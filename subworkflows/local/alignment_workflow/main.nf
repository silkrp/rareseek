//
// Subworkflow to trim, align, mark duplicates and QC exome reads against the reference genome.
// Its BAMs feed germline variant calling (DeepVariant) and sample QC (somalier, VerifyBamID2).
//

include { FASTP                           } from '../../../modules/nf-core/fastp/main'
include { BWAMEM3_INDEX                   } from '../../../modules/nf-core/bwamem3/index/main'
include { BWAMEM3_MEM                     } from '../../../modules/nf-core/bwamem3/mem/main'
include { SAMTOOLS_FAIDX                  } from '../../../modules/nf-core/samtools/faidx/main'
include { PICARD_CREATESEQUENCEDICTIONARY } from '../../../modules/nf-core/picard/createsequencedictionary/main'
include { SAMBAMBA_MARKDUP                } from '../../../modules/nf-core/sambamba/markdup/main'
include { SAMTOOLS_FLAGSTAT               } from '../../../modules/nf-core/samtools/flagstat/main'
include { SAMTOOLS_STATS                  } from '../../../modules/nf-core/samtools/stats/main'
include { MOSDEPTH                        } from '../../../modules/nf-core/mosdepth/main'
include { PICARD_COLLECTHSMETRICS         } from '../../../modules/nf-core/picard/collecthsmetrics/main'

workflow ALIGNMENT_WORKFLOW {

    take:
    ch_samplesheet  // channel: [ val(meta), [ fastq_1, fastq_2 ] ] read in from --input
    fasta           // path: reference FASTA
    bwa_index       // path: BWA-MEM3 index folder for `fasta`, or null to build one
    fai             // path: samtools .fai index for `fasta`, or null to build one
    dict            // path: Picard sequence dictionary for `fasta`, or null to build one
    target_bed      // path: BED of capture target regions
    bait_bed        // path: BED of capture bait regions (the target BED if the kit's bait BED isn't available)

    main:
    ch_versions = channel.empty()

    //
    // MODULE: Run fastp to trim adapters and filter reads
    //
    FASTP (
        ch_samplesheet.map { meta, reads -> [ meta, reads, [] ] }, // no adapter FASTA: fastp auto-detects adapters
        false,  // discard_trimmed_pass: keep the trimmed reads, needed for alignment
        false,  // save_trimmed_fail: don't write reads that fail filtering
        false   // save_merged: don't merge read pairs
    )

    //
    // Reference indexes: each one is built only if it wasn't supplied.
    // All are value channels (single input), so they're reused for every sample.
    //
    def ch_fasta = channel.value([ [ id: fasta.baseName ], fasta ])

    // MODULE: BWA-MEM3 index
    def ch_index
    if (bwa_index) {
        ch_index = channel.value([ [ id: fasta.baseName ], bwa_index ])
    } else {
        BWAMEM3_INDEX(ch_fasta)
        ch_index = BWAMEM3_INDEX.out.index
    }

    // MODULE: samtools .fai index
    def ch_fai
    if (fai) {
        ch_fai = channel.value([ [ id: fasta.baseName ], fai ])
    } else {
        SAMTOOLS_FAIDX(ch_fasta.map { meta, fa -> [ meta, fa, [] ] }, false)
        ch_fai = SAMTOOLS_FAIDX.out.fai
    }

    // MODULE: Picard sequence dictionary (<fasta basename>.dict), needed by Picard and GATK tools
    def ch_dict
    if (dict) {
        ch_dict = channel.value([ [ id: fasta.baseName ], dict ])
    } else {
        PICARD_CREATESEQUENCEDICTIONARY(ch_fasta)
        ch_dict = PICARD_CREATESEQUENCEDICTIONARY.out.reference_dict
    }

    //
    // MODULE: Align trimmed reads with BWA-MEM3 and coordinate-sort the BAM.
    // Read groups (-R) are set in conf/modules.config.
    //
    BWAMEM3_MEM (
        FASTP.out.reads,
        ch_index,
        ch_fasta,
        true,   // sort_bam: sambamba markdup needs coordinate-sorted input
        false   // index_format: no index here, sambamba indexes the marked BAM
    )

    //
    // MODULE: Mark (not remove) PCR and optical duplicates with sambamba.
    // sambamba writes <prefix>.bam.bai alongside the BAM.
    //
    SAMBAMBA_MARKDUP(BWAMEM3_MEM.out.aligned)

    def ch_bam_bai = SAMBAMBA_MARKDUP.out.bam
        .join(SAMBAMBA_MARKDUP.out.bai, failOnMismatch: true) // [ meta, bam, bai ]; fail loudly if an index is missing

    //
    // MODULES: Alignment statistics for each duplicate-marked BAM (flagstat and stats report the duplicate rate)
    //
    SAMTOOLS_FLAGSTAT(ch_bam_bai)
    SAMTOOLS_STATS(
        ch_bam_bai,
        ch_fasta.map { meta, fa -> [ meta, fa, [] ] } // reference for mismatch-based error rates; .fai built by samtools
    )

    //
    // MODULE: Coverage, overall and across the target regions.
    // Depth thresholds and --no-per-base are set in conf/modules.config.
    //
    MOSDEPTH(
        ch_bam_bai.map { meta, bam, bai -> [ meta, bam, bai, target_bed ] },
        ch_fasta,   // only needed for CRAM input
        []          // no quantized coverage bins
    )

    //
    // MODULE: Capture QC: on-target rate, fold-80 penalty, % of target bases at each depth.
    // The module converts the BEDs to Picard interval lists itself, using the sequence dictionary.
    //
    PICARD_COLLECTHSMETRICS(
        ch_bam_bai.map { meta, bam, bai -> [ meta, bam, bai, bait_bed, target_bed ] },
        ch_fasta,
        ch_fai,
        ch_dict,
        [ [:], [] ] // no .gzi: the FASTA isn't bgzip-compressed
    )

    emit:
    reads            = FASTP.out.reads                // channel: [ val(meta), [ fastq_1, fastq_2 ] ] trimmed reads
    fastp_json       = FASTP.out.json                 // channel: [ val(meta), path(json) ] for MultiQC
    bam_bai          = ch_bam_bai                     // channel: [ val(meta), path(bam), path(bai) ] sorted, duplicate-marked, indexed BAM
    fasta            = ch_fasta                       // channel: [ val(meta), path(fasta) ], value channel
    fai              = ch_fai                         // channel: [ val(meta), path(fai) ], value channel
    dict             = ch_dict                        // channel: [ val(meta), path(dict) ], value channel
    flagstat         = SAMTOOLS_FLAGSTAT.out.flagstat // channel: [ val(meta), path(flagstat) ] for MultiQC
    stats            = SAMTOOLS_STATS.out.stats       // channel: [ val(meta), path(stats) ] for MultiQC
    mosdepth_global  = MOSDEPTH.out.global_txt        // channel: [ val(meta), path(txt) ] for MultiQC
    mosdepth_summary = MOSDEPTH.out.summary_txt       // channel: [ val(meta), path(txt) ] for MultiQC
    mosdepth_region  = MOSDEPTH.out.regions_txt       // channel: [ val(meta), path(txt) ] for MultiQC
    hsmetrics        = PICARD_COLLECTHSMETRICS.out.metrics // channel: [ val(meta), path(metrics) ] for MultiQC
    versions         = ch_versions
}
