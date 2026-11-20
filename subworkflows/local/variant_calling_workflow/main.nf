//
// Subworkflow for germline small-variant calling with DeepVariant (WES model).
// Calls are restricted to the capture targets, padded so that variants just outside
// them (e.g. at splice sites) are still called. Outputs a VCF and a gVCF per sample, a clean
// VCF (PASS only, normalised, optionally flagged for difficult regions) for annotation and
// benchmarking, and bcftools stats for MultiQC.
//

include { BEDTOOLS_SLOP } from '../../../modules/nf-core/bedtools/slop/main'
include { DEEPVARIANT   } from '../../nf-core/deepvariant/main'
include { BCFTOOLS_STATS } from '../../../modules/nf-core/bcftools/stats/main'
include { BCFTOOLS_VIEW  } from '../../../modules/nf-core/bcftools/view/main'
include { BCFTOOLS_NORM  } from '../../../modules/nf-core/bcftools/norm/main'
include { BCFTOOLS_ANNOTATE } from '../../../modules/nf-core/bcftools/annotate/main'

workflow VARIANT_CALLING_WORKFLOW {

    take:
    ch_bam_bai      // channel: [ val(meta), path(bam), path(bai) ] duplicate-marked, indexed BAMs
    ch_fasta        // channel: [ val(meta), path(fasta) ], value channel
    ch_fai          // channel: [ val(meta), path(fai) ], value channel
    target_bed      // path: BED of capture target regions
    padding         // val: bp added to each side of every target region
    par_bed         // path: BED of pseudoautosomal regions (kept diploid for haploid-called samples)
    difficult_bed   // path or null: bgzipped, tabix-indexed labelled BED of difficult regions
                    //   (null: the clean VCF isn't flagged)

    main:
    ch_versions = channel.empty()

    //
    // MODULE: Pad the targets. The .fai is the genome file, so regions are clipped at contig ends.
    // DeepVariant merges any regions that overlap after padding.
    //
    BEDTOOLS_SLOP(
        channel.value([ [ id: target_bed.baseName ], target_bed ]),
        ch_fai.map { _meta, fai -> fai }
    )
    def ch_regions = BEDTOOLS_SLOP.out.bed.map { _meta, bed -> bed } // a value channel (single input)

    //
    // SUBWORKFLOW: DeepVariant make_examples -> call_variants -> postprocess_variants.
    // The WES model is selected in conf/modules.config.
    //
    DEEPVARIANT(
        ch_bam_bai.combine(ch_regions), // [ meta, bam, bai, regions ]
        ch_fasta,
        ch_fai,
        [ [:], [] ],    // no .gzi: the FASTA isn't bgzip-compressed
        channel.value([ [ id: par_bed.baseName ], par_bed ]), // PARs stay diploid in male samples (haploid flags in conf/modules.config)
        false           // no read phasing
    )

    //
    // MODULE: Variant summary statistics (counts, Ts/Tv, indel lengths, per-sample het/hom)
    // for each VCF. PASS-only and per-sample stats are set in conf/modules.config.
    //
    BCFTOOLS_STATS(
        DEEPVARIANT.out.vcf.join(DEEPVARIANT.out.vcf_index, failOnMismatch: true), // [ meta, vcf, tbi ]
        [ [:], [] ],    // no regions: the VCF only covers the padded targets already
        [ [:], [] ],    // no targets
        [ [:], [] ],    // no samples file
        [ [:], [] ],    // no exons file
        [ [:], [] ]     // no reference: skips the indel repeat-context stats
    )

    //
    // MODULES: Clean VCF for annotation and benchmarking. Options in conf/modules.config.
    // 1. Split multi-allelic sites and left-align indels against the reference, so the same
    //    variant always has the same representation.
    // 2. Keep PASS records (DeepVariant's VCF also holds RefCall/NoCall) where the sample carries
    //    the ALT allele. Filtering after splitting matters: splitting e.g. a 0/1 site with two
    //    ALTs gives a 0/0 record for the ALT the sample doesn't carry, which must be dropped.
    // The raw VCF and gVCF are kept unchanged.
    //
    BCFTOOLS_NORM(
        DEEPVARIANT.out.vcf.join(DEEPVARIANT.out.vcf_index, failOnMismatch: true), // [ meta, vcf, tbi ]
        ch_fasta,
        ch_fai      // patched module input: staged so the .fai isn't rebuilt
    )

    BCFTOOLS_VIEW(
        BCFTOOLS_NORM.out.vcf.join(BCFTOOLS_NORM.out.index, failOnMismatch: true),
        [],     // no regions
        [],     // no targets
        []      // no samples file
    )

    //
    // MODULE: Flag clean-VCF calls in difficult regions (segmental duplications, low mappability,
    // MHC, repeats): INFO/DIFFICULT gets the overlapping region's label from difficult_bed's 4th
    // column, e.g. SEGDUP,LOWMAP. Calls are flagged for review, not removed. Options in
    // conf/modules.config. Skipped without a BED; the clean VCF is then BCFTOOLS_VIEW's.
    //
    def ch_vcf_clean       = BCFTOOLS_VIEW.out.vcf
    def ch_vcf_clean_index = BCFTOOLS_VIEW.out.index
    if (difficult_bed) {
        BCFTOOLS_ANNOTATE(
            BCFTOOLS_VIEW.out.vcf
                .join(BCFTOOLS_VIEW.out.index, failOnMismatch: true)
                .map { meta, vcf, tbi -> [
                    meta, vcf, tbi,
                    difficult_bed, file("${difficult_bed}.tbi", checkIfExists: true),
                    [],     // no columns file: -c is set in conf/modules.config
                    file("${projectDir}/assets/difficult_regions_header.txt", checkIfExists: true),
                    []      // no chromosome renaming
                ] }
        )
        ch_vcf_clean       = BCFTOOLS_ANNOTATE.out.vcf
        ch_vcf_clean_index = BCFTOOLS_ANNOTATE.out.index
    }

    emit:
    regions    = ch_regions                  // channel: path(bed) padded calling regions
    vcf        = DEEPVARIANT.out.vcf         // channel: [ val(meta), path(vcf.gz) ]
    vcf_index  = DEEPVARIANT.out.vcf_index   // channel: [ val(meta), path(vcf.gz.tbi) ]
    gvcf       = DEEPVARIANT.out.gvcf        // channel: [ val(meta), path(g.vcf.gz) ]
    gvcf_index = DEEPVARIANT.out.gvcf_index  // channel: [ val(meta), path(g.vcf.gz.tbi) ]
    stats      = BCFTOOLS_STATS.out.stats    // channel: [ val(meta), path(bcftools_stats.txt) ] for MultiQC
    vcf_clean       = ch_vcf_clean        // channel: [ val(meta), path(pass.norm.vcf.gz) ] normalised, PASS, carried alleles only (+ INFO/DIFFICULT)
    vcf_clean_index = ch_vcf_clean_index  // channel: [ val(meta), path(pass.norm.vcf.gz.tbi) ]
    versions   = ch_versions
}
