//
// Subworkflow for germline small-variant calling with DeepVariant (WES model).
// Calls are restricted to the capture targets, padded so that variants just outside
// them (e.g. at splice sites) are still called. Outputs a VCF and a gVCF per sample,
// and bcftools stats on each VCF for MultiQC.
//

include { BEDTOOLS_SLOP } from '../../../modules/nf-core/bedtools/slop/main'
include { DEEPVARIANT   } from '../../nf-core/deepvariant/main'
include { BCFTOOLS_STATS } from '../../../modules/nf-core/bcftools/stats/main'

workflow VARIANT_CALLING_WORKFLOW {

    take:
    ch_bam_bai      // channel: [ val(meta), path(bam), path(bai) ] duplicate-marked, indexed BAMs
    ch_fasta        // channel: [ val(meta), path(fasta) ], value channel
    ch_fai          // channel: [ val(meta), path(fai) ], value channel
    target_bed      // path: BED of capture target regions
    padding         // val: bp added to each side of every target region
    par_bed         // path: BED of pseudoautosomal regions (kept diploid for haploid-called samples)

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

    emit:
    regions    = ch_regions                  // channel: path(bed) padded calling regions
    vcf        = DEEPVARIANT.out.vcf         // channel: [ val(meta), path(vcf.gz) ]
    vcf_index  = DEEPVARIANT.out.vcf_index   // channel: [ val(meta), path(vcf.gz.tbi) ]
    gvcf       = DEEPVARIANT.out.gvcf        // channel: [ val(meta), path(g.vcf.gz) ]
    gvcf_index = DEEPVARIANT.out.gvcf_index  // channel: [ val(meta), path(g.vcf.gz.tbi) ]
    stats      = BCFTOOLS_STATS.out.stats    // channel: [ val(meta), path(bcftools_stats.txt) ] for MultiQC
    versions   = ch_versions
}
