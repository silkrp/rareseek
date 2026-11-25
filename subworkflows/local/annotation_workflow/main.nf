//
// Subworkflow to annotate the clean (PASS, normalised) VCF with Ensembl VEP:
// consequences on Ensembl + RefSeq transcripts (MANE Select flagged), HGVS, gene symbols,
// SIFT/PolyPhen, existing variant IDs and ClinVar significance, and gnomAD v4.1 exome and
// genome allele frequencies from the VEP cache. Options in conf/modules.config.
//

include { ENSEMBLVEP_VEP } from '../../../modules/nf-core/ensemblvep/vep/main'

workflow ANNOTATION_WORKFLOW {

    take:
    ch_vcf            // channel: [ val(meta), path(vcf.gz) ] clean VCF (PASS, normalised)
    ch_fasta          // channel: [ val(meta), path(fasta) ], value channel (for HGVS)
    ch_fai            // channel: [ val(meta), path(fai) ], value channel
    vep_cache         // path: VEP cache directory (holding <species>[_merged]/<version>_<assembly>/)
    vep_genome        // val: assembly, e.g. GRCh38
    vep_species       // val: species, e.g. homo_sapiens
    vep_cache_version // val: cache version, must match the VEP release (115)

    main:
    ch_versions = channel.empty()

    //
    // MODULE: VEP, offline, using the cache's built-in gnomAD frequencies
    //
    ENSEMBLVEP_VEP(
        ch_vcf.map { meta, vcf -> [ meta, vcf, [] ] }, // no per-sample custom annotation files
        vep_genome,
        vep_species,
        vep_cache_version,
        channel.value([ [ id: 'vep_cache' ], vep_cache ]),
        ch_fasta,
        // Extra files are only staged into the task folder. The .fai goes there so VEP finds it
        // next to the FASTA instead of building its own per sample. Plugin/custom annotation
        // data would be added to this list too.
        ch_fai.map { _meta, fai -> [ fai ] }
    )

    emit:
    vcf      = ENSEMBLVEP_VEP.out.vcf                                       // channel: [ val(meta), path(vcf.gz) ] annotated VCF
    tbi      = ENSEMBLVEP_VEP.out.tbi                                       // channel: [ val(meta), path(vcf.gz.tbi) ]
    report   = ENSEMBLVEP_VEP.out.report.map { _meta, _proc, _tool, html -> html } // channel: path(html) VEP summary, for MultiQC
    versions = ch_versions
}
