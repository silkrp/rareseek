//
// Subworkflow for per-sample QC on the duplicate-marked BAMs:
//  - somalier: sample identity, relatedness and sex checks across the batch
//  - VerifyBamID2: cross-sample contamination
// Each tool runs only if its resource files are supplied.
//

include { SOMALIER_EXTRACT         } from '../../../modules/nf-core/somalier/extract/main'
include { SOMALIER_RELATE          } from '../../../modules/nf-core/somalier/relate/main'
include { VERIFYBAMID_VERIFYBAMID2 } from '../../../modules/nf-core/verifybamid/verifybamid2/main'

workflow SAMPLE_QC_WORKFLOW {

    take:
    ch_bam_bai        // channel: [ val(meta), path(bam), path(bai) ] duplicate-marked, indexed BAMs
    ch_fasta          // channel: [ val(meta), path(fasta) ], value channel
    ch_fai            // channel: [ val(meta), path(fai) ], value channel
    somalier_sites    // path: somalier sites VCF for the reference build, or null to skip somalier
    somalier_ped      // path: PED file of expected sexes and relationships, or null
    verifybamid_svd   // list: [ path(UD), path(mu), path(bed) ] VerifyBamID2 SVD resource, or null to skip
    fasta             // path: reference FASTA (VerifyBamID2 takes it as a plain path)

    main:
    ch_versions = channel.empty()

    def ch_somalier_pairs   = channel.empty()
    def ch_somalier_samples = channel.empty()
    def ch_somalier_html    = channel.empty()
    def ch_verifybamid      = channel.empty()

    //
    // MODULES: somalier extracts genotypes at known polymorphic sites from each BAM,
    // then relates all samples in the run together
    //
    if (somalier_sites) {
        SOMALIER_EXTRACT(
            ch_bam_bai,
            ch_fasta,
            ch_fai,
            channel.value([ [ id: 'somalier_sites' ], somalier_sites ])
        )

        SOMALIER_RELATE(
            SOMALIER_EXTRACT.out.extract
                .map { _meta, extract -> extract }
                .collect()
                .map { extracts -> [ [ id: 'somalier' ], extracts, somalier_ped ?: [] ] },
            [],         // no sample groups
            [ [:], [] ] // sites only needed for VCF input
        )
        ch_somalier_pairs   = SOMALIER_RELATE.out.pairs_tsv
        ch_somalier_samples = SOMALIER_RELATE.out.samples_tsv
        ch_somalier_html    = SOMALIER_RELATE.out.html
    } else {
        log.warn "No --somalier_sites given: skipping somalier sample identity, relatedness and sex checks."
    }

    //
    // MODULE: VerifyBamID2 estimates contamination from allele balance at common SNPs
    //
    if (verifybamid_svd) {
        VERIFYBAMID_VERIFYBAMID2(
            ch_bam_bai,
            channel.value(verifybamid_svd),
            [],     // no reference VCF: the SVD resource is used instead
            fasta
        )
        ch_verifybamid = VERIFYBAMID_VERIFYBAMID2.out.self_sm
    } else {
        log.warn "No --verifybamid_svd_prefix given: skipping VerifyBamID2 contamination estimates."
    }

    emit:
    somalier_pairs   = ch_somalier_pairs   // channel: [ val(meta), path(pairs.tsv) ] for MultiQC
    somalier_samples = ch_somalier_samples // channel: [ val(meta), path(samples.tsv) ] for MultiQC
    somalier_html    = ch_somalier_html    // channel: [ val(meta), path(html) ] interactive report
    verifybamid      = ch_verifybamid      // channel: [ val(meta), path(selfSM) ] for MultiQC
    versions         = ch_versions
}
