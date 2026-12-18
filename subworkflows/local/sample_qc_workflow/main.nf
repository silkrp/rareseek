//
// Subworkflow for per-sample QC on the duplicate-marked BAMs:
//  - sex check: sex inferred by ngs-bits SampleGender (three methods), compared with the declared sex
//  - somalier: sample identity, relatedness and sex checks across the batch
//  - VerifyBamID2: cross-sample contamination
// somalier and VerifyBamID2 run only if their resource files are supplied.
//

include { NGSBITS_SAMPLEGENDER     } from '../../../modules/nf-core/ngsbits/samplegender/main'
include { SOMALIER_EXTRACT         } from '../../../modules/nf-core/somalier/extract/main'
include { SOMALIER_RELATE          } from '../../../modules/nf-core/somalier/relate/main'
include { VERIFYBAMID_VERIFYBAMID2 } from '../../../modules/nf-core/verifybamid/verifybamid2/main'

workflow SAMPLE_QC_WORKFLOW {

    take:
    ch_bam_bai          // channel: [ val(meta), path(bam), path(bai) ] duplicate-marked, indexed BAMs
    ch_fasta            // channel: [ val(meta), path(fasta) ], value channel
    ch_fai              // channel: [ val(meta), path(fai) ], value channel
    somalier_sites      // path: somalier sites VCF for the reference build, or null to skip somalier
    somalier_ped        // path: PED file of expected sexes and relationships, or null to build one from the samplesheet
    verifybamid_svd     // list: [ path(UD), path(mu), path(bed) ] VerifyBamID2 SVD resource, or null to skip
    fasta               // path: reference FASTA (VerifyBamID2 takes it as a plain path)

    main:
    ch_versions = channel.empty()

    def ch_somalier_pairs   = channel.empty()
    def ch_somalier_samples = channel.empty()
    def ch_somalier_html    = channel.empty()
    def ch_verifybamid      = channel.empty()

    //
    // MODULE: Sex check with ngs-bits SampleGender, three independent methods per sample:
    //   xy:   ratio of chrY to chrX reads (amount of Y)
    //   hetx: fraction of heterozygous known SNPs on chrX (number of X chromosomes)
    //   sry:  mean coverage of SRY (in the capture targets)
    // Each BAM is paired with each method; the method travels in meta.sex_method (used for the
    // output names in conf/modules.config) and in the method input. Default thresholds (tool's).
    //
    def ch_samplegender_in = ch_bam_bai
        .combine(channel.of('xy', 'hetx', 'sry'))
        .multiMap { meta, bam, bai, method ->
            bam:    [ meta + [ sex_method: method ], bam, bai ]
            method: method
        }

    NGSBITS_SAMPLEGENDER(
        ch_samplegender_in.bam,
        ch_fasta,
        ch_fai,
        ch_samplegender_in.method
    )

    //
    // Combine the three calls per sample and compare with the sex declared in the samplesheet
    // (which is what DeepVariant's haploid calling uses). Mismatches are reported, never
    // "corrected". Disagreeing methods (e.g. Y present but heterozygous X, as in XXY) -> CHECK.
    //
    def ch_sex_check = NGSBITS_SAMPLEGENDER.out.tsv
        .map { meta, tsv -> [ meta.id, meta.subMap(meta.keySet() - 'sex_method'), meta.sex_method, parseSampleGender(tsv.text) ] }
        .groupTuple(size: 3)
        .map { _id, metas, methods, results ->
            def meta     = metas[0]
            def by       = [ methods, results ].transpose().collectEntries { method, result -> [ method, result ] }
            def calls    = by.values()*.gender.findAll { gender -> gender in [ 'male', 'female' ] }.unique()
            def inferred = calls.size() == 1 ? calls[0] : calls ? 'discordant' : 'unknown'
            def declared = meta.sex ?: 'unknown'
            def status   = declared == 'unknown'                      ? 'NOT DECLARED'
                         : inferred in [ 'discordant', 'unknown' ]    ? 'CHECK'
                         : inferred == declared                       ? 'OK'
                         : 'MISMATCH'
            def summary  = [ 'xy', 'hetx', 'sry' ].collect { method -> "${method} ${by[method].gender} (${by[method].value})" }.join(', ')
            if (status == 'MISMATCH' || status == 'CHECK') {
                log.warn "Sex check ${status} for ${meta.id}: declared ${declared}, inferred ${inferred} (${summary}). " +
                    "Check for a sample swap or sex chromosome aneuploidy."
            }
            [
                meta.id, declared, inferred,
                by.xy.gender,   by.xy.value,
                by.hetx.gender, by.hetx.value,
                by.sry.gender,  by.sry.value,
                status
            ].join('\t')
        }
        .collectFile(
            name:     'sex_check_mqc.tsv',
            seed:     sexCheckHeader(),
            newLine:  true,
            sort:     true,
            storeDir: "${params.outdir}/sex_check"
        )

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

        // PED file: the one supplied, or one built from the declared sexes, so that
        // somalier's own sex check compares against them (1 = male, 2 = female, 0 = unknown)
        def ch_ped = somalier_ped
            ? channel.value(somalier_ped)
            : ch_bam_bai
                .map { meta, _bam, _bai ->
                    def sex_code = [ male: 1, female: 2 ][ meta.sex ] ?: 0
                    [ meta.id, meta.id, 0, 0, sex_code, -9 ].join('\t')
                }
                .collectFile(name: 'samples.ped', newLine: true, sort: true)

        SOMALIER_RELATE(
            SOMALIER_EXTRACT.out.extract
                .map { _meta, extract -> extract }
                .collect()
                .combine(ch_ped)
                .map { items -> [ [ id: 'somalier' ], items[0..-2], items[-1] ] },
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
            fasta,
            ch_fai.map { _meta, fai -> fai } // patched module input: staged so the .fai isn't rebuilt
        )
        ch_verifybamid = VERIFYBAMID_VERIFYBAMID2.out.self_sm
    } else {
        log.warn "No --verifybamid_svd_prefix given: skipping VerifyBamID2 contamination estimates."
    }

    emit:
    sex_check        = ch_sex_check        // channel: path(sex_check_mqc.tsv) for MultiQC
    somalier_pairs   = ch_somalier_pairs   // channel: [ val(meta), path(pairs.tsv) ] for MultiQC
    somalier_samples = ch_somalier_samples // channel: [ val(meta), path(samples.tsv) ] for MultiQC
    somalier_html    = ch_somalier_html    // channel: [ val(meta), path(html) ] interactive report
    verifybamid      = ch_verifybamid      // channel: [ val(meta), path(selfSM) ] for MultiQC
    versions         = ch_versions
}

//
// Parse a SampleGender TSV (a "#file" header line, then one line per BAM) into the call and the
// method's metric: xy -> ratio_chry_chrx, hetx -> het_fraction, sry -> coverage_sry. Calls other
// than male/female (e.g. between the thresholds) count as unknown.
//
def parseSampleGender(String text) {
    def lines = text.readLines().findAll { line -> line.trim() }
    if (lines.size() < 2) {
        return [ gender: 'unknown', value: 'NA' ]
    }
    def row    = [ lines[0].replaceFirst(/^#/, '').split('\t') as List, lines[1].split('\t') as List ].transpose().collectEntries { key, value -> [ key, value ] }
    def gender = row.gender in [ 'male', 'female' ] ? row.gender : 'unknown'
    def value  = row.ratio_chry_chrx ?: row.het_fraction ?: row.coverage_sry ?: 'NA'
    return [ gender: gender, value: value ]
}

// MultiQC custom content header for the sex check table
def sexCheckHeader() {
    return [
        "# id: 'sex_check'",
        "# section_name: 'Sex check'",
        "# description: 'Declared sex (samplesheet) compared with sex inferred by ngs-bits SampleGender. " +
            "xy: chrY/chrX read ratio (female <= 0.06, male >= 0.09); hetx: heterozygous fraction of known chrX SNPs " +
            "(male <= 0.05, female >= 0.25); sry: SRY mean coverage (male >= 20). Inferred sex is the call the methods agree on; " +
            "methods that disagree (e.g. XXY) or make no call give CHECK. Haploid chrX/chrY calling uses the declared sex.'",
        "# plot_type: 'table'",
        "Sample\tDeclared sex\tInferred sex\txy call\tchrY/chrX reads\thetx call\tchrX het fraction\tsry call\tSRY coverage\tStatus"
    ].join('\n')
}
