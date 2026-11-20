//
// Subworkflow for per-sample QC on the duplicate-marked BAMs:
//  - sex check: sex inferred from chrX/chrY coverage, compared with the declared sex
//  - somalier: sample identity, relatedness and sex checks across the batch
//  - VerifyBamID2: cross-sample contamination
// somalier and VerifyBamID2 run only if their resource files are supplied.
//

include { SOMALIER_EXTRACT         } from '../../../modules/nf-core/somalier/extract/main'
include { SOMALIER_RELATE          } from '../../../modules/nf-core/somalier/relate/main'
include { VERIFYBAMID_VERIFYBAMID2 } from '../../../modules/nf-core/verifybamid/verifybamid2/main'

workflow SAMPLE_QC_WORKFLOW {

    take:
    ch_bam_bai          // channel: [ val(meta), path(bam), path(bai) ] duplicate-marked, indexed BAMs
    ch_mosdepth_summary // channel: [ val(meta), path(mosdepth.summary.txt) ] per-contig coverage over the targets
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
    // Sex check: infer each sample's sex from mosdepth's chrX/chrY coverage relative to the
    // autosomes and compare it with the sex declared in the samplesheet (which is what
    // DeepVariant's haploid calling uses). Mismatches are reported, never "corrected".
    //
    def ch_sex_check = ch_mosdepth_summary
        .map { meta, summary ->
            def inferred = inferSex(summary.text)
            def declared = meta.sex ?: 'unknown'
            def status   = declared == 'unknown'          ? 'NOT DECLARED'
                         : inferred.sex == 'ambiguous'    ? 'CHECK'
                         : inferred.sex == declared       ? 'OK'
                         : 'MISMATCH'
            if (status == 'MISMATCH' || status == 'CHECK') {
                log.warn "Sex check ${status} for ${meta.id}: declared ${declared}, inferred ${inferred.sex} " +
                    "(chrX/autosome ${inferred.x_ratio}, chrY/autosome ${inferred.y_ratio}). " +
                    "Check for a sample swap or sex chromosome aneuploidy."
            }
            [ meta.id, declared, inferred.sex, inferred.x_ratio, inferred.y_ratio, status ].join('\t')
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
// Infer sex from a mosdepth summary (columns: chrom, length, bases, mean, min, max), using the
// "<contig>_region" rows, i.e. coverage over the target regions only:
//   male:      chrX/autosome < 0.75 and chrY/autosome >= 0.25 (one X, Y present)
//   female:    chrX/autosome >= 0.85 and chrY/autosome < 0.10 (two X, no Y)
//   ambiguous: anything else, e.g. XXY or X0, contamination, or too little coverage
//
def inferSex(String summary) {
    def autosomes = (1..22).collectMany { n -> [ "chr${n}_region".toString(), "${n}_region".toString() ] } as Set
    def auto_len   = 0L
    def auto_bases = 0L
    def mean = [:]
    summary.readLines().drop(1).each { line ->
        def f = line.split('\t')
        if (f.size() < 4) { return }
        if (f[0] in autosomes) {
            auto_len   += f[1] as long
            auto_bases += f[2] as long
        }
        mean[f[0]] = f[3] as double
    }
    def auto_mean = auto_len ? auto_bases / auto_len : 0
    if (!auto_mean) {
        return [ sex: 'ambiguous', x_ratio: 'NA', y_ratio: 'NA' ]
    }
    def x = (mean['chrX_region'] ?: mean['X_region'] ?: 0) / auto_mean
    def y = (mean['chrY_region'] ?: mean['Y_region'] ?: 0) / auto_mean
    def sex = (x < 0.75 && y >= 0.25) ? 'male'
            : (x >= 0.85 && y < 0.10) ? 'female'
            : 'ambiguous'
    return [ sex: sex, x_ratio: String.format('%.3f', x), y_ratio: String.format('%.3f', y) ]
}

// MultiQC custom content header for the sex check table
def sexCheckHeader() {
    return [
        "# id: 'sex_check'",
        "# section_name: 'Sex check'",
        "# description: 'Declared sex (samplesheet) compared with sex inferred from chrX/chrY coverage over the targets. " +
            "Male: chrX/autosome < 0.75 and chrY/autosome >= 0.25; female: chrX/autosome >= 0.85 and chrY/autosome < 0.10. " +
            "Haploid chrX/chrY calling uses the declared sex.'",
        "# plot_type: 'table'",
        "Sample\tDeclared sex\tInferred sex\tchrX/autosome\tchrY/autosome\tStatus"
    ].join('\n')
}
