//
// Optional subworkflow for benchmarking against a truth set (e.g. a Genome in a Bottle sample
// with its GIAB benchmark VCF and confident-regions BED). Runs only for samples listed in
// --benchmark_truth. Using RTG vcfeval:
//  - raw DeepVariant VCF and clean (PASS, normalised) VCF, genotype-aware and allele-only
//    (--squash-ploidy), within the truth confident regions restricted to the capture targets;
//    raw and clean are checked to agree
//  - clean VCF also over the padded calling regions, to see how the target flanks perform
//  - clean VCF per stratification (e.g. GIAB homopolymers, segdups, low mappability), if
//    --benchmark_stratifications is given
//  - ROC plots (SNV and non-SNV) per sample
//  - hap.py (GA4GH standard, vcfeval engine) on the clean VCF, with the same stratifications;
//    its summary.csv is read by MultiQC
//

include { RTGTOOLS_FORMAT             } from '../../../modules/nf-core/rtgtools/format/main'
include { RTGTOOLS_VCFEVAL            } from '../../../modules/nf-core/rtgtools/vcfeval/main'
include { RTGTOOLS_ROCPLOT            } from '../../../modules/nf-core/rtgtools/rocplot/main'
include { BEDTOOLS_INTERSECT          } from '../../../modules/nf-core/bedtools/intersect/main'
include { RTGTOOLS_VCFEVAL_STRATIFIED } from '../../../modules/local/rtgtools_vcfeval_stratified/main'
include { HAPPY_HAPPY                 } from '../../../modules/nf-core/happy/happy/main'

workflow BENCHMARK_WORKFLOW {

    take:
    ch_raw_vcf       // channel: [ val(meta), path(vcf.gz), path(tbi) ] raw DeepVariant VCF
    ch_clean_vcf     // channel: [ val(meta), path(vcf.gz), path(tbi) ] clean (PASS, normalised) VCF
    ch_truth         // channel: [ val(sample id as string), path(truth_vcf), path(truth_tbi) or [], path(truth_bed) ]
    target_bed       // path: capture targets (unpadded); vcfeval --bed-regions
    ch_padded_bed    // channel: path(bed) padded calling regions, value channel
    stratifications  // list: [ path(tsv), [ path(bed), ... ] ] stratification BEDs, or null to skip
    fasta            // path: reference FASTA
    ch_fai           // channel: [ val(meta), path(fai) ], value channel (for hap.py)
    sdf              // path: RTG SDF of the reference, or null to build one

    main:
    ch_versions = channel.empty()

    //
    // MODULE: RTG SDF of the reference, built only if it wasn't supplied
    //
    def ch_sdf
    if (sdf) {
        ch_sdf = channel.value([ [ id: fasta.baseName ], sdf ])
    } else {
        RTGTOOLS_FORMAT(channel.value([ [ id: fasta.baseName, single_end: true ], fasta, [], [] ]))
        ch_sdf = RTGTOOLS_FORMAT.out.sdf
    }

    //
    // Comparisons, for samples that have a truth set only:
    //   targets: raw and clean VCF x genotype and allele matching
    //   padded:  clean VCF x genotype and allele matching, over the padded calling regions
    //
    def ch_sample_vcfs = ch_raw_vcf
        .map { meta, vcf, tbi -> [ meta.id.toString(), meta + [ vcf_set: 'raw' ], vcf, tbi ] }
        .mix(ch_clean_vcf.map { meta, vcf, tbi -> [ meta.id.toString(), meta + [ vcf_set: 'clean' ], vcf, tbi ] })
        .combine(ch_truth, by: 0) // keeps only samples listed in --benchmark_truth

    def ch_queries = ch_sample_vcfs
        .combine(channel.of('genotype', 'allele'))
        .combine(ch_padded_bed)
        .flatMap { _id, meta, vcf, tbi, truth_vcf, truth_tbi, truth_bed, match, padded_bed ->
            def runs = [ [ meta + [ match: match, regions: 'targets' ], vcf, tbi, truth_vcf, truth_tbi, truth_bed, target_bed ] ]
            if (meta.vcf_set == 'clean') {
                runs << [ meta + [ match: match, regions: 'padded' ], vcf, tbi, truth_vcf, truth_tbi, truth_bed, padded_bed ]
            }
            runs
        }

    //
    // MODULE: RTG vcfeval. --squash-ploidy for the allele-only runs is set in conf/modules.config.
    //
    RTGTOOLS_VCFEVAL(ch_queries, ch_sdf)

    //
    // Summary table: precision/recall/F1 for SNVs and non-SNVs (indels etc.) with no score
    // threshold, from the last line of vcfeval's ROC files. The raw and clean VCFs over the
    // targets should give identical results; a difference is flagged in the table and the log.
    //
    def ch_summary = RTGTOOLS_VCFEVAL.out.snp_roc
        .join(RTGTOOLS_VCFEVAL.out.non_snp_roc, failOnMismatch: true)
        .flatMap { meta, snp_roc, non_snp_roc -> [ rocCounts(meta, 'SNV', snp_roc), rocCounts(meta, 'non-SNV', non_snp_roc) ] }
        .collect(flat: false)
        .map { rows -> benchmarkTable(rows) }
        .collectFile(name: 'benchmark_mqc.tsv', storeDir: "${params.outdir}/benchmark")

    //
    // MODULE: ROC plots per sample (one SNV and one non-SNV plot, all target-region runs)
    //
    def ch_roc = RTGTOOLS_VCFEVAL.out.snp_roc.map { meta, roc -> [ meta, 'SNV', roc ] }
        .mix(RTGTOOLS_VCFEVAL.out.non_snp_roc.map { meta, roc -> [ meta, 'non-SNV', roc ] })
        .filter { meta, _type, _roc -> meta.regions == 'targets' }
        .map { meta, type, roc -> [ [ id: meta.id, plot: type ], roc ] }
        .groupTuple()
    RTGTOOLS_ROCPLOT(ch_roc)

    //
    // MODULE: truth confident regions within the targets, per sample (evaluation regions for the
    // stratified vcfeval runs, and hap.py's target regions)
    //
    BEDTOOLS_INTERSECT(
        ch_truth.map { id, _truth_vcf, _truth_tbi, truth_bed -> [ [ id: id ], truth_bed, target_bed ] },
        [ [:], [] ],    // no genome file
        'bed'
    )
    def ch_eval_bed = BEDTOOLS_INTERSECT.out.intersect.map { meta, bed -> [ meta.id, bed ] }

    //
    // MODULES: Stratified results (clean VCF, genotype and allele matching), one vcfeval per
    // stratification BED within the evaluation regions.
    //
    def ch_stratified = channel.empty()
    if (stratifications) {
        def ch_strat_queries = ch_sample_vcfs
            .filter { _id, meta, _vcf, _tbi, _truth_vcf, _truth_tbi, _truth_bed -> meta.vcf_set == 'clean' }
            .combine(ch_eval_bed, by: 0)
            .combine(channel.of('genotype', 'allele'))
            .map { _id, meta, vcf, tbi, truth_vcf, truth_tbi, _truth_bed, eval_bed, match ->
                [ meta + [ match: match ], vcf, tbi, truth_vcf, truth_tbi, eval_bed ]
            }
        RTGTOOLS_VCFEVAL_STRATIFIED(ch_strat_queries, channel.value(stratifications), ch_sdf)
        ch_stratified = RTGTOOLS_VCFEVAL_STRATIFIED.out.table
            .map { _meta, table -> table }
            .collectFile(
                name:     'benchmark_stratified_mqc.tsv',
                seed:     stratifiedHeader(),
                newLine:  false,
                sort:     true,
                storeDir: "${params.outdir}/benchmark"
            )
    }

    //
    // MODULE: hap.py with the vcfeval engine on the clean VCF, restricted (-T) to the truth confident
    // regions within the targets, stratified if stratifications are given. Stratification BEDs are
    // staged flat, so hap.py gets a TSV of name <tab> BED file name.
    //
    def ch_happy_strat_tsv  = channel.value([ [:], [] ])
    def ch_happy_strat_beds = channel.value([ [:], [] ])
    if (stratifications) {
        def (strat_tsv, strat_beds) = stratifications
        def happy_lines = strat_tsv.readLines().findAll { line -> line.trim() }.collect { line ->
            def f = line.split('\t'); "${f[0]}\t${file(f[1]).name}"
        }
        ch_happy_strat_tsv  = channel.of(happy_lines.join('\n'))
            .collectFile(name: 'happy_stratifications.tsv', newLine: true)
            .map { tsv -> [ [ id: 'stratifications' ], tsv ] }
            .first()
        ch_happy_strat_beds = channel.value([ [ id: 'stratifications' ], strat_beds ])
    }
    HAPPY_HAPPY(
        ch_sample_vcfs
            .filter { _id, meta, _vcf, _tbi, _truth_vcf, _truth_tbi, _truth_bed -> meta.vcf_set == 'clean' }
            .combine(ch_eval_bed, by: 0)
            .map { _id, meta, vcf, _tbi, truth_vcf, _truth_tbi, _truth_bed, eval_bed -> [ meta, vcf, truth_vcf, [], eval_bed ] },
        channel.value([ [ id: fasta.baseName ], fasta ]),
        ch_fai,
        [ [:], [] ],        // no separate confident-regions BED: -T already restricts to it
        ch_happy_strat_tsv,
        ch_happy_strat_beds,
        ch_sdf
    )

    emit:
    summary    = ch_summary                  // channel: path(benchmark_mqc.tsv) for MultiQC
    stratified = ch_stratified               // channel: path(benchmark_stratified_mqc.tsv) for MultiQC
    vcfeval    = RTGTOOLS_VCFEVAL.out.summary  // channel: [ val(meta), path(summary.txt) ]
    roc_png    = RTGTOOLS_ROCPLOT.out.png    // channel: [ val(meta), path(png) ]
    happy      = HAPPY_HAPPY.out.summary_csv // channel: [ val(meta), path(summary.csv) ] for MultiQC
    versions   = ch_versions
}

//
// TP/FP/FN from a vcfeval ROC file (gzipped TSV, '#'-prefixed header lines). The last data line is
// the lowest score threshold, i.e. all calls. Columns: score, true_positives_baseline,
// false_positives, true_positives_call, false_negatives, precision, sensitivity, f_measure.
//
def rocCounts(meta, var_type, roc_gz) {
    def last = null
    new java.util.zip.GZIPInputStream(roc_gz.newInputStream()).withReader { reader ->
        reader.eachLine { line -> if (line && !line.startsWith('#')) { last = line } }
    }
    def f = last ? last.split('\t') : []
    return [ id: meta.id.toString(), vcf_set: meta.vcf_set, match: meta.match, regions: meta.regions, type: var_type,
             tp: f ? (f[1] as double) as long : 0L, fp: f ? (f[2] as double) as long : 0L, fn: f ? (f[4] as double) as long : 0L ]
}

//
// Whole benchmark table (MultiQC custom content), with the raw-vs-clean agreement check
//
def benchmarkKey(r) {
    return [ r.id, r.match, r.regions, r.type ]
}

def benchmarkTable(rows) {
    def raw = rows.findAll { r -> r.vcf_set == 'raw' }.collectEntries { r -> [ benchmarkKey(r), r ] }
    def lines = rows.sort { r -> [ r.id, r.regions, r.vcf_set, r.match, r.type ].join('.') }.collect { r ->
        def check = 'NA'
        if (r.vcf_set == 'clean' && r.regions == 'targets') {
            def other = raw[benchmarkKey(r)]
            check = (other && other.tp == r.tp && other.fp == r.fp && other.fn == r.fn) ? 'OK' : 'DIFFERS'
            if (check == 'DIFFERS') {
                log.warn "Benchmark: raw and clean VCFs differ for ${r.id} (${r.match}, ${r.type}): " +
                    "raw TP/FP/FN ${other?.tp}/${other?.fp}/${other?.fn}, clean ${r.tp}/${r.fp}/${r.fn}. " +
                    "Check the PASS filtering / normalisation step."
            }
        }
        // NA where there is nothing to divide by (e.g. no variants of that type)
        def precision = (r.tp + r.fp) ? r.tp / (r.tp + r.fp) : null
        def recall    = (r.tp + r.fn) ? r.tp / (r.tp + r.fn) : null
        def f1        = (precision != null && recall != null && precision + recall) ? 2 * precision * recall / (precision + recall) : null
        def fmt       = { x -> x == null ? 'NA' : String.format('%.4f', x) }
        [ "${r.id}.${r.vcf_set}.${r.match}.${r.regions}.${r.type}", r.id, r.vcf_set, r.match, r.regions, r.type,
          r.tp, r.fp, r.fn, fmt.call(precision), fmt.call(recall), fmt.call(f1), check
        ].join('\t')
    }
    return ([ benchmarkHeader() ] + lines).join('\n') + '\n'
}

// MultiQC custom content headers
def benchmarkHeader() {
    return [
        "# id: 'benchmark'",
        "# section_name: 'Benchmark (RTG vcfeval)'",
        "# description: 'Comparison with the truth set within its confident regions, restricted to the capture targets (targets) " +
            "or the padded calling regions (padded). raw = DeepVariant VCF, clean = PASS + normalised; genotype = genotype must match, " +
            "allele = allele only (--squash-ploidy). TP = truth variants found, FP = calls not in the truth set, FN = truth variants missed; " +
            "no score threshold. Raw vs clean: the two VCFs should agree over the targets.'",
        "# plot_type: 'table'",
        "Run\tSample\tVCF\tMatch\tRegions\tType\tTP\tFP\tFN\tPrecision\tRecall\tF1\tRaw vs clean"
    ].join('\n')
}

def stratifiedHeader() {
    return [
        "# id: 'benchmark_stratified'",
        "# section_name: 'Benchmark by stratification'",
        "# description: 'Clean VCF vs the truth set within each stratification (e.g. GIAB homopolymers, segmental duplications, " +
            "low mappability), inside the truth confident regions within the capture targets. Rows with TP+FN = 0 have no truth " +
            "variants in that stratification.'",
        "# plot_type: 'table'",
        "Run\tSample\tVCF\tMatch\tStratification\tType\tTP\tFP\tFN\tPrecision\tRecall\tF1"
    ].join('\n') + '\n'
}
