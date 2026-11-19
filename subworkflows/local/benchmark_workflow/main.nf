//
// Optional subworkflow for benchmarking against a truth set (e.g. a Genome in a Bottle sample
// with its GIAB benchmark VCF and confident-regions BED). Runs only for samples listed in
// --benchmark_truth. Each sample's raw DeepVariant VCF and clean (PASS, normalised) VCF are
// compared with RTG vcfeval, both genotype-aware and allele-only (--squash-ploidy), within the
// truth confident regions restricted to the capture targets.
//

include { RTGTOOLS_FORMAT  } from '../../../modules/nf-core/rtgtools/format/main'
include { RTGTOOLS_VCFEVAL } from '../../../modules/nf-core/rtgtools/vcfeval/main'

workflow BENCHMARK_WORKFLOW {

    take:
    ch_raw_vcf      // channel: [ val(meta), path(vcf.gz), path(tbi) ] raw DeepVariant VCF
    ch_clean_vcf    // channel: [ val(meta), path(vcf.gz), path(tbi) ] clean (PASS, normalised) VCF
    ch_truth        // channel: [ val(sample id as string), path(truth_vcf), path(truth_tbi) or [], path(truth_bed) ]
    target_bed      // path: capture targets (unpadded); vcfeval --bed-regions
    fasta           // path: reference FASTA
    sdf             // path: RTG SDF of the reference, or null to build one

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
    // Query VCFs x match modes, for samples that have a truth set only
    //
    def ch_queries = ch_raw_vcf
        .map { meta, vcf, tbi -> [ meta.id.toString(), meta + [ vcf_set: 'raw' ], vcf, tbi ] }
        .mix(ch_clean_vcf.map { meta, vcf, tbi -> [ meta.id.toString(), meta + [ vcf_set: 'clean' ], vcf, tbi ] })
        .combine(ch_truth, by: 0) // keeps only samples listed in --benchmark_truth
        .combine(channel.of('genotype', 'allele'))
        .map { _id, meta, vcf, tbi, truth_vcf, truth_tbi, truth_bed, match ->
            [ meta + [ match: match ], vcf, tbi, truth_vcf, truth_tbi, truth_bed, target_bed ]
        }

    //
    // MODULE: RTG vcfeval. --squash-ploidy for the allele-only runs is set in conf/modules.config.
    //
    RTGTOOLS_VCFEVAL(ch_queries, ch_sdf)

    //
    // Summary table: precision/recall/F1 for SNVs and non-SNVs (indels etc.) with no score
    // threshold, from the last line of vcfeval's ROC files
    //
    def ch_summary = RTGTOOLS_VCFEVAL.out.snp_roc
        .join(RTGTOOLS_VCFEVAL.out.non_snp_roc, failOnMismatch: true)
        .map { meta, snp_roc, non_snp_roc ->
            [ rocRow(meta, 'SNV', snp_roc), rocRow(meta, 'non-SNV', non_snp_roc) ].join('\n')
        }
        .collectFile(
            name:     'benchmark_mqc.tsv',
            seed:     benchmarkHeader(),
            newLine:  true,
            sort:     true,
            storeDir: "${params.outdir}/benchmark"
        )

    emit:
    summary  = ch_summary                    // channel: path(benchmark_mqc.tsv) for MultiQC
    vcfeval  = RTGTOOLS_VCFEVAL.out.summary  // channel: [ val(meta), path(summary.txt) ]
    versions = ch_versions
}

//
// One table row from a vcfeval ROC file (gzipped TSV, '#'-prefixed header lines). The last data
// line is the lowest score threshold, i.e. all calls. Columns: score, true_positives_baseline,
// false_positives, true_positives_call, false_negatives, precision, sensitivity, f_measure.
//
def rocRow(meta, var_type, roc_gz) {
    def last = null
    new java.util.zip.GZIPInputStream(roc_gz.newInputStream()).withReader { reader ->
        reader.eachLine { line -> if (line && !line.startsWith('#')) { last = line } }
    }
    def f = last ? last.split('\t') : []
    def tp = f ? f[1] as double : 0
    def fp = f ? f[2] as double : 0
    def fn = f ? f[4] as double : 0
    def precision = (tp + fp) ? tp / (tp + fp) : 0
    def recall    = (tp + fn) ? tp / (tp + fn) : 0
    def f1        = (precision + recall) ? 2 * precision * recall / (precision + recall) : 0
    def name = "${meta.id}.${meta.vcf_set}.${meta.match}.${var_type}"
    return [ name, meta.id, meta.vcf_set, meta.match, var_type,
        tp as long, fp as long, fn as long,
        String.format('%.4f', precision), String.format('%.4f', recall), String.format('%.4f', f1)
    ].join('\t')
}

// MultiQC custom content header for the benchmark table
def benchmarkHeader() {
    return [
        "# id: 'benchmark'",
        "# section_name: 'Benchmark (RTG vcfeval)'",
        "# description: 'Comparison with the truth set within its confident regions restricted to the capture targets. " +
            "raw = DeepVariant VCF, clean = PASS + normalised; genotype = genotype must match, allele = allele only (--squash-ploidy). " +
            "TP = truth variants found, FP = calls not in the truth set, FN = truth variants missed; no score threshold.'",
        "# plot_type: 'table'",
        "Run\tSample\tVCF\tMatch\tType\tTP\tFP\tFN\tPrecision\tRecall\tF1"
    ].join('\n')
}
