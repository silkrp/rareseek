//
// Subworkflow for the gene/exon coverage report: how well each coding exon of the genes analysed
// is covered, per sample, and where coverage falls below the report threshold (gaps).
//
//  - coverage is measured once per sample over every exon in --exon_bed (MANE transcripts, see
//    bin/prepare_mane_exons.py), in a mosdepth run of its own (MOSDEPTH_PANEL) with a
//    mapping-quality filter (capture QC over the targets is Picard CollectHsMetrics)
//  - panels only select what is reported: each sample's `panels` (samplesheet) are one or more
//    gene lists, the first the main panel and the rest sub-panels; without panels every gene is
//    reported. Changing a panel re-runs only the report step.
//

include { BEDTOOLS_SLOP as SLOP_EXONS } from '../../../modules/nf-core/bedtools/slop/main'
include { MOSDEPTH as MOSDEPTH_PANEL  } from '../../../modules/nf-core/mosdepth/main'
include { PANEL_COVERAGE              } from '../../../modules/local/panel_coverage/main'

workflow COVERAGE_REPORT_WORKFLOW {

    take:
    ch_bam_bai       // channel: [ val(meta), path(bam), path(bai) ] duplicate-marked, indexed BAMs; meta.panels: ';'-separated gene-list paths or ''
    ch_fasta         // channel: [ val(meta), path(fasta) ], value channel
    ch_fai           // channel: [ val(meta), path(fai) ], value channel
    exon_bed         // path: exon BED, name column SYMBOL|HGNC|REFSEQ|ENST|EXON|MANE_STATUS
    target_bed       // path: capture target BED (marks exons and gaps the kit doesn't target)
    exon_padding     // val: bp added to each side of every exon (0 = coding bases only)
    report_threshold // val: depth below which bases count as gaps (one of the mosdepth thresholds)

    main:
    ch_versions = channel.empty()

    //
    // MODULE: optionally pad the exons (e.g. to include splice sites)
    //
    def ch_exons = channel.value(exon_bed)
    if (exon_padding > 0) {
        SLOP_EXONS(
            channel.value([ [ id: exon_bed.baseName.replaceAll(/\.bed$/, '') ], exon_bed ]),
            ch_fai.map { _meta, fai -> fai }
        )
        ch_exons = SLOP_EXONS.out.bed.map { _meta, bed -> bed }
    }

    //
    // MODULE: coverage over every exon: per-exon mean depth, bases at each threshold, and
    // genome-wide stretches below the report threshold (labelled LOW, the rest OK).
    // Thresholds and filters are set in conf/modules.config.
    //
    MOSDEPTH_PANEL(
        ch_bam_bai.combine(ch_exons).map { meta, bam, bai, bed -> [ meta, bam, bai, bed ] },
        ch_fasta,
        [ 'LOW', 'OK' ]
    )

    //
    // MODULE: per-sample report: genes, exons and gaps for each of the sample's panels
    //
    def ch_report_in = MOSDEPTH_PANEL.out.thresholds_bed
        .join(MOSDEPTH_PANEL.out.regions_bed)
        .join(MOSDEPTH_PANEL.out.quantized_bed)
        .map { meta, thresholds, regions, quantized ->
            def panels = meta.panels
                ? meta.panels.tokenize(';')*.trim().findAll { path -> path }.collect { path -> file(path, checkIfExists: true) }
                : []
            [ meta, thresholds, regions, quantized, panels ]
        }

    PANEL_COVERAGE(
        ch_report_in,
        target_bed,
        report_threshold
    )

    // One MultiQC table: a row per sample and panel
    def ch_summary = PANEL_COVERAGE.out.summary
        .map { _meta, summary ->
            summary.readLines().drop(1).findAll { line -> line.trim() }.collect { line ->
                def f = line.split('\t', -1)
                // sample, panel, version, listed, found, not_found, not_in_main, bp, pct, gaps, gap_bp, genes_with_gaps
                [ "${f[0]}: ${f[1]}", f[0], f[1], f[2], f[4], f[5], f[6], f[8], f[9], f[10], f[11] ].join('\t')
            }
        }
        .flatten()
        .collectFile(
            name:     'coverage_summary_mqc.tsv',
            seed:     coverageSummaryHeader(report_threshold),
            newLine:  true,
            sort:     true,
            storeDir: "${params.outdir}/coverage"
        )

    emit:
    summary  = ch_summary                    // channel: path(coverage_summary_mqc.tsv) for MultiQC
    genes    = PANEL_COVERAGE.out.genes      // channel: [ val(meta), path(tsv) ]
    exons    = PANEL_COVERAGE.out.exons      // channel: [ val(meta), path(tsv) ]
    gaps     = PANEL_COVERAGE.out.gaps       // channel: [ val(meta), [ path(tsv) ] ] one per panel
    versions = ch_versions
}

// MultiQC custom content header for the coverage summary table
def coverageSummaryHeader(report_threshold) {
    return [
        "# id: 'coverage_report'",
        "# section_name: 'Gene panel coverage'",
        "# description: 'Coverage of the coding exons (MANE transcripts) of the genes in each panel of each sample, " +
            "after duplicate and mapping-quality filtering. % bases is over the exons of the panel; gaps are stretches " +
            "below ${report_threshold}x, listed per panel in coverage/SAMPLE.PANEL.coverage_gaps.tsv. Not found: panel " +
            "genes missing from the exon BED. Not in main panel: genes of a sub-panel absent from the first panel of the sample.'",
        "# plot_type: 'table'",
        "Sample: panel\tSample\tPanel\tVersion\tGenes\tNot found\tNot in main panel\t% bases >=${report_threshold}x\tGaps\tbp <${report_threshold}x\tGenes with gaps"
    ].join('\n')
}
