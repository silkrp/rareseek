//
// Gene/exon coverage report for one sample, from a mosdepth run over the exon BED
// (bin/coverage_report.py; Python standard library only). One report per sample covering all of
// its panels; the first panel is the main one, later ones are sub-panels.
//
process PANEL_COVERAGE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://depot.galaxyproject.org/singularity/python:3.12'
        : 'biocontainers/python:3.12'}"

    input:
    // panels: gene-list files in samplesheet order, each staged in its own folder so that two
    // panels with the same file name don't collide
    tuple val(meta), path(thresholds), path(regions), path(quantized), path(panels, stageAs: 'panels/panel?/*')
    path target_bed
    val report_threshold

    output:
    tuple val(meta), path("*.coverage_genes.tsv")  , emit: genes
    tuple val(meta), path("*.coverage_exons.tsv")  , emit: exons
    tuple val(meta), path("*.coverage_gaps.tsv")   , emit: gaps
    tuple val(meta), path("*.coverage_gaps.bed")   , emit: gaps_bed
    tuple val(meta), path("*.coverage_summary.tsv"), emit: summary
    tuple val("${task.process}"), val('python'), eval("python3 --version | sed 's/Python //'"), topic: versions, emit: versions_python

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def panel_args = panels ? "--panels ${[ panels ].flatten().join(' ')}" : ''
    """
    coverage_report.py \\
        --prefix ${prefix} \\
        --thresholds ${thresholds} \\
        --regions ${regions} \\
        --quantized ${quantized} \\
        --targets ${target_bed} \\
        --report-threshold ${report_threshold} \\
        ${panel_args} \\
        ${args}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.coverage_genes.tsv ${prefix}.coverage_exons.tsv ${prefix}.coverage_summary.tsv
    touch ${prefix}.all_genes.coverage_gaps.tsv ${prefix}.all_genes.coverage_gaps.bed
    """
}
