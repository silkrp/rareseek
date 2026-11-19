//
// Stratified benchmarking: RTG vcfeval run once per stratification BED (e.g. GIAB genome
// stratifications: homopolymers, segmental duplications, low mappability, ...), in one task.
// Each run is restricted to the evaluation regions (truth confident regions within the capture
// targets) and to the stratification (--bed-regions). Writes one table row per stratification
// and variant type (SNV / non-SNV), from the lowest-threshold line of vcfeval's ROC files.
// Same container as the nf-core rtgtools/vcfeval module.
//
process RTGTOOLS_VCFEVAL_STRATIFIED {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/dc/dca5ba13b7ec38bf7cacf00a33517b9080067bea638745c05d50a4957c75fc2e/data':
        'community.wave.seqera.io/library/rtg-tools:3.13--3465421f1b0be0ce' }"

    input:
    tuple val(meta), path(query_vcf), path(query_tbi), path(truth_vcf), path(truth_tbi), path(evaluation_bed)
    tuple path(strat_tsv), path(strat_beds, stageAs: 'strat/*')   // TSV: name <tab> BED file name
    tuple val(meta2), path(sdf)

    output:
    tuple val(meta), path("*.stratified.tsv"), emit: table
    tuple val("${task.process}"), val('rtgtools'), eval("rtg version | sed 's/Product: RTG Tools //; q'"), topic: versions, emit: versions_rtgtools

    when:
    task.ext.when == null || task.ext.when

    script:
    def args      = task.ext.args ?: ''          // e.g. --squash-ploidy for allele-only matching
    def prefix    = task.ext.prefix ?: "${meta.id}"
    def avail_mem = task.memory ? task.memory.toGiga() + "G" : "4G"
    def index_truth = truth_tbi ? "" : "rtg index ${truth_vcf}"
    def index_query = query_tbi ? "" : "rtg index ${query_vcf}"
    """
    ${index_truth}
    ${index_query}

    # last data line of a vcfeval ROC file = all calls (lowest score threshold):
    # score, true_positives_baseline, false_positives, true_positives_call, false_negatives, ...
    roc_counts() {
        if [ -s "\$1" ]; then
            # '|| true': a stratification with no variants has a header-only ROC file, and grep's
            # non-zero exit would otherwise fail the task (Nextflow runs scripts with pipefail)
            { zcat "\$1" | grep -v '^#' || true; } | tail -n 1 | awk -F'\\t' '{ print \$2"\\t"\$3"\\t"\$5 }'
        fi
    }
    row() {  # stratum, type, tp, fp, fn -> table row with precision/recall/F1
        awk -v id="${meta.id}" -v vs="${meta.vcf_set}" -v m="${meta.match}" -v s="\$1" -v t="\$2" \\
            -v tp="\$3" -v fp="\$4" -v fn="\$5" 'BEGIN {
            # NA where there is nothing to divide by (e.g. no variants in the stratification)
            p  = (tp + fp) ? sprintf("%.4f", tp / (tp + fp)) : "NA"
            r  = (tp + fn) ? sprintf("%.4f", tp / (tp + fn)) : "NA"
            f1 = (p != "NA" && r != "NA" && p + r > 0) ? sprintf("%.4f", 2 * p * r / (p + r)) : "NA"
            printf "%s.%s.%s.%s.%s\\t%s\\t%s\\t%s\\t%s\\t%s\\t%d\\t%d\\t%d\\t%s\\t%s\\t%s\\n",
                id, vs, m, s, t, id, vs, m, s, t, tp, fp, fn, p, r, f1 }'
    }

    : > ${prefix}.stratified.tsv
    while IFS=\$'\\t' read -r name bed; do
        [ -z "\$name" ] && continue
        out="vcfeval_\${name}"
        if rtg RTG_MEM=${avail_mem} vcfeval \\
                ${args} \\
                --baseline=${truth_vcf} \\
                --calls=${query_vcf} \\
                --evaluation-regions=${evaluation_bed} \\
                --bed-regions=strat/\$(basename "\$bed") \\
                --template=${sdf} \\
                --threads=${task.cpus} \\
                --output="\$out" > "\$out.log" 2>&1; then
            for t in snp:SNV non_snp:non-SNV; do
                counts=\$(roc_counts "\$out/\${t%%:*}_roc.tsv.gz")
                if [ -n "\$counts" ]; then
                    row "\$name" "\${t#*:}" \$counts >> ${prefix}.stratified.tsv
                else
                    row "\$name" "\${t#*:}" 0 0 0 >> ${prefix}.stratified.tsv
                fi
            done
        else
            # e.g. no variants at all in this stratification within the targets
            echo "vcfeval failed or had nothing to compare for \$name:" >&2; tail -n 3 "\$out.log" >&2
            for t in SNV non-SNV; do row "\$name" "\$t" 0 0 0 >> ${prefix}.stratified.tsv; done
        fi
    done < ${strat_tsv}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.stratified.tsv
    """
}
