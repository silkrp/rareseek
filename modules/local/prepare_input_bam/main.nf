//
// Check an already-aligned input BAM and prepare it for the rest of the pipeline:
//  - it must be coordinate-sorted, and aligned to the pipeline's reference (its @SQ contigs must
//    match the .fai: same names, lengths and order, as Picard and GATK require)
//  - it must have read groups; their sample name (SM) is set to the samplesheet's sample name,
//    because DeepVariant and somalier name their results after SM
// Only the header is rewritten (samtools reheader), so this is quick. Indexes the result if asked
// (when duplicates aren't re-marked; otherwise sambamba markdup writes the index).
//
process PREPARE_INPUT_BAM {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/87/87660348a4d032cc08d6ac8101ff9d4d27164300d39c9472043bb5001f9ba801/data'
        : 'community.wave.seqera.io/library/htslib_samtools:1.25--704fb80d75745bd4'}"

    input:
    // staged in a subfolder, so the output can't overwrite it whatever the input is called
    tuple val(meta), path(bam, stageAs: 'input/*')
    tuple val(meta2), path(fai)
    val index_bam

    output:
    tuple val(meta), path("*.bam")    , emit: bam
    tuple val(meta), path("*.bam.bai"), emit: bai, optional: true
    tuple val("${task.process}"), val('samtools'), eval('samtools version | sed "1!d;s/.* //"'), topic: versions, emit: versions_samtools

    when:
    task.ext.when == null || task.ext.when

    script:
    def prefix = task.ext.prefix ?: "${meta.id}.input"
    """
    samtools view -H ${bam} > original_header.sam

    fail() {
        echo "ERROR: input BAM for sample ${meta.id} (${bam.name}): \$1" >&2
        exit 1
    }

    # Coordinate-sorted
    grep -qP '^@HD\\t.*SO:coordinate' original_header.sam \\
        || fail "not coordinate-sorted (no @HD SO:coordinate). Sort it with samtools sort first."

    # Aligned to the pipeline's reference: @SQ names and lengths, in order, match the .fai
    awk -F '\\t' '\$1 == "@SQ" {
        sn = ""; ln = ""
        for (i = 2; i <= NF; i++) {
            if (\$i ~ /^SN:/) sn = substr(\$i, 4)
            if (\$i ~ /^LN:/) ln = substr(\$i, 4)
        }
        print sn "\\t" ln
    }' original_header.sam > bam_contigs.tsv
    cut -f 1,2 ${fai} > reference_contigs.tsv
    if ! cmp -s bam_contigs.tsv reference_contigs.tsv; then
        diff bam_contigs.tsv reference_contigs.tsv | head -5 >&2 || true
        fail "its contigs (@SQ names, lengths and order) don't match the reference (--fasta), so it wasn't aligned to it. Differences above (< BAM, > reference). Align the reads to --fasta, or give FASTQs instead."
    fi

    # Read groups, with SM set to the sample name
    grep -q '^@RG' original_header.sam \\
        || fail "no read groups (@RG). Add one with samtools addreplacerg first."
    awk -F '\\t' 'BEGIN { OFS = "\\t" }
        /^@RG/ {
            found = 0
            for (i = 2; i <= NF; i++) if (\$i ~ /^SM:/) { \$i = "SM:${meta.id}"; found = 1 }
            if (!found) \$0 = \$0 "\\tSM:${meta.id}"
        }
        { print }' original_header.sam > header.sam

    samtools reheader header.sam ${bam} > ${prefix}.bam

    if [ "${index_bam}" = "true" ]; then
        samtools index -@ ${task.cpus} ${prefix}.bam
    fi
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}.input"
    """
    touch ${prefix}.bam
    if [ "${index_bam}" = "true" ]; then
        touch ${prefix}.bam.bai
    fi
    """
}
