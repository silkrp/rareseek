/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { FASTQC                   } from '../modules/nf-core/fastqc/main'
include { MULTIQC                  } from '../modules/nf-core/multiqc/main'
include { ALIGNMENT_WORKFLOW       } from '../subworkflows/local/alignment_workflow/main'
include { SAMPLE_QC_WORKFLOW       } from '../subworkflows/local/sample_qc_workflow/main'
include { VARIANT_CALLING_WORKFLOW } from '../subworkflows/local/variant_calling_workflow/main'
include { ANNOTATION_WORKFLOW      } from '../subworkflows/local/annotation_workflow/main'
include { CNV_CALLING_WORKFLOW     } from '../subworkflows/local/cnv_calling_workflow/main'
include { COVERAGE_REPORT_WORKFLOW } from '../subworkflows/local/coverage_report_workflow/main'
include { paramsSummaryMap         } from 'plugin/nf-schema'
include { paramsSummaryMultiqc     } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML   } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText   } from '../subworkflows/local/utils_nfcore_rareseek_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow RARESEEK {

    take:
    ch_samplesheet // channel: [ val(meta), [ fastq_1, fastq_2 ] ] samples starting from FASTQs
    ch_bams        // channel: [ val(meta), path(bam) ] samples starting from aligned BAMs
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:

    def ch_versions = channel.empty()
    def ch_multiqc_files = channel.empty()
    
    //
    // MODULE: Run FastQC (samples starting from FASTQs)
    //
    FASTQC(ch_samplesheet)
    ch_multiqc_files = ch_multiqc_files.mix(FASTQC.out.zip.map{ _meta, file -> file })

    //
    // Reference files.
    // Use an existing BWA-MEM3 index if its files sit next to the FASTA and are
    // named after it (as bwa-mem3 writes them); otherwise build one (bwa_index = null).
    //
    if (!params.fasta) {
        error("No reference FASTA: supply --fasta (or --genome with an iGenomes key).")
    }
    if (!params.target_bed) {
        error("No capture target BED: supply --target_bed.")
    }
    
    def fasta       = file(params.fasta, checkIfExists: true)
    def index_files = ['amb', 'ann', 'pac', 'bwt.2bit.64'].collect { ext -> file("${fasta}.${ext}") }
    def bwa_index   = index_files.every { index_file -> index_file.exists() } ? fasta.parent : null
    
    if (!bwa_index) {
        log.info "No BWA-MEM3 index found next to ${fasta}: one will be built."
    }
    
    // Same for the samtools .fai index (<fasta>.fai)
    def fai = file("${fasta}.fai").exists() ? file("${fasta}.fai") : null
    
    if (!fai) {
        log.info "No .fai index found next to ${fasta}: one will be built."
    }
    
    // Same for the Picard sequence dictionary: <basename>.dict (Picard/GATK convention) or <fasta>.dict
    def dict = [ file("${fasta.parent}/${fasta.baseName}.dict"), file("${fasta}.dict") ].find { dict_file -> dict_file.exists() }
    
    if (!dict) {
        log.info "No sequence dictionary found next to ${fasta}: one will be built."
    }
    
    def target_bed = file(params.target_bed, checkIfExists: true)
    
    // Without the kit's bait BED, the targets stand in for the baits (a slight underestimate of on-bait metrics)
    def bait_bed   = params.bait_bed ? file(params.bait_bed, checkIfExists: true) : target_bed

    //
    // SUBWORKFLOW: Trim, align, mark duplicates and QC reads
    // (fastp, BWA-MEM3, sambamba, samtools, Picard CollectHsMetrics);
    // samples starting from aligned BAMs skip trimming and alignment
    //
    ALIGNMENT_WORKFLOW(
        ch_samplesheet,
        ch_bams,
        fasta,
        bwa_index,
        fai,
        dict,
        target_bed,
        bait_bed,
        params.bam_markdup.toString().toBoolean() // from the command line it's a string ('false')
    )

    ch_multiqc_files = ch_multiqc_files.mix(
        ALIGNMENT_WORKFLOW.out.fastp_json
            .mix(
                ALIGNMENT_WORKFLOW.out.flagstat, ALIGNMENT_WORKFLOW.out.stats,
                ALIGNMENT_WORKFLOW.out.hsmetrics
            )
            .map { _meta, report -> report }
    )

    //
    // SUBWORKFLOW: Sample identity, relatedness and sex (somalier) and contamination (VerifyBamID2).
    // Each tool is skipped if its resource files aren't supplied.
    //
    def somalier_sites  = params.somalier_sites ? file(params.somalier_sites, checkIfExists: true) : null
    def somalier_ped    = params.somalier_ped   ? file(params.somalier_ped,   checkIfExists: true) : null
    def verifybamid_svd = params.verifybamid_svd_prefix
        ? ['UD', 'mu', 'bed'].collect { ext -> file("${params.verifybamid_svd_prefix}.${ext}", checkIfExists: true) }
        : null

    SAMPLE_QC_WORKFLOW(
        ALIGNMENT_WORKFLOW.out.bam_bai,
        ALIGNMENT_WORKFLOW.out.fasta,
        ALIGNMENT_WORKFLOW.out.fai,
        somalier_sites,
        somalier_ped,
        verifybamid_svd,
        fasta
    )

    ch_multiqc_files = ch_multiqc_files.mix(
        SAMPLE_QC_WORKFLOW.out.somalier_pairs
            .mix(SAMPLE_QC_WORKFLOW.out.somalier_samples, SAMPLE_QC_WORKFLOW.out.verifybamid)
            .map { _meta, report -> report },
        SAMPLE_QC_WORKFLOW.out.sex_check
    )

    //
    // SUBWORKFLOW: Gene/exon coverage report for each sample's panels (or all genes), from a
    // mosdepth run over the exon BED; skipped if --exon_bed isn't given
    //
    if (params.exon_bed) {
        def coverage_thresholds = params.coverage_thresholds.toString().tokenize(',')*.trim()*.toInteger()
        if (!(params.coverage_report_threshold in coverage_thresholds)) {
            error("--coverage_report_threshold (${params.coverage_report_threshold}) must be one of --coverage_thresholds (${params.coverage_thresholds}).")
        }
        COVERAGE_REPORT_WORKFLOW(
            ALIGNMENT_WORKFLOW.out.bam_bai,
            ALIGNMENT_WORKFLOW.out.fasta,
            ALIGNMENT_WORKFLOW.out.fai,
            file(params.exon_bed, checkIfExists: true),
            target_bed,
            params.coverage_exon_padding,
            params.coverage_report_threshold
        )
        ch_multiqc_files = ch_multiqc_files.mix(COVERAGE_REPORT_WORKFLOW.out.summary)
    } else {
        log.warn "No --exon_bed given: skipping the gene/exon coverage report."
    }

    //
    // SUBWORKFLOW: Germline variant calling with DeepVariant (WES model) over the padded targets
    //
    VARIANT_CALLING_WORKFLOW(
        ALIGNMENT_WORKFLOW.out.bam_bai,
        ALIGNMENT_WORKFLOW.out.fasta,
        ALIGNMENT_WORKFLOW.out.fai,
        target_bed,
        params.deepvariant_padding,
        file(params.par_bed, checkIfExists: true),
        params.difficult_regions_bed ? file(params.difficult_regions_bed, checkIfExists: true) : null
    )

    ch_multiqc_files = ch_multiqc_files.mix(
        VARIANT_CALLING_WORKFLOW.out.stats.map { _meta, stats -> stats }
    )
    if (!params.difficult_regions_bed) {
        log.warn "No --difficult_regions_bed given: the clean VCF won't flag calls in difficult regions."
    }

    //
    // SUBWORKFLOW: Germline CNV calling with GATK gCNV: builds a model from this run
    // (--cnv_build_model) or calls against a saved one (--cnv_model); skipped otherwise
    //
    if (params.cnv_build_model && params.cnv_model) {
        error("Give either --cnv_build_model (build a CNV model from this run) or --cnv_model (use a saved one), not both.")
    }
    if (params.cnv_build_model || params.cnv_model) {
        CNV_CALLING_WORKFLOW(
            ALIGNMENT_WORKFLOW.out.bam_bai,
            ALIGNMENT_WORKFLOW.out.fasta,
            ALIGNMENT_WORKFLOW.out.fai,
            ALIGNMENT_WORKFLOW.out.dict,
            target_bed,
            params.cnv_model ? file(params.cnv_model, checkIfExists: true) : null,
            file(params.cnv_contig_ploidy_priors, checkIfExists: true)
        )
    } else {
        log.warn "Neither --cnv_build_model nor --cnv_model given: skipping CNV calling."
    }

    //
    // SUBWORKFLOW: Annotate the clean VCF with VEP (skipped if --vep_cache isn't given)
    //
    if (params.vep_cache) {
        ANNOTATION_WORKFLOW(
            VARIANT_CALLING_WORKFLOW.out.vcf_clean,
            ALIGNMENT_WORKFLOW.out.fasta,
            ALIGNMENT_WORKFLOW.out.fai,
            file(params.vep_cache, checkIfExists: true),
            params.vep_genome,
            params.vep_species,
            params.vep_cache_version
        )
        ch_multiqc_files = ch_multiqc_files.mix(ANNOTATION_WORKFLOW.out.report)
    } else {
        log.warn "No --vep_cache given: skipping VEP annotation."
    }

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(ch_versions.mix(topic_versions.versions_file))
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'rareseek_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'rareseek'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
    versions       = ch_versions                 // channel: [ path(versions.yml) ]
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
