//
// Subworkflow for germline CNV calling with GATK gCNV (GermlineCNVCaller), following GATK's
// cnv_germline_cohort_workflow.wdl and cnv_germline_case_workflow.wdl. Two modes:
//
//  - cohort (--cnv_build_model): builds a model from this run's samples and calls them against
//    it. The model is saved to <outdir>/cnv/model/ for later case-mode runs. Needs a large
//    batch of samples sequenced the same way (same capture kit and chemistry).
//  - case (--cnv_model <dir>): calls this run's samples against a saved model. The model's own
//    preprocessed intervals are used for counting, so counts always match the model.
//
// Steps (cohort):  PreprocessIntervals -> AnnotateIntervals (GC) -> CollectReadCounts (per sample)
//                  -> FilterIntervals -> DetermineGermlineContigPloidy -> IntervalListTools (shards)
//                  -> GermlineCNVCaller (per shard) -> PostprocessGermlineCNVCalls (per sample)
// Steps (case):    CollectReadCounts (per sample) -> DetermineGermlineContigPloidy (model)
//                  -> GermlineCNVCaller (per model shard) -> PostprocessGermlineCNVCalls (per sample)
//
// All samples of the run go through the ploidy and gCNV steps together. Each sample's position
// in that list (sorted by sample ID) is its sample index in the gCNV outputs.
//

include { GATK4_PREPROCESSINTERVALS           } from '../../../modules/nf-core/gatk4/preprocessintervals/main'
include { GATK4_ANNOTATEINTERVALS             } from '../../../modules/nf-core/gatk4/annotateintervals/main'
include { GATK4_COLLECTREADCOUNTS             } from '../../../modules/nf-core/gatk4/collectreadcounts/main'
include { GATK4_FILTERINTERVALS               } from '../../../modules/nf-core/gatk4/filterintervals/main'
include { GATK4_DETERMINEGERMLINECONTIGPLOIDY } from '../../../modules/nf-core/gatk4/determinegermlinecontigploidy/main'
include { GATK4_INTERVALLISTTOOLS             } from '../../../modules/nf-core/gatk4/intervallisttools/main'
include { GATK4_GERMLINECNVCALLER             } from '../../../modules/nf-core/gatk4/germlinecnvcaller/main'
include { GATK4_POSTPROCESSGERMLINECNVCALLS   } from '../../../modules/nf-core/gatk4/postprocessgermlinecnvcalls/main'

workflow CNV_CALLING_WORKFLOW {

    take:
    ch_bam_bai           // channel: [ val(meta), path(bam), path(bai) ] duplicate-marked, indexed BAMs
    ch_fasta             // channel: [ val(meta), path(fasta) ], value channel
    ch_fai               // channel: [ val(meta), path(fai) ], value channel
    ch_dict              // channel: [ val(meta), path(dict) ], value channel
    target_bed           // path: capture target BED (cohort mode only)
    cnv_model            // path: saved model directory for case mode, or null for cohort mode
    contig_ploidy_priors // path: contig ploidy priors TSV (cohort mode only)

    main:
    ch_versions = channel.empty()

    def cohort_mode = !cnv_model

    //
    // Intervals: in cohort mode, the targets padded by 250 bp, one interval per target (no
    // binning). In case mode, the intervals saved with the model.
    //
    def ch_intervals
    def ch_annotated
    if (cohort_mode) {
        GATK4_PREPROCESSINTERVALS(
            ch_fasta,
            ch_fai,
            ch_dict,
            channel.value([ [ id: 'targets' ], target_bed ]),
            [ [:], [] ]     // no excluded intervals
        )
        ch_intervals = GATK4_PREPROCESSINTERVALS.out.interval_list
            .map { _meta, intervals -> [ [ id: 'targets' ], intervals ] }

        // GC content per interval: used by FilterIntervals and modelled by GermlineCNVCaller
        GATK4_ANNOTATEINTERVALS(
            ch_intervals,
            ch_fasta,
            ch_fai,
            ch_dict,
            [ [:], [] ], [ [:], [] ],   // no mappability track
            [ [:], [] ], [ [:], [] ]    // no segmental duplication track
        )
        ch_annotated = GATK4_ANNOTATEINTERVALS.out.annotated_intervals
    } else {
        ch_intervals = channel.value([ [ id: 'targets' ], file("${cnv_model}/targets.preprocessed.interval_list", checkIfExists: true) ])
        ch_annotated = channel.value([ [:], [] ])   // only used in cohort mode
    }

    //
    // MODULE: read counts per interval, per sample (each read counted once, at its start)
    //
    GATK4_COLLECTREADCOUNTS(
        ch_bam_bai.combine(ch_intervals.map { _meta, intervals -> intervals }),
        ch_fasta,
        ch_fai,
        ch_dict
    )

    // All samples together, sorted by ID: [ [ metas ], [ counts ] ]. The sample index used by
    // gCNV is the position in this list.
    def ch_counts = GATK4_COLLECTREADCOUNTS.out.hdf5
        .toSortedList { a, b -> a[0].id <=> b[0].id }
        .map { samples ->
            [
                samples.withIndex().collect { sample, index -> sample[0] + [ sample_index: index ] },
                samples.collect { sample -> sample[1] }
            ]
        }

    def ch_ploidy_calls
    def ch_shard_calls
    def ch_shard_models

    if (cohort_mode) {
        //
        // MODULE: drop intervals with extreme GC content or with low or extreme counts across
        // the cohort (GATK defaults)
        //
        GATK4_FILTERINTERVALS(
            ch_intervals,
            ch_counts.map { _metas, counts -> [ [ id: 'cohort' ], counts ] },
            ch_annotated
        )
        def ch_filtered = GATK4_FILTERINTERVALS.out.interval_list

        //
        // MODULE: ploidy of each contig in each sample, and the ploidy model
        //
        GATK4_DETERMINEGERMLINECONTIGPLOIDY(
            ch_counts
                .combine(ch_filtered.map { _meta, intervals -> intervals })
                .map { _metas, counts, intervals -> [ [ id: 'rareseek' ], counts, intervals, [] ] },
            [ [:], [] ],    // no ploidy model: build one
            contig_ploidy_priors
        )
        ch_ploidy_calls = GATK4_DETERMINEGERMLINECONTIGPLOIDY.out.calls

        //
        // MODULE: split the filtered intervals into shards, modelled separately
        //
        GATK4_INTERVALLISTTOOLS(ch_filtered)

        def ch_shard_intervals = GATK4_INTERVALLISTTOOLS.out.interval_list
            .flatMap { _meta, shards -> [ shards ].flatten() }
            .map { shard -> [ [ id: "shard_${shardNumber(shard.parent.name)}", shard: shardNumber(shard.parent.name) ], shard ] }

        //
        // MODULE: GermlineCNVCaller in cohort mode, per shard: trains the model and calls the samples
        //
        GATK4_GERMLINECNVCALLER(
            ch_shard_intervals
                .combine(ch_counts)
                .combine(ch_ploidy_calls.map { _meta, calls -> calls })
                .map { meta, shard, _metas, counts, ploidy -> [ meta, counts, shard, ploidy, [] ] },
            ch_annotated
        )
        ch_shard_calls  = GATK4_GERMLINECNVCALLER.out.cohortcalls
        ch_shard_models = GATK4_GERMLINECNVCALLER.out.cohortmodel
    } else {
        //
        // MODULE: ploidy of each contig in each sample, using the saved ploidy model
        //
        GATK4_DETERMINEGERMLINECONTIGPLOIDY(
            ch_counts.map { _metas, counts -> [ [ id: 'rareseek' ], counts, [], [] ] },
            channel.value([ [ id: 'ploidy_model' ], file("${cnv_model}/ploidy-model", type: 'dir', checkIfExists: true) ]),
            []              // priors are in the model
        )
        ch_ploidy_calls = GATK4_DETERMINEGERMLINECONTIGPLOIDY.out.calls

        // The saved gCNV model: one directory per shard, shard_NNNN-model
        def ch_model_shards = channel.fromPath("${cnv_model}/gcnv/shard_*-model", type: 'dir', checkIfExists: true)
            .map { model -> [ [ id: model.name - ~/-model$/, shard: model.name.replaceAll(/^shard_|-model$/, '') ], model ] }

        //
        // MODULE: GermlineCNVCaller in case mode, per model shard
        //
        GATK4_GERMLINECNVCALLER(
            ch_model_shards
                .combine(ch_counts)
                .combine(ch_ploidy_calls.map { _meta, calls -> calls })
                .map { meta, model, _metas, counts, ploidy -> [ meta, counts, [], ploidy, model ] },
            ch_annotated
        )
        ch_shard_calls  = GATK4_GERMLINECNVCALLER.out.casecalls
        ch_shard_models = ch_model_shards
    }

    //
    // MODULE: per sample, stitch the shards together into interval and segment VCFs.
    // Shard calls and models must be given in the same (genomic) order.
    //
    def ch_postprocess_in = ch_counts
        .flatMap { metas, _counts -> metas }
        .combine(sortedByShard(ch_shard_calls))
        .combine(sortedByShard(ch_shard_models))
        .combine(ch_ploidy_calls.map { _meta, calls -> calls })
        .map { meta, calls, models, ploidy -> [ meta, calls, models, ploidy ] }

    GATK4_POSTPROCESSGERMLINECNVCALLS(ch_postprocess_in)

    emit:
    counts    = GATK4_COLLECTREADCOUNTS.out.hdf5                 // channel: [ val(meta), path(hdf5) ] read counts per interval
    ploidy    = ch_ploidy_calls                                  // channel: [ val(meta), path(dir) ] contig ploidy calls, all samples
    intervals = GATK4_POSTPROCESSGERMLINECNVCALLS.out.intervals  // channel: [ val(meta), path(vcf) ] copy number per interval
    segments  = GATK4_POSTPROCESSGERMLINECNVCALLS.out.segments   // channel: [ val(meta), path(vcf) ] CNV segments
    denoised  = GATK4_POSTPROCESSGERMLINECNVCALLS.out.denoised   // channel: [ val(meta), path(tsv) ] denoised copy ratios
    versions  = ch_versions
}

// Shard number from an IntervalListTools scatter directory name, e.g. temp_0003_of_40 -> 0003
def shardNumber(String dir_name) {
    def match = dir_name =~ /^temp_(\d+)_of_\d+$/
    if (!match) {
        error("Unexpected IntervalListTools shard directory: ${dir_name}")
    }
    return match[0][1]
}

// Gather per-shard [ meta, path ] items into one list of paths in shard order, wrapped in a
// one-item list so that combine() adds the list as a single element
def sortedByShard(ch_shards) {
    return ch_shards
        .toSortedList { a, b -> a[0].shard <=> b[0].shard }
        .map { shards -> [ shards.collect { shard -> shard[1] } ] }
}
