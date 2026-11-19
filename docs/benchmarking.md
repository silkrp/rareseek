# labgenetics-qeuh/westray: Benchmarking

westray can compare its variant calls with a truth set, for example a
[Genome in a Bottle](https://www.nist.gov/programs-projects/genome-bottle) (GIAB) reference
sample. Use it for testing and validation. It runs only when `--benchmark_truth` is given, so
normal runs are unaffected.

## Input

A CSV with one row per sample to benchmark:

```csv
sample,truth_vcf,truth_bed
HG002,/path/to/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz,/path/to/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed
```

| Column      | Description                                                                                  |
| ----------- | -------------------------------------------------------------------------------------------- |
| `sample`    | Must match a `sample` in the main samplesheet (`--input`). Samples not listed are not benchmarked. |
| `truth_vcf` | Truth VCF, bgzipped (`.vcf.gz`). A `.tbi` next to it is used if present, otherwise it is indexed. |
| `truth_bed` | The truth set's confident (benchmark) regions.                                               |

Several samples can be benchmarked in one run, each against its own truth set.

## Running

```bash
nextflow run labgenetics-qeuh/westray \
    --input samplesheet.csv \
    --outdir results \
    --fasta GRCh38.fna \
    --target_bed targets.bed \
    --benchmark_truth truth.csv \
    -profile docker
```

`vcfeval` needs the reference in RTG's SDF format. The pipeline uses `<fasta basename>.sdf`
next to the FASTA if it exists, or the folder given with `--sdf`. Otherwise it builds one and
publishes it to `<outdir>/reference/`. Copy it next to the FASTA to skip the build next time.

## What is compared

For each listed sample, [RTG vcfeval](https://github.com/RealTimeGenomics/rtg-tools) compares
two VCFs with the truth set, in two matching modes, so there are four comparisons:

|              | `genotype` (genotype must match)  | `allele` (`--squash-ploidy`, allele only) |
| ------------ | --------------------------------- | ----------------------------------------- |
| `raw`: DeepVariant VCF (vcfeval counts PASS records only) | `<id>.raw.genotype`   | `<id>.raw.allele`   |
| `clean`: `pass.norm` VCF (PASS, normalised)        | `<id>.clean.genotype` | `<id>.clean.allele` |

- Comparisons are restricted to the truth confident regions **within the capture targets**
  (`--target_bed`, unpadded), i.e. what the assay is designed to cover.
- vcfeval matches variants by the haplotypes they produce, so the same variant written
  differently (e.g. indel position in a repeat, split vs merged) still matches.
- `genotype` vs `allele` separates the two error types. A variant counted wrong in `genotype` but
  right in `allele` was found, but with the wrong zygosity.
- `raw` and `clean` should agree. A difference would point at the PASS filtering or
  normalisation step.

## Output

```
<outdir>/benchmark/
├── benchmark_mqc.tsv     # summary table, also shown in the MultiQC report
└── vcfeval/
    ├── <id>.<vcf>.<match>.summary.txt                 # vcfeval summary (all calls / best GQ threshold)
    ├── <id>.<vcf>.<match>.tp.vcf.gz, .tp-baseline.vcf.gz  # true positives (call / truth side)
    ├── <id>.<vcf>.<match>.fp.vcf.gz                   # false positives: calls not in the truth set
    ├── <id>.<vcf>.<match>.fn.vcf.gz                   # false negatives: truth variants missed
    └── <id>.<vcf>.<match>.{snp,non_snp,weighted}_roc.tsv.gz  # ROC data by GQ threshold
```

`benchmark_mqc.tsv` gives TP, FP, FN, precision, recall and F1 for each comparison, **split into
SNVs and non-SNVs** (indels etc.), with no score threshold. The FP and FN VCFs are the place to
start when reviewing errors, e.g. in IGV.

## Notes

- **Use the right DNA.** GIAB truth sets describe the NIST reference material (e.g. RM8391 for
  HG002); for validation, sequence that DNA on the same kit and protocol as patient samples.
  Public GIAB exome data from other capture kits is fine for testing the workflow itself.
- **Check the truth set's coverage.** For example, the HG002 v4.2.1 small-variant benchmark covers
  chromosomes 1-22 only (as its file names say), so chrX/chrY calling isn't assessed with it.
- **Results aren't yet stratified.** The table reports the whole target region. Performance in
  difficult regions (homopolymers, segmental duplications, low mappability) needs the GIAB
  stratification BEDs; this is planned.
- The ROC files use DeepVariant's GQ as the score.
