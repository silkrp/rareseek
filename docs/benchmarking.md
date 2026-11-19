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
    --benchmark_stratifications westray_stratifications.tsv \
    -profile docker
```

`vcfeval` needs the reference in RTG's SDF format. The pipeline uses `<fasta basename>.sdf`
next to the FASTA if it exists, or the folder given with `--sdf`. Otherwise it builds one and
publishes it to `<outdir>/reference/`. Copy it next to the FASTA to skip the build next time.

## What is compared

For each listed sample, [RTG vcfeval](https://github.com/RealTimeGenomics/rtg-tools) compares
two VCFs with the truth set, in two matching modes, so there are four main comparisons:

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
- `raw` and `clean` should agree. The `Raw vs clean` column checks this (`OK` / `DIFFERS`,
  with a warning in the log); a difference would point at the PASS filtering or normalisation
  step.
- **Padded regions:** the clean VCF is also compared over the padded calling regions
  (targets +/- `--deepvariant_padding`), shown as `Regions = padded`, to see how the target
  flanks perform.
- **Stratifications** (optional, `--benchmark_stratifications`): the clean VCF is also compared
  within each stratification, e.g. homopolymers, segmental duplications, low mappability, MHC,
  coding regions. The TSV lists `name <tab> BED path` (paths relative to the TSV or absolute).
  `download_resources.sh` fetches a focused subset of the
  [GIAB genome stratifications v3.6](https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/)
  (15 of the 189 GRCh38 ones, md5-checked) and writes `westray_stratifications.tsv`.
  Each stratification is restricted to the truth confident regions within the targets.
- **hap.py:** the clean VCF is also compared with [hap.py](https://github.com/Illumina/hap.py),
  the GA4GH standard benchmarking tool, using its vcfeval engine (so matching is the same as
  above), restricted to the truth confident regions within the targets and stratified with the
  same stratifications. Its `summary.csv` appears in MultiQC (SNP and INDEL sections) and
  `extended.csv` has the per-stratification metrics, including `FP.gt` (genotype mismatches).
  hap.py runs in a Seqera Containers image with hap.py 0.3.15 and RTG Tools 3.13
  (`community.wave.seqera.io/library/hap.py_rtg-tools:5de06c00cb4eb89f`); the nf-core
  `happy/happy` module is patched to use it and to take the RTG SDF.

## Output

```
<outdir>/benchmark/
├── benchmark_mqc.tsv              # main table (targets + padded), also in the MultiQC report
├── benchmark_stratified_mqc.tsv   # per-stratification table, also in MultiQC (if requested)
├── vcfeval/
│   ├── <id>.<vcf>.<match>.<regions>.summary.txt                 # vcfeval summary
│   ├── <id>.<vcf>.<match>.<regions>.tp.vcf.gz, .tp-baseline.vcf.gz  # true positives (call / truth side)
│   ├── <id>.<vcf>.<match>.<regions>.fp.vcf.gz                   # false positives: calls not in the truth set
│   ├── <id>.<vcf>.<match>.<regions>.fn.vcf.gz                   # false negatives: truth variants missed
│   └── <id>.<vcf>.<match>.<regions>.{snp,non_snp,weighted}_roc.tsv.gz  # ROC data by GQ threshold
├── stratified/<id>.clean.<match>.stratified.tsv                 # per-sample stratified rows
├── happy/<id>.clean.happy.{summary.csv,extended.csv,roc.*.csv.gz,vcf.gz,...}  # hap.py outputs
└── roc/<id>.{SNV,non-SNV}_roc.{png,svg}                         # ROC plots (target-region runs)
```

The tables give TP, FP, FN, precision, recall and F1 for each comparison, **split into SNVs and
non-SNVs** (indels etc.), with no score threshold. `NA` means there was nothing to compare (e.g.
no truth variants in a stratification). The FP and FN VCFs are the place to start when reviewing
errors, e.g. in IGV.

## Notes

- **Use the right DNA.** GIAB truth sets describe the NIST reference material (e.g. RM8391 for
  HG002); for validation, sequence that DNA on the same kit and protocol as patient samples.
  Public GIAB exome data from other capture kits is fine for testing the workflow itself.
- **Check the truth set's coverage.** For example, the HG002 v4.2.1 small-variant benchmark covers
  chromosomes 1-22 only (as its file names say), so chrX/chrY calling isn't assessed with it.
- **vcfeval and hap.py should agree.** Both use vcfeval matching; the vcfeval tables add the
  raw VCF, allele-only matching and the padded regions, hap.py adds GA4GH-standard outputs.
- The ROC files and plots use DeepVariant's GQ as the score.
