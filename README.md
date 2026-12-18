# silkrp/rareseek

[![Open in GitHub Codespaces](https://img.shields.io/badge/Open_In_GitHub_Codespaces-black?labelColor=grey&logo=github)](https://github.com/codespaces/new/silkrp/rareseek)
[![GitHub Actions CI Status](https://github.com/silkrp/rareseek/actions/workflows/nf-test.yml/badge.svg)](https://github.com/silkrp/rareseek/actions/workflows/nf-test.yml)
[![GitHub Actions Linting Status](https://github.com/silkrp/rareseek/actions/workflows/linting.yml/badge.svg)](https://github.com/silkrp/rareseek/actions/workflows/linting.yml)[![Cite with Zenodo](http://img.shields.io/badge/DOI-10.5281/zenodo.XXXXXXX-1073c8?labelColor=000000)](https://doi.org/10.5281/zenodo.XXXXXXX)
[![nf-test](https://img.shields.io/badge/unit_tests-nf--test-337ab7.svg)](https://www.nf-test.com)

[![Nextflow](https://img.shields.io/badge/version-%E2%89%A525.10.4-green?style=flat&logo=nextflow&logoColor=white&color=%230DC09D&link=https%3A%2F%2Fnextflow.io)](https://www.nextflow.io/)
[![nf-core template version](https://img.shields.io/badge/nf--core_template-4.2.1-green?style=flat&logo=nfcore&logoColor=white&color=%2324B064&link=https%3A%2F%2Fnf-co.re)](https://github.com/nf-core/tools/releases/tag/4.2.1)
[![run with conda](http://img.shields.io/badge/run%20with-conda-3EB049?labelColor=000000&logo=anaconda)](https://docs.conda.io/en/latest/)
[![run with docker](https://img.shields.io/badge/run%20with-docker-0db7ed?labelColor=000000&logo=docker)](https://www.docker.com/)
[![run with singularity](https://img.shields.io/badge/run%20with-singularity-1d355c.svg?labelColor=000000)](https://sylabs.io/docs/)
[![Launch on Seqera Platform](https://img.shields.io/badge/Launch%20%F0%9F%9A%80-Seqera%20Platform-%234256e7)](https://cloud.seqera.io/launch?pipeline=https://github.com/silkrp/rareseek)

## Introduction

**silkrp/rareseek** is a bioinformatics pipeline for rare disease exome sequencing. It takes Illumina exome reads (FASTQ), or BAMs already aligned to the reference, and produces duplicate-marked BAMs, sample QC, small variant calls (SNVs and indels), copy number variant calls, variant annotation and gene panel coverage reports, all summarised in a single MultiQC report.

> [!WARNING]
> rareseek is under active development and has not had a release yet. It currently assumes the GRCh38 reference with `chr`-prefixed contig names.

```mermaid
flowchart TD
    A[FASTQ + samplesheet] --> B[FastQC]
    A --> C[fastp<br/>trim adapters]
    C --> D[BWA-MEM3<br/>align]
    D --> E[sambamba<br/>mark duplicates]
    N[aligned BAM + samplesheet] --> N2[samtools<br/>check BAM, set sample name]
    N2 --> E
    E --> F[Alignment QC<br/>samtools, Picard HsMetrics]
    E --> G[Sample QC<br/>sex check, somalier, VerifyBamID2]
    E --> H[DeepVariant<br/>SNVs + indels]
    H --> I[bcftools<br/>normalise, filter, flag difficult regions]
    I --> J[VEP<br/>annotation]
    E --> K[mosdepth<br/>gene panel coverage report]
    E --> L[GATK gCNV<br/>CNV calling]
    B & F & G & I & J & K --> M[MultiQC]
```

### Pipeline steps

1. Read QC ([`FastQC`](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/))
2. Adapter and quality trimming ([`fastp`](https://github.com/OpenGene/fastp))
3. Alignment to the reference genome ([`BWA-MEM3`](https://github.com/fg-labs/bwa-mem3))
4. Duplicate marking ([`sambamba`](https://lomereiter.github.io/sambamba/))
5. Alignment and capture QC ([`samtools`](https://www.htslib.org/), [`Picard CollectHsMetrics`](https://broadinstitute.github.io/picard/))
6. Sample QC:
   - Sex check against the declared sex ([`ngs-bits SampleGender`](https://github.com/imgag/ngs-bits))
   - Sample identity and relatedness ([`somalier`](https://github.com/brentp/somalier))
   - Contamination ([`VerifyBamID2`](https://github.com/Griffan/VerifyBamID))
7. Small variant calling with the exome model, calling chrX and chrY as haploid in samples declared male ([`DeepVariant`](https://github.com/google/deepvariant))
8. A clean VCF: multi-allelic sites split, indels left-aligned, PASS calls only, with calls in difficult regions flagged ([`bcftools`](https://samtools.github.io/bcftools/))
9. Variant annotation: consequences, HGVS, MANE transcripts, ClinVar and gnomAD frequencies ([`Ensembl VEP`](https://www.ensembl.org/info/docs/tools/vep/index.html))
10. Gene panel coverage: per-gene and per-exon coverage and lists of poorly covered regions, for one or more gene panels per sample ([`mosdepth`](https://github.com/brentp/mosdepth))
11. Copy number variant calling against a panel of normals ([`GATK gCNV`](https://gatk.broadinstitute.org/))
12. QC report ([`MultiQC`](http://multiqc.info/))

Samples starting from aligned BAMs skip steps 1 to 3 (and step 4 with `--bam_markdup false`).

Steps 6 (somalier and VerifyBamID2), 8 (difficult-region flags), 9, 10 and 11 run only when their reference files are given; see [Optional steps](#optional-steps).

### How rareseek compares with nf-core/raredisease

[nf-core/raredisease](https://nf-co.re/raredisease) is a comprehensive rare disease pipeline for genomes and exomes. rareseek is smaller and exome-focused. It aims to give a diagnostic laboratory what it needs to report an exome: calls from one well-benchmarked caller (DeepVariant), CNVs called against a panel of normals from the same capture kit, and coverage reports for the gene panels each sample was analysed with.

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/get_started/environment_setup/overview) on how to set-up Nextflow.

First, prepare a samplesheet with your input data that looks as follows:

`samplesheet.csv`:

```csv
sample,fastq_1,fastq_2,sex,panels
PATIENT_1,PATIENT_1_S1_L001_R1_001.fastq.gz,PATIENT_1_S1_L001_R2_001.fastq.gz,female,epilepsy.txt
PATIENT_2,PATIENT_2_S2_L001_R1_001.fastq.gz,PATIENT_2_S2_L001_R2_001.fastq.gz,male,cardiac.txt;cardiomyopathy.txt
PATIENT_3,PATIENT_3_S3_L001_R1_001.fastq.gz,PATIENT_3_S3_L001_R2_001.fastq.gz,unknown,
```

| Column    | Description                                                                                                                                                                                                                  |
| --------- | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `sample`  | Sample name, unique within the samplesheet (one row per sample).                                                                                                                                                             |
| `fastq_1` | Read 1 FASTQ (gzipped).                                                                                                                                                                                                      |
| `fastq_2` | Read 2 FASTQ (gzipped).                                                                                                                                                                                                      |
| `bam`     | Instead of FASTQs: a BAM already aligned to `--fasta`. See [Starting from BAMs](#starting-from-bams).                                                                                                                       |
| `sex`     | Optional: `male`, `female` or `unknown` (empty means unknown). Used for haploid chrX/chrY calling in males, and checked against the sex inferred from the data.                                                              |
| `panels`  | Optional: one or more gene-list files for the coverage report, separated by `;`. The first is the main panel; any others are sub-panels. Left empty, every gene is reported. See [Gene panel coverage](#gene-panel-coverage). |

Each row gives either FASTQs or a BAM, never both. A run can mix the two, in which case the samplesheet has all of the columns and each row leaves the ones it doesn't use empty.

Now, you can run the pipeline using:

```bash
nextflow run silkrp/rareseek \
   -profile <docker/singularity/.../institute> \
   --input samplesheet.csv \
   --fasta GRCh38_no_alt_analysis_set.fna \
   --target_bed capture_targets.bed \
   --outdir <OUTDIR>
```

The BWA-MEM3 index, `.fai` and `.dict` are used if they are found next to the FASTA; otherwise they are built once and saved to `<OUTDIR>/reference/`.

> [!WARNING]
> Please provide pipeline parameters via the CLI or Nextflow `-params-file` option. Custom config files including those provided by the `-c` Nextflow option can be used to provide any configuration _**except for parameters**_; see [docs](https://nf-co.re/docs/running/run-pipelines#using-parameter-files).

### Starting from BAMs

Samples can start from BAMs that are already aligned to the reference given with `--fasta`, e.g. from an earlier run or another pipeline:

```csv
sample,bam,sex,panels
PATIENT_4,PATIENT_4.bam,female,epilepsy.txt
```

These samples skip FastQC, fastp and alignment. Each BAM is checked first: it must be coordinate-sorted, have read groups, and have the same contigs (names, lengths and order) as the reference; if not, the run stops with an error saying what's wrong. The read groups' sample name (`SM`) is set to the samplesheet's `sample`, so results are named consistently. Duplicates are then re-marked with sambamba, as for FASTQ input, so every sample is marked the same way. If your BAMs already have duplicates marked, `--bam_markdup false` skips this and keeps their existing flags; don't use it for BAMs that haven't been marked.

### Optional steps

Each of these steps runs when its files are given, and is skipped with a warning otherwise.

| Step                                   | Parameter(s)                                     | Resource                                                                                                                                                                                                               |
| -------------------------------------- | ------------------------------------------------ | ---------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| Capture QC with the kit's bait regions | `--bait_bed`                                     | The capture kit's probe BED (the target BED is used otherwise)                                                                                                                                                         |
| Identity and relatedness (somalier)    | `--somalier_sites`, optionally `--somalier_ped`  | [somalier sites VCF](https://github.com/brentp/somalier/releases)                                                                                                                                                      |
| Contamination (VerifyBamID2)           | `--verifybamid_svd_prefix`                       | [VerifyBamID2 SVD resource](https://github.com/Griffan/VerifyBamID/tree/master/resource)                                                                                                                               |
| Difficult-region flags                 | `--difficult_regions_bed`                        | A bgzipped, tabix-indexed BED whose 4th column labels each region (e.g. from the [GIAB stratifications](https://github.com/genome-in-a-bottle/genome-stratifications))                                                  |
| Variant annotation (VEP)               | `--vep_cache`                                    | The [merged Ensembl/RefSeq VEP cache](https://www.ensembl.org/info/docs/tools/vep/script/vep_cache.html), version 115                                                                                                  |
| Gene panel coverage                    | `--exon_bed`                                     | A coding-exon BED built with `bin/prepare_mane_exons.py` (below)                                                                                                                                                       |
| CNV calling                            | `--cnv_build_model` (cohort) or `--cnv_model` (case) | See [CNV calling](#cnv-calling)                                                                                                                                                                                    |

### Gene panel coverage

The coverage report measures how well every coding exon is covered in each sample, then reports on the genes in that sample's panels. Build the exon BED once from a [MANE](https://www.ncbi.nlm.nih.gov/refseq/MANE/) release:

```bash
wget https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz
wget https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.5/MANE.GRCh38.v1.5.summary.txt.gz
bin/prepare_mane_exons.py \
    --gtf MANE.GRCh38.v1.5.ensembl_genomic.gtf.gz \
    --summary MANE.GRCh38.v1.5.summary.txt.gz \
    --fai GRCh38_no_alt_analysis_set.fna.fai \
    --output mane_v1.5_coding_exons.bed
```

A panel file lists one gene per line, as an HGNC ID (e.g. `HGNC:1884`) or a gene symbol, with optional `# name:` and `# version:` header lines:

```text
# name: Cystic fibrosis
# version: 2.1
HGNC:1884
SCNN1A
```

For each sample this gives per-transcript and per-exon coverage tables, a list of regions below `--coverage_report_threshold` (default 20x) for each panel, and a summary in the MultiQC report. Genes not found in the exon BED, and sub-panel genes that aren't in the main panel, are flagged. Reads with mapping quality below `--coverage_min_mapq` (default 20) aren't counted, so genes with close copies elsewhere in the genome (e.g. _PMS2_, _SMN1_) show as poorly covered.

### CNV calling

CNVs are called with GATK gCNV, which compares each sample with a model (panel of normals) built from samples sequenced with the same capture kit. It runs in one of two modes:

- **Cohort mode** (`--cnv_build_model`): builds a model from the run's samples and calls CNVs in them. Use a large batch (dozens of samples, both sexes) from one capture kit. The model is saved to `<OUTDIR>/cnv/model/`.
- **Case mode** (`--cnv_model <OUTDIR>/cnv/model`): calls CNVs in a routine run against a saved model.

CNV calls are not yet filtered or annotated.

## Pipeline output

Results are written to `--outdir`, one folder per tool: duplicate-marked BAMs in `alignment/` (`<sample>.markdup.bam`, or `<sample>.input.bam` for input BAMs used with `--bam_markdup false`), the raw and clean VCFs in `deepvariant/`, annotated VCFs in `vep/`, coverage reports in `coverage/`, CNV calls in `cnv/` and the QC report in `multiqc/`.

## Credits

silkrp/rareseek was originally written by Ryan Silk.

## Contributions and Support

If you would like to contribute to this pipeline, please see the [contributing guidelines](docs/CONTRIBUTING.md).

## Citations

<!-- TODO nf-core: Add citation for pipeline after first release. Uncomment lines below and update Zenodo doi and badge at the top of this file. -->
<!-- If you use silkrp/rareseek for your analysis, please cite it using the following doi: [10.5281/zenodo.XXXXXX](https://doi.org/10.5281/zenodo.XXXXXX) -->

An extensive list of references for the tools used by the pipeline can be found in the [`CITATIONS.md`](CITATIONS.md) file.

This pipeline uses code and infrastructure developed and maintained by the [nf-core](https://nf-co.re) community, reused here under the [MIT license](https://github.com/nf-core/tools/blob/main/LICENSE).

> **The nf-core framework for community-curated bioinformatics pipelines.**
>
> Philip Ewels, Alexander Peltzer, Sven Fillinger, Harshil Patel, Johannes Alneberg, Andreas Wilm, Maxime Ulysse Garcia, Paolo Di Tommaso & Sven Nahnsen.
>
> _Nat Biotechnol._ 2020 Feb 13. doi: [10.1038/s41587-020-0439-x](https://dx.doi.org/10.1038/s41587-020-0439-x).
