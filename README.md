# 🧬 GATK Best-Practices WGS/WES Variant Calling Pipeline

[![Snakemake](https://img.shields.io/badge/snakemake-≥8.0-brightgreen.svg)](https://snakemake.github.io)
[![GATK](https://img.shields.io/badge/GATK-4.5.0-blue.svg)](https://gatk.broadinstitute.org)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)
[![Platform](https://img.shields.io/badge/platform-Linux%20%7C%20WSL2-lightgrey.svg)]()
[![hg38](https://img.shields.io/badge/reference-hg38-orange.svg)]()

A **fully reproducible, end-to-end somatic & germline variant calling pipeline** built on
GATK Best Practices — the same standard used by clinical genomics labs at the Broad Institute,
NHS Genomics England, and hospitals worldwide.

---

## 📋 Table of Contents

- [Overview](#overview)
- [Pipeline Architecture](#pipeline-architecture)
- [Features](#features)
- [Prerequisites](#prerequisites)
- [Quickstart](#quickstart)
- [Project Structure](#project-structure)
- [Configuration](#configuration)
- [Running the Pipeline](#running-the-pipeline)
- [Outputs](#outputs)
- [Benchmarking](#benchmarking)
- [Why GATK?](#why-gatk)
- [Author](#author)

---

## Overview

This pipeline processes paired-end Illumina WGS/WES FASTQ files through the complete
GATK Best Practices workflow:

| Stage | Tools |
|-------|-------|
| Quality Control | FastQC, Trimmomatic, MultiQC |
| Alignment | BWA-MEM2, samtools |
| Pre-processing | GATK MarkDuplicates, BQSR |
| Germline Calling | GATK HaplotypeCaller (GVCF), GenotypeGVCFs |
| Somatic Calling | GATK Mutect2, FilterMutectCalls |
| Filtering | VQSR (WGS) / Hard Filters (WES) |
| Annotation | ANNOVAR (ClinVar, gnomAD, dbNSFP) |
| Reporting | Custom interactive HTML report (Plotly + DataTables) |

**Test dataset:** HG002 (NA24385) from the Genome in a Bottle (GIAB) consortium,
chromosome 20 subset — fully reproducible with public data.

---

## Pipeline Architecture

```
FASTQ (R1 + R2)
     │
     ▼
┌─────────────┐
│  FastQC     │  → Raw QC report
│  Trimmomatic│  → Adapter trimming
│  FastQC     │  → Post-trim QC
│  MultiQC    │  → Aggregated QC HTML
└──────┬──────┘
       │
       ▼
┌─────────────┐
│  BWA-MEM2   │  → Alignment (with read groups)
│  samtools   │  → Sort + Index + Flagstat
└──────┬──────┘
       │
       ▼
┌─────────────────┐
│ MarkDuplicates  │  → PCR duplicate marking
│ BaseRecalibrator│  → BQSR model (dbSNP + Mills)
│ ApplyBQSR       │  → Analysis-ready BAM ✓
│ WGS Metrics     │  → Coverage stats
└──────┬──────────┘
       │
       ├──────────────────────┐
       ▼                      ▼
┌────────────┐        ┌────────────────┐
│ Germline   │        │ Somatic        │
│            │        │                │
│HaplotypeC. │        │ Mutect2        │
│GenotypeG.  │        │ LearnReadOrient│
│VQSR / Hard │        │ CalcContaminat.│
│Filter      │        │ FilterMutect   │
└─────┬──────┘        └───────┬────────┘
      │                       │
      └──────────┬────────────┘
                 ▼
         ┌──────────────┐
         │   ANNOVAR    │  → refGene, ClinVar, gnomAD, dbNSFP
         └──────┬───────┘
                ▼
         ┌──────────────┐
         │ HTML Report  │  → Variant table, Ti/Tv, ClinVar hits
         │ TSV Export   │  → Filtered variants spreadsheet
         │ Run Summary  │  → Pipeline-wide QC dashboard
         └──────────────┘
```

---

## Features

- ✅ **Germline + Somatic** variant calling in a single pipeline run
- ✅ **Snakemake** workflow — automatic parallelism, resume on failure, reproducible
- ✅ **Conda environments** per stage — no dependency conflicts, fully portable
- ✅ **BQSR** (Base Quality Score Recalibration) — mandatory for clinical-grade calls
- ✅ **VQSR** for WGS cohorts; hard filters for WES — with documented rationale
- ✅ **ANNOVAR annotation** — ClinVar, gnomAD AF, CADD, PolyPhen, SIFT
- ✅ **Interactive HTML report** — filterable variant table, Ti/Tv chart, ClinVar flags
- ✅ **GIAB benchmarking** — precision, recall, F1 against gold-standard truth VCF
- ✅ **chr20 test mode** — full pipeline validation in < 2 hours on a laptop

---

## Prerequisites

| Requirement | Version |
|-------------|---------|
| WSL2 (Ubuntu 22.04) or Linux | — |
| RAM | ≥ 8 GB |
| CPU | ≥ 4 cores |
| Disk space | ≥ 50 GB (for chr20 test) |
| Internet | Required for data download |

---

## Quickstart

```bash
# 1. Clone the repository
git clone https://github.com/Talharehman421/gatk-wgs-pipeline.git
cd gatk-wgs-pipeline

# 2. Run setup (installs Miniconda, mamba, snakemake, gcloud SDK)
bash setup.sh

# 3. Download biological data (see docs/data_download.md for full guide)
gcloud auth login
# ... follow docs/data_download.md ...

# 4. Dry run (validates the pipeline without processing data)
conda activate snakemake
snakemake --cores 4 --use-conda --snakefile workflow/Snakefile --dry-run

# 5. Run the pipeline
snakemake --cores 4 --use-conda --snakefile workflow/Snakefile
```

---

## Project Structure

```
gatk-wgs-pipeline/
├── workflow/
│   ├── Snakefile               # Master pipeline orchestrator
│   ├── rules/
│   │   ├── qc.smk              # FastQC, Trimmomatic, MultiQC
│   │   ├── align.smk           # BWA-MEM2, samtools
│   │   ├── preprocess.smk      # MarkDuplicates, BQSR
│   │   ├── germline.smk        # HaplotypeCaller, GenotypeGVCFs
│   │   ├── somatic.smk         # Mutect2, FilterMutectCalls
│   │   ├── filter.smk          # VQSR / hard filters
│   │   ├── annotate.smk        # ANNOVAR
│   │   └── report.smk          # HTML report generation
│   └── envs/
│       ├── qc.yaml             # FastQC, Trimmomatic, MultiQC
│       ├── align.yaml          # BWA-MEM2, samtools, GATK
│       ├── gatk.yaml           # GATK4, samtools, bcftools, R
│       ├── annotate.yaml       # ANNOVAR, bcftools, cyvcf2
│       └── report.yaml         # pandas, plotly, jinja2
├── config/
│   └── config.yaml             # ← Edit sample paths and parameters here
├── scripts/
│   ├── generate_report.py      # Per-sample HTML report generator
│   └── pipeline_summary.py     # Pipeline-wide summary dashboard
├── docs/
│   └── data_download.md        # Step-by-step data download guide
├── benchmark/                  # GIAB truth VCF + hap.py benchmark results
├── resources/                  # Reference genome + known variant sites
├── data/samples/               # Input FASTQ files (git-ignored)
├── results/                    # Pipeline outputs (git-ignored)
├── logs/                       # Per-rule log files (git-ignored)
├── setup.sh                    # One-time environment setup script
├── .gitignore
├── LICENSE
└── README.md
```

---

## Configuration

All parameters are in `config/config.yaml`. The key section to edit before running:

```yaml
# Reference genome (chr20 for testing, full genome for production)
genome: "resources/hg38/chr20.fasta"

# Sample definitions
samples:
  HG002_germline:
    type:      germline
    r1:        "data/samples/HG002_R1.fastq.gz"
    r2:        "data/samples/HG002_R2.fastq.gz"
    intervals: "chr20"      # Remove for whole-genome
    rg_id: "HG002"
    rg_sm: "HG002"
    rg_pl: "ILLUMINA"
    rg_lb: "HG002_lib1"
    rg_pu: "HG002_unit1"
```

To add a new sample, add another entry under `samples:` with the same structure.

---

## Running the Pipeline

```bash
conda activate snakemake

# Dry run (always do this first)
snakemake --cores 4 --use-conda --snakefile workflow/Snakefile --dry-run

# Full run
snakemake --cores 4 --use-conda --snakefile workflow/Snakefile

# Generate a visual DAG of the pipeline
snakemake --dag --snakefile workflow/Snakefile | dot -Tpng > pipeline_dag.png

# If a step fails, fix the issue and resume
snakemake --cores 4 --use-conda --snakefile workflow/Snakefile --rerun-incomplete
```

---

## Outputs

```
results/
├── qc/
│   └── multiqc_report.html                     # Aggregated QC report
├── align/{sample}/
│   ├── {sample}.sorted.bam                     # Aligned reads
│   └── {sample}.flagstat.txt                   # Alignment stats
├── preprocess/{sample}/
│   ├── {sample}.bqsr.bam                       # Analysis-ready BAM
│   ├── {sample}.wgs_metrics.txt                # Coverage stats
│   └── {sample}.BQSR_report.pdf                # Before/after BQSR
├── germline/{sample}/
│   ├── gvcf/{sample}.g.vcf.gz                  # Per-sample GVCF
│   ├── filtered/{sample}.filtered.vcf.gz       # VQSR-filtered VCF
│   ├── annotated/{sample}.annotated.vcf        # ANNOVAR-annotated VCF
│   └── report/{sample}_variant_report.html     # ← Portfolio piece
├── somatic/{sample}/
│   ├── filtered/{sample}.filtered.vcf.gz       # FilterMutectCalls output
│   ├── annotated/{sample}.annotated.vcf        # ANNOVAR-annotated VCF
│   └── report/{sample}_variant_report.html     # ← Portfolio piece
└── pipeline_summary.html                       # ← Overall run dashboard
```

---

## Benchmarking

Benchmark germline calls against the GIAB HG002 truth set using `hap.py`:

```bash
conda create -n happy -c conda-forge -c bioconda hap.py
conda activate happy

hap.py \
    benchmark/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz \
    results/germline/HG002_germline/filtered/HG002_germline.filtered.vcf.gz \
    -f benchmark/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed \
    -r resources/hg38/chr20.fasta \
    -o benchmark/HG002_happy_results \
    --engine=vcfeval \
    --threads 4
```

**Expected results for HG002 chr20 (GATK Best Practices):**

| Metric | SNV | Indel |
|--------|-----|-------|
| Precision | ≥ 99.5% | ≥ 98.5% |
| Recall | ≥ 99.5% | ≥ 96.5% |
| F1 Score | ≥ 99.5% | ≥ 97.5% |

These numbers match what production clinical genomics labs achieve.

---

## Why GATK?

GATK (Genome Analysis Toolkit) is the **FDA-recognised, peer-reviewed** standard for variant
calling in clinical genomics:

- Used at **Broad Institute**, **NHS Genomics England**, **Mayo Clinic**, and hospitals worldwide
- HaplotypeCaller's local re-assembly model outperforms simple pileup callers for indels
- BQSR corrects systematic sequencer errors, dramatically reducing false positives
- VQSR uses machine learning to calibrate variant quality against known truth sites
- Mutect2's somatic model accounts for tumour heterogeneity and FFPE oxidative artifacts

---

## Author

**Talha Rehman**
- GitHub: [@Talharehman421](https://github.com/Talharehman421)
- Pipeline built following GATK Best Practices documentation and Broad Institute guidelines

---

*This project was built as a portfolio piece demonstrating end-to-end clinical bioinformatics skills.*
*All data used is publicly available with no data-sharing restrictions.*
