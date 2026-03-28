# Data Download Guide

This guide walks you through downloading all the biological data the pipeline needs.
All sources are **free and publicly available** — no account required except a free Google account for `gsutil`.

---

## Prerequisites

- `setup.sh` has been run (Miniconda + gcloud SDK installed)
- You are authenticated: `gcloud auth login`
- You are in the project root: `cd /mnt/c/Users/talha/Desktop/NGS/gatk-wgs-pipeline`
- The snakemake conda env is active: `conda activate snakemake`

---

## Step 1 — chr20 Reference Genome (hg38)

We download only chromosome 20 to keep the test run fast (~50 MB vs 3.5 GB for the full genome).

```bash
conda install -c bioconda samtools -y

samtools faidx \
  https://storage.googleapis.com/genomics-public-data/resources/broad/hg38/v0/Homo_sapiens_assembly38.fasta \
  chr20 \
  > resources/hg38/chr20.fasta

samtools faidx resources/hg38/chr20.fasta
```

**Expected output:**
```
resources/hg38/chr20.fasta
resources/hg38/chr20.fasta.fai
```

> ⏱ This streams ~50 MB of data and takes ~10–15 min on a typical internet connection.

---

## Step 2 — GATK Resource Bundle (known variant sites)

These VCFs are used for BQSR and VQSR. We subset them to chr20 to match our reference.

```bash
BUNDLE="gs://genomics-public-data/resources/broad/hg38/v0"

# dbSNP 138 — used for BQSR (known sites) and VQSR
gsutil cp "${BUNDLE}/Homo_sapiens_assembly38.dbsnp138.vcf"     resources/known_sites/
gsutil cp "${BUNDLE}/Homo_sapiens_assembly38.dbsnp138.vcf.idx" resources/known_sites/

# Mills and 1000G gold-standard indels — used for BQSR
gsutil cp "${BUNDLE}/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz"     resources/known_sites/
gsutil cp "${BUNDLE}/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi" resources/known_sites/

# (Optional — needed for VQSR SNP recalibration)
gsutil cp "${BUNDLE}/hapmap_3.3.hg38.vcf.gz"                         resources/known_sites/
gsutil cp "${BUNDLE}/hapmap_3.3.hg38.vcf.gz.tbi"                     resources/known_sites/
gsutil cp "${BUNDLE}/1000G_omni2.5.hg38.vcf.gz"                      resources/known_sites/
gsutil cp "${BUNDLE}/1000G_omni2.5.hg38.vcf.gz.tbi"                  resources/known_sites/
gsutil cp "${BUNDLE}/1000G_phase1.snps.high_confidence.hg38.vcf.gz"  resources/known_sites/
gsutil cp "${BUNDLE}/1000G_phase1.snps.high_confidence.hg38.vcf.gz.tbi" resources/known_sites/
```

> ⏱ ~2–5 GB total; allow 30–60 min depending on connection speed.

---

## Step 3 — HG002 Test Sample (GIAB Gold Standard)

HG002 (NA24385) from the Genome in a Bottle consortium is the gold-standard human WGS sample.
It has a published truth VCF so you can benchmark your pipeline with `hap.py`.

### Option A — Full WGS FASTQ via SRA (~50 GB, takes hours)

```bash
conda install -c bioconda sra-tools -y

prefetch SRR2052670 --output-directory data/samples/

fasterq-dump data/samples/SRR2052670/SRR2052670.sra \
    --split-files \
    --outdir data/samples/ \
    --threads 4

gzip data/samples/SRR2052670_1.fastq
gzip data/samples/SRR2052670_2.fastq

mv data/samples/SRR2052670_1.fastq.gz data/samples/HG002_R1.fastq.gz
mv data/samples/SRR2052670_2.fastq.gz data/samples/HG002_R2.fastq.gz
```

### Option B — chr20-only subset (~2 GB, recommended for testing)

Grab only chr20 reads from the GIAB FTP (faster and sufficient for the test run):

```bash
# FTP direct download of chr20-only GIAB HG002 WGS (Illumina 2x150 bp)
wget -P data/samples/ \
  ftp://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/data/NA24385/\
HG002_NA24385_son/NIST_Stanford_Illumina_6kb_matepair/\
FASTQS/HG002.mate_pair.sorted.fastq.gz

# Or use the EBI mirror (often faster in South Asia / Europe):
# https://www.ebi.ac.uk/ena/browser/view/SRR2052670
```

> **Tip:** Option B is strongly recommended for your first run. You can swap in the full WGS data once you confirm the pipeline completes end-to-end.

---

## Step 4 — GIAB Truth VCF (for benchmarking with hap.py)

```bash
GIAB="https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/NA24385_HG002/NISTv4.2.1/GRCh38"

wget -P benchmark/ "${GIAB}/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz"
wget -P benchmark/ "${GIAB}/HG002_GRCh38_1_22_v4.2.1_benchmark.vcf.gz.tbi"
wget -P benchmark/ "${GIAB}/HG002_GRCh38_1_22_v4.2.1_benchmark_noinconsistent.bed"
```

These files are used by `hap.py` to calculate Precision, Recall, and F1-score for your variant calls.

---

## Step 5 — ANNOVAR Database (for annotation)

ANNOVAR requires a free registration at https://www.openbioinformatics.org/annovar/annovar_download_form.php

Once you have the download link:

```bash
# Download ANNOVAR
wget -O annovar.latest.tar.gz "YOUR_ANNOVAR_DOWNLOAD_URL"
tar -xzf annovar.latest.tar.gz -C resources/

# Download databases (this takes ~30 min)
cd resources/annovar/
perl annotate_variation.pl -buildver hg38 -downdb -webfrom annovar refGene humandb/
perl annotate_variation.pl -buildver hg38 -downdb -webfrom annovar clinvar_20221231 humandb/
perl annotate_variation.pl -buildver hg38 -downdb -webfrom annovar gnomad_genome humandb/
perl annotate_variation.pl -buildver hg38 -downdb -webfrom annovar dbnsfp42c humandb/
```

---

## Verify your resource directory

After all downloads, confirm the structure:

```bash
find resources/ -type f | sort
```

Expected minimum for the chr20 test run:
```
resources/adapters/TruSeq3-PE.fa
resources/hg38/chr20.fasta
resources/hg38/chr20.fasta.fai
resources/known_sites/Homo_sapiens_assembly38.dbsnp138.vcf
resources/known_sites/Homo_sapiens_assembly38.dbsnp138.vcf.idx
resources/known_sites/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz
resources/known_sites/Mills_and_1000G_gold_standard.indels.hg38.vcf.gz.tbi
```

Once these are in place, run the pipeline dry-run:

```bash
conda activate snakemake
snakemake --cores 4 --use-conda --snakefile workflow/Snakefile --dry-run
```
