# =============================================================================
# workflow/rules/preprocess.smk
# GATK Best-Practices Pre-processing:
#   1. MarkDuplicates (Picard/GATK)
#   2. Base Quality Score Recalibration (BQSR) — BaseRecalibrator + ApplyBQSR
# Output: Analysis-ready BAM (.bam) ready for HaplotypeCaller / Mutect2
# =============================================================================

rule mark_duplicates:
    """
    Mark (not remove) duplicate reads with GATK MarkDuplicates (formerly Picard).
    Duplicates arise from PCR amplification during library prep.
    The metrics file is critical for QC — report duplication rate in your README.
    """
    input:
        bam = "results/align/{sample}/{sample}.sorted.bam",
        bai = "results/align/{sample}/{sample}.sorted.bam.bai",
    output:
        bam     = "results/preprocess/{sample}/{sample}.markdup.bam",
        metrics = "results/preprocess/{sample}/{sample}.markdup_metrics.txt",
    log:
        "logs/mark_duplicates/{sample}.log",
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts = config["gatk"]["java_opts"],
    shell:
        """
        gatk {params.java_opts} MarkDuplicates \
            --INPUT {input.bam} \
            --OUTPUT {output.bam} \
            --METRICS_FILE {output.metrics} \
            --OPTICAL_DUPLICATE_PIXEL_DISTANCE 2500 \
            --CREATE_INDEX true \
            --VALIDATION_STRINGENCY SILENT \
            2> {log}
        """


rule base_recalibrator:
    """
    Step 1 of BQSR: BaseRecalibrator builds the recalibration model.
    It compares observed base qualities against known variant sites
    (dbSNP + Mills indels) to compute systematic errors in the sequencer.
    Output: a recalibration table (not a BAM).
    """
    input:
        bam   = "results/preprocess/{sample}/{sample}.markdup.bam",
        ref   = config["genome"],
        fai   = config["genome"] + ".fai",
        dict  = config["genome"].replace(".fasta", ".dict").replace(".fa", ".dict"),
        dbsnp = config["known_sites"]["dbsnp"],
        mills = config["known_sites"]["mills"],
    output:
        table = "results/preprocess/{sample}/{sample}.recal_data.table",
    log:
        "logs/base_recalibrator/{sample}.log",
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts = config["gatk"]["java_opts"],
        intervals = lambda wc: (
            f"--intervals {config['samples'][wc.sample]['intervals']}"
            if "intervals" in config["samples"][wc.sample]
            else ""
        ),
    shell:
        """
        gatk {params.java_opts} BaseRecalibrator \
            --input {input.bam} \
            --reference {input.ref} \
            --known-sites {input.dbsnp} \
            --known-sites {input.mills} \
            --output {output.table} \
            {params.intervals} \
            2> {log}
        """


rule apply_bqsr:
    """
    Step 2 of BQSR: ApplyBQSR applies the recalibration model to produce
    the analysis-ready BAM.  This is the BAM that goes into HaplotypeCaller
    or Mutect2 — never skip this step for clinical-grade results.
    """
    input:
        bam   = "results/preprocess/{sample}/{sample}.markdup.bam",
        table = "results/preprocess/{sample}/{sample}.recal_data.table",
        ref   = config["genome"],
    output:
        bam = "results/preprocess/{sample}/{sample}.bqsr.bam",
        bai = "results/preprocess/{sample}/{sample}.bqsr.bam.bai",
    log:
        "logs/apply_bqsr/{sample}.log",
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts = config["gatk"]["java_opts"],
        intervals = lambda wc: (
            f"--intervals {config['samples'][wc.sample]['intervals']}"
            if "intervals" in config["samples"][wc.sample]
            else ""
        ),
    shell:
        """
        gatk {params.java_opts} ApplyBQSR \
            --input {input.bam} \
            --reference {input.ref} \
            --bqsr-recal-file {input.table} \
            --output {output.bam} \
            --create-output-bam-index true \
            {params.intervals} \
            2> {log}
        """


rule analyze_covariates:
    """
    Optional but recommended: AnalyzeCovariates plots before/after BQSR.
    Produces a PDF you can include in your GitHub README or report.
    Requires R and ggplot2 (included in the gatk conda env).
    """
    input:
        before = "results/preprocess/{sample}/{sample}.recal_data.table",
    output:
        pdf = "results/preprocess/{sample}/{sample}.BQSR_report.pdf",
    log:
        "logs/analyze_covariates/{sample}.log",
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts = config["gatk"]["java_opts"],
    shell:
        """
        gatk {params.java_opts} AnalyzeCovariates \
            --before-report-file {input.before} \
            --plots-report-file {output.pdf} \
            2> {log}
        """


rule collect_wgs_metrics:
    """
    CollectWgsMetrics — mean coverage, % bases ≥20x, % bases ≥30x.
    Essential numbers for your GitHub README and recruiter conversations.
    """
    input:
        bam = "results/preprocess/{sample}/{sample}.bqsr.bam",
        ref = config["genome"],
    output:
        metrics = "results/preprocess/{sample}/{sample}.wgs_metrics.txt",
    log:
        "logs/wgs_metrics/{sample}.log",
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts = config["gatk"]["java_opts"],
    shell:
        """
        gatk {params.java_opts} CollectWgsMetrics \
            --INPUT {input.bam} \
            --REFERENCE_SEQUENCE {input.ref} \
            --OUTPUT {output.metrics} \
            --INCLUDE_BQ_HISTOGRAM true \
            2> {log}
        """
