# =============================================================================
# workflow/rules/somatic.smk
# Somatic Variant Calling (GATK Best Practices):
#   1. Mutect2              → raw somatic VCF + stats
#   2. GetPileupSummaries   → pileup at known germline sites
#   3. CalculateContamination → contamination estimate
#   4. FilterMutectCalls    → somatic filter pass/fail
# =============================================================================

# ---------------------------------------------------------------------------
# Helper: get the matched normal BAM path for a somatic sample (if defined)
# ---------------------------------------------------------------------------
def get_normal_bam(wildcards):
    sample_cfg = config["samples"][wildcards.sample]
    if "matched_normal" in sample_cfg:
        return sample_cfg["matched_normal"]
    return []   # tumour-only mode


rule mutect2:
    """
    Mutect2 — GATK somatic SNV/indel caller.
    Supports tumour-only OR matched tumour-normal mode.
    If matched_normal is defined in config, we pass --normal-sample.
    Output is an unfiltered VCF + stats file (required for FilterMutectCalls).
    """
    input:
        tumor_bam  = "results/preprocess/{sample}/{sample}.bqsr.bam",
        tumor_bai  = "results/preprocess/{sample}/{sample}.bqsr.bam.bai",
        normal_bam = get_normal_bam,          # empty list = tumour-only
        ref        = config["genome"],
        fai        = config["genome"] + ".fai",
        dict       = config["genome"].replace(".fasta", ".dict").replace(".fa", ".dict"),
        germline_resource = config["known_sites"]["dbsnp"],   # gnomAD preferred in production
    output:
        vcf   = "results/somatic/{sample}/raw/{sample}.unfiltered.vcf.gz",
        tbi   = "results/somatic/{sample}/raw/{sample}.unfiltered.vcf.gz.tbi",
        stats = "results/somatic/{sample}/raw/{sample}.unfiltered.vcf.gz.stats",
        f1r2  = "results/somatic/{sample}/raw/{sample}.f1r2.tar.gz",
    log:
        "logs/mutect2/{sample}.log",
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts = config["gatk"]["java_opts"],
        af_resource = config["gatk"]["mutect2"]["af_of_alleles_not_in_resource"],
        intervals = lambda wc: (
            f"--intervals {config['samples'][wc.sample]['intervals']}"
            if "intervals" in config["samples"][wc.sample]
            else ""
        ),
        normal_flag = lambda wc: (
            f"--normal-sample {config['samples'][wc.sample]['rg_sm']}"
            if "matched_normal" in config["samples"][wc.sample]
            else ""
        ),
        normal_input_flag = lambda wc, input: (
            f"--input {input.normal_bam}"
            if input.normal_bam
            else ""
        ),
    shell:
        """
        gatk {params.java_opts} Mutect2 \
            --input {input.tumor_bam} \
            {params.normal_input_flag} \
            --reference {input.ref} \
            --germline-resource {input.germline_resource} \
            --af-of-alleles-not-in-resource {params.af_resource} \
            --f1r2-tar-gz {output.f1r2} \
            --output {output.vcf} \
            {params.normal_flag} \
            {params.intervals} \
            2> {log}
        """


rule learn_read_orientation_model:
    """
    LearnReadOrientationModel — builds an artifact prior from F1R2 counts.
    Corrects for FFPE oxidative artifacts (G→T at read 1, C→A at read 2).
    This step is critical for tumour biopsies from FFPE tissue.
    """
    input:
        f1r2 = "results/somatic/{sample}/raw/{sample}.f1r2.tar.gz",
    output:
        model = "results/somatic/{sample}/raw/{sample}.read_orientation_model.tar.gz",
    log:
        "logs/learn_orientation/{sample}.log",
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts = config["gatk"]["java_opts"],
    shell:
        """
        gatk {params.java_opts} LearnReadOrientationModel \
            --input {input.f1r2} \
            --output {output.model} \
            2> {log}
        """


rule get_pileup_summaries:
    """
    GetPileupSummaries — calculates allele fractions at known germline sites
    (from gnomAD / dbSNP common variants).  Used to estimate contamination.
    """
    input:
        bam     = "results/preprocess/{sample}/{sample}.bqsr.bam",
        ref     = config["genome"],
        germline = config["known_sites"]["dbsnp"],
    output:
        table = "results/somatic/{sample}/raw/{sample}.pileup_summaries.table",
    log:
        "logs/pileup_summaries/{sample}.log",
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
        gatk {params.java_opts} GetPileupSummaries \
            --input {input.bam} \
            --reference {input.ref} \
            --variant {input.germline} \
            --output {output.table} \
            {params.intervals} \
            2> {log}
        """


rule calculate_contamination:
    """
    CalculateContamination — estimates cross-sample contamination.
    The contamination table is passed to FilterMutectCalls.
    If contamination > 5% the sample should be flagged in the report.
    """
    input:
        pileup = "results/somatic/{sample}/raw/{sample}.pileup_summaries.table",
    output:
        contamination = "results/somatic/{sample}/raw/{sample}.contamination.table",
        segments      = "results/somatic/{sample}/raw/{sample}.tumor_segments.table",
    log:
        "logs/calculate_contamination/{sample}.log",
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts = config["gatk"]["java_opts"],
    shell:
        """
        gatk {params.java_opts} CalculateContamination \
            --input {input.pileup} \
            --tumor-segmentation {output.segments} \
            --output {output.contamination} \
            2> {log}
        """


rule filter_mutect_calls_raw:
    """
    FilterMutectCalls — applies somatic filters (germline, strand artifact,
    base quality, contamination, orientation bias, etc.) to the raw Mutect2 VCF.
    PASS variants are the final somatic calls; FILTER variants are retained
    with their filter reason for downstream review.
    """
    input:
        vcf           = "results/somatic/{sample}/raw/{sample}.unfiltered.vcf.gz",
        stats         = "results/somatic/{sample}/raw/{sample}.unfiltered.vcf.gz.stats",
        contamination = "results/somatic/{sample}/raw/{sample}.contamination.table",
        segments      = "results/somatic/{sample}/raw/{sample}.tumor_segments.table",
        orientation   = "results/somatic/{sample}/raw/{sample}.read_orientation_model.tar.gz",
        ref           = config["genome"],
    output:
        vcf = "results/somatic/{sample}/filtered/{sample}.filtered.vcf.gz",
        tbi = "results/somatic/{sample}/filtered/{sample}.filtered.vcf.gz.tbi",
    log:
        "logs/filter_mutect/{sample}.log",
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts = config["gatk"]["java_opts"],
    shell:
        """
        gatk {params.java_opts} FilterMutectCalls \
            --variant {input.vcf} \
            --reference {input.ref} \
            --contamination-table {input.contamination} \
            --tumor-segmentation {input.segments} \
            --ob-priors {input.orientation} \
            --output {output.vcf} \
            2> {log}
        """
