# =============================================================================
# workflow/rules/filter.smk
# Germline Variant Filtering:
#   Option A — VQSR (for WGS or large cohorts, ≥30 samples recommended)
#   Option B — Hard filters (for WES or small cohorts)
# Somatic:
#   Extract PASS-only variants from FilterMutectCalls output (in somatic.smk)
# =============================================================================

# ---------------------------------------------------------------------------
# GERMLINE — VQSR (Variant Quality Score Recalibration)
# GATK recommends VQSR for WGS.  Requires ≥1 sample; works best with cohorts.
# If your cohort is too small, use hard filters below.
# ---------------------------------------------------------------------------

rule vqsr_snp_recalibrate:
    """
    VariantRecalibrator for SNPs.
    Uses HapMap, 1000G Omni, 1000G phase1 SNPs, and dbSNP as training resources.
    max-gaussians 4 is appropriate for single or small cohorts.
    """
    input:
        vcf    = "results/germline/{sample}/genotyped/{sample}.vcf.gz",
        tbi    = "results/germline/{sample}/genotyped/{sample}.vcf.gz.tbi",
        ref    = config["genome"],
        hapmap = config["vqsr_resources"]["hapmap"],
        omni   = config["vqsr_resources"]["omni"],
        g1000  = config["vqsr_resources"]["g1000"],
        dbsnp  = config["vqsr_resources"]["dbsnp"],
    output:
        recal   = "results/germline/{sample}/vqsr/{sample}.snp.recal.vcf.gz",
        tranches= "results/germline/{sample}/vqsr/{sample}.snp.tranches",
        rscript = "results/germline/{sample}/vqsr/{sample}.snp.plots.R",
    log:
        "logs/vqsr_snp/{sample}.log",
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts = config["gatk"]["java_opts"],
        max_gauss = config["gatk"]["vqsr"]["snp_max_gaussians"],
    shell:
        """
        gatk {params.java_opts} VariantRecalibrator \
            --variant {input.vcf} \
            --reference {input.ref} \
            --resource:hapmap,known=false,training=true,truth=true,prior=15 {input.hapmap} \
            --resource:omni,known=false,training=true,truth=true,prior=12 {input.omni} \
            --resource:1000G,known=false,training=true,truth=false,prior=10 {input.g1000} \
            --resource:dbsnp,known=true,training=false,truth=false,prior=7 {input.dbsnp} \
            --annotations MQRankSum --annotations QD --annotations ReadPosRankSum \
            --annotations FS --annotations MQ --annotations SOR \
            --mode SNP \
            --max-gaussians {params.max_gauss} \
            --output {output.recal} \
            --tranches-file {output.tranches} \
            --rscript-file {output.rscript} \
            2> {log}
        """


rule vqsr_snp_apply:
    """ApplyVQSR for SNPs — truth sensitivity filter level 99.5% (standard)."""
    input:
        vcf     = "results/germline/{sample}/genotyped/{sample}.vcf.gz",
        recal   = "results/germline/{sample}/vqsr/{sample}.snp.recal.vcf.gz",
        tranches= "results/germline/{sample}/vqsr/{sample}.snp.tranches",
        ref     = config["genome"],
    output:
        vcf = "results/germline/{sample}/vqsr/{sample}.snp_applied.vcf.gz",
        tbi = "results/germline/{sample}/vqsr/{sample}.snp_applied.vcf.gz.tbi",
    log:
        "logs/vqsr_snp_apply/{sample}.log",
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts = config["gatk"]["java_opts"],
    shell:
        """
        gatk {params.java_opts} ApplyVQSR \
            --variant {input.vcf} \
            --reference {input.ref} \
            --recal-file {input.recal} \
            --tranches-file {input.tranches} \
            --truth-sensitivity-filter-level 99.5 \
            --mode SNP \
            --output {output.vcf} \
            2> {log}
        """


rule vqsr_indel_recalibrate:
    """VariantRecalibrator for indels — uses Mills + dbSNP."""
    input:
        vcf   = "results/germline/{sample}/vqsr/{sample}.snp_applied.vcf.gz",
        tbi   = "results/germline/{sample}/vqsr/{sample}.snp_applied.vcf.gz.tbi",
        ref   = config["genome"],
        mills = config["vqsr_resources"]["dbsnp"],
        dbsnp = config["vqsr_resources"]["dbsnp"],
    output:
        recal   = "results/germline/{sample}/vqsr/{sample}.indel.recal.vcf.gz",
        tranches= "results/germline/{sample}/vqsr/{sample}.indel.tranches",
        rscript = "results/germline/{sample}/vqsr/{sample}.indel.plots.R",
    log:
        "logs/vqsr_indel/{sample}.log",
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts = config["gatk"]["java_opts"],
        max_gauss = config["gatk"]["vqsr"]["indel_max_gaussians"],
    shell:
        """
        gatk {params.java_opts} VariantRecalibrator \
            --variant {input.vcf} \
            --reference {input.ref} \
            --resource:mills,known=false,training=true,truth=true,prior=12 {input.mills} \
            --resource:dbsnp,known=true,training=false,truth=false,prior=2 {input.dbsnp} \
            --annotations QD --annotations DP --annotations FS \
            --annotations SOR --annotations ReadPosRankSum --annotations MQRankSum \
            --mode INDEL \
            --max-gaussians {params.max_gauss} \
            --output {output.recal} \
            --tranches-file {output.tranches} \
            --rscript-file {output.rscript} \
            2> {log}
        """


rule vqsr_indel_apply:
    """ApplyVQSR for indels — truth sensitivity 99.0% (standard for indels)."""
    input:
        vcf     = "results/germline/{sample}/vqsr/{sample}.snp_applied.vcf.gz",
        recal   = "results/germline/{sample}/vqsr/{sample}.indel.recal.vcf.gz",
        tranches= "results/germline/{sample}/vqsr/{sample}.indel.tranches",
        ref     = config["genome"],
    output:
        vcf = "results/germline/{sample}/filtered/{sample}.filtered.vcf.gz",
        tbi = "results/germline/{sample}/filtered/{sample}.filtered.vcf.gz.tbi",
    log:
        "logs/vqsr_indel_apply/{sample}.log",
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts = config["gatk"]["java_opts"],
    shell:
        """
        gatk {params.java_opts} ApplyVQSR \
            --variant {input.vcf} \
            --reference {input.ref} \
            --recal-file {input.recal} \
            --tranches-file {input.tranches} \
            --truth-sensitivity-filter-level 99.0 \
            --mode INDEL \
            --output {output.vcf} \
            2> {log}
        """


# ---------------------------------------------------------------------------
# GERMLINE — Hard Filters (alternative to VQSR for WES / small cohorts)
# Call this rule instead of the VQSR chain by removing the VQSR rules from
# the `rule all` targets and adding hard_filter_germline output instead.
# ---------------------------------------------------------------------------

rule hard_filter_germline:
    """
    Hard filter germline VCF using GATK-recommended thresholds.
    Use this when VQSR is not appropriate (WES < 30 samples, small cohort).
    SNP filter:   QD<2, FS>60, MQ<40, MQRankSum<-12.5, ReadPosRankSum<-8
    Indel filter: QD<2, FS>200, ReadPosRankSum<-20
    """
    input:
        vcf = "results/germline/{sample}/genotyped/{sample}.vcf.gz",
        tbi = "results/germline/{sample}/genotyped/{sample}.vcf.gz.tbi",
        ref = config["genome"],
    output:
        vcf = "results/germline/{sample}/filtered/{sample}.hard_filtered.vcf.gz",
        tbi = "results/germline/{sample}/filtered/{sample}.hard_filtered.vcf.gz.tbi",
    log:
        "logs/hard_filter/{sample}.log",
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts    = config["gatk"]["java_opts"],
        snp_filter   = config["gatk"]["hard_filter"]["snp_filter"],
        indel_filter = config["gatk"]["hard_filter"]["indel_filter"],
    shell:
        """
        # Step 1: mark SNPs
        gatk {params.java_opts} VariantFiltration \
            --variant {input.vcf} \
            --reference {input.ref} \
            --filter-expression "{params.snp_filter}" \
            --filter-name "SNP_HARD_FILTER" \
            --select-type-to-include SNP \
            --output results/germline/{wildcards.sample}/filtered/{wildcards.sample}.snp_marked.vcf.gz \
            2>> {log}

        # Step 2: mark indels
        gatk {params.java_opts} VariantFiltration \
            --variant {input.vcf} \
            --reference {input.ref} \
            --filter-expression "{params.indel_filter}" \
            --filter-name "INDEL_HARD_FILTER" \
            --select-type-to-include INDEL \
            --output results/germline/{wildcards.sample}/filtered/{wildcards.sample}.indel_marked.vcf.gz \
            2>> {log}

        # Step 3: merge SNPs and indels
        gatk {params.java_opts} MergeVcfs \
            --INPUT results/germline/{wildcards.sample}/filtered/{wildcards.sample}.snp_marked.vcf.gz \
            --INPUT results/germline/{wildcards.sample}/filtered/{wildcards.sample}.indel_marked.vcf.gz \
            --OUTPUT {output.vcf} \
            2>> {log}
        """
