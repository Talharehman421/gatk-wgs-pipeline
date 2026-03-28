# =============================================================================
# workflow/rules/report.smk
# Reporting:
#   Per-sample HTML variant report  (generate_report.py)
#   Pipeline-wide summary HTML      (pipeline_summary.py)
# =============================================================================

rule generate_germline_report:
    """
    Parse the annotated germline VCF and produce a clinical-style HTML report:
      - Variant counts (SNV / indel / Ti-Tv ratio)
      - ClinVar pathogenic / likely-pathogenic hits (flagged in red)
      - gnomAD allele frequency distribution
      - Coverage summary from WGS metrics
      - Interactive table (DataTables) filterable by gene, consequence, AF
    """
    input:
        vcf     = "results/germline/{sample}/annotated/{sample}.annotated.vcf",
        txt     = "results/germline/{sample}/annotated/{sample}.annotated.hg38_multianno.txt",
        metrics = "results/preprocess/{sample}/{sample}.wgs_metrics.txt",
        markdup = "results/preprocess/{sample}/{sample}.markdup_metrics.txt",
        flagstat= "results/align/{sample}/{sample}.flagstat.txt",
    output:
        html = "results/germline/{sample}/report/{sample}_variant_report.html",
        tsv  = "results/germline/{sample}/report/{sample}_variants_filtered.tsv",
    log:
        "logs/report/{sample}.log",
    conda:
        "../envs/report.yaml"
    params:
        sample_type = "germline",
    shell:
        """
        python3 scripts/generate_report.py \
            --vcf {input.vcf} \
            --multianno {input.txt} \
            --wgs-metrics {input.metrics} \
            --markdup-metrics {input.markdup} \
            --flagstat {input.flagstat} \
            --sample {wildcards.sample} \
            --sample-type {params.sample_type} \
            --output-html {output.html} \
            --output-tsv {output.tsv} \
            2> {log}
        """


rule generate_somatic_report:
    """
    Parse the annotated somatic VCF and produce an HTML report:
      - PASS-only somatic variants
      - Mutation burden (TMB) estimate
      - Variant allele frequency (VAF) distribution plot
      - ClinVar oncogenic / drug-sensitivity hits
      - Contamination and read-orientation artifact summary
    """
    input:
        vcf          = "results/somatic/{sample}/annotated/{sample}.annotated.vcf",
        txt          = "results/somatic/{sample}/annotated/{sample}.annotated.hg38_multianno.txt",
        contamination= "results/somatic/{sample}/raw/{sample}.contamination.table",
        flagstat     = "results/align/{sample}/{sample}.flagstat.txt",
        markdup      = "results/preprocess/{sample}/{sample}.markdup_metrics.txt",
    output:
        html = "results/somatic/{sample}/report/{sample}_variant_report.html",
        tsv  = "results/somatic/{sample}/report/{sample}_variants_filtered.tsv",
    log:
        "logs/report_somatic/{sample}.log",
    conda:
        "../envs/report.yaml"
    params:
        sample_type = "somatic",
    shell:
        """
        python3 scripts/generate_report.py \
            --vcf {input.vcf} \
            --multianno {input.txt} \
            --contamination {input.contamination} \
            --flagstat {input.flagstat} \
            --markdup-metrics {input.markdup} \
            --sample {wildcards.sample} \
            --sample-type {params.sample_type} \
            --output-html {output.html} \
            --output-tsv {output.tsv} \
            2> {log}
        """


rule pipeline_summary:
    """
    Aggregate all per-sample reports into a single pipeline-level HTML summary.
    Includes run statistics, QC pass/fail flags, and links to individual reports.
    """
    input:
        germline_reports = expand(
            "results/germline/{sample}/report/{sample}_variant_report.html",
            sample=GERMLINE_SAMPLES,
        ),
        somatic_reports = expand(
            "results/somatic/{sample}/report/{sample}_variant_report.html",
            sample=SOMATIC_SAMPLES,
        ),
        multiqc = "results/qc/multiqc_report.html",
    output:
        html = "results/pipeline_summary.html",
    log:
        "logs/pipeline_summary/pipeline_summary.log",
    conda:
        "../envs/report.yaml"
    shell:
        """
        python3 scripts/pipeline_summary.py \
            --germline-samples {GERMLINE_SAMPLES} \
            --somatic-samples {SOMATIC_SAMPLES} \
            --results-dir results/ \
            --output {output.html} \
            2> {log}
        """
