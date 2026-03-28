# =============================================================================
# workflow/rules/annotate.smk
# Variant Annotation:
#   1. Normalize VCF (left-align indels, split multi-allelic sites)
#   2. ANNOVAR — refGene, ClinVar, gnomAD, dbNSFP
# Runs for both germline and somatic filtered VCFs
# =============================================================================

# ---------------------------------------------------------------------------
# Helper: figure out the filtered VCF path for any sample type
# ---------------------------------------------------------------------------
def get_filtered_vcf(wildcards):
    sample_type = config["samples"][wildcards.sample]["type"]
    if sample_type == "germline":
        return f"results/germline/{wildcards.sample}/filtered/{wildcards.sample}.filtered.vcf.gz"
    else:
        return f"results/somatic/{wildcards.sample}/filtered/{wildcards.sample}.filtered.vcf.gz"

def get_filtered_tbi(wildcards):
    return get_filtered_vcf(wildcards) + ".tbi"


rule normalize_vcf:
    """
    Normalize VCF before annotation:
    - Left-align and normalize indels
    - Split multi-allelic sites into separate records
    This ensures consistent matching against ClinVar and gnomAD databases.
    """
    input:
        vcf = get_filtered_vcf,
        tbi = get_filtered_tbi,
        ref = config["genome"],
    output:
        vcf = "results/{sample_type}/{sample}/normalized/{sample}.normalized.vcf.gz",
        tbi = "results/{sample_type}/{sample}/normalized/{sample}.normalized.vcf.gz.tbi",
    log:
        "logs/normalize/{sample}.log",
    conda:
        "../envs/annotate.yaml"
    wildcard_constraints:
        sample_type = "germline|somatic",
    shell:
        """
        bcftools norm \
            --fasta-ref {input.ref} \
            --multiallelics -both \
            --output-type z \
            --output {output.vcf} \
            {input.vcf} \
            2> {log}

        bcftools index --tbi {output.vcf} 2>> {log}
        """


rule annovar_germline:
    """
    ANNOVAR annotation for germline variants.
    Protocols:
      refGene        — gene-level consequence (exonic, splicing, etc.)
      clinvar        — clinical significance + disease associations
      gnomad_genome  — population allele frequencies (filtration tool)
      dbnsfp         — functional prediction scores (SIFT, PolyPhen, CADD)
    """
    input:
        vcf = "results/germline/{sample}/filtered/{sample}.filtered.vcf.gz",
        db  = config["annovar"]["db_path"],
    output:
        vcf = "results/germline/{sample}/annotated/{sample}.annotated.vcf",
        txt = "results/germline/{sample}/annotated/{sample}.annotated.hg38_multianno.txt",
    log:
        "logs/annovar/{sample}.log",
    conda:
        "../envs/annotate.yaml"
    params:
        buildver   = config["annovar"]["build_ver"],
        protocols  = config["annovar"]["protocols"],
        operation  = config["annovar"]["operation"],
        outprefix  = "results/germline/{sample}/annotated/{sample}.annotated",
    shell:
        """
        # Convert VCF to ANNOVAR input format
        convert2annovar.pl \
            -format vcf4 \
            -withzyg \
            -includeinfo \
            {input.vcf} \
            > results/germline/{wildcards.sample}/annotated/{wildcards.sample}.avinput \
            2> {log}

        # Run table_annovar.pl
        table_annovar.pl \
            results/germline/{wildcards.sample}/annotated/{wildcards.sample}.avinput \
            {input.db} \
            -buildver {params.buildver} \
            -out {params.outprefix} \
            -remove \
            -protocol {params.protocols} \
            -operation {params.operation} \
            -nastring . \
            -vcfinput \
            -polish \
            2>> {log}

        # Rename the annotated VCF output
        mv {params.outprefix}.hg38_multianno.vcf {output.vcf}
        """


rule annovar_somatic:
    """
    ANNOVAR annotation for somatic variants.
    Same protocol as germline — somatic-specific filtering (PASS-only)
    is handled by the reporting script downstream.
    """
    input:
        vcf = "results/somatic/{sample}/filtered/{sample}.filtered.vcf.gz",
        db  = config["annovar"]["db_path"],
    output:
        vcf = "results/somatic/{sample}/annotated/{sample}.annotated.vcf",
        txt = "results/somatic/{sample}/annotated/{sample}.annotated.hg38_multianno.txt",
    log:
        "logs/annovar_somatic/{sample}.log",
    conda:
        "../envs/annotate.yaml"
    params:
        buildver   = config["annovar"]["build_ver"],
        protocols  = config["annovar"]["protocols"],
        operation  = config["annovar"]["operation"],
        outprefix  = "results/somatic/{sample}/annotated/{sample}.annotated",
    shell:
        """
        convert2annovar.pl \
            -format vcf4 \
            -withzyg \
            -includeinfo \
            {input.vcf} \
            > results/somatic/{wildcards.sample}/annotated/{wildcards.sample}.avinput \
            2> {log}

        table_annovar.pl \
            results/somatic/{wildcards.sample}/annotated/{wildcards.sample}.avinput \
            {input.db} \
            -buildver {params.buildver} \
            -out {params.outprefix} \
            -remove \
            -protocol {params.protocols} \
            -operation {params.operation} \
            -nastring . \
            -vcfinput \
            -polish \
            2>> {log}

        mv {params.outprefix}.hg38_multianno.vcf {output.vcf}
        """
