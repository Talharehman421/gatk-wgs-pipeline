# =============================================================================
# workflow/rules/germline.smk
# Germline Variant Calling (GATK Best Practices):
#   1. HaplotypeCaller  → per-sample GVCF
#   2. GenotypeGVCFs    → genotyped VCF
# =============================================================================

rule haplotypecaller:
    """
    HaplotypeCaller in GVCF mode — the GATK-recommended approach for germline
    variant calling.  GVCF mode emits reference-confidence blocks so you can
    add more samples later without re-calling (scalable cohort design).

    The output .g.vcf.gz is NOT the final VCF — it feeds into GenotypeGVCFs.
    """
    input:
        bam  = "results/preprocess/{sample}/{sample}.bqsr.bam",
        bai  = "results/preprocess/{sample}/{sample}.bqsr.bam.bai",
        ref  = config["genome"],
        fai  = config["genome"] + ".fai",
        dict = config["genome"].replace(".fasta", ".dict").replace(".fa", ".dict"),
        dbsnp = config["known_sites"]["dbsnp"],
    output:
        gvcf = "results/germline/{sample}/gvcf/{sample}.g.vcf.gz",
        tbi  = "results/germline/{sample}/gvcf/{sample}.g.vcf.gz.tbi",
    log:
        "logs/haplotypecaller/{sample}.log",
    threads: 2
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts       = config["gatk"]["java_opts"],
        erc             = config["gatk"]["haplotypecaller"]["emit_ref_confidence"],
        stand_call_conf = config["gatk"]["haplotypecaller"]["stand_call_conf"],
        intervals       = lambda wc: (
            f"--intervals {config['samples'][wc.sample]['intervals']}"
            if "intervals" in config["samples"][wc.sample]
            else ""
        ),
    shell:
        """
        gatk {params.java_opts} HaplotypeCaller \
            --input {input.bam} \
            --reference {input.ref} \
            --dbsnp {input.dbsnp} \
            --emit-ref-confidence {params.erc} \
            --standard-min-confidence-threshold-for-calling {params.stand_call_conf} \
            --output {output.gvcf} \
            --native-pair-hmm-threads {threads} \
            {params.intervals} \
            2> {log}
        """


rule genomics_db_import:
    """
    GenomicsDBImport consolidates per-sample GVCFs into a GenomicsDB datastore.
    This step is required before GenotypeGVCFs for cohort calling.
    For a single sample, we use a single-sample import — it still works.
    """
    input:
        gvcfs = expand(
            "results/germline/{sample}/gvcf/{sample}.g.vcf.gz",
            sample=GERMLINE_SAMPLES,
        ),
    output:
        db = directory("results/germline/genomicsdb/combined"),
    log:
        "logs/genomicsdb_import/combined.log",
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts     = config["gatk"]["java_opts"],
        sample_map    = "results/germline/genomicsdb/sample_map.txt",
        intervals     = "chr20",   # must match config intervals for test run
        tmp_dir       = "/tmp/genomicsdb",
    shell:
        """
        # Build sample map file
        python3 - <<'EOF'
import os, sys
samples = {input.gvcfs!r}
with open("{params.sample_map}", "w") as f:
    for g in samples.split():
        name = os.path.basename(g).replace(".g.vcf.gz","")
        f.write(f"{{name}}\\t{{g}}\\n")
EOF

        mkdir -p {params.tmp_dir}

        gatk {params.java_opts} GenomicsDBImport \
            --sample-name-map {params.sample_map} \
            --genomicsdb-workspace-path {output.db} \
            --intervals {params.intervals} \
            --tmp-dir {params.tmp_dir} \
            --reader-threads 4 \
            2> {log}
        """


rule genotype_gvcfs:
    """
    GenotypeGVCFs — converts the GenomicsDB datastore into a genotyped VCF.
    This is the final multi-sample VCF before filtering.
    """
    input:
        db   = "results/germline/genomicsdb/combined",
        ref  = config["genome"],
        dbsnp = config["known_sites"]["dbsnp"],
    output:
        vcf = "results/germline/genotyped/combined.vcf.gz",
        tbi = "results/germline/genotyped/combined.vcf.gz.tbi",
    log:
        "logs/genotype_gvcfs/combined.log",
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts       = config["gatk"]["java_opts"],
        stand_call_conf = config["gatk"]["genotype_gvcfs"]["stand_call_conf"],
    shell:
        """
        gatk {params.java_opts} GenotypeGVCFs \
            --reference {input.ref} \
            --variant gendb://{input.db} \
            --dbsnp {input.dbsnp} \
            --standard-min-confidence-threshold-for-calling {params.stand_call_conf} \
            --output {output.vcf} \
            2> {log}
        """


rule split_germline_vcf_per_sample:
    """
    Extract a single sample's variants from the joint VCF.
    Useful when running a cohort — downstream rules work per-sample.
    For a single-sample run this is essentially a passthrough.
    """
    input:
        vcf = "results/germline/genotyped/combined.vcf.gz",
        tbi = "results/germline/genotyped/combined.vcf.gz.tbi",
        ref = config["genome"],
    output:
        vcf = "results/germline/{sample}/genotyped/{sample}.vcf.gz",
        tbi = "results/germline/{sample}/genotyped/{sample}.vcf.gz.tbi",
    log:
        "logs/split_vcf/{sample}.log",
    conda:
        "../envs/gatk.yaml"
    params:
        java_opts = config["gatk"]["java_opts"],
    shell:
        """
        gatk {params.java_opts} SelectVariants \
            --reference {input.ref} \
            --variant {input.vcf} \
            --sample-name {wildcards.sample} \
            --output {output.vcf} \
            --exclude-non-variants true \
            --remove-unused-alternates true \
            2> {log}
        """
