# =============================================================================
# workflow/rules/align.smk
# Alignment: BWA-MEM2 → samtools sort → samtools index
# Produces coordinate-sorted BAM ready for MarkDuplicates.
# =============================================================================

rule bwa_index:
    """
    Index the reference genome for BWA-MEM2.
    Only needs to run once per reference — Snakemake skips it if index exists.
    """
    input:
        ref = config["genome"],
    output:
        multiext(
            config["genome"],
            ".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac",
        ),
    log:
        "logs/bwa_index/bwa_index.log",
    conda:
        "../envs/align.yaml"
    shell:
        "bwa-mem2 index {input.ref} 2> {log}"


rule samtools_faidx:
    """Create FASTA index (.fai) for the reference — required by GATK."""
    input:
        ref = config["genome"],
    output:
        fai = config["genome"] + ".fai",
    log:
        "logs/faidx/faidx.log",
    conda:
        "../envs/align.yaml"
    shell:
        "samtools faidx {input.ref} 2> {log}"


rule create_sequence_dict:
    """
    Create a sequence dictionary (.dict) for the reference — required by GATK.
    Picard CreateSequenceDictionary.
    """
    input:
        ref = config["genome"],
    output:
        dict = config["genome"].replace(".fasta", ".dict").replace(".fa", ".dict"),
    log:
        "logs/seq_dict/seq_dict.log",
    conda:
        "../envs/align.yaml"
    params:
        java_opts = config["gatk"]["java_opts"],
    shell:
        """
        gatk {params.java_opts} CreateSequenceDictionary \
            -R {input.ref} \
            -O {output.dict} \
            2> {log}
        """


rule bwa_mem2_align:
    """
    Align trimmed paired-end reads with BWA-MEM2.
    Read groups are embedded here (required for GATK downstream).
    Pipe directly into samtools sort to avoid temporary SAM files.
    """
    input:
        r1      = "results/qc/{sample}/trimmed/{sample}_R1_paired.fastq.gz",
        r2      = "results/qc/{sample}/trimmed/{sample}_R2_paired.fastq.gz",
        ref     = config["genome"],
        indexes = multiext(
            config["genome"],
            ".0123", ".amb", ".ann", ".bwt.2bit.64", ".pac",
        ),
    output:
        bam = "results/align/{sample}/{sample}.sorted.bam",
    log:
        "logs/bwa_mem2/{sample}.log",
    threads: config["bwa"]["threads"]
    conda:
        "../envs/align.yaml"
    params:
        extra = config["bwa"]["extra"],
        rg_id = lambda wc: config["samples"][wc.sample]["rg_id"],
        rg_sm = lambda wc: config["samples"][wc.sample]["rg_sm"],
        rg_pl = lambda wc: config["samples"][wc.sample]["rg_pl"],
        rg_lb = lambda wc: config["samples"][wc.sample]["rg_lb"],
        rg_pu = lambda wc: config["samples"][wc.sample]["rg_pu"],
    shell:
        """
        bwa-mem2 mem \
            {params.extra} \
            -t {threads} \
            -R "@RG\\tID:{params.rg_id}\\tSM:{params.rg_sm}\\tPL:{params.rg_pl}\\tLB:{params.rg_lb}\\tPU:{params.rg_pu}" \
            {input.ref} \
            {input.r1} {input.r2} \
        2> {log} \
        | samtools sort \
            -@ {threads} \
            -o {output.bam} \
            -
        """


rule samtools_index_sorted:
    """Index the sorted BAM produced by BWA-MEM2."""
    input:
        bam = "results/align/{sample}/{sample}.sorted.bam",
    output:
        bai = "results/align/{sample}/{sample}.sorted.bam.bai",
    log:
        "logs/samtools_index/{sample}.log",
    conda:
        "../envs/align.yaml"
    shell:
        "samtools index {input.bam} 2> {log}"


rule samtools_flagstat:
    """
    Alignment statistics — percentage mapped, properly paired, etc.
    Used by MultiQC and for QC review.
    """
    input:
        bam = "results/align/{sample}/{sample}.sorted.bam",
        bai = "results/align/{sample}/{sample}.sorted.bam.bai",
    output:
        stats = "results/align/{sample}/{sample}.flagstat.txt",
    log:
        "logs/flagstat/{sample}.log",
    conda:
        "../envs/align.yaml"
    shell:
        "samtools flagstat {input.bam} > {output.stats} 2> {log}"
