# =============================================================================
# workflow/rules/qc.smk
# Quality control: FastQC (raw) → Trimmomatic → FastQC (trimmed) → MultiQC
# =============================================================================

rule fastqc_raw:
    """Run FastQC on raw FASTQ files before trimming."""
    input:
        r1 = lambda wc: config["samples"][wc.sample]["r1"],
        r2 = lambda wc: config["samples"][wc.sample]["r2"],
    output:
        html_r1 = "results/qc/{sample}/fastqc_raw/{sample}_R1_fastqc.html",
        zip_r1  = "results/qc/{sample}/fastqc_raw/{sample}_R1_fastqc.zip",
        html_r2 = "results/qc/{sample}/fastqc_raw/{sample}_R2_fastqc.html",
        zip_r2  = "results/qc/{sample}/fastqc_raw/{sample}_R2_fastqc.zip",
    log:
        "logs/fastqc_raw/{sample}.log",
    threads: 2
    conda:
        "../envs/qc.yaml"
    shell:
        """
        fastqc \
            --outdir results/qc/{wildcards.sample}/fastqc_raw/ \
            --threads {threads} \
            {input.r1} {input.r2} \
            2> {log}

        # Rename outputs to our naming scheme
        mv results/qc/{wildcards.sample}/fastqc_raw/$(basename {input.r1} .fastq.gz)_fastqc.html {output.html_r1}
        mv results/qc/{wildcards.sample}/fastqc_raw/$(basename {input.r1} .fastq.gz)_fastqc.zip  {output.zip_r1}
        mv results/qc/{wildcards.sample}/fastqc_raw/$(basename {input.r2} .fastq.gz)_fastqc.html {output.html_r2}
        mv results/qc/{wildcards.sample}/fastqc_raw/$(basename {input.r2} .fastq.gz)_fastqc.zip  {output.zip_r2}
        """


rule trimmomatic:
    """
    Adapter trimming and quality filtering with Trimmomatic (paired-end mode).
    Uses parameters from config.yaml.
    """
    input:
        r1 = lambda wc: config["samples"][wc.sample]["r1"],
        r2 = lambda wc: config["samples"][wc.sample]["r2"],
        adapters = config["trimmomatic"]["adapters"],
    output:
        r1_paired   = "results/qc/{sample}/trimmed/{sample}_R1_paired.fastq.gz",
        r2_paired   = "results/qc/{sample}/trimmed/{sample}_R2_paired.fastq.gz",
        r1_unpaired = "results/qc/{sample}/trimmed/{sample}_R1_unpaired.fastq.gz",
        r2_unpaired = "results/qc/{sample}/trimmed/{sample}_R2_unpaired.fastq.gz",
    log:
        "logs/trimmomatic/{sample}.log",
    threads: 4
    conda:
        "../envs/qc.yaml"
    params:
        leading        = config["trimmomatic"]["leading"],
        trailing       = config["trimmomatic"]["trailing"],
        sliding_window = config["trimmomatic"]["sliding_window"],
        minlen         = config["trimmomatic"]["minlen"],
    shell:
        """
        trimmomatic PE \
            -threads {threads} \
            -phred33 \
            {input.r1} {input.r2} \
            {output.r1_paired} {output.r1_unpaired} \
            {output.r2_paired} {output.r2_unpaired} \
            ILLUMINACLIP:{input.adapters}:2:30:10:2:keepBothReads \
            LEADING:{params.leading} \
            TRAILING:{params.trailing} \
            SLIDINGWINDOW:{params.sliding_window} \
            MINLEN:{params.minlen} \
            2> {log}
        """


rule fastqc_trimmed:
    """Run FastQC on trimmed FASTQ files to confirm quality improvement."""
    input:
        r1 = "results/qc/{sample}/trimmed/{sample}_R1_paired.fastq.gz",
        r2 = "results/qc/{sample}/trimmed/{sample}_R2_paired.fastq.gz",
    output:
        html_r1 = "results/qc/{sample}/fastqc_trimmed/{sample}_R1_paired_fastqc.html",
        zip_r1  = "results/qc/{sample}/fastqc_trimmed/{sample}_R1_paired_fastqc.zip",
        html_r2 = "results/qc/{sample}/fastqc_trimmed/{sample}_R2_paired_fastqc.html",
        zip_r2  = "results/qc/{sample}/fastqc_trimmed/{sample}_R2_paired_fastqc.zip",
    log:
        "logs/fastqc_trimmed/{sample}.log",
    threads: 2
    conda:
        "../envs/qc.yaml"
    shell:
        """
        fastqc \
            --outdir results/qc/{wildcards.sample}/fastqc_trimmed/ \
            --threads {threads} \
            {input.r1} {input.r2} \
            2> {log}
        """


rule multiqc:
    """
    Aggregate all FastQC + Trimmomatic logs into a single MultiQC HTML report.
    This is the QC summary a PI or clinical bioinformatician would review first.
    """
    input:
        # raw FastQC zips for all samples
        expand(
            "results/qc/{sample}/fastqc_raw/{sample}_R{read}_fastqc.zip",
            sample=SAMPLES, read=["1","2"],
        ),
        # trimmed FastQC zips for all samples
        expand(
            "results/qc/{sample}/fastqc_trimmed/{sample}_R{read}_paired_fastqc.zip",
            sample=SAMPLES, read=["1","2"],
        ),
        # Trimmomatic logs
        expand("logs/trimmomatic/{sample}.log", sample=SAMPLES),
    output:
        html   = "results/qc/multiqc_report.html",
        data   = directory("results/qc/multiqc_data"),
    log:
        "logs/multiqc/multiqc.log",
    conda:
        "../envs/qc.yaml"
    params:
        extra = config["multiqc"]["extra"],
    shell:
        """
        multiqc \
            results/qc/ \
            logs/trimmomatic/ \
            --outdir results/qc/ \
            --filename multiqc_report.html \
            {params.extra} \
            2> {log}
        """
