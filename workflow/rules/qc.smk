rule clumpify:
    input:
        r1=lookup(query="sample_name == '{sample}'", within=samples, cols="r1"),
        r2=lookup(query="sample_name == '{sample}'", within=samples, cols="r2"),
        bbtools="resources/bbmap",
    output:
        r1=temp("results/{sample}/01_qc/{sample}_dedupe_r1.fq.gz"),
        r2=temp("results/{sample}/01_qc/{sample}_dedupe_r2.fq.gz"),
    log:
        "logs/clumpify/{sample}.log",
    shadow:
        "shallow"
    conda:
        "../envs/qc.yaml"
    threads: 8
    shell:
        """
        (
        {input.bbtools}/clumpify.sh \
                in={input.r1} in2={input.r2} \
                out={output.r1} out2={output.r2} \
                dedupe=t subs=2 optical=f -eoom\
                threads={threads} overwrite=t
        ) >{log} 2>&1
        """


rule fastp:
    input:
        r1=rules.clumpify.output.r1,
        r2=rules.clumpify.output.r2,
    output:
        r1=temp("results/{sample}/01_qc/{sample}_trim_r1.fq.gz"),
        r2=temp("results/{sample}/01_qc/{sample}_trim_r2.fq.gz"),
    log:
        "logs/fastp/{sample}.log",
    shadow:
        "shallow"
    conda:
        "../envs/qc.yaml"
    threads: 3
    shell:
        """
        (
        fastp \
                --in1 {input.r1} --out1 {output.r1} \
                --in2 {input.r2} --out2 {output.r2} \
                --thread {threads}
        ) >{log} 2>&1
        """


rule hostile:
    input:
        r1=rules.fastp.output.r1,
        r2=rules.fastp.output.r2,
    output:
        r1="results/{sample}/01_qc/{sample}_clean_r1.fq.gz",
        r2="results/{sample}/01_qc/{sample}_clean_r2.fq.gz",
    log:
        "logs/hostile/{sample}.log",
    benchmark:
        "benchmarks/hostile/{sample}.tsv"
    shadow:
        "shallow"
    conda:
        "../envs/qc.yaml"
    threads: 10
    params:
        index=config["hostile_index"],
    shell:
        """
        (
        hostile clean \
                --fastq1 {input.r1} --fastq2 {input.r2} \
                --index {params.index}  --aligner bowtie2 \
                --threads {threads} --airplane --force

        mv *.clean_1.fastq.gz {output.r1}
        mv *.clean_2.fastq.gz {output.r2}
        ) >{log} 2>&1
        """


rule fastqc:
    input:
        r1=branch(
            lambda wildcards: wildcards.stage == "pre_QC",
            lookup(query="sample_name == '{sample}'", within=samples, cols="r1"),
            rules.hostile.output.r1,
        ),
        r2=branch(
            lambda wildcards: wildcards.stage == "pre_QC",
            lookup(query="sample_name == '{sample}'", within=samples, cols="r2"),
            rules.hostile.output.r2,
        ),
    output:
        r1_zip=temp("results/{sample}/01_qc/{sample}_{stage}_r1_fastqc.zip"),
        r2_zip=temp("results/{sample}/01_qc/{sample}_{stage}_r2_fastqc.zip"),
    log:
        "logs/fastqc/{sample}_{stage}.log",
    shadow:
        "minimal"
    conda:
        "../envs/qc.yaml"
    threads: 4
    shell:
        """
        (
        fastqc {input.r1} {input.r2} --threads {threads} --outdir .

        name_r1=$(basename {input.r1} | sed -E 's/\\.(fastq|fq)\\.gz$//')
        name_r2=$(basename {input.r2} | sed -E 's/\\.(fastq|fq)\\.gz$//')

        mv "${{name_r1}}_fastqc.zip" {output.r1_zip}
        mv "${{name_r2}}_fastqc.zip" {output.r2_zip}
        ) >{log} 2>&1
        """
