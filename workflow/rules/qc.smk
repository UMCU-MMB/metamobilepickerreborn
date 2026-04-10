rule fastp:
    input:
        r1=lookup(query="sample_name == '{sample}'", within=samples, cols="r1"),
        r2=lookup(query="sample_name == '{sample}'", within=samples, cols="r2"),
    output:
        r1="results/{sample}/01_fastp/fastp/{sample}_trim_r1.fastq.gz",
        r2="results/{sample}/01_fastp/fastp/{sample}_trim_r2.fastq.gz",
        html="results/{sample}/01_fastp/fastp/{sample}.html",
        json="results/{sample}/01_fastp/fastp/{sample}.json",
    log:
        "logs/fastp/{sample}.log",
    conda:
        "../envs/qc.yaml"
    threads: 3
    shell:
        """
        (
        fastp --in1 {input.r1} --out1 {output.r1} --in2 {input.r2} --out2 {output.r2} --html {output.html} --json {output.json} --thread {threads}
        ) >{log} 2>&1
        """


rule hostile:
    input:
        r1=rules.fastp.output.r1,
        r2=rules.fastp.output.r2,
    output:
        r1="results/{sample}/02_hostile/hostile/{sample}_r1_clean.fastq.gz",
        r2="results/{sample}/02_hostile/hostile/{sample}_r2_clean.fastq.gz",
    params:
        index=config["hostile_index"],
    log:
        "logs/hostile/{sample}.log",
    shadow:
        "shallow"
    conda:
        "../envs/qc.yaml"
    threads: 10
    shell:
        """
        (
        hostile clean --fastq1 {input.r1} --fastq2 {input.r2} --index {params.index} --threads {threads} --aligner bowtie2 --airplane --force 
        mv *.clean_1.fastq.gz {output.r1}
        mv *.clean_2.fastq.gz {output.r2}
        ) >{log} 2>&1
        """
