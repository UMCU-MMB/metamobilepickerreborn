rule fastp:
    """
    Adapter trimming and read filtering for illumina paired reads.
    """
    input:
        fastq_r1=lookup(
            query="sample_name == '{sample}'", within=samples, cols="fastq_r1"
        ),
        fastq_r2=lookup(
            query="sample_name == '{sample}'", within=samples, cols="fastq_r2"
        ),
    output:
        fastq_r1="results/{sample}/01_qc/fastp/{sample}_r1.fastq.gz",
        fastq_r2="results/{sample}/01_qc/fastp/{sample}_r2.fastq.gz",
        html="results/{sample}/01_qc/fastp/{sample}.html",
        json="results/{sample}/01_qc/fastp/{sample}.json",
    conda:
        "../envs/qc.yaml"
    log:
        "logs/fastp/{sample}.log",
    threads: 1
    shell:
        """
        (

        fastp \
            --in1 {input.fastq_r1} \
            --out1 {output.fastq_r1} \
            --in2 {input.fastq_r2} \
            --out2 {output.fastq_r2} \
            --html {output.html} \
            --json {output.json} \
            --thread {threads}

        ) >{log} 2>&1            
        """

rule hostile:
    input:
        r1=rules.fastp.output.fastq_r1,
        r2=rules.fastp.output.fastq_r2,
        index=config["human_index"],
    output:
        r1_clean="results/{sample}/01_qc/hostile/{sample}_clean_r1.fastq.gz",
        r2_clean="results/{sample}/01_qc/hostile/{sample}_clean_r2.fastq.gz",
    shadow:
        "shallow"
    conda:
        "../envs/qc.yaml"
    log:
        "logs/hostile/{sample}.log"
    threads: 4 
    shell:
        """
        hostile clean \
                --fastq1 {input.r1} \
                --fastq2 {input.r2} \
                --threads ${threads} \
                --airplane \
                --index ${input.index} \
                --output .

        mv {wildcards.sample}_clean_1.fastq.gz ${output.r1}
        mv ${wildcards.sample}_clean2.fastq.fz  ${output.r2}
        """


