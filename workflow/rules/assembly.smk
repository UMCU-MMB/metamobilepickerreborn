rule metaspades:
    input:
        r1=rules.hostile.output.r1,
        r2=rules.hostile.output.r2,
    output:
        fa="results/{sample}/03_metaspades/{sample}.fa"
    log:
        "logs/metaspades/{sample}.log",
    shadow:
        "shallow"
    conda:
        "../envs/assembly.yaml"
    threads: 16
    shell:
        """
        (
        spades.py --meta -1 {input.r1} -2 {input.r2} --threads {threads} -o .
        seqkit seq -m 1000 contigs.fasta > {output.fa}
        ) >{log} 2>&1
        """

