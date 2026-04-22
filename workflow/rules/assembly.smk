rule metaspades:
    input:
        r1=rules.hostile.output.r1,
        r2=rules.hostile.output.r2,
    output:
        fa="results/{sample}/03_metaspades/{sample}.fa",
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
        mv contigs.fasta {output.fa}
        ) >{log} 2>&1
        """


rule anvio_reformat:
    input:
        fa=rules.metaspades.output.fa,
    output:
        fa="results/{sample}/04_anvio_reformat/{sample}_re.fa",
        fa_keys="results/{sample}/04_anvio_reformat/{sample}_keys.tsv",
    log:
        "logs/anvio_reformat/{sample}.log",
    shadow:
        "shallow"
    conda:
        "../envs/anvio.yaml"
    threads: 1
    shell:
        """
        (
        anvi-script-reformat-fasta --simplify-names -o {output.fa} -r {output.fa_keys} -l 1000 {input.fa}
        ) >{log} 2>&1
        """
