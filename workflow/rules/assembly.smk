rule metaspades:
    input:
        r1=rules.hostile.output.r1,
        r2=rules.hostile.output.r2,
    output:
        fa=temp("results/{sample}/02_assembly/{sample}.fa"),
    log:
        "logs/metaspades/{sample}.log",
    benchmark:
        "benchmarks/metaspades/{sample}.tsv"
    shadow:
        "shallow"
    conda:
        "../envs/assembly.yaml"
    threads: 32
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
        fa=temp("results/{sample}/02_assembly/{sample}_re.fa"),
        fa_keys="results/{sample}/02_assembly/{sample}_keys.tsv",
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
        anvi-script-reformat-fasta --simplify-names --prefix {wildcards.sample} -o {output.fa} -r {output.fa_keys} -l 1000 {input.fa}
        ) >{log} 2>&1
        """


rule readmapping:
    input:
        fa=rules.anvio_reformat.output.fa,
        r1=rules.hostile.output.r1,
        r2=rules.hostile.output.r2,
    output:
        bam=temp("results/{sample}/02_assembly/{sample}.bam"),
        coverage=temp("results/{sample}/02_assembly/{sample}_coverage.tsv"),
    log:
        "logs/readmapping/{sample}.log",
    benchmark:
        "benchmarks/readmapping/{sample}.tsv"
    shadow:
        "shallow"
    conda:
        "../envs/align.yaml"
    threads: 8
    shell:
        """
        (
        cp {input.fa} temp.fa
        bwa index temp.fa
        bwa mem -t {threads} temp.fa {input.r1} {input.r2} | samtools view -Sb | samtools sort -@ {threads} -o temp.bam 
        samtools index temp.bam
        samtools coverage temp.bam > {output.coverage}
        mv temp.bam {output.bam}
        ) >{log} 2>&1
        """


rule anvio_database:
    input:
        fa=rules.anvio_reformat.output.fa,
        bam=rules.readmapping.output.bam,
    output:
        contig_db="results/{sample}/03_anvio_downstream/{sample}_contigs.db",
        aux_db="results/{sample}/03_anvio_downstream/{sample}_auxilary_data.db",
        profile_db="results/{sample}/03_anvio_downstream/{sample}_profile.db",
    log:
        "logs/anvio_database/{sample}.log",
    benchmark:
        "benchmarks/anvio_database/{sample}.tsv"
    shadow:
        "shallow"
    conda:
        "../envs/anvio.yaml"
    threads: 32
    shell:
        """
        (
        cp {input.bam} temp.bam
        anvi-init-bam temp.bam -o temp_anvio.bam

        anvi-gen-contigs-database -f {input.fa} -o temp_contig.db -n '{wildcards.sample} contigdb' -T {threads}
        anvi-run-hmms -c temp_contig.db --num-threads {threads}
        anvi-profile -i temp_anvio.bam -c temp_contig.db --cluster-contigs -T {threads} --output-dir temp_profile_outdir

        mv temp_contig.db {output.contig_db}
        mv temp_profile_outdir/AUXILIARY-DATA.db {output.aux_db}
        mv temp_profile_outdir/PROFILE.db {output.profile_db}
        ) >{log} 2>&1
        """
