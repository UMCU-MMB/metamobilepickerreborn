
rule plasclass:
    input:
        fa=rules.anvio_reformat.output.fa,
    output:
        classification="results/{sample}/05_plasclass/{sample}_plasclass.tsv",
    params:
        cutoff=config["plasclass_cutoff"],
    log:
        "logs/plasclass/{sample}.log",
    shadow:
        "shallow"
    conda:
        "../envs/classify.yaml"
    threads: 8
    shell:
        """
        (
        classify_fasta.py -f {input.fa} -o temp.tsv -p {threads}
        awk '{{if($2 > {params.cutoff}){{print $0}}}}' temp.tsv > {output.classification}
        ) >{log} 2>&1
        """


rule isescan:
    input:
        fa=rules.anvio_reformat.output.fa,
    output:
        classification="results/{sample}/05_isescan/{sample}_isescan.tsv",
    log:
        "logs/isescan/{sample}.log",
    shadow:
        "shallow"
    conda:
        "../envs/classify.yaml"
    threads: 8
    shell:
        """
        (
        cp {input.fa} temp.fa

        isescan.py --seqfile temp.fa --output . --nthread {threads}

        if [ -e "temp.fa.tsv" ]; then
            mv temp.fa.tsv {output.classification}
        else
            echo "No insertion sequences found"
            touch {output.classification}
        fi
        ) >{log} 2>&1
        """


rule prodigal:
    input:
        fa=rules.anvio_reformat.output.fa,
    output:
        genes_fa="results/{sample}/05_prodigal/{sample}_prodigal.fa",
        coords="results/{sample}/05_prodigal/{sample}_prodigal_coords.txt",
    log:
        "logs/prodigal/{sample}.log",
    shadow:
        "shallow"
    conda:
        "../envs/classify.yaml"
    threads: 1
    shell:
        """
        (
        prodigal -i {input.fa} -p meta -d {output.genes_fa} -f sco > {output.coords}
        ) >{log} 2>&1
        """


rule deepvirfinder:
    input:
        fa=rules.anvio_reformat.output.fa,
        deepvir_dir="resources/",
    output:
        classified="results/{sample}/05_deepvirfinder/{sample}_deepvirfinder.tsv",
    params:
        cutoff=config["deepvirfinder_cutoff"],
    log:
        "logs/deepvirfinder/{sample}.log",
    shadow:
        "shallow"
    conda:
        "../envs/deepvirfinder.yaml"
    threads: 8
    shell:
        """
        (
        cp {input.fa} temp.fa
        {input.deepvir_dir}/DeepVirFinder/dvf.py -i temp.fa -o . -l 1000 -c {threads}

        if [ -e "temp.fa_gt1000bp_dvfpred.txt"  ]; then
            awk '{{if($3 > {params.cutoff}){{print $0}}}}' temp.fa_gt1000bp_dvfpred.txt > {output.classified}
        else
            echo "No phages were found"
            touch {output.classified}
        fi
        ) >{log} 2>&1
        """


rule abricate:
    input:
        fa=rules.anvio_reformat.output.fa,
    output:
        resfinder="results/{sample}/05_abricate/{sample}_resfinder.csv",
    shadow:
        "minimal"
    conda:
        "../envs/abricate.yaml"
    log:
        "logs/abricate/{sample}.log",
    threads: 1
    shell:
        """
        (
        abricate --csv --noheader --nopath --db resfinder {input} > {output.resfinder}
        ) >{log} 2>&1
        """
