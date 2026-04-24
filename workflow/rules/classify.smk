
rule plasclass:
    input:
        fa=rules.anvio_reformat.output.fa,
    output:
        tsv="results/{sample}/05_plasclass/{sample}_plasclass.tsv",
    params:
        cutoff=config["plasclass_cutoff"],
    log:
        "logs/plasclass/{sample}.log",
    shadow:
        "shallow"
    conda:
        "../envs/classify.yaml"
    threads: 8
    params:
        cutoff=config["plasclass_cutoff"],
    shell:
        """
        (
        classify_fasta.py -f {input.fa} -o temp.tsv -p {threads}
        awk '{{if($2 > {params.cutoff}){{print $0}}}}' temp.tsv > {output.tsv}
        ) >{log} 2>&1
        """


rule isescan:
    input:
        fa=rules.anvio_reformat.output.fa,
    output:
        tsv="results/{sample}/05_isescan/{sample}_isescan.tsv",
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
            mv temp.fa.tsv {output.tsv}
        else
            echo "No insertion sequences found"
            touch {output.tsv}
        fi
        ) >{log} 2>&1
        """


rule prodigal:
    input:
        fa=rules.anvio_reformat.output.fa,
    output:
        fa="results/{sample}/05_prodigal/{sample}_prodigal.fa",
        txt="results/{sample}/05_prodigal/{sample}_prodigal_coords.txt",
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
        prodigal -i {input.fa} -p meta -d {output.fa} -f sco > {output.txt}
        ) >{log} 2>&1
        """


rule deepvirfinder:
    input:
        fa=rules.anvio_reformat.output.fa,
        deepvir_dir="resources/",
    output:
        tsv="results/{sample}/05_deepvirfinder/{sample}_deepvirfinder.tsv",
    log:
        "logs/deepvirfinder/{sample}.log",
    shadow:
        "shallow"
    conda:
        "../envs/deepvirfinder.yaml"
    threads: 8
    params:
        cutoff=config["deepvirfinder_cutoff"],
    shell:
        """
        (
        cp {input.fa} temp.fa
        {input.deepvir_dir}/DeepVirFinder/dvf.py -i temp.fa -o . -l 1000 -c {threads}

        if [ -e "temp.fa_gt1000bp_dvfpred.txt"  ]; then
            awk '{{if($3 > {params.cutoff}){{print $0}}}}' temp.fa_gt1000bp_dvfpred.txt > {output.tsv}
        else
            echo "No phages were found"
            touch {output.tsv}
        fi
        ) >{log} 2>&1
        """


rule abricate:
    input:
        fa=rules.anvio_reformat.output.fa,
    output:
        csv="results/{sample}/05_abricate/{sample}_resfinder.csv",
    log:
        "logs/abricate/{sample}.log",
    shadow:
        "minimal"
    conda:
        "../envs/abricate.yaml"
    threads: 1
    shell:
        """
        (
        abricate --csv --nopath --db resfinder {input} > {output.csv}
        ) >{log} 2>&1
        """


rule combine_annotations:
    input:
        deepvirfinder=rules.deepvirfinder.output.tsv,
        isescan=rules.isescan.output.tsv,
        plasclass=rules.plasclass.output.tsv,
        resfinder=rules.abricate.output.csv,
        prodigal=rules.prodigal.output.fa,
    output:
        annotation_table="results/{sample}/06_combined_annot/{sample}_MMPR.out",
    log:
        "logs/combine_annotations/{sample}.log",
    shell:
        """ 
        (
        python scripts/output_construction.py {params.sample} {params.outdir} > {output.final} 
        ) >{log} 2>&1
        """
