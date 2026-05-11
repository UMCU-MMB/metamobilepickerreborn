
rule plasclass:
    input:
        fa=rules.anvio_reformat.output.fa,
    output:
        tsv="results/{sample}/04_annotations/{sample}_plasclass.tsv",
    log:
        "logs/plasclass/{sample}.log",
    benchmark:
        "benchmarks/plasclass/{sample}.tsv"
    shadow:
        "shallow"
    conda:
        "../envs/classify.yaml"
    threads: 4
    shell:
        """
        (
        classify_fasta.py -f {input.fa} -o temp.tsv -p {threads}
        mv temp.tsv {output.tsv}
        ) >{log} 2>&1
        """


rule isescan:
    input:
        fa=rules.anvio_reformat.output.fa,
    output:
        tsv="results/{sample}/04_annotations/{sample}_isescan.tsv",
    log:
        "logs/isescan/{sample}.log",
    benchmark:
        "benchmarks/isescan/{sample}.tsv"
    shadow:
        "shallow"
    conda:
        "../envs/classify.yaml"
    threads: 32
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


rule deepvirfinder:
    input:
        fa=rules.anvio_reformat.output.fa,
        deepvir_dir="resources/",
    output:
        tsv="results/{sample}/04_annotations/{sample}_deepvirfinder.tsv",
    log:
        "logs/deepvirfinder/{sample}.log",
    benchmark:
        "benchmarks/deepvirfinder/{sample}.tsv"
    shadow:
        "shallow"
    conda:
        "../envs/deepvirfinder.yaml"
    threads: 32
    shell:
        """
        (
        cp {input.fa} temp.fa
        {input.deepvir_dir}/DeepVirFinder/dvf.py -i temp.fa -o . -l 1000 -c {threads}

        if [ -e "temp.fa_gt1000bp_dvfpred.txt"  ]; then
            mv temp.fa_gt1000bp_dvfpred.txt {output.tsv}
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
        csv="results/{sample}/04_annotations/{sample}_resfinder.csv",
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
        cov_stats=rules.readmapping.output.coverage,
        deepvirfinder=rules.deepvirfinder.output.tsv,
        isescan=rules.isescan.output.tsv,
        plasclass=rules.plasclass.output.tsv,
        resfinder=rules.abricate.output.csv,
    output:
        filtered_json="results/{sample}/05_MGE/{sample}_MMPR_filtered.json",
        unfiltered_json="results/{sample}/05_MGE/{sample}_MMPR_unfiltered.json",
        passed_contigs=temp("results/{sample}/05_MGE/{sample}_passed_contig_names.txt"),
    log:
        "logs/combine_annotations/{sample}.log",
    threads: 1
    params:
        snake_dir=workflow.basedir,
        deepvirf_cutoff=config["deepvirfinder_cutoff"],
        plasclass_cutoff=config["plasclass_cutoff"],
        uniq_amr_cutoff=config["uniq_amr_cutoff"],
    shell:
        """
        (
        python {params.snake_dir}/scripts/mge.py \
                --coverage {input.cov_stats} \
                --plasclass {input.plasclass} \
                --isescan {input.isescan} \
                --deepvirfinder {input.deepvirfinder} \
                --abricate {input.resfinder} \
                --phage_cutoff {params.deepvirf_cutoff} \
                --plasmid_cutoff {params.plasclass_cutoff} \
                --amr_cutoff {params.uniq_amr_cutoff} \
                --filtered {output.filtered_json} \
                --unfiltered {output.unfiltered_json} \
                --contigs_out {output.passed_contigs}
        ) >{log} 2>&1
        """


rule extract_contigs:
    input:
        passed_contigs=rules.combine_annotations.output.passed_contigs,
        fa=rules.anvio_reformat.output.fa,
    output:
        passed_fa="results/{sample}/05_MGE/{sample}_MMPR_filtered.fa",
    log:
        "logs/extract_contigs/{sample}.log",
    shadow:
        "minimal"
    conda:
        "../envs/classify.yaml"
    threads: 1
    shell:
        """
        (
        seqkit grep -f {input.passed_contigs} {input.fa} -o {output.passed_fa}
        ) >{log} 2>&1
        """


rule prodigal:
    input:
        fa=rules.anvio_reformat.output.fa,
    output:
        fa="results/{sample}/04_annotations/{sample}_prodigal.fa",
        txt="results/{sample}/04_annotations/{sample}_prodigal_coords.txt",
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
