# MetaMobilePickerReborn 

A ground-up rewrite of MetaMobilePicker

## Installation

The repo provides a pixi.toml that contains all dependencies to run Snakemake. To install pixi refer to their installation [guide](https://pixi.prefix.dev/latest/installation/).

```bash
git clone https://gitlab.com/mmb-umcu/metamobilepickerreborn.git
cd metamobilepickerreborn
pixi shell  # Will install all dependencies from the environment
```


## Configuration

### Samplesheet

Samples are passed to the pipeline through a samplesheet in CSV format:

| Sample_name | r1                  | r2                  |
|-------------|---------------------|---------------------|
| test10k     | test10k_r1.fastq.gz | test10k_r2.fastq.gz |

Sample names must be a single word (you can use underscore characters, but nothing more!).

The samplesheet must be specified in the `config/config.yaml` file:
```yaml
---
samplesheet: "config/sampleheet.csv"
...
```

### configuration file

Parameters and other requirements can or must be specified in the `config/config.yaml`.

```yaml
---
samplesheet: "config/samplesheet.csv"
hostile_index: "resources/human-t2t-hla/human-t2t-hla"
plasclass_cutoff: 0.8
deepvirfinder_cutoff: 0.95
uniq_amr_cutoff: 0
```

The Hostile index must be downloaded beforehand and be placed in the `resources` directory of the pipeline. To obtain the hostile index refer to their [repository](https://github.com/bede/hostile).

The `uniq_amr_cutoff` refers to the minimum number of genes detected by abricate for a contig to pass the filters.

## Running the pipeline

The pipeline has two preconfigured profiles. One for local runs and the other for use on HPC systems with SLURM schedulers.

When inside the cloned repository:
```bash
pixi shell  ## To activate the snakemake environment

# To run locally:
snakemake -j unlimited --workflow-profile workflow/profiles/local
# To submit jobs through SLURM:
snakemake -j unlimited --workflow-profile workflow/profiles/slurm
```


