# MetaMobilePickerReborn 

<img src="docs/images/MMP_logo_reborn.png" width="250px" style="display: block; margin: auto;" />

A ground-up rewrite of MetaMobilePicker.

## Installation

The repo provides a `pixi.toml` that contains all dependencies to run Snakemake. To install pixi refer to their installation [guide](https://pixi.prefix.dev/latest/installation/).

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

### Configuration file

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

The pipeline has two pre-configured profiles. One for local runs and the other for use on HPC systems with SLURM schedulers. The Pixi environment comes with the Snakemake SLURM plugin pre-installed. The local profile will work out of the box. The SLURM profile will likely need to be tweaked to work with your exact cluster environment. As a user you can add plugins or profiles for other schedulers to fit the needs of you cluster environment. Other executor plugins can be found in the [Snakemake plugin catalog](https://snakemake.github.io/snakemake-plugin-catalog/index.html). Refer to the [Snakemake profile docs](https://snakemake.readthedocs.io/en/stable/executing/cli.html#profiles) for instructions on creating your own custom profile.

When inside the cloned repository:
```bash
# First activate the Pixi env
pixi shell

# Then to run the pipeline locally:
snakemake -j unlimited --workflow-profile workflow/profiles/local
# Or to run the pipeline by submitting jobs through SLURM:
snakemake -j unlimited --workflow-profile workflow/profiles/slurm
```

