# qbic-pipelines/vcftocounts: Usage

> _Documentation of pipeline parameters is generated automatically from the pipeline schema and can no longer be found in markdown files._

## Introduction

This document describes the usage of the pipeline. The pipeline processes (g)VCF files coming from different variant calling pipelines and converts them to a matrix format which is suitable for downstream clustering analysis. The pipeline is built using [Nextflow](https://www.nextflow.io/).

## Samplesheet input

You will need to create a samplesheet with information about the samples you would like to analyse before running the pipeline. Use this parameter to specify its location. It has to be a comma-separated file with 5 columns, and a header row as shown in the examples below.

```bash
--input '[path to samplesheet file]' --genome '[genome version]'
```

### Same sample, different callers

The `sample` identifiers have to be the same when the vcfs originate from the same bam but were yielded with different callers. The pipeline will merge all vcfs from the same sample into one vcf file but is also able to handle if there is only one vcf file for a sample (merging will then be skipped).

```csv title="samplesheet.csv"
sample,label,gvcf,vcf_path,vcf_index_path
SAMPLE-1,pipelineA-callerA,false,path/to/vcf.gz,path/to/.vcf.gz.tbi
SAMPLE-1,pipelineB-callerA,false,path/to/vcf.gz,path/to/.vcf.gz.tbi
SAMPLE-2,pipelineB-callerB,true,path/to/g.vcf.gz,path/to/g.vcf.gz.tbi
SAMPLE-2,pipelineB-callerB,true,path/to/g.vcf.gz,path/to/g.vcf.gz.tbi
```

| Column           | Description                                                                                                                                                                                                  |
| ---------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| `sample`         | Custom sample name. This entry will be identical for vcfs that originate from the same bam but were yielded with different callers. Spaces in sample names are automatically converted to underscores (`_`). |
| `label`          | Label for the vcf file. This is used to concatenate vcfs with the same label.                                                                                                                                |
| `gvcf`           | Boolean whether the supplied sample is a gvcf (true) or a normal vcf (false).                                                                                                                                |
| `vcf_path`       | Full path to VCF file, should have the extension ".g.vcf.gz", ".vcf.gz", ".g.vcf" or ".vcf".                                                                                                                 |
| `vcf_index_path` | Full path to index of (g)VCF file. Optional. Should have extension ".tbi".                                                                                                                                   |

An [example samplesheet](../assets/samplesheet.csv) has been provided with the pipeline.

## Running the pipeline

The typical command for running the pipeline is as follows:

```bash
nextflow run qbic-pipelines/vcftocounts --input ./samplesheet.csv --outdir ./results --genome GATK.GRCh38 -profile docker
```

This will launch the pipeline with the `docker` configuration profile. See below for more information about profiles.

Note that the pipeline will create the following files in your working directory:

```bash
work                # Directory containing the nextflow working files
<OUTDIR>            # Finished results in specified location (defined with --outdir)
.nextflow_log       # Log file from Nextflow
# Other nextflow hidden files, eg. history of pipeline runs and old logs.
```

If you wish to repeatedly use the same parameters for multiple runs, rather than specifying each flag in the command, you can specify these in a params file.

Pipeline settings can be provided in a `yaml` or `json` file via `-params-file <file>`.

> [!WARNING]
> Do not use `-c <file>` to specify parameters as this will result in errors. Custom config files specified with `-c` must only be used for [tuning process resource specifications](https://nf-co.re/docs/running/run-pipelines#configuring-pipelines), other infrastructural tweaks (such as output directories), or module arguments (args).

The above pipeline run specified with a params file in yaml format:

```bash
nextflow run qbic-pipelines/vcftocounts -profile docker -params-file params.yaml
```

with:

```yaml title="params.yaml"
input: "./samplesheet.csv"
outdir: "./results/"
genome: "GATK.GRCh38"
```

You can also generate such `YAML`/`JSON` files via [nf-core/launch](https://nf-co.re/launch).

### Renaming of sample names in VCFs and removal of rsIDs

- Use `--rename false` if you do not want the sample names in the VCF files to be replaced by the `label` entry in the samplesheet.
- Use `--removeIDs false` if you want to keep all entries in the `ID` column of the VCF files untouched.

### Filter VCFs

VEP annotated VCF files can be filtered for certain flags present after VEP annotation. Use `--filter <filterCriterium>` to filter your VCF files with `bcftools view -i` for specific patterns. The default is `'FORMAT/DS >= 0.5'`, so the run always has a filtered arm to plan against; pass another expression to filter differently, or `--filter ''` to keep everything.

Notably, this enables filtering for variants with certain impact levels or consequences. Examples include:

- Setting `--filter 'INFO/CSQ ~ "HIGH"'` will keep only variants with the IMPACT marked as high.
- Setting `--filter 'INFO/CSQ ~ "MODERATE" || INFO/CSQ ~ "HIGH"'` will keep only variants with the IMPACT marked as moderate or high.
- Setting `--filter 'INFO/CSQ ~ "missense_variant"'` will keep only variants with the consequence `missense_variant`.

> [!NOTE]
> The filtering step only works with conda for nextflow versions above 24.10.2 (use docker or singularity if you want to use an older nextflow version)

### Sample metadata

The pipeline joins sample metadata onto the final count matrix so that the RDS is ready for a population-level analysis without any further file wrangling. Two parameters control this:

- `--sample_metadata`: maps each sample to a population code.
- `--population_info`: maps each population code to a superpopulation code and descriptions.

Both accept a local path or a URL and default to the 1000 Genomes phase 3 files, so a run on 1000 Genomes data needs no extra arguments:

```bash
--sample_metadata 'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/20130502.phase3.analysis.sequence.index'
--population_info 'https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/phase3/20131219.populations.tsv'
```

`--sample_metadata` accepts two shapes, detected from the column names rather than from the file extension or a flag:

| Shape                       | Example columns             | Notes                                                                                                                                                  |
| --------------------------- | --------------------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------ |
| Analysis-shaped             | `Run`, `population`         | One row per sample. Also accepts `SAMPLE_NAME`, `Sample` or `sample` for the sample column and `POPULATION` or `Population` for the population column. |
| 1000 Genomes sequence index | `SAMPLE_NAME`, `POPULATION` | Tab-separated, many rows per sample. Only those two columns are read; the other 24 are skipped, so the 67 MB index costs one two-column scan.          |

The file is collapsed to one row per sample first, so many FASTQ rows per sample do not multiply the count table. The first row seen wins.

`--population_info` is keyed on population code and supplies `super_population_code`. Header names with spaces (`Population Code`, `Super Population`, as in the 1000 Genomes `populations.tsv`) and the underscore form are both accepted. Since that file has no description column, `super_population_description` is derived from the code (`EAS` → `East Asian`).

`--sample_metadata` supplies the sample names the count matrices are joined on and always has to resolve to a file. Samples it cannot group (no population or superpopulation code, or no row at all) are dropped, since the analysis compares populations.

### Customizing counts2rds params

`--counts2rds_include_sex` keeps variants on chrX and chrY. Off by default, because their ploidy differs from the autosomes and the analysis reads the null as diploid.

`--counts2rds_exclude_callers` keeps comma-separated caller columns out of the null, for example `--counts2rds_exclude_callers 'GATK,DeepVariant'`. Names as they appear in the count tables, without the sample prefix.

### Diversity analysis

`--filter` runs twice, once on the VCFs and once not, and the two arms diverge in `counts2rds`. `meta.status` is the key: the unfiltered arm prepares the null, the filtered arm only writes its tidied call table. The three analysis steps then follow:

```
VCFs ──┬─ unfiltered ── counts2rds --status full     ── null, variants, info, q2
       └─ --filter ─── counts2rds --status filtered  ── filtered.rds
                                                            │
                         diversity_plan ◄───────────────────┘  ── plan.rds
                                │                                 │
                 (null, q2) ────┴──► diversity_shard (x count) ───┴──► diversity_report ── CSVs, rds
```

Both arms are produced on every run, so there is no extra option to set to get a plan. The arms are kept apart by directory and by file prefix (`all_samples` against `all_samples_filtered`), never by renaming the per-sample CSVs, because `counts2rds` reads the sample name off the filename.

`diversity_plan` takes no pipeline parameter of its own. Its settings (`--q`, `--num-variant-sets`, `--fast-q2`, `--evaluate-population`, and the rest) default to the values the `compareDiversity` analysis uses and can be overridden per run via a config with `ext.args`, as described in the [output documentation](output.md#diversity-plan).

A caller excluded with `--counts2rds_exclude_callers` is excluded from the null but not from the filtered table. Add the same names to `diversity_plan`'s `-e/--exclude-callers` to keep the two arms on the same set of pipelines.

`diversity_shard` draws the null replicates: `--diversity_shard_count` tasks (default 10) split the plan's `--num-variant-sets` into equally sized ranges, and each task covers every sample set of its range. The split is derived from the plan, so the shard count only decides how the work is spread over CPUs; the values are the same for any split.

`diversity_report` combines a plan and all of its shards and writes the closest-pipeline rankings, the null pair contrasts, the variance decomposition and the `.rds` with the same objects. Two pipeline parameters drive it: `--diversity_correction` (`minP` or `bonferroni`) and `--diversity_focal_pipeline`, your own caller column, which restricts the ranking and the tests to pairs involving it ("which pipeline is most like ours") and shrinks the multiple-testing family accordingly.

### Updating the pipeline

When you run the above command, Nextflow automatically pulls the pipeline code from GitHub and stores it as a cached version. When running the pipeline after this, it will always use the cached version if available - even if the pipeline has been updated since. To make sure that you're running the latest version of the pipeline, make sure that you regularly update the cached version of the pipeline:

```bash
nextflow pull qbic-pipelines/vcftocounts
```

### Reproducibility

It is a good idea to specify the pipeline version when running the pipeline on your data. This ensures that a specific version of the pipeline code and software are used when you run your pipeline. If you keep using the same tag, you'll be running the same version of the pipeline, even if there have been changes to the code since.

First, go to the [qbic-pipelines/vcftocounts releases page](https://github.com/qbic-pipelines/vcftocounts/releases) and find the latest pipeline version - numeric only (eg. `1.3.1`). Then specify this when running the pipeline with `-r` (one hyphen) - eg. `-r 1.3.1`. Of course, you can switch to another version by changing the number after the `-r` flag.

This version number will be logged in reports when you run the pipeline, so that you'll know what you used when you look back in the future. For example, at the bottom of the MultiQC reports.

To further assist in reproducibility, you can use share and reuse [parameter files](#running-the-pipeline) to repeat pipeline runs with the same settings without having to write out a command with every single parameter.

> [!TIP]
> If you wish to share such profile (such as upload as supplementary material for academic publications), make sure to NOT include cluster specific paths to files, nor institutional specific profiles.

## Core Nextflow arguments

> [!NOTE]
> These options are part of Nextflow and use a _single_ hyphen (pipeline parameters use a double-hyphen)

### `-profile`

Use this parameter to choose a configuration profile. Profiles can give configuration presets for different compute environments.

Several generic profiles are bundled with the pipeline which instruct the pipeline to use software packaged using different methods (Docker, Singularity, Podman, Shifter, Charliecloud, Apptainer, Conda) - see below.

> [!IMPORTANT]
> We highly recommend the use of Docker or Singularity containers for full pipeline reproducibility, however when this is not possible, Conda is also supported.

The pipeline also dynamically loads configurations from [https://github.com/nf-core/configs](https://github.com/nf-core/configs) when it runs, making multiple config profiles for various institutional clusters available at run time. For more information and to check if your system is supported, please see the [nf-core/configs documentation](https://github.com/nf-core/configs#documentation).

Note that multiple profiles can be loaded, for example: `-profile test,docker` - the order of arguments is important!
They are loaded in sequence, so later profiles can overwrite earlier profiles.

If `-profile` is not specified, the pipeline will run locally and expect all software to be installed and available on the `PATH`. This is _not_ recommended, since it can lead to different results on different machines dependent on the computer environment.

- `test`
  - A profile with a complete configuration for automated testing
  - Includes links to test data so needs no other parameters
- `docker`
  - A generic configuration profile to be used with [Docker](https://docker.com/)
- `singularity`
  - A generic configuration profile to be used with [Singularity](https://sylabs.io/docs/)
- `podman`
  - A generic configuration profile to be used with [Podman](https://podman.io/)
- `shifter`
  - A generic configuration profile to be used with [Shifter](https://nersc.gitlab.io/development/shifter/how-to-use/)
- `charliecloud`
  - A generic configuration profile to be used with [Charliecloud](https://charliecloud.io/)
- `apptainer`
  - A generic configuration profile to be used with [Apptainer](https://apptainer.org/)
- `wave`
  - A generic configuration profile to enable [Wave](https://seqera.io/wave/) containers. Use together with one of the above (requires Nextflow `24.03.0-edge` or later).
- `conda`
  - A generic configuration profile to be used with [Conda](https://conda.io/docs/). Please only use Conda as a last resort i.e. when it's not possible to run the pipeline with Docker, Singularity, Podman, Shifter, Charliecloud, or Apptainer.

### `-resume`

Specify this when restarting a pipeline. Nextflow will use cached results from any pipeline steps where the inputs are the same, continuing from where it got to previously. For input to be considered the same, not only the names must be identical but the files' contents as well. For more info about this parameter, see [this blog post](https://www.nextflow.io/blog/2019/demystifying-nextflow-resume.html).

You can also supply a run name to resume a specific run: `-resume [run-name]`. Use the `nextflow log` command to show previous run names.

### `-c`

Specify the path to a specific config file (this is a core Nextflow command). See the [nf-core website documentation](https://nf-co.re/usage/configuration) for more information.

## Custom configuration

### Resource requests

Whilst the default requirements set within the pipeline will hopefully work for most people and with most input data, you may find that you want to customise the compute resources that the pipeline requests. Each step in the pipeline has a default set of requirements for number of CPUs, memory and time. For most of the pipeline steps, if the job exits with any of the error codes specified [here](https://github.com/nf-core/rnaseq/blob/4c27ef5610c87db00c3c5a3eed10b1d161abf575/conf/base.config#L18) it will automatically be resubmitted with higher resources request (2 x original, then 3 x original). If it still fails after the third attempt then the pipeline execution is stopped.

To change the resource requests, please see the [max resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#set-max-resources) and [customise process resources](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#customize-process-resources) section of the nf-core website.

### Custom Containers

In some cases, you may wish to change the container or conda environment used by a pipeline steps for a particular tool. By default, nf-core pipelines use containers and software from the [biocontainers](https://biocontainers.pro/) or [bioconda](https://bioconda.github.io/) projects. However, in some cases the pipeline specified version maybe out of date.

To use a different container from the default container or conda environment specified in a pipeline, please see the [updating tool versions](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#update-tool-versions) section of the nf-core website.

### Custom Tool Arguments

A pipeline might not always support every possible argument or option of a particular tool used in pipeline. Fortunately, nf-core pipelines provide some freedom to users to insert additional parameters that the pipeline does not include by default.

To learn how to provide additional arguments to a particular tool of the pipeline, please see the [customising tool arguments](https://nf-co.re/docs/running/configuration/nextflow-for-your-system#modifying-tool-arguments) section of the nf-core website.

### nf-core/configs

In most cases, you will only need to create a custom config as a one-off but if you and others within your organisation are likely to be running nf-core pipelines regularly and need to use the same settings regularly it may be a good idea to request that your custom config file is uploaded to the `nf-core/configs` git repository. Before you do this please can you test that the config file works with your pipeline of choice using the `-c` parameter. You can then create a pull request to the `nf-core/configs` repository with the addition of your config file, associated documentation file (see examples in [`nf-core/configs/docs`](https://github.com/nf-core/configs/tree/master/docs)), and amending [`nfcore_custom.config`](https://github.com/nf-core/configs/blob/master/nfcore_custom.config) to include your custom profile.

See the main [Nextflow documentation](https://www.nextflow.io/docs/latest/config.html) for more information about creating your own configuration files.

If you have any questions or issues please send us a message on [Slack](https://nf-co.re/join/slack) on the [`#configs` channel](https://nfcore.slack.com/channels/configs).

## Running in the background

Nextflow handles job submissions and supervises the running jobs. The Nextflow process must run until the pipeline is finished.

The Nextflow `-bg` flag launches Nextflow in the background, detached from your terminal so that the workflow does not stop if you log out of your session. The logs are saved to a file.

Alternatively, you can use `screen` / `tmux` or similar tool to create a detached session which you can log back into at a later time.
Some HPC setups also allow you to run nextflow within a cluster job submitted your job scheduler (from where it submits more jobs).

## Nextflow memory requirements

In some cases, the Nextflow Java virtual machines can start to request a large amount of memory.
We recommend adding the following line to your environment to limit this (typically in `~/.bashrc` or `~./bash_profile`):

```bash
NXF_OPTS='-Xms1g -Xmx4g'
```
