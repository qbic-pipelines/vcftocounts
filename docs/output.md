# qbic-pipelines/vcftocounts: Output

## Introduction

This document describes the output produced by the pipeline. Most of the plots are taken from the MultiQC report, which summarises results at the end of the pipeline.

The directories listed below will be created in the results directory after the pipeline has finished. All paths are relative to the top-level results directory.

## Pipeline overview

The pipeline is built using [Nextflow](https://www.nextflow.io/) and processes data using the following steps:

- [Tabix](#tabix) - Recompresses and indexes (g.)vcf files
- [GenotypeGVCFs](#genotypegvcfs) - Converts g.vcf files to vcf with GATK
- [Filter VCFs](#filter-vcfs) - Filters the VCF based on a string given to the `filter` param with bcftools/view
- [Concatenate VCFs](#concatenate-vcfs) - Concatenates all vcfs that have the same id and the same label with bcftools/concat
- [Rename Samples](#rename-samples) - Changes the sample name in the vcf file to the label with bcftools/reheader
- [Merge VCFs](#merge-vcfs) - Merges all vcfs from the same sample with bcftools/merge
- [Remove IDs](#remove-ids) - Removes entries in ID field with bcftools/annotate
- [Convert to matrix](#convert-to-matrix) - Converts the (merged) vcfs to a matrix using a custom Python script written by @ellisdoro
- [Merge to RDS](#merge-to-rds) - Merges the per-sample matrices into the prepared null, variants and info objects the diversity analysis reads, using `counts2rds`
- [Diversity plan](#diversity-plan) - One diversity plan per run, built from the filtered call table and the prepared null, using `diversity_plan`
- [MultiQC](#multiqc) - Aggregate report describing results and QC from the whole pipeline
- [Pipeline information](#pipeline-information) - Report metrics generated during the workflow execution

### Tabix

<details markdown="1">
<summary>Output files</summary>

- `htslib/{meta.label}/`
  - `{filename}.indexed.vcf.gz`: bgzf-compressed vcf file.
  - `{filename}.indexed.vcf.gz.tbi`: tabix index of the vcf file.

</details>

For all `(g).vcf` files that are given to the pipeline without an index, `htslib/bgziptabix` recompresses the input to bgzf (if it is not already bgzf-compressed) and generates a tabix index with `.tbi` extension. The indexed VCF and its index are emitted together by the same process, so they always belong to each other. The suffix `.indexed` keeps the output distinct from the input file name.

### GenotypeGVCFs

<details markdown="1">
<summary>Output files</summary>

- `gvcftovcf/{meta.label}/`
  - `{filename}.normal.vcf.gz`: normal vcf file based on gvcf input.
  - `{filename}.normal.vcf.gz.tbi`: tabix index of the vcf file.

</details>

The GATK GenotypeGVCFs module translates genotype (g) vcf files into classic vcf files. The key difference between a regular VCF and a GVCF is that the GVCF has records for all sites, whether there is a variant call there or not.

### Filter VCFs

<details markdown="1">
<summary>Output files</summary>

- `bcftools/view/{meta.label}/`
  - `{filename}.filter.vcf.gz`: vcf file with filtered variants.
  - `{filename}.filter.vcf.gz.tbi`: tabix index of the vcf file.
- `bcftools/view/csv/`
  - `info_filtered_variants.csv`: table containing numbers of variants before and after filtering and the fraction.
- `bcftools/stats/{meta.label}/`
  - `{filename}.bcftools_stats.txt`: bcftools/stats output on vcf before filtering.
  - `{filename}.filter.bcftools_stats.txt`: bcftools/stats output on vcf after filtering.

</details>

VEP annotated VCF files can be filtered for certain flags present after VEP annotation. Notably, this enables filtering for variants with certain impact levels or consequences. Filtering will extract variants that match the specific patterns. When filtering is turned on, `bcftools/stats` is run twice - before and after filtering. The resulting stats are used to compile a CSV file (`info_filtered_variants.csv`) with variant counts and the fraction of variants which are kept.

### Concatenate VCFs

<details markdown="1">
<summary>Output files</summary>

- `bcftools/concat/`
  - `{sample}.{label}.concat.vcf.gz`: vcf file containing all variants from files with same {sample} and {label}.
  - `{sample}.{label}.concat.vcf.gz.tbi`: tabix index of the vcf file.

</details>

Some variant calling pipelines will return multiple (g)VCF files for one patient. The `concatenate` function of `bcftools` is used to add these VCFs to one VCF.

### Rename Samples

<details markdown="1">
<summary>Output files</summary>

- `bcftools/reheader/{sample}/`
  - `{sample}.{label}.reheader.vcf.gz`: vcf file with renamed sample {label}.
  - `{sample}.{label}.reheader.vcf.gz.tbi`: tabix index of the vcf file.

</details>

To make enable the comparison of the finalized CSV files, `bcftools reheader` can be enabled to rename the variant sample name from the generic name given by the variant caller to a custom label given with the samplesheet. Can be turned off with `--rename false`.

### Merge VCFs

<details markdown="1">
<summary>Output files</summary>

- `bcftools/merge/`
  - `{sample}.merge.vcf.gz`: merged vcf file with multiple samples (one per pipeline/caller).
  - `{sample}.merge.vcf.gz.tbi`: tabix index of the vcf file.

</details>

To enable comparison of different variant callers or variant calling pipelines, all VCFs that come from the same sample are merged based on the sample ID submitted by the user.

### Remove IDs

<details markdown="1">
<summary>Output files</summary>

- `bcftools/annotate/`
  - `{sample}.IDremoved.vcf.gz`: vcf file without rsIDs as variant names.
  - `{sample}.IDremoved.vcf.gz.tbi`: tabix index of the vcf file.

</details>

Removes entries in the `ID` column of the VCF using `bcftools annotate -x ID` to prepare for matrix conversion. If the entries are not removed, the matrix conversion script will use available IDs instead of chromosome + position to map the variants. Can be turned off with `--removeIDs false`.

### Convert to matrix

<details markdown="1">
<summary>Output files</summary>

- `vcf2counts/`
  - `{sample}.csv`: csv file containing the variants, one column per {label}

</details>

A custom Python script is used to convert the finalized VCF to a CSV which can be used for further downstream analysis. Script was written by [Dorothy Ellis](https://github.com/ellisdoro). The VCF is streamed line by line rather than loaded into memory, so large cohort VCFs can be converted without a memory penalty.

The CSV holds one row per variant, labelled `{chrom}:{pos}_{REF}/{ALT}` using the first ALT allele only, and one column per sample. Cells encode the genotype: `0` for hom-ref (`0/0`), `1` for het (`0/1`, `1/0`), `2` for hom-alt (`1/1`) and `NA` for anything else, such as multi-allelic genotypes (`0/2`).

The first column holds the variant id (chromosome and position, unless rsIDs were kept), and every further column is one caller, holding the genotype call per variant as `0` (homozygous reference), `1` (heterozygous), `2` (homozygous alternate) or `NA` (not called). The column name is the `label` from the samplesheet, or the sample name recorded in the VCF when `--rename false` is used. A sample that had no variants surviving filtering still produces a header-only CSV rather than no file at all.

### Merge to RDS

<details markdown="1">
<summary>Output files</summary>

- `counts2rds/full/`
  - `all_samples.null.rds`: the prepared null. `M` (integer call matrix, rows = sample x variant, columns = callers), `row_var`, `var_start`, `var_len`, `variant_chr`, `row_sample`, `sample_pop`, `sample_super`.
  - `all_samples.variants.rds`: `id`, `chr`, `pos`, in the null's variant order.
  - `all_samples.info.rds`: `samples`, the code-to-description maps, the pipeline names, the number of null rows and variants.
  - `all_samples.q2.rds`: call-pattern codes for `--fastQ2`, which needs `--qHillNumber 2`. One integer per null row. Absent above 1e8 call patterns, where `--fastQ2` cannot be used.
  - `all_samples.summary.csv`: `metric,value` run metrics.
  - `all_samples.dropped.csv`: `sample_name`, `reason` for every sample left out. Header only when nothing was dropped.

- `counts2rds/filtered/`
  - `all_samples_filtered.filtered.rds`: the filtered arm's tidied call table. `sample_name`, `variant_called`, one `0`/`1`/`2` column per caller, `population_code`, `super_population_code`. No null, no q2: the diversity plan scores these rows directly.
  - `all_samples_filtered.summary.csv`, `all_samples_filtered.dropped.csv`: as above.

`--status full` writes the first set, `--status filtered` the second. Every name carries the task prefix (`all_samples` or `all_samples_filtered`).

What the merge does:

- Calls are `0` (hom reference), `1` (het), `2` (hom alternate). A genotype the caller left uncalled or multi-allelic becomes `0`: the Hill numbers count absence, not missing data.
- Variants are ordered by chromosome in byte order (`chr1`, `chr10`, `chr2`), then position, then id. Rows are grouped by variant, which `var_start` and `var_len` index.
- Samples are indexed by the `row_sample` factor; the metadata decides the group of each row. Samples without a population or superpopulation label, or without a metadata row, are dropped and listed in the dropped-samples report.
- chrX and chrY are dropped unless `--counts2rds_include_sex` is set.
- Repeated `(sample, variant)` rows collapse to the maximum call per caller.

### Diversity plan

<details markdown="1">
<summary>Output files</summary>

- `diversity/`
  - `all_samples.plan.rds`: the plan for the run: `settings`, `pipelines`, `filtered_data`, `filtered_var` (each filtered variant's row in the null), `sample_sets`, `FilteredHillValues`, `pop_desc`, `super_desc`, `null_info` and the `inputs` it records as provenance. Every later step reads it.
  - `all_samples.plan.summary.csv`: `metric,value` for the same plan. `null_variants`, `null_rows`, `filtered_variants`, `filtered_in_null`, `samples`, `pipelines`, `num_sample_sets`, `num_variant_sets`, `q`, `null_blocks`, `fast_q2`, followed by the filtered set's overall Hill numbers (`TD_gamma`, `TD_alpha`, `TD_beta`, `local_similarity`, `region_similarity`).

</details>

One plan for the run, built by `diversity_plan` from the `filtered.rds` that `COUNTS2RDS --status filtered` wrote, plus the `variants.rds` and `info.rds` from the same run's unfiltered arm. No VCF is read here and no null is rebuilt: the plan matches the filtered variants against the null's variant order and records that mapping in `filtered_var`.

The plan is a port of the `compareDiversity` analysis' own plan step, so a later step reads it instead of redoing the set-up. Defaults, overridable via `ext.args`:

| Option                                                | Default     | Effect                                                 |
| ----------------------------------------------------- | ----------- | ------------------------------------------------------ |
| `--seed`                                              | `1234`      | Seed for the sample and variant sets.                  |
| `--num-sample-sets`                                   | `1`         | Number of downsampled sample sets.                     |
| `--num-variant-sets`                                  | `10000`     | Number of variant sets for the null distribution.      |
| `--q`                                                 | `2`         | Hill number order.                                     |
| `--alternative`                                       | `two.sided` | `two.sided`, `greater` or `less`.                      |
| `--evaluate-population`, `--evaluate-superpopulation` | off         | Add per-group outputs.                                 |
| `--down-sample-by-pop`, `--down-sample-by-superpop`   | off         | Downsample to equal group sizes.                       |
| `--fast-q2`                                           | off         | Use the precomputed call-pattern codes, needs `--q 2`. |
| `--null-blocks`                                       | off         | Compute the null in blocks.                            |
| `-e`, `--exclude-callers`                             | none        | Drop caller columns from the filtered table.           |
| `-s`, `--include-sex`                                 | off         | Keep chrX/chrY.                                        |

Hill numbers are rounded to 14 significant digits, so the plan's md5 is stable across machines whose BLAS differs in the last bits.

### Diversity null replicates

<details markdown="1">
<summary>Output files</summary>

- `diversity/shards/`
  - `all_samples.shard_<k>.rds`: the Hill numbers of every null draw this shard made, one `data.table` with `component`, `group`, `site1`, `site2` (the last two only for the pairwise components), the Hill columns (`TD_gamma`, `TD_alpha`, `TD_beta`, `local_similarity`, `region_similarity`), `variant_set_id` and `sample_set_id`.

</details>

`--diversity_shard_count` tasks (default 10) split the plan's `--num-variant-sets` replicates into equally sized ranges; a task reads the variant-set count off the plan, so that number stays a single setting. Every shard covers all sample sets of its range, because the plan holds the downsampled patient sets, so the shard count never depends on `--num-sample-sets`. A draw samples variants from the prepared null (independent variants, or contiguous blocks with `--null-blocks`), and with `--fast-q2` it counts the precomputed call-pattern codes instead of the patient-by-variant rows.

Every variant set has its own random-number sub-stream derived from `(seed, variant set)` and draws from the cohort-wide variant list, so draw _v_ picks the same variants in every sample set. The result is therefore identical for any shard count and any `--diversity_shard_count`; changing either only changes how the work is split.

### Diversity report

<details markdown="1">
<summary>Output files</summary>

- `diversity/`
  - `all_samples_closest_pipelines_<level>.csv`: per group and pipeline, the other pipelines ranked by filtered pairwise beta (rank 1 = closest), with `Filtered_Beta`, `Null_Mean_Beta`, `Difference`, the empirical `P`, the adjusted `P_adj` and a `Versus_Null` label (`closer than null`, `farther than null`, `as expected`).
  - `all_samples_pair_contrasts_<level>.csv`: paired null contrasts such as beta(A,B) - beta(A,C): `N_Replicates`, `Mean_Diff`, `Lower95`/`Upper95`, `Prop_Positive`, `P` and `P_adj`.
  - `all_samples_summary.csv`: `Category,Metric,Value` with the run shape, the filtered means per population and superpopulation, and the null variance decomposition.
  - `all_samples.rds`: one named list with `NullHillValues`, `FilteredHillValues`, `AnalysisMetadata`, `alignment_results` and `contrast_results`, for further analysis in R. Read it with `readRDS()`, which returns the list instead of writing the objects into your environment:

    ```r
    res <- readRDS("diversity/all_samples.rds")
    res$NullHillValues$TotalData
    ```

</details>

`<level>` is `total`, `by_population`, `by_superpopulation` and, when the plan produced them, `by_population_byvariant` and `by_superpopulation_byvariant`. A level only appears when both the filtered and the null values for it exist.

The tests compare each filtered value with its null draws, matched by sample set: the statistic is the mean over sample sets of the filtered value minus that set's null mean, so a sample set's own level drops out. `--alternative` (a plan setting) decides the direction. `--diversity_correction` picks how the p-values are corrected within a level: `minP` (Westfall-Young single-step minP, from the joint null, so the dependence between pairs sharing a pipeline is kept) or `bonferroni`. The smallest possible two-sided p-value is `2/(variant sets + 1)`, so a level with many tests needs many replicates to reach significance; `--diversity_focal_pipeline` restricts the ranking and the tests to pairs involving your own pipeline, which shrinks the family from k(k-1)/2 to k-1 tests per group.

The variance decomposition needs `--num-sample-sets > 1`; it splits the null's variance into a between-sample-set and a within-sample-set (variant) part.

### MultiQC

<details markdown="1">
<summary>Output files</summary>

- `multiqc/`
  - `multiqc_report.html`: a standalone HTML file that can be viewed in your web browser.
  - `multiqc_data/`: directory containing parsed statistics from the different tools used in the pipeline.
  - `multiqc_plots/`: directory containing static images from the report in various formats.

</details>

[MultiQC](http://multiqc.info) is a visualization tool that generates a single HTML report summarising all samples in your project. Most of the pipeline QC results are visualised in the report and further statistics are available in the report data directory.

Results generated by MultiQC collate pipeline QC from supported tools e.g. FastQC. The pipeline has special steps which also allow the software versions to be reported in the MultiQC output for future traceability. For more information about how to use MultiQC reports, see <http://multiqc.info>.

### Pipeline information

<details markdown="1">
<summary>Output files</summary>

- `pipeline_info/`
  - Reports generated by Nextflow: `execution_report.html`, `execution_timeline.html`, `execution_trace.txt` and `pipeline_dag.dot`/`pipeline_dag.svg`.
  - Reports generated by the pipeline: `pipeline_report.html`, `pipeline_report.txt` and `software_versions.yml`. The `pipeline_report*` files will only be present if the `--email` / `--email_on_fail` parameter's are used when running the pipeline.
  - Reformatted samplesheet files used as input to the pipeline: `samplesheet.valid.csv`.
  - Parameters used by the pipeline run: `params.json`.

</details>

[Nextflow](https://docs.seqera.io/platform-cloud/reports/overview) provides excellent functionality for generating various reports relevant to the running and execution of the pipeline. This will allow you to troubleshoot errors with the running of the pipeline, and also provide you with other information such as launch commands, run times and resource usage.
