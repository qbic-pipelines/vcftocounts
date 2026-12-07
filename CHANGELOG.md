# qbic-pipelines/vcftocounts: Changelog

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## v2.2.0dev

### `Added`

- [#53](https://github.com/qbic-pipelines/vcftocounts/pull/53) - Add `counts2rds`, which pools the per-sample `vcf2counts` matrices into rds files and joins the sample metadata onto it. Modify `vcf2counts` so that uncalled variants are denoted as NA instead of 0.
- [#55](https://github.com/qbic-pipelines/vcftocounts/pull/55) - Add mmd based pipeline diagram
- [#60](https://github.com/qbic-pipelines/vcftocounts/pull/60) - Add the `diversity/plan` module and its `diversity_analysis` subworkflow, which builds the diversity plan from the filtered call table and the prepared null.
- [#61](https://github.com/qbic-pipelines/vcftocounts/pull/61) - Add the `diversity/shard` and `diversity/report` modules: the null replicates of the plan, and the closest-pipeline rankings, null pair contrasts, variance decomposition and `.RData` that the analysis reports.

### `Changed`

- [#51](https://github.com/qbic-pipelines/vcftocounts/pull/51) - Back to dev, update all nf-core modules and subworkflows, replace the deprecated `tabix/tabix` module with `htslib/bgziptabix`.
- [#52](https://github.com/qbic-pipelines/vcftocounts/pull/52) - Template update for nf-core/tools version 4.2.1
- [#54](https://github.com/qbic-pipelines/vcftocounts/pull/54) - Rewrite the `vcf2counts` matrix conversion script from R to Python, streaming the VCF line by line instead of loading it into memory.
- [#56](https://github.com/qbic-pipelines/vcftocounts/pull/56) - Template update for nf-core/tools version 4.2.2

### `Fixed`

### `Dependencies`

| Dependency | Old version | New version |
| ---------- | ----------- | ----------- |
| BCFtools   | 1.23.1      | 1.25        |
| HTSlib     | 1.21        | 1.25        |
| GATK4      | 4.6.2.0     | 4.7.0.0     |
| MultiQC    | 1.34        | 1.35        |
| nf-schema  | 2.5.1       | 2.7.3       |

## v2.1.0 - Kelvin Teal - 20.05.2025

### `Added`

- [#34](https://github.com/qbic-pipelines/vcftocounts/pull/34) - Swap CI tests to nf-test and fix small channel issue
- [#40](https://github.com/qbic-pipelines/vcftocounts/pull/40) - Create csv containing info on filtered variants

### `Fixed`

- [#33](https://github.com/qbic-pipelines/vcftocounts/pull/33) - Back to dev 2.0.2dev
- [#35](https://github.com/qbic-pipelines/vcftocounts/pull/35) - Template update to version 3.2.1
- [#36](https://github.com/qbic-pipelines/vcftocounts/pull/36) - Update all nf-core modules
- [#37](https://github.com/qbic-pipelines/vcftocounts/pull/37) - Fix output of filtering module to avoid overwriting
- [#38](https://github.com/qbic-pipelines/vcftocounts/pull/38) - Template update to version 3.3.1 + update multiqc
- [#41](https://github.com/qbic-pipelines/vcftocounts/pull/41) - Template update to version 3.3.2
- [#42](https://github.com/qbic-pipelines/vcftocounts/pull/42) - Template update to version 3.5.1
- [#44](https://github.com/qbic-pipelines/vcftocounts/pull/44) - Template update to version 4.0.2
- [#45](https://github.com/qbic-pipelines/vcftocounts/pull/45) - Update all nf-core modules and subworkflows, remove nf-core test folders, swap to version topics
- [#47](https://github.com/qbic-pipelines/vcftocounts/pull/47) - Prepare release, remove workflow version from snaps

### `Dependencies`

| Dependency | Old version | New version |
| ---------- | ----------- | ----------- |
| BCFtools   | 1.2         | 1.23.1      |
| GATK4      | 4.6.1.0     | 4.6.2.0     |
| Tabix      | 1.2         | 1.21        |
| MultiQC    | 1.27        | 1.34        |
| nft-utils  | 0.0.3       | 0.0.9       |

Bump minimum Nextflow version to 25.10.4.

## v2.0.1 - Pipe Cerulean - 16.04.2025

### `Fixed`

- [#29](https://github.com/qbic-pipelines/vcftocounts/pull/29) - Use whole name instead of baseName for gvcf to vcf
- [#30](https://github.com/qbic-pipelines/vcftocounts/pull/30) - Use filtered vcfs for subsequent processes
- [#31](https://github.com/qbic-pipelines/vcftocounts/pull/31) - Prepare release 2.0.1

## v2.0.0 - Rad Sepia - 12.02.2025

Initial release of (renamed) qbic-pipelines/vcftocounts.

### `Changed`

- [#25](https://github.com/qbic-pipelines/vcftocounts/pull/25) - Rename pipeline to vcftocounts + Prepare Release 2.0.0
- [#28](https://github.com/qbic-pipelines/vcftocounts/pull/28) - Move test data to test-datasets, create filter nf-test

### `Added`

- [#22](https://github.com/qbic-pipelines/vcftocounts/pull/22) - Remove ID column entries from VCFs
- [#23](https://github.com/qbic-pipelines/vcftocounts/pull/23) - Add filtering of VEP annotated VCF files using bcftools/view (no conda for NXF_VER <= 24.10.2)

### `Fixed`

- [#15](https://github.com/qbic-pipelines/vcftocounts/pull/15) - template update to v3.1.1
- [#16](https://github.com/qbic-pipelines/vcftocounts/pull/16) - Fix bcftools/reheader bug
- [#21](https://github.com/qbic-pipelines/vcftocounts/pull/21) - template update to v3.2.0
- [#24](https://github.com/qbic-pipelines/vcftocounts/pull/24) - Change branching logic to enable caching again + rename vcf2mat to vcf2counts (thank you @awgymer for helping)

## v1.1.0 - Newton Puccoon - 08.01.2025

### `Added`

- [#7](https://github.com/qbic-pipelines/vcftocounts/pull/7) - samplenames to columns
- [#8](https://github.com/qbic-pipelines/vcftocounts/pull/8) - concat for sample, label pairs

### `Fixed`

- [#5](https://github.com/qbic-pipelines/vcftocounts/pull/5) - filename collision
- [#10](https://github.com/qbic-pipelines/vcftocounts/pull/10) - prepare release 1.1.0

## v1.0.0 - Curie Purpureal - 16.12.2024

Initial release of qbic-pipelines/vcftocounts, created with the [nf-core](https://nf-co.re/) template.
