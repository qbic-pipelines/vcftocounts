/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    IMPORT MODULES / SUBWORKFLOWS / FUNCTIONS
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
include { MULTIQC                               } from '../modules/nf-core/multiqc'
include { VCF2COUNTS                            } from '../modules/local/vcf2counts'
include { COUNTS2RDS                            } from '../modules/local/counts2rds'
include { VCF_PREPARATION                       } from '../subworkflows/local/vcf_preparation'
include { VCF_FILTER                            } from '../subworkflows/local/vcf_filter'
include { VCF_MERGE                             } from '../subworkflows/local/vcf_merge'
include { DIVERSITY_ANALYSIS                    } from '../subworkflows/local/diversity_analysis'
include { paramsSummaryMap                      } from 'plugin/nf-schema'
include { paramsSummaryMultiqc                  } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { softwareVersionsToYAML                } from '../subworkflows/nf-core/utils_nfcore_pipeline'
include { methodsDescriptionText                } from '../subworkflows/local/utils_nfcore_vcftocounts_pipeline'

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow VCFTOCOUNTS {
    take:
    ch_samplesheet // channel: samplesheet read in from --input
    fasta
    fai
    dict
    ch_metadata_table
    multiqc_config
    multiqc_logo
    multiqc_methods_description
    outdir

    main:
    ch_multiqc_files = channel.empty()

    //
    // Index non-indexed VCFs and convert GVCFs to VCFs
    //
    VCF_PREPARATION(
        ch_samplesheet,
        fasta,
        fai,
        dict,
    )

    ch_vcf = VCF_PREPARATION.out.vcf // channel: [ meta, vcf, tbi ]

    //
    // Filter, and keep both arms. The full arm keeps every variant and builds the null;
    // the filtered arm keeps what params.filter selects and is what the diversity analysis
    // compares against the null. meta.status tells them apart from here on.
    //
    VCF_FILTER(
        ch_vcf,
        outdir,
    )

    ch_vcf_arms = VCF_FILTER.out.vcf // channel: [ meta, vcf, tbi ]

    //
    // Concatenate, rename, merge and de-ID the VCFs into one VCF per sample, per arm
    //
    VCF_MERGE(
        ch_vcf_arms,
        params.rename,
        params.removeIDs,
    )

    ch_removedIDs_vcfs = VCF_MERGE.out.vcf // channel: [ meta, vcf, tbi ]

    //
    // Convert VCFs to Count Matrices. One task per sample per arm: the CSV basename must
    // stay <sample>.csv because counts2rds reads the sample name off the filename, so the
    // arms are separated by directory instead.
    //
    VCF2COUNTS(
        ch_removedIDs_vcfs.map { meta, vcf, _tbi -> [meta, vcf] }
    )

    // One counts2rds task per arm: meta.status tells the script whether to prepare the
    // null (full) or just tidy the call table (filtered).
    ch_counts_csvs = VCF2COUNTS.out.csv
        .map { meta, csv -> [meta.status, meta, csv] }
        .groupTuple(by: 0)
        .map { status, _metas, csvs ->
            def id = status == 'full' ? 'all_samples' : 'all_samples_filtered'
            [[id: id, status: status], csvs.flatten()]
        }

    COUNTS2RDS(
        ch_counts_csvs,
        ch_metadata_table
    )

    //
    // Diversity analysis. counts2rds emits one channel per object, so the subworkflow takes
    // them as they come and lines them up by meta itself: the unfiltered arm supplies the
    // null and its variants+info, the filtered arm the call table planned against them.
    DIVERSITY_ANALYSIS(
        COUNTS2RDS.out.nulltable,
        COUNTS2RDS.out.variants,
        COUNTS2RDS.out.info,
        COUNTS2RDS.out.q2,
        COUNTS2RDS.out.filtered,
    )

    //
    // Collate and save software versions
    //
    def topic_versions = channel.topic("versions")
        .distinct()
        .branch { entry ->
            versions_file: entry instanceof Path
            versions_tuple: true
        }

    def topic_versions_string = topic_versions.versions_tuple
        .map { process, tool, version ->
            [ process[process.lastIndexOf(':')+1..-1], "  ${tool}: ${version}" ]
        }
        .groupTuple(by:0)
        .map { process, tool_versions ->
            tool_versions.unique().sort()
            "${process}:\n${tool_versions.join('\n')}"
        }

    def ch_collated_versions = softwareVersionsToYAML(topic_versions.versions_file)
        .mix(topic_versions_string)
        .collectFile(
            storeDir: "${outdir}/pipeline_info",
            name:  'vcftocounts_software_'  + 'mqc_'  + 'versions.yml',
            sort: true,
            newLine: true
        )

    //
    // MODULE: MultiQC
    //
    ch_multiqc_files = ch_multiqc_files.mix(ch_collated_versions)
    def ch_summary_params = paramsSummaryMap(workflow, parameters_schema: "nextflow_schema.json")
    def ch_workflow_summary = channel.value(paramsSummaryMultiqc(ch_summary_params))
    ch_multiqc_files = ch_multiqc_files.mix(ch_workflow_summary.collectFile(name: 'workflow_summary_mqc.yaml'))
    def ch_multiqc_custom_methods_description = multiqc_methods_description
        ? file(multiqc_methods_description, checkIfExists: true)
        : file("${projectDir}/assets/methods_description_template.yml", checkIfExists: true)
    def ch_methods_description = channel.value(methodsDescriptionText(ch_multiqc_custom_methods_description))
    ch_multiqc_files = ch_multiqc_files.mix(ch_methods_description.collectFile(name: 'methods_description_mqc.yaml', sort: true))
    MULTIQC(
        ch_multiqc_files.flatten().collect().map { files ->
            [
                [id: 'vcftocounts'],
                files,
                multiqc_config
                    ? file(multiqc_config, checkIfExists: true)
                    : file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true),
                multiqc_logo ? file(multiqc_logo, checkIfExists: true) : [],
                [],
                [],
            ]
        }
    )
    emit:multiqc_report = MULTIQC.out.report.map { _meta, report -> [report] }.toList() // channel: /path/to/multiqc_report.html
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    THE END
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/
