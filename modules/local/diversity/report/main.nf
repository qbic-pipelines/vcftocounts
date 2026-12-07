process DIVERSITY_REPORT {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/6a/6a5f40d32ae6ef6abebdb9f2898f84f31f52fe8bee37b71f9b8ff97b1ebf1d35/data'
        : 'community.wave.seqera.io/library/r-base_r-data.table_r-optparse:bdc0c95ecea704b8'}"

    input:
    // Every shard of the plan: all sample sets, all variant sets.
    tuple val(meta), path(plan), path(shards, stageAs: 'shards/*')

    output:
    tuple val(meta), path("${prefix}.RData"),          emit: results,  optional: true
    tuple val(meta), path("${prefix}_*.csv"),          emit: tables
    tuple val("${task.process}"), val('diversity_report'), eval("echo 1.0.0"), topic: versions, emit: versions_diversity_report

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def args = task.ext.args ?: ''
    """
    diversity_report.R \\
        --plan ${plan} \\
        ${args} \\
        --out ${prefix}.RData \\
        shards/*.rds
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.RData ${prefix}_summary.csv
    """
}
