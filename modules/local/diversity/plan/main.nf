process DIVERSITY_PLAN {
    tag "${meta.id}"
    label 'process_medium'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/6a/6a5f40d32ae6ef6abebdb9f2898f84f31f52fe8bee37b71f9b8ff97b1ebf1d35/data'
        : 'community.wave.seqera.io/library/r-base_r-data.table_r-optparse:bdc0c95ecea704b8'}"

    input:
    // counts2rds --status full: the variants the filtered set is compared against.
    tuple val(meta), path(variants), path(info)
    // counts2rds --status filtered: the tidied call table with demographics attached.
    tuple val(meta2), path(filtered)

    output:
    tuple val(meta), path("${prefix}.plan.rds"),         emit: plan
    tuple val(meta), path("${prefix}.plan.summary.csv"), emit: summary
    tuple val("${task.process}"), val('diversity_plan'), eval("echo 1.0.0"), topic: versions, emit: versions_diversity_plan

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def args = task.ext.args ?: ''
    """
    diversity_plan.R \\
        --variants ${variants} \\
        --info ${info} \\
        --filtered ${filtered} \\
        ${args} \\
        --out ${prefix}.plan.rds
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.plan.rds ${prefix}.plan.summary.csv
    """
}
