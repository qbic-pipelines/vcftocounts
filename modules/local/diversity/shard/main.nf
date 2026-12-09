process DIVERSITY_SHARD {
    tag "${meta.id} ${k}/${n}"
    label 'process_long'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/6a/6a5f40d32ae6ef6abebdb9f2898f84f31f52fe8bee37b71f9b8ff97b1ebf1d35/data'
        : 'community.wave.seqera.io/library/r-base_r-data.table_r-optparse:bdc0c95ecea704b8'}"

    input:
    // The plan fixes the settings, the pipelines, the filtered set and the number of
    // variant sets; the prepared null supplies the rows a draw samples from.
    tuple val(meta), path(plan)
    path nullpart
    // Call-pattern codes, present only when counts2rds could build them. Used instead of
    // the rows when the plan sets --fast-q2.
    path q2
    val k
    val n

    output:
    tuple val(meta), path("${prefix}.shard_${k}.rds"), emit: shard
    tuple val("${task.process}"), val('diversity_shard'), eval("echo 1.0.0"), topic: versions, emit: versions_diversity_shard

    script:
    prefix = task.ext.prefix ?: "${meta.id}"
    def args = task.ext.args ?: ''
    def q2arg = q2 ? "--q2 ${q2}" : ''
    """
    diversity_shard.R \\
        --plan ${plan} \\
        --null ${nullpart} \\
        ${q2arg} \\
        --shard ${k} \\
        --of ${n} \\
        --num-cores ${task.cpus} \\
        ${args} \\
        --out ${prefix}.shard_${k}.rds
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.shard_${k}.rds
    """
}
