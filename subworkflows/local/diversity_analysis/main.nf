/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Diversity analysis: the filtered arm's per-sample count matrices, planned against the
    prepared null the full arm produced, then the null replicates and the report
    (a port of compareDiversity).
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { DIVERSITY_PLAN   } from '../../../modules/local/diversity/plan'
include { DIVERSITY_SHARD  } from '../../../modules/local/diversity/shard'
include { DIVERSITY_REPORT } from '../../../modules/local/diversity/report'

workflow DIVERSITY_ANALYSIS {
    take:
    // counts2rds emits one channel per object, and the objects differ by arm: the unfiltered
    // run writes the null and everything that goes with it, the filtered run only its call
    // table. The subworkflow lines them up by meta, so the call site just passes the emits.
    ch_null     // tuple val(meta), path(nullpart) - unfiltered arm only
    ch_variants // tuple val(meta), path(variants) - unfiltered arm only
    ch_info     // tuple val(meta), path(info)     - unfiltered arm only
    ch_q2       // tuple val(meta), path(q2)       - optional, may be entirely absent
    ch_filtered // tuple val(meta), path(csvs)     - the filtered arm, one CSV per sample

    main:
    // The null is what the unfiltered arm is for, so joining on it also picks the arm: the
    // filtered run has no null and drops out here.
    // q2 is optional: counts2rds leaves it out when the call patterns exceed its ceiling,
    // and then the whole emit is empty rather than one field of it. remainder: true keeps
    // the null either way and pads the missing slot with null, but a null path is not the
    // same as no file to a process input, so it is turned into an empty list here.
    ch_prepared = ch_null
        .join(ch_variants, by: 0)
        .join(ch_info, by: 0)
        .join(ch_q2, by: 0, remainder: true)
        .map { meta, nullpart, variants, info, q2 -> [meta, nullpart, variants, info, q2 ?: []] }

    // The plan reads the variants and info only; the null and q2 are what the shards need,
    // so they take a separate route and the plan task does not stage them.
    DIVERSITY_PLAN(
        ch_prepared.map { meta, _nullpart, variants, info, _q2 -> [meta, variants, info] },
        ch_filtered
    )

    // One shard per range of variant sets. The split reads numVariantSets off the plan, so
    // no second copy of that number is kept here; a shard covers every sample set of its
    // range, so the shard count does not depend on how many sample sets the plan has.
    def nShards = params.diversity_shard_count as int

    // Both sides already carry meta.id as their first field, so the join is by position and
    // the key is not repeated in the result: [id, meta, plan, id, nullpart, q2, k, n].
    ch_shard_inputs = DIVERSITY_PLAN.out.plan
        .map { meta, plan -> [meta.id, meta, plan] }
        .join(ch_prepared.map { meta, nullpart, _variants, _info, q2 -> [meta.id, nullpart, q2] }, by: 0)
        .combine(channel.fromList((1..nShards).collect { k -> [k, nShards] }))

    DIVERSITY_SHARD(
        ch_shard_inputs.map { _id, meta, plan, _nullpart, _q2, _k, _n -> [meta, plan] },
        ch_shard_inputs.map { _id, _meta, _plan, nullpart, _q2, _k, _n -> nullpart },
        ch_shard_inputs.map { _id, _meta, _plan, _nullpart, q2, _k, _n -> q2 },
        ch_shard_inputs.map { _id, _meta, _plan, _nullpart, _q2, k, _n -> k },
        ch_shard_inputs.map { _id, _meta, _plan, _nullpart, _q2, _k, n -> n }
    )

    // Gather a plan's shards; the size lets each report start as soon as its own shards
    // are done instead of waiting for every plan in the run.
    DIVERSITY_REPORT(
        DIVERSITY_PLAN.out.plan.join(DIVERSITY_SHARD.out.shard.groupTuple(size: nShards))
    )

    emit:
    plan    = DIVERSITY_PLAN.out.plan
    summary = DIVERSITY_PLAN.out.summary
    shard   = DIVERSITY_SHARD.out.shard
    results = DIVERSITY_REPORT.out.results
    tables  = DIVERSITY_REPORT.out.tables
}
