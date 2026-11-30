/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Diversity analysis: the filtered arm's per-sample count matrices, planned against
    the prepared null the full arm produced (a port of compareDiversity).
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { DIVERSITY_PLAN } from '../../../modules/local/diversity/plan'

workflow DIVERSITY_ANALYSIS {
    take:
    ch_prepared // tuple val(meta), path(null), path(variants), path(info)
    ch_filtered // tuple val(meta), path(csvs) - the filtered arm, one CSV per sample

    main:
    DIVERSITY_PLAN(ch_prepared, ch_filtered)

    emit:
    plan    = DIVERSITY_PLAN.out.plan
    summary = DIVERSITY_PLAN.out.summary
}
