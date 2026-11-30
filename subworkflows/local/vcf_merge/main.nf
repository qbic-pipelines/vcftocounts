/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Collapse the per-label VCFs into one VCF per sample.
    Concatenates same-id/same-label VCFs, optionally renames samples to their label,
    merges the per-sample VCFs, and optionally strips the ID column.
    Emits one (meta, vcf, tbi) channel in which every VCF is paired with its own index.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { BCFTOOLS_CONCAT               } from '../../../modules/nf-core/bcftools/concat'
include { CREATE_SAMPLE_FILE            } from '../../../modules/local/createsamplefile'
include { BCFTOOLS_REHEADER             } from '../../../modules/nf-core/bcftools/reheader'
include { BCFTOOLS_MERGE                } from '../../../modules/nf-core/bcftools/merge'
include { BCFTOOLS_ANNOTATE             } from '../../../modules/nf-core/bcftools/annotate'

workflow VCF_MERGE {
    take:
    ch_vcf                // channel: [ meta, vcf, tbi ]
    rename                // boolean: rename the VCF sample to its label
    remove_ids            // boolean: empty the ID column

    main:
    //
    // Concatenate converted VCFs if the entries for "id", "label" and "status" are the same
    //
    (ch_single_vcf, ch_multiple_vcf) = ch_vcf
        .map { meta, vcf, tbi ->
            [[meta.id, meta.label, meta.status], meta, vcf, tbi]
        }
        .groupTuple(by: 0)
        .map { _id, metas, vcfs, tbis ->
            def meta = metas[0].findAll { k, _v -> k != 'name' }
            // Take the first meta without filename, they should all be the same for a given ID
            [meta, vcfs.flatten(), tbis.flatten()]
        }
        .branch { _meta, vcfs, _tbis ->
            single: vcfs.size == 1
            multiple: vcfs.size > 1
        }

    BCFTOOLS_CONCAT(ch_multiple_vcf)

    ch_vcf_index = BCFTOOLS_CONCAT.out.vcf.join(BCFTOOLS_CONCAT.out.index)

    ch_vcf_concat = ch_single_vcf.mix(ch_vcf_index)

    if (rename) {
        // Create the sample file and add them to ch_vcf_concat
        CREATE_SAMPLE_FILE(ch_vcf_concat.map { meta, _vcf, _tbi -> meta })

        ch_vcf_sample = ch_vcf_concat
            .join(CREATE_SAMPLE_FILE.out.samplefile)
            .map { meta, vcf, _tbi, samplefile -> [meta, vcf, [], samplefile] }

        // Rename samples in vcf with the label
        BCFTOOLS_REHEADER(
            ch_vcf_sample,
            [[], []],
        )

        ch_vcf_renamed = BCFTOOLS_REHEADER.out.vcf.join(BCFTOOLS_REHEADER.out.index)
    }
    else {
        ch_vcf_renamed = ch_vcf_concat
    }

    //
    // Merge multiple VCFs per sample (patient) with BCFTOOLS_MERGE
    //

    // Bring all vcfs from one sample into a channel
    // Branch based on the number of VCFs per sample
    //
    // Group by [id, status], NOT by id alone: the filtered and full arms are separate
    // count matrices, so merging them together folds a sample's two VCFs into one file,
    // the surviving meta carries whichever status landed first, and the run collapses
    // to a single arm.
    (ch_single_id, ch_multiple_id) = ch_vcf_renamed
        .map { meta, vcf, tbi ->
            [meta.id, meta.status, meta, vcf, tbi]
        }
        .groupTuple(by: [0, 1])
        .map { id, status, _metas, vcfs, tbis ->
            // improve caching by using a stable meta
            [[id: id, status: status], vcfs.flatten(), tbis.flatten()]
        }
        .branch { _meta, vcfs, _tbis ->
            single: vcfs.size == 1
            multiple: vcfs.size > 1
        }

    // Run BCFTOOLS_MERGE only on samples with multiple VCFs
    BCFTOOLS_MERGE(
        ch_multiple_id.map { meta, vcfs, tbis -> [meta, vcfs, tbis, []] },
        [[], [], []],
    )

    // Merge the results back into a single channel
    ch_merged_vcfs = ch_single_id.mix(
        BCFTOOLS_MERGE.out.vcf.join(BCFTOOLS_MERGE.out.index)
    )

    //
    // remove any IDs from the ID column of the VCF
    //
    if (remove_ids) {
        BCFTOOLS_ANNOTATE(
            ch_merged_vcfs.map { meta, vcf, tbi -> [meta, vcf, tbi, [], [], [], [], []] }
        )

        ch_removed_ids = BCFTOOLS_ANNOTATE.out.vcf.join(BCFTOOLS_ANNOTATE.out.index)
    }
    else {
        ch_removed_ids = ch_merged_vcfs
    }

    emit:
    vcf = ch_removed_ids // channel: [ meta, vcf, tbi ]
}
