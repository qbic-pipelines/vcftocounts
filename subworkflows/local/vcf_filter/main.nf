/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    One VCF per sample per arm.
    bcftools stats before and after the filter, a bcftools view for the filtered arm, a
    per-sample summary of what the filter removed, and the untouched input as the full arm.
    Both arms leave here carrying meta.status, so everything downstream keeps them apart.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { BCFTOOLS_STATS as BEFORE_FILTER_STATS } from '../../../modules/nf-core/bcftools/stats'
include { BCFTOOLS_STATS as AFTER_FILTER_STATS  } from '../../../modules/nf-core/bcftools/stats'
include { BCFTOOLS_VIEW                         } from '../../../modules/nf-core/bcftools/view'

workflow VCF_FILTER {
    take:
    ch_vcf                        // channel: [ meta, vcf, tbi ]
    outdir                        // string: where the per-sample summary is stored

    main:
    BEFORE_FILTER_STATS(
        ch_vcf,
        [[], []],
        [[], []],
        [[], []],
        [[], []],
        [[], []],
    )

    ch_vcf_counted = ch_vcf
        .join(BEFORE_FILTER_STATS.out.stats)
        .map { meta, vcf, tbi, stats_file ->
            // Read the file as a string
            def statsText = stats_file.text
            // Use a regex to find the line and extract the number
            def matcher = statsText =~ /number of records:\s*(\d+)/
            def numVar = matcher.find() ? matcher.group(1) : null
            [meta + [numVarBefore: numVar], vcf, tbi]
        }

    //
    // Filter VCFs for the expression params.filter supplies via conf/modules.config
    // Use meta.name for the VCF filename
    //
    BCFTOOLS_VIEW(
        ch_vcf_counted,
        [],
        [],
        [],
    )

    ch_filtered_vcf = BCFTOOLS_VIEW.out.vcf.join(BCFTOOLS_VIEW.out.index)

    AFTER_FILTER_STATS(
        ch_filtered_vcf,
        [[], []],
        [[], []],
        [[], []],
        [[], []],
        [[], []],
    )

    ch_filtered_vcf_counted = ch_filtered_vcf
        .join(AFTER_FILTER_STATS.out.stats)
        .map { meta, vcf, tbi, stats_file ->
            // Read the file as a string
            def statsText = stats_file.text
            // Use a regex to find the line and extract the number
            def matcher = statsText =~ /number of records:\s*(\d+)/
            def numVar = matcher.find() ? matcher.group(1) : null
            [meta + [numVarAfter: numVar, status: 'filtered'], vcf, tbi]
        }

    ch_filtered_vcf_counted.collectFile(keepHeader: true, skip: 1, sort: true, storeDir: "${outdir}/bcftools/view/csv") { meta, _vcf, _tbi ->
        def sample = meta.id
        def label = meta.label
        def numVarBefore = meta.numVarBefore
        def numVarAfter = meta.numVarAfter
        def fracFiltered = numVarBefore ? (numVarAfter.toFloat() / numVarBefore.toFloat()) : 0
        def vcf_path = "bcftools/view/${meta.label}/${meta.name}.filter.vcf.gz"
        def tbi_path = "bcftools/view/${meta.label}/${meta.name}.filter.vcf.gz.tbi"

        ["info_filtered_variants.csv", "sample,label,numVarBefore,numVarAfter,fractionFilteredVar,vcf,tbi\n${sample},${label},${numVarBefore},${numVarAfter},${fracFiltered},${vcf_path},${tbi_path}\n"]
    }

    // Full arm: same samples, no filtering.
    ch_vcf_full = ch_vcf.map { meta, vcf, tbi -> [meta + [status: 'full'], vcf, tbi] }

    emit:
    // Both arms, distinguished only by meta.status.
    vcf = ch_vcf_full.mix(ch_filtered_vcf_counted) // channel: [ meta, vcf, tbi ]
}
