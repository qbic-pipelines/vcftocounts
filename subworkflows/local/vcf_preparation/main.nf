/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Index non-indexed VCFs and convert GVCFs to VCFs.
    Emits one (meta, vcf, tbi) channel in which every VCF is paired with its own index.
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

include { HTSLIB_BGZIPTABIX   } from '../../../modules/nf-core/htslib/bgziptabix'
include { GATK4_GENOTYPEGVCFS } from '../../../modules/nf-core/gatk4/genotypegvcfs'

workflow VCF_PREPARATION {
    take:
    ch_samplesheet // channel: [ meta, vcf, tbi ]
    fasta
    fai
    dict

    main:
    //
    // add index to non-indexed VCFs
    //
    (ch_has_index, ch_has_no_index) = ch_samplesheet
        .map { meta, vcf, tbi ->
            // Strip common VCF/GVCF and compression extensions reliably
            def cleanedName = vcf.name.replaceFirst(/(\.g\.vcf\.gz|\.gvcf\.gz|\.vcf\.gz|\.g\.vcf|\.gvcf|\.vcf|\.gz)$/, '')
            // keep the original file name so every input file has a unique meta key
            [meta + [name: cleanedName, wholename: vcf.name], vcf, tbi]
        }
        .branch { _meta, _vcf, tbi ->
            has_index: tbi
            to_index: !tbi
        }

    HTSLIB_BGZIPTABIX (
        ch_has_no_index.map { meta, vcf, _tbi -> [meta, vcf, [], []] },
        'compress',
        true,
        'vcf'
        )

    // Use the module's own output VCF together with its index so that the two
    // always belong to each other (a recompressed input would otherwise be
    // paired with an index built from the original file)
    ch_indexed = ch_has_no_index
        .join(HTSLIB_BGZIPTABIX.out.output.join(HTSLIB_BGZIPTABIX.out.index))
        .map { meta, _vcf, _tbi, indexed_vcf, tbi ->
            [meta, indexed_vcf, tbi]
        }

    // Join both channels back together
    ch_vcf_tbi = ch_has_index.mix(ch_indexed)

    //
    // Convert gvcfs to vcfs
    //
    (ch_gvcf, ch_normal_vcf) = ch_vcf_tbi.branch { meta, _vcf, _tbi ->
        gvcf: meta.gvcf
        vcf: !meta.gvcf
    }

    GATK4_GENOTYPEGVCFS(
        ch_gvcf.map { meta, vcf, tbi -> [meta, vcf, tbi, [], []] },
        fasta.map { fasta_file -> [[id: fasta_file.baseName], fasta_file] },
        fai.map { fai_file -> [[id: fai_file.baseName], fai_file] },
        dict.map { dict_file -> [[id: dict_file.baseName], dict_file] },
        [[], []],
        [[], []],
    )

    ch_vcf_index = GATK4_GENOTYPEGVCFS.out.vcf.join(GATK4_GENOTYPEGVCFS.out.tbi)

    ch_vcf = ch_normal_vcf.mix(ch_vcf_index)

    emit:
    vcf = ch_vcf // channel: [ meta, vcf, tbi ]
}
