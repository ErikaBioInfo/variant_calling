include { INPUT_CHECK      } from '../subworkflows/input_check.nf'
include { FASTP            } from '../modules/fastp/main.nf'
include { SAMTOOLS_FAIDX   } from '../modules/samtools_faidx/main.nf'
include { BWA_INDEX        } from '../modules/bwa_index/main.nf'
include { BWA_MEM          } from '../modules/bwa_mem/main.nf'
include { SAMTOOLS_MARKDUP } from '../modules/samtools_markdup/main.nf'
include { BCFTOOLS_CALL    } from '../modules/bcftools_call/main.nf'
include { BCFTOOLS_FILTER  } from '../modules/bcftools_filter/main.nf'
include { BCFTOOLS_STATS   } from '../modules/bcftools_stats/main.nf'
include { COMPARE_VARIANTS } from '../modules/compare_variants/main.nf'
include { MULTIQC          } from '../modules/multiqc/main.nf'

workflow VARIANT_CALLING {
    take:
    samplesheet
    fasta

    main:
    versions = channel.empty()

    INPUT_CHECK(samplesheet)

    // Reference preparation, run once and shared by all samples
    SAMTOOLS_FAIDX(fasta)
    BWA_INDEX(fasta)

    // Per-sample processing
    FASTP(INPUT_CHECK.out.reads)
    BWA_MEM(FASTP.out.reads, BWA_INDEX.out.index)
    SAMTOOLS_MARKDUP(BWA_MEM.out.bam)
    BCFTOOLS_CALL(SAMTOOLS_MARKDUP.out.bam, fasta, SAMTOOLS_FAIDX.out.fai)
    BCFTOOLS_FILTER(BCFTOOLS_CALL.out.vcf)
    BCFTOOLS_STATS(BCFTOOLS_FILTER.out.vcf, fasta)

    // Validation against a truth set, for samples that have one
    to_compare = BCFTOOLS_FILTER.out.vcf
        .map { meta, vcf, tbi -> [meta.id, meta, vcf, tbi] }
        .join(INPUT_CHECK.out.truth.map { meta, truth -> [meta.id, truth] })
        .map { _id, meta, vcf, tbi, truth -> [meta, vcf, tbi, truth] }
    COMPARE_VARIANTS(to_compare)

    versions = versions.mix(
        SAMTOOLS_FAIDX.out.versions,
        BWA_INDEX.out.versions,
        FASTP.out.versions.first(),
        BWA_MEM.out.versions.first(),
        SAMTOOLS_MARKDUP.out.versions.first(),
        BCFTOOLS_CALL.out.versions.first(),
        BCFTOOLS_FILTER.out.versions.first(),
        BCFTOOLS_STATS.out.versions.first(),
        COMPARE_VARIANTS.out.versions.first()
    )

    software_versions = versions
        .unique()
        .collectFile(name: 'software_versions.yml', storeDir: "${params.outdir}/pipeline_info", sort: true)

    qc_files = channel.empty().mix(
        FASTP.out.json.map { _meta, f -> f },
        SAMTOOLS_MARKDUP.out.flagstat.map { _meta, f -> f },
        SAMTOOLS_MARKDUP.out.stats.map { _meta, f -> f },
        BCFTOOLS_STATS.out.stats.map { _meta, f -> f }
    ).collect()

    MULTIQC(qc_files, file("${projectDir}/assets/multiqc_config.yml", checkIfExists: true))

    emit:
    vcf      = BCFTOOLS_FILTER.out.vcf
    bam      = SAMTOOLS_MARKDUP.out.bam
    metrics  = COMPARE_VARIANTS.out.metrics
    report   = MULTIQC.out.report
    versions = software_versions
}
