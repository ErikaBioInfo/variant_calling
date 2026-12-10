#!/usr/bin/env nextflow
/*
 * Short-read variant calling pipeline
 *
 * Paired-end Illumina reads -> fastp -> BWA-MEM -> samtools markdup
 * -> bcftools mpileup/call/norm -> soft filters -> optional truth-set validation
 * -> MultiQC report
 */

nextflow.enable.dsl = 2

include { VARIANT_CALLING } from './workflows/variant_calling.nf'

workflow {
    if (!params.input) {
        error "Missing required parameter: --input (samplesheet CSV)"
    }
    if (!params.fasta) {
        error "Missing required parameter: --fasta (reference genome FASTA)"
    }

    log.info """
    variant_calling
    ===============
    input  : ${params.input}
    fasta  : ${params.fasta}
    outdir : ${params.outdir}
    ploidy : ${params.ploidy}
    """.stripIndent()

    VARIANT_CALLING(
        params.input,
        file(params.fasta, checkIfExists: true)
    )
}
