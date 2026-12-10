// Call SNPs and short indels with bcftools mpileup and call, then normalise:
// split multi-allelic records and left-align indels against the reference.

process BCFTOOLS_CALL {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(bam), path(bai)
    path fasta
    path fai

    output:
    tuple val(meta), path("${meta.id}.raw.vcf.gz"), path("${meta.id}.raw.vcf.gz.tbi"), emit: vcf
    path "versions.yml"                                                             , emit: versions

    script:
    """
    bcftools mpileup \\
        --threads ${task.cpus} \\
        --fasta-ref ${fasta} \\
        --min-MQ ${params.min_mapq} \\
        --min-BQ ${params.min_baseq} \\
        --max-depth ${params.max_depth} \\
        --annotate FORMAT/AD,FORMAT/DP,INFO/AD \\
        --output-type u \\
        ${bam} \\
    | bcftools call \\
        --multiallelic-caller \\
        --variants-only \\
        --ploidy ${params.ploidy} \\
        --output-type u \\
    | bcftools norm \\
        --fasta-ref ${fasta} \\
        --multiallelics -any \\
        --output-type z \\
        --output ${meta.id}.raw.vcf.gz

    bcftools index --tbi ${meta.id}.raw.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/^bcftools //')
    END_VERSIONS
    """
}
