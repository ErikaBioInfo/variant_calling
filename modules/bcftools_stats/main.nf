// Summary statistics for the filtered calls (only PASS records), read by MultiQC

process BCFTOOLS_STATS {
    tag "${meta.id}"
    label 'process_single'

    input:
    tuple val(meta), path(vcf), path(tbi)
    path fasta

    output:
    tuple val(meta), path("${meta.id}.bcftools_stats.txt"), emit: stats
    path "versions.yml"                                  , emit: versions

    script:
    """
    bcftools stats --apply-filters PASS --fasta-ref ${fasta} ${vcf} > ${meta.id}.bcftools_stats.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/^bcftools //')
    END_VERSIONS
    """
}
