// Mark PCR and optical duplicates, index the BAM and collect alignment statistics

process SAMTOOLS_MARKDUP {
    tag "${meta.id}"
    label 'process_medium'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.id}.markdup.bam"), path("${meta.id}.markdup.bam.bai"), emit: bam
    tuple val(meta), path("${meta.id}.markdup.stats.txt")                             , emit: markdup_stats
    tuple val(meta), path("${meta.id}.flagstat.txt")                                  , emit: flagstat
    tuple val(meta), path("${meta.id}.samtools_stats.txt")                            , emit: stats
    path "versions.yml"                                                               , emit: versions

    script:
    """
    samtools markdup -@ ${task.cpus} -s -f ${meta.id}.markdup.stats.txt ${bam} ${meta.id}.markdup.bam
    samtools index ${meta.id}.markdup.bam
    samtools flagstat ${meta.id}.markdup.bam > ${meta.id}.flagstat.txt
    samtools stats ${meta.id}.markdup.bam > ${meta.id}.samtools_stats.txt

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/^samtools //')
    END_VERSIONS
    """
}
