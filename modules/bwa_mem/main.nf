// Align paired-end reads with BWA-MEM and prepare them for duplicate marking:
// collate by read name, add mate tags with fixmate, then sort by coordinate.

process BWA_MEM {
    tag "${meta.id}"
    label 'process_high'

    input:
    tuple val(meta), path(reads)
    path index

    output:
    tuple val(meta), path("${meta.id}.sorted.bam"), emit: bam
    path "versions.yml"                          , emit: versions

    script:
    def read_group = "@RG\\tID:${meta.id}\\tSM:${meta.id}\\tPL:ILLUMINA"
    """
    INDEX=\$(find -L ${index}/ -name "*.amb" | sed 's/\\.amb\$//')

    bwa mem \\
        -t ${task.cpus} \\
        -R '${read_group}' \\
        \$INDEX \\
        ${reads[0]} ${reads[1]} \\
    | samtools collate -O -u - \\
    | samtools fixmate -m -u - - \\
    | samtools sort -@ ${task.cpus} -o ${meta.id}.sorted.bam -

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwa: \$(bwa 2>&1 | sed -n 's/^Version: //p')
        samtools: \$(samtools --version | head -1 | sed 's/^samtools //')
    END_VERSIONS
    """
}
