// Index the reference FASTA, needed by bcftools mpileup and norm

process SAMTOOLS_FAIDX {
    tag "${fasta.simpleName}"
    label 'process_single'

    input:
    path fasta

    output:
    path "${fasta}.fai", emit: fai
    path "versions.yml", emit: versions

    script:
    """
    samtools faidx ${fasta}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        samtools: \$(samtools --version | head -1 | sed 's/^samtools //')
    END_VERSIONS
    """
}
