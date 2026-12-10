// Build the BWA index for the reference genome

process BWA_INDEX {
    tag "${fasta.simpleName}"
    label 'process_low'

    input:
    path fasta

    output:
    path "bwa_index", emit: index
    path "versions.yml", emit: versions

    script:
    """
    mkdir bwa_index
    bwa index -p bwa_index/${fasta.simpleName} ${fasta}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bwa: \$(bwa 2>&1 | sed -n 's/^Version: //p')
    END_VERSIONS
    """
}
