// Compare PASS calls with a truth VCF and report precision, recall and F1.
// Runs only for samples that have a truth_vcf in the samplesheet.

process COMPARE_VARIANTS {
    tag "${meta.id}"
    label 'process_single'

    input:
    tuple val(meta), path(vcf), path(tbi), path(truth)

    output:
    tuple val(meta), path("${meta.id}.metrics.json")   , emit: metrics
    tuple val(meta), path("${meta.id}.discordant.tsv") , emit: discordant
    path "versions.yml"                                , emit: versions

    script:
    def min_recall    = params.min_recall    != null ? "--min-recall ${params.min_recall}" : ''
    def min_precision = params.min_precision != null ? "--min-precision ${params.min_precision}" : ''
    """
    compare_variants.py \\
        --truth ${truth} \\
        --calls ${vcf} \\
        --sample ${meta.id} \\
        --prefix ${meta.id} \\
        ${min_recall} ${min_precision}

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        python: \$(python3 --version | sed 's/^Python //')
    END_VERSIONS
    """
}
