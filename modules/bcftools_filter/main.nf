// Soft-filter variants: records below the quality or depth thresholds keep their
// line in the VCF but get FILTER = LowQual or LowDepth instead of PASS.

process BCFTOOLS_FILTER {
    tag "${meta.id}"
    label 'process_single'

    input:
    tuple val(meta), path(vcf), path(tbi)

    output:
    tuple val(meta), path("${meta.id}.filtered.vcf.gz"), path("${meta.id}.filtered.vcf.gz.tbi"), emit: vcf
    path "versions.yml"                                                                       , emit: versions

    script:
    """
    bcftools filter \\
        --soft-filter LowQual \\
        --exclude 'QUAL<${params.min_qual}' \\
        --output-type u \\
        ${vcf} \\
    | bcftools filter \\
        --soft-filter LowDepth \\
        --mode + \\
        --exclude 'INFO/DP<${params.min_depth}' \\
        --output-type z \\
        --output ${meta.id}.filtered.vcf.gz

    bcftools index --tbi ${meta.id}.filtered.vcf.gz

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version | head -1 | sed 's/^bcftools //')
    END_VERSIONS
    """
}
