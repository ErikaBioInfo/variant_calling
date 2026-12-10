// Collect QC reports from all steps into one HTML report

process MULTIQC {
    label 'process_single'

    input:
    path qc_files, stageAs: 'qc/*'
    path config

    output:
    path "multiqc_report.html", emit: report
    path "multiqc_report_data", emit: data
    path "versions.yml"       , emit: versions

    script:
    """
    multiqc --force --config ${config} --filename multiqc_report.html qc/

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        multiqc: \$(multiqc --version | sed 's/^multiqc, version //')
    END_VERSIONS
    """
}
