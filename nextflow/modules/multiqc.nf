process MULTIQC {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/multiqc", mode: 'copy'

    input:
    tuple val(meta), path(qc_files, stageAs: "qc_input/*")

    output:
    tuple val(meta), path("multiqc_report.html"), emit: report

    script:
    """
    multiqc qc_input/ -o .
    """
}
