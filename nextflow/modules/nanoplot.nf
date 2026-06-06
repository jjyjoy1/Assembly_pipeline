process NANOPLOT {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/raw_qc/nanoplot", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("NanoPlot-report.html"), emit: report
    tuple val(meta), path("*.png"),                emit: plots

    script:
    """
    NanoPlot --fastq ${reads} --threads ${params.threads} --outdir .
    """
}
