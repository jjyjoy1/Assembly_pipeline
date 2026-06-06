process FASTQC {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/raw_qc/fastqc", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.html"), emit: html
    tuple val(meta), path("*.zip"),  emit: zip

    script:
    """
    fastqc --threads ${params.threads} --outdir . ${reads}
    """
}
