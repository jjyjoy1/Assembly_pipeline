process NANOSTAT {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/raw_qc/nanostat", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("nanostat_summary.txt"), emit: stats

    script:
    """
    NanoStat --fastq ${reads} --threads ${params.threads} > nanostat_summary.txt
    """
}
