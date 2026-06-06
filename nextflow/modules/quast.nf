process QUAST {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/contig_qc/quast", mode: 'copy'

    input:
    tuple val(meta), path(assembly)

    output:
    tuple val(meta), path("quast_output"), emit: results

    script:
    """
    quast.py ${assembly} -o quast_output --threads ${params.threads}
    """
}
