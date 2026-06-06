process BUSCO {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/contig_qc/busco", mode: 'copy'

    input:
    tuple val(meta), path(assembly)

    output:
    tuple val(meta), path("busco_output"), emit: results

    script:
    """
    busco \
        -i ${assembly} \
        -o busco_output \
        -m genome \
        -l ${params.busco_lineage} \
        -c ${params.threads}
    """
}
