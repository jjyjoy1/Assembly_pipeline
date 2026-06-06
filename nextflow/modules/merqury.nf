process MERQURY {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/contig_qc/merqury", mode: 'copy'

    input:
    tuple val(meta), path(assembly), path(meryl_db)

    output:
    tuple val(meta), path("${meta.sample}.*"), emit: results

    script:
    """
    merqury.sh ${meryl_db} ${assembly} ${meta.sample}
    """
}
