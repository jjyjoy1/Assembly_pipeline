process MERYL {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/meryl_db", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.sample}.meryl"), emit: db

    script:
    """
    meryl count k=21 ${reads} output ${meta.sample}.meryl
    """
}
