process MEDAKA {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/polished", mode: 'copy'

    input:
    tuple val(meta), path(reads), path(assembly)

    output:
    tuple val(meta), path("${meta.sample}.polished.fasta"), emit: polished

    script:
    """
    medaka_consensus \
        -i ${reads} \
        -d ${assembly} \
        -o medaka_out \
        -t ${params.threads} \
        -m ${params.medaka_model}
    cp medaka_out/consensus.fasta ${meta.sample}.polished.fasta
    """
}
