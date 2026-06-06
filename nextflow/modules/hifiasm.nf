process HIFIASM {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/assembly", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.sample}.p_ctg.fasta"), emit: assembly

    script:
    """
    hifiasm -o ${meta.sample} -t ${params.threads} ${params.hifiasm_opts} ${reads}
    awk '/^S/{print ">"\$2; print \$3}' ${meta.sample}.bp.p_ctg.gfa \
        > ${meta.sample}.p_ctg.fasta
    """
}
