process SAMTOOLS_FLAGSTAT {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/contig_qc/flagstat", mode: 'copy'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.sample}.flagstat.txt"), emit: stats

    script:
    """
    samtools flagstat ${bam} > ${meta.sample}.flagstat.txt
    """
}
