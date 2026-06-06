process MINIMAP2 {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/contig_qc/flagstat", mode: 'copy'

    input:
    tuple val(meta), path(reads), path(assembly)

    output:
    tuple val(meta), path("${meta.sample}.bam"), emit: bam

    script:
    def preset = meta.technology == 'hifi' ? 'map-hifi' : 'map-ont'
    """
    minimap2 -ax ${preset} -t ${params.threads} ${assembly} ${reads} \
        | samtools sort -@ ${params.threads} -o ${meta.sample}.bam
    samtools index ${meta.sample}.bam
    """
}
