process FLYE {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/assembly", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("flye_out/assembly.fasta"), emit: assembly

    script:
    """
    flye --nano-hq ${reads} \
         --genome-size ${params.flye_genome_size} \
         --threads ${params.threads} \
         --out-dir flye_out
    """
}
