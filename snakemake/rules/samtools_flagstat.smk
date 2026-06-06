rule samtools_flagstat:
    input:
        bam = "{outdir}/{sample}/contig_qc/flagstat/{sample}.bam"
    output:
        stats = "{outdir}/{sample}/contig_qc/flagstat/{sample}.flagstat.txt"
    shell:
        "samtools flagstat {input.bam} > {output.stats}"
