def minimap2_assembly(wc):
    tech = samples.loc[wc.sample, "technology"]
    if tech == "hifi":
        return f"{wc.outdir}/{wc.sample}/assembly/{wc.sample}.p_ctg.fasta"
    return f"{wc.outdir}/{wc.sample}/polished/{wc.sample}.polished.fasta"


rule minimap2:
    input:
        reads    = lambda wc: samples.loc[wc.sample, "fastq"],
        assembly = minimap2_assembly
    output:
        bam = "{outdir}/{sample}/contig_qc/flagstat/{sample}.bam"
    params:
        preset = lambda wc: "map-hifi" if samples.loc[wc.sample, "technology"] == "hifi" else "map-ont"
    threads: config["threads"]
    shell:
        """
        mkdir -p $(dirname {output.bam})
        minimap2 -ax {params.preset} -t {threads} {input.assembly} {input.reads} \
            | samtools sort -@ {threads} -o {output.bam}
        samtools index {output.bam}
        """
