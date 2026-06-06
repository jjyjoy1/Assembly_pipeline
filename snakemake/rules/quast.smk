def quast_assembly(wc):
    tech = samples.loc[wc.sample, "technology"]
    if tech == "hifi":
        return f"{wc.outdir}/{wc.sample}/assembly/{wc.sample}.p_ctg.fasta"
    return f"{wc.outdir}/{wc.sample}/polished/{wc.sample}.polished.fasta"


rule quast:
    input:
        assembly = quast_assembly
    output:
        report = "{outdir}/{sample}/contig_qc/quast/quast_output/report.tsv"
    params:
        outdir = "{outdir}/{sample}/contig_qc/quast/quast_output"
    threads: config["threads"]
    shell:
        """
        quast.py {input.assembly} -o {params.outdir} --threads {threads}
        """
