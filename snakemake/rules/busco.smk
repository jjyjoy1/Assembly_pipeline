def busco_assembly(wc):
    tech = samples.loc[wc.sample, "technology"]
    if tech == "hifi":
        return f"{wc.outdir}/{wc.sample}/assembly/{wc.sample}.p_ctg.fasta"
    return f"{wc.outdir}/{wc.sample}/polished/{wc.sample}.polished.fasta"


rule busco:
    input:
        assembly = busco_assembly
    output:
        summary = f"{{outdir}}/{{sample}}/contig_qc/busco/busco_output/short_summary.specific.{BUSCO_LINEAGE}.busco_output.txt"
    params:
        outdir  = "{outdir}/{sample}/contig_qc/busco",
        lineage = config["busco_lineage"]
    threads: config["threads"]
    shell:
        """
        mkdir -p {params.outdir}
        busco \
            -i {input.assembly} \
            -o busco_output \
            --out_path {params.outdir} \
            -m genome \
            -l {params.lineage} \
            -c {threads}
        """
