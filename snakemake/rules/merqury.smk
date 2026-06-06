def merqury_assembly(wc):
    tech = samples.loc[wc.sample, "technology"]
    if tech == "hifi":
        return f"{wc.outdir}/{wc.sample}/assembly/{wc.sample}.p_ctg.fasta"
    return f"{wc.outdir}/{wc.sample}/polished/{wc.sample}.polished.fasta"


rule merqury:
    input:
        assembly = merqury_assembly,
        meryl_db = "{outdir}/{sample}/meryl_db/{sample}.meryl"
    output:
        qv = "{outdir}/{sample}/contig_qc/merqury/{sample}.qv"
    params:
        outdir = "{outdir}/{sample}/contig_qc/merqury"
    shell:
        """
        mkdir -p {params.outdir}
        cd {params.outdir}
        merqury.sh \
            $OLDPWD/{input.meryl_db} \
            $OLDPWD/{input.assembly} \
            {wildcards.sample}
        """
