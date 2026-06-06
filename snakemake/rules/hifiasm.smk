rule hifiasm:
    input:
        reads = lambda wc: samples.loc[wc.sample, "fastq"]
    output:
        assembly = "{outdir}/{sample}/assembly/{sample}.p_ctg.fasta"
    params:
        prefix = "{outdir}/{sample}/assembly/{sample}",
        opts   = config.get("hifiasm_opts", "")
    threads: config["threads"]
    shell:
        """
        mkdir -p $(dirname {output.assembly})
        hifiasm -o {params.prefix} -t {threads} {params.opts} {input.reads}
        awk '/^S/{{print ">"\$2; print \$3}}' \
            {params.prefix}.bp.p_ctg.gfa > {output.assembly}
        """
