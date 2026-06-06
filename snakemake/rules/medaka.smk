rule medaka:
    input:
        reads    = lambda wc: samples.loc[wc.sample, "fastq"],
        assembly = "{outdir}/{sample}/assembly/flye_out/assembly.fasta"
    output:
        polished = "{outdir}/{sample}/polished/{sample}.polished.fasta"
    params:
        tmpdir = "{outdir}/{sample}/polished/medaka_tmp",
        model  = config["medaka_model"]
    threads: config["threads"]
    shell:
        """
        mkdir -p {params.tmpdir}
        medaka_consensus \
            -i {input.reads} \
            -d {input.assembly} \
            -o {params.tmpdir} \
            -t {threads} \
            -m {params.model}
        cp {params.tmpdir}/consensus.fasta {output.polished}
        """
