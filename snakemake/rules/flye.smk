rule flye:
    input:
        reads = lambda wc: samples.loc[wc.sample, "fastq"]
    output:
        assembly = "{outdir}/{sample}/assembly/flye_out/assembly.fasta"
    params:
        outdir      = "{outdir}/{sample}/assembly/flye_out",
        genome_size = config["flye_genome_size"]
    threads: config["threads"]
    shell:
        """
        flye --nano-hq {input.reads} \
             --genome-size {params.genome_size} \
             --threads {threads} \
             --out-dir {params.outdir}
        """
