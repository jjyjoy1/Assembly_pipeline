rule meryl:
    input:
        reads = lambda wc: samples.loc[wc.sample, "fastq"]
    output:
        db = directory("{outdir}/{sample}/meryl_db/{sample}.meryl")
    threads: config["threads"]
    shell:
        """
        mkdir -p $(dirname {output.db})
        meryl count k=21 {input.reads} output {output.db}
        """
