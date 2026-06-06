rule nanostat:
    input:
        reads = lambda wc: samples.loc[wc.sample, "fastq"]
    output:
        stats = "{outdir}/{sample}/raw_qc/nanostat/nanostat_summary.txt"
    threads: config["threads"]
    shell:
        """
        mkdir -p $(dirname {output.stats})
        NanoStat --fastq {input.reads} --threads {threads} > {output.stats}
        """
