rule nanoplot:
    input:
        reads = lambda wc: samples.loc[wc.sample, "fastq"]
    output:
        report = "{outdir}/{sample}/raw_qc/nanoplot/NanoPlot-report.html"
    params:
        outdir = "{outdir}/{sample}/raw_qc/nanoplot"
    threads: config["threads"]
    shell:
        """
        mkdir -p {params.outdir}
        NanoPlot --fastq {input.reads} --threads {threads} --outdir {params.outdir}
        """
