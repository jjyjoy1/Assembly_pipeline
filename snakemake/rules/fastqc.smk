rule fastqc:
    input:
        reads = lambda wc: samples.loc[wc.sample, "fastq"]
    output:
        html = "{outdir}/{sample}/raw_qc/fastqc/{sample}_fastqc.html",
        zip  = "{outdir}/{sample}/raw_qc/fastqc/{sample}_fastqc.zip"
    params:
        outdir = "{outdir}/{sample}/raw_qc/fastqc"
    threads: config["threads"]
    shell:
        """
        mkdir -p {params.outdir}
        fastqc --threads {threads} {input.reads} --outdir {params.outdir}
        html=$(ls {params.outdir}/*_fastqc.html | head -1)
        zip=$(ls {params.outdir}/*_fastqc.zip | head -1)
        mv "$html" {output.html}
        mv "$zip"  {output.zip}
        """
