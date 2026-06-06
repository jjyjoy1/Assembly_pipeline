rule multiqc:
    input:
        lambda wc: multiqc_inputs(wc.sample)
    output:
        report = "{outdir}/{sample}/multiqc/multiqc_report.html"
    params:
        outdir    = "{outdir}/{sample}/multiqc",
        input_dir = "{outdir}/{sample}"
    shell:
        """
        mkdir -p {params.outdir}
        multiqc {params.input_dir} \
            --ignore {params.outdir} \
            -o {params.outdir}
        """
