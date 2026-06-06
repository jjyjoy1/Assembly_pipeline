# Genome Assembly Pipeline Design

**Date:** 2026-06-05
**Scope:** Nextflow and Snakemake pipelines for de novo long-read genome assembly (human/mouse), from raw read QC through contig QC.

---

## 1. Overview

Two parallel pipelines — one in Nextflow, one in Snakemake — covering the same biological steps with identical tool choices. Both consume the same samplesheet and params file. The pipelines support two sequencing technologies (PacBio HiFi and Oxford Nanopore) as separate, independent execution paths within a single run. All required tools are assumed pre-installed.

Target organisms: human and mouse (both use `mammalia_odb10` BUSCO lineage).

---

## 2. Repository Structure

```
Assembly_pipeline/
├── samplesheet.csv              # shared input for both pipelines
├── requirements.txt             # all tools with pinned versions
│
├── nextflow/
│   ├── main.nf                  # entry point; routes samples by technology
│   ├── nextflow.config          # executor settings, resource limits
│   ├── params.yaml              # tool parameters
│   └── modules/
│       ├── fastqc.nf
│       ├── nanostat.nf
│       ├── nanoplot.nf
│       ├── hifiasm.nf
│       ├── flye.nf
│       ├── medaka.nf
│       ├── meryl.nf
│       ├── merqury.nf
│       ├── busco.nf
│       ├── quast.nf
│       ├── minimap2.nf
│       ├── samtools_flagstat.nf
│       └── multiqc.nf
│
└── snakemake/
    ├── Snakefile                # entry point; defines all final targets
    ├── params.yaml              # same parameters as Nextflow version
    └── rules/
        ├── fastqc.smk
        ├── nanostat.smk
        ├── nanoplot.smk
        ├── hifiasm.smk
        ├── flye.smk
        ├── medaka.smk
        ├── meryl.smk
        ├── merqury.smk
        ├── busco.smk
        ├── quast.smk
        ├── minimap2.smk
        ├── samtools_flagstat.smk
        └── multiqc.smk
```

---

## 3. Configuration

### samplesheet.csv (shared by both pipelines)

```csv
sample,technology,fastq
HG002,hifi,/data/HG002.hifi.fastq.gz
NA12878,ont,/data/NA12878.ont.fastq.gz
```

- `technology` must be `hifi` or `ont`
- Multiple samples run in parallel; each is an independent execution unit
- Paths must be absolute

### params.yaml (identical content for both pipelines)

```yaml
samplesheet: samplesheet.csv
outdir: results/

# Assembly
flye_genome_size: "3g"                          # "3g" for human, "2.7g" for mouse
hifiasm_opts: ""                                # extra hifiasm flags, empty by default
medaka_model: "r1041_e82_400bps_sup_v5.0.0"   # must match ONT basecaller version

# QC
busco_lineage: "mammalia_odb10"                 # use "vertebrata_odb10" as fallback
threads: 16
```

### Output directory layout

```
results/
└── {sample}/
    ├── raw_qc/        # FastQC, NanoStat, NanoPlot outputs
    ├── assembly/      # hifiasm or Flye FASTA
    ├── polished/      # Medaka output (ONT only)
    ├── meryl_db/      # k-mer database (input to Merqury)
    ├── contig_qc/     # BUSCO, QUAST, Merqury, samtools flagstat
    └── multiqc/       # aggregated HTML report
```

---

## 4. Pipeline Steps

### 4.1 PacBio HiFi Path

```
FASTQ (HiFi)
  │
  ├─► FastQC                      → raw_qc/fastqc/
  │
  ├─► hifiasm                     → assembly/{sample}.p_ctg.fasta
  │     (GFA → FASTA via inline awk; no extra tool required)
  │
  ├─► Meryl (k-mer count on reads) → meryl_db/
  │
  ├─┬► BUSCO                      → contig_qc/busco/
  │ ├─► QUAST                     → contig_qc/quast/
  │ ├─► Merqury                   → contig_qc/merqury/
  │ └─► minimap2 (map-hifi preset)
  │       └─► samtools flagstat   → contig_qc/flagstat/
  │
  └─► MultiQC                     → multiqc/multiqc_report.html
```

### 4.2 ONT Path

```
FASTQ (ONT)
  │
  ├─► FastQC                      → raw_qc/fastqc/
  ├─► NanoStat                    → raw_qc/nanostat/
  ├─► NanoPlot                    → raw_qc/nanoplot/
  │
  ├─► Flye (--nano-hq)            → assembly/{sample}.assembly.fasta
  │     (swap to --nano-raw for older, lower-accuracy data via params)
  │
  ├─► minimap2 (map-ont)          → BAM (input to Medaka only)
  ├─► Medaka                      → polished/{sample}.polished.fasta
  │
  ├─► Meryl (k-mer count on reads) → meryl_db/
  │
  ├─┬► BUSCO                      → contig_qc/busco/
  │ ├─► QUAST                     → contig_qc/quast/
  │ ├─► Merqury                   → contig_qc/merqury/
  │ └─► minimap2 (map-ont)        (maps reads to polished assembly)
  │       └─► samtools flagstat   → contig_qc/flagstat/
  │
  └─► MultiQC                     → multiqc/multiqc_report.html
```

**Notes:**
- Meryl runs on **raw reads** (not the assembly); Merqury then compares the k-mer database against the assembly to produce QV and completeness scores
- The ONT path runs minimap2 twice: once to produce a BAM for Medaka, once post-polishing for flagstat
- MultiQC natively parses FastQC, QUAST, BUSCO, and samtools flagstat; Merqury outputs are included as custom text content

---

## 5. Module & Rule Design

Both pipelines follow the same one-tool-per-file convention. Each module/rule declares its inputs, outputs, and reads parameters from the shared params file.

### Nextflow module pattern

```nextflow
process HIFIASM {
    tag "$meta.sample"
    publishDir "${params.outdir}/${meta.sample}/assembly", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.p_ctg.fasta"), emit: assembly

    script:
    """
    hifiasm -o ${meta.sample} -t ${params.threads} ${params.hifiasm_opts} ${reads}
    awk '/^S/{print ">"\$2; print \$3}' ${meta.sample}.bp.p_ctg.gfa > ${meta.sample}.p_ctg.fasta
    """
}
```

### Snakemake rule pattern

```python
rule hifiasm:
    input:
        reads = lambda wc: samples.loc[wc.sample, "fastq"]
    output:
        assembly = "{outdir}/{sample}/assembly/{sample}.p_ctg.fasta"
    threads: config["threads"]
    shell:
        """
        hifiasm -o {wildcards.sample} -t {threads} {config[hifiasm_opts]} {input.reads}
        awk '/^S/{{print ">"\$2; print \$3}}' {wildcards.sample}.bp.p_ctg.gfa > {output.assembly}
        """
```

### Technology routing

**Nextflow (`main.nf`):**
```nextflow
ch_samples = Channel.fromPath(params.samplesheet)
    | splitCsv(header: true)
    | map { row -> [row, file(row.fastq)] }

ch_hifi = ch_samples.filter { meta, _ -> meta.technology == 'hifi' }
ch_ont  = ch_samples.filter { meta, _ -> meta.technology == 'ont' }
```

**Snakemake (`Snakefile`):**
```python
import pandas as pd

samples = pd.read_csv(config["samplesheet"]).set_index("sample")
hifi_samples = samples[samples.technology == "hifi"].index.tolist()
ont_samples  = samples[samples.technology == "ont"].index.tolist()

rule all:
    input:
        expand("{outdir}/{sample}/multiqc/multiqc_report.html",
               outdir=config["outdir"],
               sample=samples.index)
```

---

## 6. Requirements

```
# Raw QC
fastqc==0.12.1
nanostat==1.6.0
nanoplot==1.42.0

# Assembly
hifiasm==0.19.9
flye==2.9.4

# Polishing
medaka==2.0.1

# K-mer & assembly QC
meryl==1.4.1
merqury==1.3
busco==5.7.1
quast==5.2.0

# Mapping & stats
minimap2==2.28
samtools==1.20

# Aggregation
multiqc==1.25.1

# Pipeline engines
nextflow==24.10.4
snakemake==8.20.6

# Snakemake Python dependency
pandas==2.2.2
```

---

## 7. Design Decisions & Constraints

| Decision | Rationale |
|---|---|
| Separate HiFi / ONT paths, not hybrid | Cleaner logic; hybrid assembly is a separate use case |
| Medaka polishing for ONT only | HiFi reads are already high-accuracy (Q20+); polishing adds little value |
| Meryl runs on raw reads | Merqury requires a read-derived k-mer db to score the assembly; running on the assembly itself is circular |
| `--nano-hq` as default Flye preset | Targets modern Q20+ ONT data; configurable via params for older data |
| MultiQC as final aggregation | Natively parses all selected QC tools; no custom parsing code needed |
| One module/rule per tool | Each file is 20-40 lines; independently readable and testable |
| Shared samplesheet & params | Ensures both pipelines produce identical results from the same inputs |
