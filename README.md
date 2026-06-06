# Assembly Pipeline

De novo whole genome assembly pipeline for PacBio HiFi and Oxford Nanopore long-read sequencing data. Available in both **Nextflow** and **Snakemake** implementations covering identical steps: raw read QC → assembly → polishing → contig QC → aggregated report.

Target organisms: human and mouse (configurable for any genome).

---

## Pipeline Overview

```
PacBio HiFi                          Oxford Nanopore
───────────                          ───────────────
FastQC                               FastQC + NanoStat + NanoPlot
   │                                    │
hifiasm → {sample}.p_ctg.fasta       Flye → assembly.fasta
   │                                    │
   │                                 Medaka (polishing)
   │                                    │
   ├── Meryl (k-mer db from reads)    ├── Meryl (k-mer db from reads)
   ├── Merqury (QV + completeness)    ├── Merqury (QV + completeness)
   ├── BUSCO (gene completeness)      ├── BUSCO (gene completeness)
   ├── QUAST (assembly stats)         ├── QUAST (assembly stats)
   └── minimap2 + samtools flagstat   └── minimap2 + samtools flagstat
         │                                  │
         └──────────── MultiQC ─────────────┘
```

---

## Repository Structure

```
Assembly_pipeline/
├── samplesheet.csv              # Sample input template
├── requirements.txt             # All tools with pinned versions
│
├── nextflow/
│   ├── main.nf                  # Entry point
│   ├── nextflow.config          # Resource limits + executor profiles
│   ├── params.yaml              # Tool parameters
│   └── modules/                 # One .nf file per tool (13 modules)
│
└── snakemake/
    ├── Snakefile                # Entry point
    ├── params.yaml              # Tool parameters
    └── rules/                   # One .smk file per tool (13 rules)
```

---

## Requirements

All tools are assumed to be installed and available on `$PATH`. See `requirements.txt` for pinned versions.

| Category       | Tools                                      |
|----------------|--------------------------------------------|
| Raw QC         | FastQC, NanoStat, NanoPlot                 |
| Assembly       | hifiasm (HiFi), Flye (ONT)                 |
| Polishing      | Medaka (ONT only)                          |
| K-mer QC       | Meryl, Merqury                             |
| Assembly QC    | BUSCO, QUAST                               |
| Mapping QC     | minimap2, samtools                         |
| Aggregation    | MultiQC                                    |
| Engines        | Nextflow ≥ 24.10, Snakemake ≥ 8.20        |

Install all tools (conda recommended):

```bash
conda install --file requirements.txt -c bioconda -c conda-forge
```

---

## Configuration

### 1. Samplesheet (`samplesheet.csv`)

Edit the template to point to your FASTQ files. `technology` must be `hifi` or `ont`.

```csv
sample,technology,fastq
HG002,hifi,/data/HG002.hifi.fastq.gz
NA12878,ont,/data/NA12878.ont.fastq.gz
```

Multiple samples are processed in parallel. Both technologies can appear in the same run.

### 2. Parameters (`params.yaml`)

Key parameters to adjust before running:

| Parameter          | Default                              | Notes                                      |
|--------------------|--------------------------------------|--------------------------------------------|
| `samplesheet`      | `samplesheet.csv`                    | Path to your samplesheet                   |
| `outdir`           | `results`                            | Output directory                           |
| `flye_genome_size` | `3g`                                 | Set `2.7g` for mouse                       |
| `busco_lineage`    | `mammalia_odb10`                     | Use `vertebrata_odb10` as broader fallback |
| `medaka_model`     | `r1041_e82_400bps_sup_v5.0.0`        | Must match your ONT basecaller version     |
| `threads`          | `16`                                 | CPU threads per process                    |

---

## Running — Nextflow

```bash
cd nextflow

# Local execution
nextflow run main.nf -params-file params.yaml -profile local

# SLURM cluster
nextflow run main.nf -params-file params.yaml -profile slurm

# AWS Batch
nextflow run main.nf -params-file params.yaml -profile aws

# Override samplesheet or outdir at the command line
nextflow run main.nf -params-file params.yaml \
    --samplesheet /path/to/my_samples.csv \
    --outdir /scratch/results
```

Dry-run to preview the workflow DAG without executing:

```bash
nextflow run main.nf -params-file params.yaml -dry-run
```

---

## Running — Snakemake

```bash
cd snakemake

# Local execution (16 cores)
snakemake --configfile params.yaml --cores 16

# SLURM cluster
snakemake --configfile params.yaml --executor slurm \
    --default-resources slurm_partition=normal mem_mb=65536

# Dry-run to preview jobs
snakemake --configfile params.yaml --cores 16 --dry-run

# Override parameters at the command line
snakemake --configfile params.yaml --cores 16 \
    --config samplesheet=/path/to/my_samples.csv outdir=/scratch/results
```

---

## Output Structure

```
results/
└── {sample}/
    ├── raw_qc/
    │   ├── fastqc/          # FastQC HTML + zip
    │   ├── nanostat/        # NanoStat summary (ONT only)
    │   └── nanoplot/        # NanoPlot HTML + plots (ONT only)
    ├── assembly/
    │   └── {sample}.p_ctg.fasta     # hifiasm primary contigs (HiFi)
    │   └── flye_out/assembly.fasta  # Flye assembly (ONT)
    ├── polished/
    │   └── {sample}.polished.fasta  # Medaka-polished assembly (ONT only)
    ├── meryl_db/
    │   └── {sample}.meryl           # K-mer database (input to Merqury)
    ├── contig_qc/
    │   ├── busco/           # BUSCO gene completeness
    │   ├── quast/           # QUAST assembly statistics
    │   ├── merqury/         # QV score + k-mer completeness
    │   └── flagstat/        # minimap2 BAM + samtools flagstat
    └── multiqc/
        └── multiqc_report.html      # Aggregated QC report
```

---

## Notes

- **HiFi reads** are not polished — HiFi (Q20+) accuracy makes polishing unnecessary.
- **ONT reads** are polished with Medaka after Flye assembly. Set `medaka_model` to match your basecaller version exactly (check `medaka tools list_models`).
- **Meryl** counts k-mers from raw reads (not the assembly). Merqury uses this database to compute a QV score and completeness estimate for the assembly.
- **BUSCO lineage**: `mammalia_odb10` works for both human and mouse. Swap to `vertebrata_odb10` if BUSCO cannot find the lineage database locally.
- **Flye genome size**: use `3g` for human, `2.7g` for mouse. This affects memory allocation, not accuracy.
