# Genome Assembly Pipeline Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** Build a modular Nextflow pipeline and a parallel Snakemake pipeline covering PacBio HiFi and Oxford Nanopore genome assembly, from raw read QC through contig QC and report aggregation.

**Architecture:** Two separate pipelines sharing identical biological logic — 13 modules (Nextflow) and 13 rules (Snakemake), one file per tool, routed by technology (`hifi`/`ont`) at runtime from a shared samplesheet CSV and params YAML. Processes shared across both technologies are aliased in Nextflow DSL2 to allow separate invocations per path.

**Tech Stack:** Nextflow DSL2 (24.10.4), Snakemake 8 (8.20.6), Python/pandas (Snakemake samplesheet parsing), FastQC, NanoStat, NanoPlot, hifiasm, Flye, Medaka, Meryl, Merqury, BUSCO, QUAST, minimap2, samtools, MultiQC.

---

## File Map

```
Assembly_pipeline/
├── samplesheet.csv
├── requirements.txt
├── test/
│   ├── samplesheet.csv
│   └── data/
│       ├── test.hifi.fastq.gz
│       └── test.ont.fastq.gz
├── nextflow/
│   ├── main.nf
│   ├── nextflow.config
│   ├── params.yaml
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
└── snakemake/
    ├── Snakefile
    ├── params.yaml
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

### Task 1: Project Scaffold

**Files:**
- Create: `requirements.txt`
- Create: `samplesheet.csv`
- Create: `nextflow/modules/` (directory)
- Create: `snakemake/rules/` (directory)

- [ ] **Step 1: Create directory structure**

```bash
mkdir -p nextflow/modules snakemake/rules
```

- [ ] **Step 2: Write requirements.txt**

Create `requirements.txt`:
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

- [ ] **Step 3: Write samplesheet.csv template**

Create `samplesheet.csv`:
```csv
sample,technology,fastq
SAMPLE1,hifi,/path/to/sample1.hifi.fastq.gz
SAMPLE2,ont,/path/to/sample2.ont.fastq.gz
```

- [ ] **Step 4: Commit**

```bash
git init
git add requirements.txt samplesheet.csv nextflow/ snakemake/
git commit -m "feat: initialize project scaffold with directory structure and requirements"
```

---

### Task 2: Create Synthetic Test Data

**Files:**
- Create: `test/data/test.hifi.fastq.gz`
- Create: `test/data/test.ont.fastq.gz`
- Create: `test/samplesheet.csv`

- [ ] **Step 1: Create test directory**

```bash
mkdir -p test/data
```

- [ ] **Step 2: Generate minimal HiFi FASTQ (10 reads × 5000 bp)**

```bash
python3 - <<'EOF'
import gzip, random
reads = []
for i in range(10):
    seq  = ''.join(random.choices('ACGT', k=5000))
    qual = 'I' * 5000
    reads.append(f"@hifi_read_{i}\n{seq}\n+\n{qual}\n")
with gzip.open('test/data/test.hifi.fastq.gz', 'wt') as f:
    f.write(''.join(reads))
print("HiFi FASTQ written")
EOF
```

Expected output: `HiFi FASTQ written`

- [ ] **Step 3: Generate minimal ONT FASTQ (10 reads, variable length)**

```bash
python3 - <<'EOF'
import gzip, random
reads = []
for i in range(10):
    length = random.randint(5000, 20000)
    seq    = ''.join(random.choices('ACGT', k=length))
    qual   = ''.join(random.choices('!"#$%&\'()*+,-./0123456789', k=length))
    reads.append(f"@ont_read_{i}\n{seq}\n+\n{qual}\n")
with gzip.open('test/data/test.ont.fastq.gz', 'wt') as f:
    f.write(''.join(reads))
print("ONT FASTQ written")
EOF
```

Expected output: `ONT FASTQ written`

- [ ] **Step 4: Write test samplesheet**

Create `test/samplesheet.csv` (use absolute paths):
```csv
sample,technology,fastq
TEST_HIFI,hifi,/absolute/path/to/Assembly_pipeline/test/data/test.hifi.fastq.gz
TEST_ONT,ont,/absolute/path/to/Assembly_pipeline/test/data/test.ont.fastq.gz
```

Replace `/absolute/path/to/Assembly_pipeline` with the actual path from `pwd`.

- [ ] **Step 5: Verify test files**

```bash
zcat test/data/test.hifi.fastq.gz | wc -l
zcat test/data/test.ont.fastq.gz | wc -l
```

Expected: `40` for each (10 reads × 4 lines per FASTQ record).

- [ ] **Step 6: Commit**

```bash
git add test/
git commit -m "test: add synthetic FASTQ test data for pipeline dry-run validation"
```

---

### Task 3: Nextflow Config and Params

**Files:**
- Create: `nextflow/nextflow.config`
- Create: `nextflow/params.yaml`

- [ ] **Step 1: Write nextflow.config**

Create `nextflow/nextflow.config`:
```groovy
manifest {
    name        = 'Assembly_pipeline'
    description = 'De novo long-read genome assembly: PacBio HiFi and Oxford Nanopore'
    version     = '1.0.0'
}

params {
    samplesheet      = 'samplesheet.csv'
    outdir           = 'results'
    flye_genome_size = '3g'
    hifiasm_opts     = ''
    medaka_model     = 'r1041_e82_400bps_sup_v5.0.0'
    busco_lineage    = 'mammalia_odb10'
    threads          = 16
}

process {
    errorStrategy = 'finish'

    withName: 'HIFIASM|FLYE|MEDAKA|BUSCO.*' {
        cpus   = { params.threads }
        memory = '64 GB'
        time   = '72h'
    }
    withName: 'FASTQC|NANOSTAT|NANOPLOT|QUAST.*|MERYL.*|MERQURY.*|MINIMAP2.*|FLAGSTAT.*|MULTIQC.*' {
        cpus   = { params.threads }
        memory = '16 GB'
        time   = '4h'
    }
}

profiles {
    local {
        process.executor = 'local'
    }
    slurm {
        process.executor = 'slurm'
        process.queue    = 'normal'
    }
    aws {
        process.executor = 'awsbatch'
        process.queue    = 'default'
        aws.region       = 'us-east-1'
    }
}
```

- [ ] **Step 2: Write params.yaml**

Create `nextflow/params.yaml`:
```yaml
samplesheet: "samplesheet.csv"
outdir: "results"
flye_genome_size: "3g"
hifiasm_opts: ""
medaka_model: "r1041_e82_400bps_sup_v5.0.0"
busco_lineage: "mammalia_odb10"
threads: 16
```

- [ ] **Step 3: Validate config parses**

```bash
cd nextflow && nextflow config -profile local 2>&1 | head -40
```

Expected: config block printed with no errors. Return to root: `cd ..`

- [ ] **Step 4: Commit**

```bash
git add nextflow/nextflow.config nextflow/params.yaml
git commit -m "feat: add Nextflow config with local/slurm/aws profiles and params"
```

---

### Task 4: Nextflow Raw QC Modules

**Files:**
- Create: `nextflow/modules/fastqc.nf`
- Create: `nextflow/modules/nanostat.nf`
- Create: `nextflow/modules/nanoplot.nf`

- [ ] **Step 1: Write fastqc.nf**

FastQC names outputs after the input file stem; glob `*.html` and `*.zip` capture them regardless of input name.

Create `nextflow/modules/fastqc.nf`:
```nextflow
process FASTQC {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/raw_qc/fastqc", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("*.html"), emit: html
    tuple val(meta), path("*.zip"),  emit: zip

    script:
    """
    fastqc --threads ${params.threads} --outdir . ${reads}
    """
}
```

- [ ] **Step 2: Write nanostat.nf**

Create `nextflow/modules/nanostat.nf`:
```nextflow
process NANOSTAT {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/raw_qc/nanostat", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("nanostat_summary.txt"), emit: stats

    script:
    """
    NanoStat --fastq ${reads} --threads ${params.threads} > nanostat_summary.txt
    """
}
```

- [ ] **Step 3: Write nanoplot.nf**

Create `nextflow/modules/nanoplot.nf`:
```nextflow
process NANOPLOT {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/raw_qc/nanoplot", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("NanoPlot-report.html"), emit: report
    tuple val(meta), path("*.png"),                emit: plots

    script:
    """
    NanoPlot --fastq ${reads} --threads ${params.threads} --outdir .
    """
}
```

- [ ] **Step 4: Commit**

```bash
git add nextflow/modules/fastqc.nf nextflow/modules/nanostat.nf nextflow/modules/nanoplot.nf
git commit -m "feat: add Nextflow raw QC modules (FastQC, NanoStat, NanoPlot)"
```

---

### Task 5: Nextflow HiFi Assembly Module

**Files:**
- Create: `nextflow/modules/hifiasm.nf`

- [ ] **Step 1: Write hifiasm.nf**

hifiasm outputs a GFA; a one-line awk converts the primary contig path to FASTA.

Create `nextflow/modules/hifiasm.nf`:
```nextflow
process HIFIASM {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/assembly", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.sample}.p_ctg.fasta"), emit: assembly

    script:
    """
    hifiasm -o ${meta.sample} -t ${params.threads} ${params.hifiasm_opts} ${reads}
    awk '/^S/{print ">"\$2; print \$3}' ${meta.sample}.bp.p_ctg.gfa \
        > ${meta.sample}.p_ctg.fasta
    """
}
```

- [ ] **Step 2: Commit**

```bash
git add nextflow/modules/hifiasm.nf
git commit -m "feat: add Nextflow hifiasm assembly module"
```

---

### Task 6: Nextflow ONT Assembly and Polishing Modules

**Files:**
- Create: `nextflow/modules/flye.nf`
- Create: `nextflow/modules/medaka.nf`

- [ ] **Step 1: Write flye.nf**

Flye writes all output to a directory; we capture `assembly.fasta` from within it.

Create `nextflow/modules/flye.nf`:
```nextflow
process FLYE {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/assembly", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("flye_out/assembly.fasta"), emit: assembly

    script:
    """
    flye --nano-hq ${reads} \
         --genome-size ${params.flye_genome_size} \
         --threads ${params.threads} \
         --out-dir flye_out
    """
}
```

- [ ] **Step 2: Write medaka.nf**

`medaka_consensus` handles read alignment internally; no separate minimap2 step is needed for polishing.

Create `nextflow/modules/medaka.nf`:
```nextflow
process MEDAKA {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/polished", mode: 'copy'

    input:
    tuple val(meta), path(reads), path(assembly)

    output:
    tuple val(meta), path("${meta.sample}.polished.fasta"), emit: polished

    script:
    """
    medaka_consensus \
        -i ${reads} \
        -d ${assembly} \
        -o medaka_out \
        -t ${params.threads} \
        -m ${params.medaka_model}
    cp medaka_out/consensus.fasta ${meta.sample}.polished.fasta
    """
}
```

- [ ] **Step 3: Commit**

```bash
git add nextflow/modules/flye.nf nextflow/modules/medaka.nf
git commit -m "feat: add Nextflow ONT assembly (Flye) and polishing (Medaka) modules"
```

---

### Task 7: Nextflow K-mer QC Modules

**Files:**
- Create: `nextflow/modules/meryl.nf`
- Create: `nextflow/modules/merqury.nf`

- [ ] **Step 1: Write meryl.nf**

Meryl counts k-mers from **raw reads** (not the assembly). The resulting database is consumed by Merqury.

Create `nextflow/modules/meryl.nf`:
```nextflow
process MERYL {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/meryl_db", mode: 'copy'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.sample}.meryl"), emit: db

    script:
    """
    meryl count k=21 ${reads} output ${meta.sample}.meryl
    """
}
```

- [ ] **Step 2: Write merqury.nf**

Input tuple carries three elements: meta, assembly path, meryl database path.

Create `nextflow/modules/merqury.nf`:
```nextflow
process MERQURY {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/contig_qc/merqury", mode: 'copy'

    input:
    tuple val(meta), path(assembly), path(meryl_db)

    output:
    tuple val(meta), path("${meta.sample}.*"), emit: results

    script:
    """
    merqury.sh ${meryl_db} ${assembly} ${meta.sample}
    """
}
```

- [ ] **Step 3: Commit**

```bash
git add nextflow/modules/meryl.nf nextflow/modules/merqury.nf
git commit -m "feat: add Nextflow k-mer QC modules (Meryl, Merqury)"
```

---

### Task 8: Nextflow Contig QC Modules

**Files:**
- Create: `nextflow/modules/busco.nf`
- Create: `nextflow/modules/quast.nf`

- [ ] **Step 1: Write busco.nf**

Create `nextflow/modules/busco.nf`:
```nextflow
process BUSCO {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/contig_qc/busco", mode: 'copy'

    input:
    tuple val(meta), path(assembly)

    output:
    tuple val(meta), path("busco_output"), emit: results

    script:
    """
    busco \
        -i ${assembly} \
        -o busco_output \
        -m genome \
        -l ${params.busco_lineage} \
        -c ${params.threads}
    """
}
```

- [ ] **Step 2: Write quast.nf**

Create `nextflow/modules/quast.nf`:
```nextflow
process QUAST {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/contig_qc/quast", mode: 'copy'

    input:
    tuple val(meta), path(assembly)

    output:
    tuple val(meta), path("quast_output"), emit: results

    script:
    """
    quast.py ${assembly} -o quast_output --threads ${params.threads}
    """
}
```

- [ ] **Step 3: Commit**

```bash
git add nextflow/modules/busco.nf nextflow/modules/quast.nf
git commit -m "feat: add Nextflow contig QC modules (BUSCO, QUAST)"
```

---

### Task 9: Nextflow Mapping QC Modules

**Files:**
- Create: `nextflow/modules/minimap2.nf`
- Create: `nextflow/modules/samtools_flagstat.nf`

- [ ] **Step 1: Write minimap2.nf**

The preset (`map-hifi` vs `map-ont`) is derived from `meta.technology` inside the process script block.

Create `nextflow/modules/minimap2.nf`:
```nextflow
process MINIMAP2 {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/contig_qc/flagstat", mode: 'copy'

    input:
    tuple val(meta), path(reads), path(assembly)

    output:
    tuple val(meta), path("${meta.sample}.bam"), emit: bam

    script:
    def preset = meta.technology == 'hifi' ? 'map-hifi' : 'map-ont'
    """
    minimap2 -ax ${preset} -t ${params.threads} ${assembly} ${reads} \
        | samtools sort -@ ${params.threads} -o ${meta.sample}.bam
    samtools index ${meta.sample}.bam
    """
}
```

- [ ] **Step 2: Write samtools_flagstat.nf**

Create `nextflow/modules/samtools_flagstat.nf`:
```nextflow
process SAMTOOLS_FLAGSTAT {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/contig_qc/flagstat", mode: 'copy'

    input:
    tuple val(meta), path(bam)

    output:
    tuple val(meta), path("${meta.sample}.flagstat.txt"), emit: stats

    script:
    """
    samtools flagstat ${bam} > ${meta.sample}.flagstat.txt
    """
}
```

- [ ] **Step 3: Commit**

```bash
git add nextflow/modules/minimap2.nf nextflow/modules/samtools_flagstat.nf
git commit -m "feat: add Nextflow mapping QC modules (minimap2, samtools flagstat)"
```

---

### Task 10: Nextflow MultiQC Module

**Files:**
- Create: `nextflow/modules/multiqc.nf`

- [ ] **Step 1: Write multiqc.nf**

All QC output paths are staged under `qc_input/`. MultiQC auto-detects FastQC zips, QUAST reports, BUSCO short summaries, and flagstat files within that directory.

Create `nextflow/modules/multiqc.nf`:
```nextflow
process MULTIQC {
    tag "${meta.sample}"
    publishDir "${params.outdir}/${meta.sample}/multiqc", mode: 'copy'

    input:
    tuple val(meta), path(qc_files, stageAs: "qc_input/*")

    output:
    tuple val(meta), path("multiqc_report.html"), emit: report

    script:
    """
    multiqc qc_input/ -o .
    """
}
```

- [ ] **Step 2: Commit**

```bash
git add nextflow/modules/multiqc.nf
git commit -m "feat: add Nextflow MultiQC aggregation module"
```

---

### Task 11: Nextflow Main Entry Point

**Files:**
- Create: `nextflow/main.nf`

- [ ] **Step 1: Write main.nf**

Processes used in both technology paths are aliased (e.g., `MERYL as MERYL_HIFI`) to allow separate channel invocations. `FASTQC` runs on all samples at once; downstream joins with technology-specific outputs naturally filter to the correct subset.

Create `nextflow/main.nf`:
```nextflow
#!/usr/bin/env nextflow
nextflow.enable.dsl=2

include { FASTQC                               } from './modules/fastqc'
include { NANOSTAT                             } from './modules/nanostat'
include { NANOPLOT                             } from './modules/nanoplot'
include { HIFIASM                              } from './modules/hifiasm'
include { FLYE                                 } from './modules/flye'
include { MEDAKA                               } from './modules/medaka'
include { MERYL             as MERYL_HIFI      } from './modules/meryl'
include { MERYL             as MERYL_ONT       } from './modules/meryl'
include { MERQURY           as MERQURY_HIFI    } from './modules/merqury'
include { MERQURY           as MERQURY_ONT     } from './modules/merqury'
include { BUSCO             as BUSCO_HIFI      } from './modules/busco'
include { BUSCO             as BUSCO_ONT       } from './modules/busco'
include { QUAST             as QUAST_HIFI      } from './modules/quast'
include { QUAST             as QUAST_ONT       } from './modules/quast'
include { MINIMAP2          as MINIMAP2_HIFI   } from './modules/minimap2'
include { MINIMAP2          as MINIMAP2_ONT    } from './modules/minimap2'
include { SAMTOOLS_FLAGSTAT as FLAGSTAT_HIFI   } from './modules/samtools_flagstat'
include { SAMTOOLS_FLAGSTAT as FLAGSTAT_ONT    } from './modules/samtools_flagstat'
include { MULTIQC           as MULTIQC_HIFI    } from './modules/multiqc'
include { MULTIQC           as MULTIQC_ONT     } from './modules/multiqc'

workflow {
    // Parse samplesheet → [meta, reads]
    // meta is [sample: ..., technology: ...] — does not include the fastq path
    ch_samples = Channel.fromPath(params.samplesheet)
        | splitCsv(header: true)
        | map { row ->
            def meta = [sample: row.sample, technology: row.technology]
            [ meta, file(row.fastq) ]
          }

    ch_hifi = ch_samples.filter { meta, _reads -> meta.technology == 'hifi' }
    ch_ont  = ch_samples.filter { meta, _reads -> meta.technology == 'ont'  }

    // ── Raw QC ──────────────────────────────────────────────────────────
    // FASTQC runs on all samples; join with tech-specific outputs
    // below will naturally filter to the matching technology subset.
    FASTQC(ch_samples)
    NANOSTAT(ch_ont)
    NANOPLOT(ch_ont)

    // ── HiFi path ───────────────────────────────────────────────────────
    HIFIASM(ch_hifi)
    MERYL_HIFI(ch_hifi)
    MERQURY_HIFI(HIFIASM.out.assembly.join(MERYL_HIFI.out.db))
    BUSCO_HIFI(HIFIASM.out.assembly)
    QUAST_HIFI(HIFIASM.out.assembly)
    MINIMAP2_HIFI(ch_hifi.join(HIFIASM.out.assembly))
    FLAGSTAT_HIFI(MINIMAP2_HIFI.out.bam)

    ch_hifi_reports = FASTQC.out.zip
        .join(BUSCO_HIFI.out.results)
        .join(QUAST_HIFI.out.results)
        .join(FLAGSTAT_HIFI.out.stats)
        .map { meta, fastqc_zip, busco, quast, flagstat ->
               [ meta, [fastqc_zip, busco, quast, flagstat].flatten() ] }
    MULTIQC_HIFI(ch_hifi_reports)

    // ── ONT path ────────────────────────────────────────────────────────
    FLYE(ch_ont)
    // ch_ont.join(FLYE.out.assembly) → [meta, reads, assembly]
    MEDAKA(ch_ont.join(FLYE.out.assembly))
    MERYL_ONT(ch_ont)
    MERQURY_ONT(MEDAKA.out.polished.join(MERYL_ONT.out.db))
    BUSCO_ONT(MEDAKA.out.polished)
    QUAST_ONT(MEDAKA.out.polished)
    MINIMAP2_ONT(ch_ont.join(MEDAKA.out.polished))
    FLAGSTAT_ONT(MINIMAP2_ONT.out.bam)

    ch_ont_reports = FASTQC.out.zip
        .join(NANOSTAT.out.stats)
        .join(NANOPLOT.out.report)
        .join(BUSCO_ONT.out.results)
        .join(QUAST_ONT.out.results)
        .join(FLAGSTAT_ONT.out.stats)
        .map { meta, fastqc_zip, nanostat, nanoplot, busco, quast, flagstat ->
               [ meta, [fastqc_zip, nanostat, nanoplot, busco, quast, flagstat].flatten() ] }
    MULTIQC_ONT(ch_ont_reports)
}
```

- [ ] **Step 2: Commit**

```bash
git add nextflow/main.nf
git commit -m "feat: add Nextflow main.nf with HiFi and ONT workflow routing"
```

---

### Task 12: Nextflow Dry-Run Validation

- [ ] **Step 1: Run dry-run against test samplesheet**

```bash
cd nextflow
nextflow run main.nf \
    -params-file params.yaml \
    --samplesheet ../test/samplesheet.csv \
    --outdir ../test/results \
    -dry-run \
    -profile local 2>&1
```

Expected: list of process calls (`FASTQC`, `HIFIASM`, `FLYE`, `MEDAKA`, ...) with no tool actually executing. No error messages.

- [ ] **Step 2: Confirm all expected processes appear**

```bash
nextflow run main.nf \
    -params-file params.yaml \
    --samplesheet ../test/samplesheet.csv \
    --outdir ../test/results \
    -dry-run \
    -profile local 2>&1 | grep -E "^\[.*\]"
```

Expected lines include: `FASTQC`, `NANOSTAT`, `NANOPLOT`, `HIFIASM`, `FLYE`, `MEDAKA`, `MERYL_HIFI`, `MERYL_ONT`, `MERQURY_HIFI`, `MERQURY_ONT`, `BUSCO_HIFI`, `BUSCO_ONT`, `QUAST_HIFI`, `QUAST_ONT`, `MINIMAP2_HIFI`, `MINIMAP2_ONT`, `FLAGSTAT_HIFI`, `FLAGSTAT_ONT`, `MULTIQC_HIFI`, `MULTIQC_ONT`.

- [ ] **Step 3: Fix any errors and re-run**

Common issues and fixes:
- `Unknown variable 'meta'` in filter lambda → change `{ meta, _reads -> ... }` to `{ it -> it[0].technology == 'hifi' }`
- `No such process` → verify the `include` path matches the actual module filename
- `Channel join produces empty` → ensure `meta` maps use identical keys in both channels being joined

- [ ] **Step 4: Commit fixes if any**

```bash
cd ..
git add nextflow/
git commit -m "fix: resolve Nextflow dry-run errors"
```

---

### Task 13: Snakemake Params and Snakefile Skeleton

**Files:**
- Create: `snakemake/params.yaml`
- Create: `snakemake/Snakefile`

- [ ] **Step 1: Write snakemake/params.yaml**

Create `snakemake/params.yaml`:
```yaml
samplesheet: "../samplesheet.csv"
outdir: "results"
flye_genome_size: "3g"
hifiasm_opts: ""
medaka_model: "r1041_e82_400bps_sup_v5.0.0"
busco_lineage: "mammalia_odb10"
threads: 16
```

- [ ] **Step 2: Write Snakefile**

Create `snakemake/Snakefile`:
```python
import os
import pandas as pd

configfile: "params.yaml"

OUTDIR       = config["outdir"]
BUSCO_LINEAGE = config["busco_lineage"]

samples = pd.read_csv(config["samplesheet"]).set_index("sample", drop=False)
hifi_samples = samples[samples.technology == "hifi"].index.tolist()
ont_samples  = samples[samples.technology == "ont"].index.tolist()


def multiqc_inputs(sample):
    """Return QC output paths that must exist before MultiQC runs for a sample."""
    tech = samples.loc[sample, "technology"]
    base = f"{OUTDIR}/{sample}"
    paths = [
        f"{base}/raw_qc/fastqc/{sample}_fastqc.html",
        f"{base}/contig_qc/busco/busco_output/short_summary.specific.{BUSCO_LINEAGE}.busco_output.txt",
        f"{base}/contig_qc/quast/quast_output/report.tsv",
        f"{base}/contig_qc/flagstat/{sample}.flagstat.txt",
    ]
    if tech == "ont":
        paths += [
            f"{base}/raw_qc/nanostat/nanostat_summary.txt",
            f"{base}/raw_qc/nanoplot/NanoPlot-report.html",
        ]
    return paths


include: "rules/fastqc.smk"
include: "rules/nanostat.smk"
include: "rules/nanoplot.smk"
include: "rules/hifiasm.smk"
include: "rules/flye.smk"
include: "rules/medaka.smk"
include: "rules/meryl.smk"
include: "rules/merqury.smk"
include: "rules/busco.smk"
include: "rules/quast.smk"
include: "rules/minimap2.smk"
include: "rules/samtools_flagstat.smk"
include: "rules/multiqc.smk"


rule all:
    input:
        expand(
            "{outdir}/{sample}/multiqc/multiqc_report.html",
            outdir=OUTDIR,
            sample=samples.index,
        )
```

- [ ] **Step 3: Commit**

```bash
git add snakemake/params.yaml snakemake/Snakefile
git commit -m "feat: add Snakemake params and Snakefile with rule all and sample routing"
```

---

### Task 14: Snakemake Raw QC Rules

**Files:**
- Create: `snakemake/rules/fastqc.smk`
- Create: `snakemake/rules/nanostat.smk`
- Create: `snakemake/rules/nanoplot.smk`

- [ ] **Step 1: Write fastqc.smk**

FastQC names outputs after the input file stem. The shell block renames them to use the sample name for predictable downstream paths.

Create `snakemake/rules/fastqc.smk`:
```python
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
```

- [ ] **Step 2: Write nanostat.smk**

Create `snakemake/rules/nanostat.smk`:
```python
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
```

- [ ] **Step 3: Write nanoplot.smk**

Create `snakemake/rules/nanoplot.smk`:
```python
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
```

- [ ] **Step 4: Commit**

```bash
git add snakemake/rules/fastqc.smk snakemake/rules/nanostat.smk snakemake/rules/nanoplot.smk
git commit -m "feat: add Snakemake raw QC rules (FastQC, NanoStat, NanoPlot)"
```

---

### Task 15: Snakemake HiFi Assembly Rule

**Files:**
- Create: `snakemake/rules/hifiasm.smk`

- [ ] **Step 1: Write hifiasm.smk**

Create `snakemake/rules/hifiasm.smk`:
```python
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
```

- [ ] **Step 2: Commit**

```bash
git add snakemake/rules/hifiasm.smk
git commit -m "feat: add Snakemake hifiasm assembly rule"
```

---

### Task 16: Snakemake ONT Assembly and Polishing Rules

**Files:**
- Create: `snakemake/rules/flye.smk`
- Create: `snakemake/rules/medaka.smk`

- [ ] **Step 1: Write flye.smk**

Create `snakemake/rules/flye.smk`:
```python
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
```

- [ ] **Step 2: Write medaka.smk**

Create `snakemake/rules/medaka.smk`:
```python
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
```

- [ ] **Step 3: Commit**

```bash
git add snakemake/rules/flye.smk snakemake/rules/medaka.smk
git commit -m "feat: add Snakemake ONT assembly (Flye) and polishing (Medaka) rules"
```

---

### Task 17: Snakemake K-mer QC Rules

**Files:**
- Create: `snakemake/rules/meryl.smk`
- Create: `snakemake/rules/merqury.smk`

- [ ] **Step 1: Write meryl.smk**

Create `snakemake/rules/meryl.smk`:
```python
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
```

- [ ] **Step 2: Write merqury.smk**

The assembly input differs by technology. Merqury must run from its output directory because it writes result files to the current working directory; `$OLDPWD` provides the original working directory after `cd`.

Create `snakemake/rules/merqury.smk`:
```python
def merqury_assembly(wc):
    tech = samples.loc[wc.sample, "technology"]
    if tech == "hifi":
        return f"{wc.outdir}/{wc.sample}/assembly/{wc.sample}.p_ctg.fasta"
    return f"{wc.outdir}/{wc.sample}/polished/{wc.sample}.polished.fasta"


rule merqury:
    input:
        assembly = merqury_assembly,
        meryl_db = "{outdir}/{sample}/meryl_db/{sample}.meryl"
    output:
        qv = "{outdir}/{sample}/contig_qc/merqury/{sample}.qv"
    params:
        outdir = "{outdir}/{sample}/contig_qc/merqury"
    shell:
        """
        mkdir -p {params.outdir}
        cd {params.outdir}
        merqury.sh \
            $OLDPWD/{input.meryl_db} \
            $OLDPWD/{input.assembly} \
            {wildcards.sample}
        """
```

- [ ] **Step 3: Commit**

```bash
git add snakemake/rules/meryl.smk snakemake/rules/merqury.smk
git commit -m "feat: add Snakemake k-mer QC rules (Meryl, Merqury)"
```

---

### Task 18: Snakemake Contig QC Rules

**Files:**
- Create: `snakemake/rules/busco.smk`
- Create: `snakemake/rules/quast.smk`

- [ ] **Step 1: Write busco.smk**

The assembly path differs by technology. BUSCO's short summary filename embeds the lineage name; the output pattern is constructed with an f-string at parse time so `BUSCO_LINEAGE` (set in Snakefile) is resolved, while `{outdir}` and `{sample}` remain wildcards.

Create `snakemake/rules/busco.smk`:
```python
def busco_assembly(wc):
    tech = samples.loc[wc.sample, "technology"]
    if tech == "hifi":
        return f"{wc.outdir}/{wc.sample}/assembly/{wc.sample}.p_ctg.fasta"
    return f"{wc.outdir}/{wc.sample}/polished/{wc.sample}.polished.fasta"


rule busco:
    input:
        assembly = busco_assembly
    output:
        summary = f"{{outdir}}/{{sample}}/contig_qc/busco/busco_output/short_summary.specific.{BUSCO_LINEAGE}.busco_output.txt"
    params:
        outdir  = "{outdir}/{sample}/contig_qc/busco",
        lineage = config["busco_lineage"]
    threads: config["threads"]
    shell:
        """
        mkdir -p {params.outdir}
        busco \
            -i {input.assembly} \
            -o busco_output \
            --out_path {params.outdir} \
            -m genome \
            -l {params.lineage} \
            -c {threads}
        """
```

- [ ] **Step 2: Write quast.smk**

Create `snakemake/rules/quast.smk`:
```python
def quast_assembly(wc):
    tech = samples.loc[wc.sample, "technology"]
    if tech == "hifi":
        return f"{wc.outdir}/{wc.sample}/assembly/{wc.sample}.p_ctg.fasta"
    return f"{wc.outdir}/{wc.sample}/polished/{wc.sample}.polished.fasta"


rule quast:
    input:
        assembly = quast_assembly
    output:
        report = "{outdir}/{sample}/contig_qc/quast/quast_output/report.tsv"
    params:
        outdir = "{outdir}/{sample}/contig_qc/quast/quast_output"
    threads: config["threads"]
    shell:
        """
        quast.py {input.assembly} -o {params.outdir} --threads {threads}
        """
```

- [ ] **Step 3: Commit**

```bash
git add snakemake/rules/busco.smk snakemake/rules/quast.smk
git commit -m "feat: add Snakemake contig QC rules (BUSCO, QUAST)"
```

---

### Task 19: Snakemake Mapping QC Rules

**Files:**
- Create: `snakemake/rules/minimap2.smk`
- Create: `snakemake/rules/samtools_flagstat.smk`

- [ ] **Step 1: Write minimap2.smk**

The preset is resolved at execution time via a `params` lambda so the shell block stays a pure string with no Python logic.

Create `snakemake/rules/minimap2.smk`:
```python
def minimap2_assembly(wc):
    tech = samples.loc[wc.sample, "technology"]
    if tech == "hifi":
        return f"{wc.outdir}/{wc.sample}/assembly/{wc.sample}.p_ctg.fasta"
    return f"{wc.outdir}/{wc.sample}/polished/{wc.sample}.polished.fasta"


rule minimap2:
    input:
        reads    = lambda wc: samples.loc[wc.sample, "fastq"],
        assembly = minimap2_assembly
    output:
        bam = "{outdir}/{sample}/contig_qc/flagstat/{sample}.bam"
    params:
        preset = lambda wc: "map-hifi" if samples.loc[wc.sample, "technology"] == "hifi" else "map-ont"
    threads: config["threads"]
    shell:
        """
        mkdir -p $(dirname {output.bam})
        minimap2 -ax {params.preset} -t {threads} {input.assembly} {input.reads} \
            | samtools sort -@ {threads} -o {output.bam}
        samtools index {output.bam}
        """
```

- [ ] **Step 2: Write samtools_flagstat.smk**

Create `snakemake/rules/samtools_flagstat.smk`:
```python
rule samtools_flagstat:
    input:
        bam = "{outdir}/{sample}/contig_qc/flagstat/{sample}.bam"
    output:
        stats = "{outdir}/{sample}/contig_qc/flagstat/{sample}.flagstat.txt"
    shell:
        "samtools flagstat {input.bam} > {output.stats}"
```

- [ ] **Step 3: Commit**

```bash
git add snakemake/rules/minimap2.smk snakemake/rules/samtools_flagstat.smk
git commit -m "feat: add Snakemake mapping QC rules (minimap2, samtools flagstat)"
```

---

### Task 20: Snakemake MultiQC Rule

**Files:**
- Create: `snakemake/rules/multiqc.smk`

- [ ] **Step 1: Write multiqc.smk**

MultiQC scans the sample output directory; `--ignore` prevents it from re-scanning its own output directory, which would cause an infinite loop on re-runs.

Create `snakemake/rules/multiqc.smk`:
```python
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
```

- [ ] **Step 2: Commit**

```bash
git add snakemake/rules/multiqc.smk
git commit -m "feat: add Snakemake MultiQC aggregation rule"
```

---

### Task 21: Snakemake Dry-Run Validation

- [ ] **Step 1: Run lint check**

```bash
cd snakemake
snakemake --lint 2>&1
```

Expected: no errors or warnings about rule structure.

- [ ] **Step 2: Run dry-run with test data**

```bash
snakemake \
    --configfile params.yaml \
    --config samplesheet=../test/samplesheet.csv outdir=../test/results \
    --dry-run \
    --cores 4 2>&1
```

Expected: job table listing rules for both `TEST_HIFI` and `TEST_ONT` samples. No `MissingRuleException`, `AmbiguousRuleException`, or `WildcardError`.

- [ ] **Step 3: Confirm all expected rules appear**

```bash
snakemake \
    --configfile params.yaml \
    --config samplesheet=../test/samplesheet.csv outdir=../test/results \
    --dry-run \
    --cores 4 2>&1 | grep "^rule\|^Job"
```

Expected rules: `fastqc` (×2), `nanostat`, `nanoplot`, `hifiasm`, `flye`, `medaka`, `meryl` (×2), `merqury` (×2), `busco` (×2), `quast` (×2), `minimap2` (×2), `samtools_flagstat` (×2), `multiqc` (×2).

- [ ] **Step 4: Fix any errors and re-run**

Common issues:
- `MissingRuleException for output X` → check that the rule producing `X` is included in Snakefile, and that the wildcard pattern in the rule output matches what `rule all` or `multiqc_inputs` requests
- `AmbiguousRuleException` → two rules produce the same output path; check for duplicate output patterns across smk files
- `WildcardError: No rule to produce X` for BUSCO summary → verify `BUSCO_LINEAGE` variable in Snakefile matches the lineage string in `multiqc_inputs`

- [ ] **Step 5: Commit final fixes**

```bash
cd ..
git add snakemake/
git commit -m "fix: resolve Snakemake dry-run errors; both pipelines fully validated"
```
