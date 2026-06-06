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
    // meta = [sample: ..., technology: ...] (does not carry the fastq path)
    ch_samples = Channel.fromPath(params.samplesheet)
        | splitCsv(header: true)
        | map { row ->
            def meta = [sample: row.sample, technology: row.technology]
            [ meta, file(row.fastq) ]
          }

    ch_hifi = ch_samples.filter { meta, _reads -> meta.technology == 'hifi' }
    ch_ont  = ch_samples.filter { meta, _reads -> meta.technology == 'ont'  }

    // ── Raw QC ──────────────────────────────────────────────────────────
    // FASTQC runs on all samples; joins below filter by technology naturally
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
