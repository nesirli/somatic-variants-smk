# Somatic Variant Calling Pipeline

Tumor–normal (and tumor-only) somatic WGS pipeline built with Snakemake and Pixi. It calls SNVs/indels, copy-number alterations and SVs, filters artifacts, annotates the calls, computes TMB, and benchmarks against the SEQC2 HCC1395 truth set.

```text
Tumor + normal FASTQ ─► fastp | bwa-mem2 | samtools markdup  (one stream per sample) ─► mosdepth + MultiQC
                                         │
                  ┌──────────────────────┼─────────────────────────────┬────────────────────┐
                  ▼                                                    ▼                    ▼
   BQSR + Mutect2 (T/N or T + PoN) in 20 Mb chunks              CNVkit (T vs N)      Manta somatic
   contamination + read-orientation model ─► FilterMutectCalls        └─────────┬──────────┘
                  │                                                             ▼
                  ▼                                                      CNA / SV tables
          Ensembl VEP ─► vcf2maf ─► TMB                                         │
                  └──────────────────────────────┬──────────────────────────────┘
                                                 ▼
             Prioritisation ─► R plots (maftools, ggplot2) + IGV snapshots ─► HTML report
                          som.py (SEQC2 benchmark)
```

## Quick start

```bash
git clone https://github.com/nesirli/somatic-variants-smk.git
cd somatic-variants-smk
pixi install --all

pixi run resources   # reference, PoN, gnomAD, VEP cache, SEQC2 truth set, SEQC2 + HG008 FASTQs
pixi run seqc2       # HCC1395 tumor–normal with benchmarking
pixi run patient     # GIAB HG008 tumor–normal with report
```

On a SLURM cluster, submit it as one job: `sbatch run_pipeline.slurm all` (or `seqc2`, `patient`, `ci`). Set the partition and account at the top of the script first.

To run everything in one go on any machine, use `./run_all.sh`: it downloads all inputs, then runs SEQC2 and patient back to back.

The downloads are about TBD GB in total. Manta and som.py only install on linux-64.

## Profiles

| Profile | Data | Runs |
| :-- | :-- | :-- |
| `ci` | Tiny HCC1395 / HCC1395BL FASTQs in `data/ci`, chr20 windows only | QC, alignment, Mutect2 + filtering |
| `seqc2` | SEQC2 HCC1395 / HCC1395BL WGS (SRA `SRP162370`), ~TBDx | Everything, including som.py |
| `patient` | GIAB HG008 tumor (HG008-T) and normal (HG008-N-D), ~TBDx | Everything except benchmarking |

Each profile loads `config/config.yaml` and then its own override, `config/<profile>.yaml`. The `steps:` block in the config switches parts of the pipeline on and off. A samplesheet row with no normal runs in tumor-only mode against the panel of normals.

## Commands

```bash
pixi run ci          # chr20 smoke test (what GitHub Actions runs)
pixi run dry         # dry run of the ci profile
pixi run lint        # snakemake --lint
pixi run dag         # redraw docs/pipeline_dag.png
```

Targets for a single stage: `resources`, `cnv_sv`, `prioritise`, `benchmark`, `report`. For example:

```bash
pixi run snakemake --profile profiles/seqc2 --cores all benchmark
```

## Layout

```text
Snakefile            rule all + target rules
rules/               one .smk per stage; shared helpers in common.smk
scripts/             TMB, prioritisation, IGV batch, report and R plotting scripts
config/              base config, profile overrides, samplesheets
profiles/            ci, seqc2, patient
run_all.sh           downloads, then seqc2 and patient back to back
run_pipeline.slurm   the same as one SLURM job
docs/                DAG, example reports, benchmark summaries
data/ci/             tiny test FASTQs (tracked)
```

## Benchmark (SEQC2 HCC1395, v1.2)

| Mode | Class | Precision | Recall | F1 |
| :-- | :-- | :-: | :-: | :-: |
| Tumor–normal | SNV | TBD | TBD | TBD |
| Tumor–normal | Indel | TBD | TBD | TBD |
| Tumor-only | SNV | TBD | TBD | TBD |
| Tumor-only | Indel | TBD | TBD | TBD |

## Runtime and resources

| | SEQC2 HCC1395 | Patient HG008 |
| :-- | :-: | :-: |
| FASTQ to final report | TBD | TBD |
| of which alignment + markdup | TBD | TBD |

## Example output

TBD

HG008 is a broadly consented GIAB donor whose data is public, but individual findings are not published here out of respect for the participant.

## Requirements for HPC

- linux-64 node with [Pixi](https://pixi.sh); every tool comes from `pixi.lock`, no modules or containers needed.
- TBD cores and RAM; threads and memory scale to the allocation.
- TBD GB scratch disk.
- Internet for `pixi run resources`. If compute nodes are offline, run it on a login or transfer node first.

## Tools and versions

| Step | Tool |
| :-- | :-- |
| Workflow | Snakemake, Pixi |
| QC | fastp, mosdepth, MultiQC |
| Alignment | bwa-mem2, samtools |
| SNV/indel | GATK Mutect2, FilterMutectCalls, bcftools |
| CNA / SV | CNVkit, Manta |
| Annotation | Ensembl VEP, vcf2maf |
| Benchmark | som.py (hap.py) |
| Plots | R, maftools, ggplot2 |
| Visualisation | IGV |

## Disclaimer

For research and portfolio use only. Not validated for clinical diagnostics.
