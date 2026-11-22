# Somatic Variant Calling, Tumor Mutational Burden & SEQC2 Benchmarking Pipeline

*Tumor–normal and tumor-only somatic workflow detecting SNVs/Indels (`GATK4 Mutect2`), copy-number alterations (`CNVkit`) and structural variants (`Manta`), with panel-of-normals artifact filtering, `Ensembl VEP` + `vcf2maf` annotation, TMB and a `maftools` Molecular Tumor Board report.*

---

## Overview

Somatic calling differs from germline calling: tumors are impure, subclonal and aneuploid, so variants appear at low and variable allele fractions, and artifacts (FFPE damage, OxoG, mapping errors) must be filtered aggressively. This repository builds a lockfile-reproducible **Snakemake + Pixi** somatic workflow around the **SEQC2 HCC1395 / HCC1395BL** tumor–normal cell-line pair:

1. **Unified Upstream Processing:** Read QC (`fastp`), alignment to `GRCh38` (`BWA-MEM`), duplicate marking (`GATK MarkDuplicates`), base quality score recalibration (`BQSR`) and coverage QC (`mosdepth`, `MultiQC`).
2. **Somatic Variant Calling (two modes):**
   * **Matched tumor–normal:** `Mutect2` with tumor + normal BAMs.
   * **Tumor-only:** `Mutect2` with a **panel of normals (PoN)** and `gnomAD` germline resource.
   * **Filtering:** `GetPileupSummaries` → `CalculateContamination`, `LearnReadOrientationModel` (FFPE/OxoG), `FilterMutectCalls`.
   * **CNAs:** `CNVkit` (tumor vs. normal reference) with purity-adjusted calls.
   * **SVs:** `Manta` somatic mode.
3. **Annotation & Biomarkers:** `Ensembl VEP` → `vcf2maf`; TMB (non-synonymous mutations / callable Mb); `maftools` oncoplot, lollipops and Ti/Tv.
4. **Analytical Validation:** Benchmarked against the SEQC2 HCC1395 somatic reference call set using `som.py` (from `hap.py`).

---

## Pipeline Architecture

```text
FASTQ (HCC1395 tumor + HCC1395BL normal)
  │
  ▼
[fastp] ──► [BWA-MEM + sort] ──► [MarkDuplicates] ──► [BQSR] ──► [mosdepth + MultiQC]
                                                         │
                          ┌──────────────────────────────┼──────────────────────────┐
                          ▼                              ▼                          ▼
                    (SNV/Indel)                        (CNA)                       (SV)
      Mutect2 (T/N or T-only + PoN)               CNVkit T vs N             Manta somatic
      Contamination + OrientationModel                   │                          │
            FilterMutectCalls                            │                          │
                          │                              └────────────┬─────────────┘
                          ▼                                           ▼
                  [VEP ─► vcf2maf]                          [CNA/SV summary tables]
                          │                                           │
                          └──────────────────┬────────────────────────┘
                                             ▼
                          [TMB + maftools + Quarto Tumor Board Report]
```

---

## Analytical Validation (SEQC2 HCC1395)

*Benchmark metrics will be populated upon completion of Phase 3 validation.*

| Mode | Variant Class | Truth Set | Precision | Recall | F1-Score | Tool |
| :--- | :--- | :--- | :---: | :---: | :---: | :--- |
| **Tumor–Normal** | SNV | SEQC2 HCC1395 v1.2 | *TBD* | *TBD* | *TBD* | `som.py` |
| **Tumor–Normal** | Indel | SEQC2 HCC1395 v1.2 | *TBD* | *TBD* | *TBD* | `som.py` |
| **Tumor-Only** | SNV | SEQC2 HCC1395 v1.2 | *TBD* | *TBD* | *TBD* | `som.py` |
| **Tumor-Only** | Indel | SEQC2 HCC1395 v1.2 | *TBD* | *TBD* | *TBD* | `som.py` |

---

## Project Roadmap & TODOs

### Phase 0: Pixi Environment & Task Setup
- [x] Initialize `pixi.toml` with `conda-forge` and `bioconda` channels and commit `pixi.lock`.
- [x] Isolated feature environments: `default` (Snakemake, BWA, GATK4, CNVkit), `legacy-py2` (`manta`, `hap.py`/`som.py`), `annotation` (`ensembl-vep`, `vcf2maf`), `report` (Quarto, R, `maftools`). Check `pixi.toml` for environments that are linux-64 only.
- [ ] Call tools from non-default environments inside rules with `pixi run -e <env> <tool>`.

### Phase 1: Dataset & Reference Setup
- [ ] Download `GRCh38` (GATK resource bundle) and build `bwa`, `faidx` and sequence dictionary indices.
- [ ] Download GATK somatic resources: `af-only-gnomad.hg38.vcf.gz`, `small_exac_common_3.hg38.vcf.gz` (contamination), and the public `1000g_pon.hg38.vcf.gz` PoN.
- [ ] Acquire **SEQC2 HCC1395 / HCC1395BL** WGS or WES FASTQs (NCBI SRA, SEQC2 project).
  - [ ] *Test profile:* downsample to a few chromosomes (e.g. `chr17` + `chr20`) for local runs.
- [ ] Download the SEQC2 somatic truth VCFs and high-confidence BED (NCBI FTP `seqc/Somatic_Mutation_WG`).

### Phase 2: Core Snakemake Pipeline
- [ ] Repository structure (`workflow/Snakefile`, `workflow/rules/`, `workflow/scripts/`, `config/`) with a `samples.tsv` of tumor/normal pairs.
- [ ] **`align_qc.smk`:** `fastp` → `bwa mem` (with `@RG`) → `samtools sort` → `MarkDuplicates` → `BaseRecalibrator` / `ApplyBQSR` → `mosdepth` → `MultiQC`.
- [ ] **`mutect2.smk`:** matched T/N and tumor-only (`--panel-of-normals`, `--germline-resource`) modes; `--f1r2-tar-gz` → `LearnReadOrientationModel`; `GetPileupSummaries` → `CalculateContamination`; `FilterMutectCalls`; keep `PASS`.
- [ ] **`cnv.smk`:** `cnvkit.py batch` tumor vs. normal; `call` with purity; export segments and gene-level calls.
- [ ] **`sv.smk`:** `configManta.py --tumorBam --normalBam`; keep `PASS` somatic SVs.
- [ ] **`annotate.smk`:** `VEP` (offline cache) → `vcf2maf.pl`; merge per-sample MAFs.

### Phase 3: Biomarkers, Reporting & Validation
- [ ] **TMB script (`workflow/scripts/tmb.py`):** count non-synonymous coding PASS variants / callable Mb from `mosdepth` callable regions.
- [ ] **`benchmark.smk`:** `som.py` vs. SEQC2 truth inside high-confidence regions for both modes; fill the validation table above.
- [ ] **Quarto report:** QC summary, `maftools` oncoplot/lollipops, CNA genome plot, SV table, TMB, and a tier-style variant table.

---

## Repository Structure

```text
somatic-variants-smk/
├── pixi.toml / pixi.lock
├── config/
│   ├── config.yaml / config_test.yaml
│   └── samples.tsv                 # tumor/normal pairs
├── workflow/
│   ├── Snakefile
│   ├── rules/                      # align_qc, mutect2, cnv, sv, annotate, benchmark, report
│   └── scripts/                    # tmb.py, report.qmd
├── resources/                      # PoN, gnomAD AF-only, interval lists (not committed)
└── README.md
```

---

## Quick Start (Target Interface)

```bash
git clone https://github.com/nesirli/somatic-variants-smk.git
cd somatic-variants-smk
pixi install --all
pixi run dry-run
pixi run test
```

---

## Disclaimer
Built for bioinformatics learning, portfolio demonstration and research benchmarking with public SEQC2 reference data. Not validated for clinical diagnostic use.
