# ViroWatch-HIV — Usage

## Introduction

ViroWatch-HIV is a Nextflow DSL2 pipeline for Oxford Nanopore HIV-1 surveillance.
It processes ONT reads through QC → de-novo assembly → consensus polishing →
variant calling and drug-resistance profiling, with aggregated QC reporting.

## Prerequisites

- **Nextflow** ≥ 23.10.0 — <https://www.nextflow.io>
- One of: **conda/mamba**, **Docker**, or **Singularity**

Install Nextflow:

```bash
curl -s https://get.nextflow.io | bash
mv nextflow ~/bin/
```

## Samplesheet

The pipeline requires a CSV samplesheet with at minimum two columns:

```csv
sample,fastq
sample_01,/data/reads/sample_01.fastq.gz
sample_02,/data/reads/sample_02.fastq.gz
```

Optional columns: `patient_id`, `specimen_id` (propagated to outputs for `nosograph-py` ingestion).

## Running the full pipeline

```bash
nextflow run STTLab/ViroWatch \
  --input samplesheet.csv \
  --outdir results/ \
  --mapping_reference assets/refs/CRF01_AE.fa \
  --mapping_reference_gff assets/refs/CRF01_AE.gff \
  -profile conda \
  -resume
```

## Profiles

| Profile | Description |
|---|---|
| `conda` | Conda environments per process (default for development) |
| `mamba` | Mamba solver for conda environments |
| `docker` | Docker containers |
| `singularity` | Singularity/Apptainer containers |
| `test` | Built-in stub samplesheet for topology checks |
| `slurm` | Submit all processes to SLURM |

Combine profiles with commas: `-profile test,docker`.

## Topology smoke-test (no bioinformatics tools required)

```bash
nextflow run . -profile test -stub-run
```

This exercises the full Nextflow DAG (22 processes) without invoking any tools.

## Staged execution (Airflow mode)

Each stage can be run independently using `--stage <name>`.
The stage reads prior outputs from `--outdir` via published path globs.

```bash
OUTDIR=/data/vw_run_001

nextflow run . --stage read_qc          --input samplesheet.csv --outdir $OUTDIR -profile conda -resume
nextflow run . --stage map_qc           --outdir $OUTDIR -profile conda -resume
nextflow run . --stage assembly         --outdir $OUTDIR -profile conda -resume
nextflow run . --stage polish_consensus --outdir $OUTDIR -profile conda -resume
nextflow run . --stage variant          --outdir $OUTDIR -profile conda -resume
nextflow run . --stage sequence_analyses --outdir $OUTDIR -profile conda -resume
nextflow run . --stage aggregate_qc     --outdir $OUTDIR -profile conda -resume
```

See `airflow/virowatch_hiv_dag.py` for Airflow automation that orchestrates these
stages with proper parallelism (`map_qc` ‖ `assembly`; `variant` ‖ `sequence_analyses`).

## Key parameters

| Parameter | Description | Default |
|---|---|---|
| `--input` | Samplesheet CSV path | *required* |
| `--outdir` | Published results directory | `./results` |
| `--stage` | Stage selector (see above) | `all` |
| `--mapping_reference` | Primary QC reference FASTA (CRF01_AE) | *required for map_qc* |
| `--mapping_reference_gff` | GFF3 annotation for the mapping reference | *required for map_qc* |
| `--medaka_model` | Medaka basecalling model string | `r1041_e82_400bps_sup_v5.2.0` |
| `--snpeff_config` | Custom SnpEff config (null = use bundled) | `null` |
| `--publish_dir_mode` | Nextflow publishDir mode | `copy` |
| `--max_cpus` | CPU ceiling per process | `32` |
| `--max_memory` | Memory ceiling per process | `128.GB` |
| `--max_time` | Walltime ceiling per process | `240.h` |

Full schema: [`nextflow_schema.json`](../nextflow_schema.json)

## Output layout

All outputs live under `<outdir>/`. Per-sample directories are named by the `sample`
column from the samplesheet.

```
<outdir>/
├── <sample>/
│   ├── <sample>.dedup.fq.gz           # SeqKit dedup
│   ├── <sample>.filtered.fq.gz        # Chopper filtered
│   ├── 00_nanostat/<sample>/          # NanoStat QC report
│   ├── 00_qualimap/                   # Qualimap BamQC
│   ├── 01_flye/                       # Flye draft assembly
│   ├── 02_racon/                      # Racon polished intermediates
│   ├── 03_medaka_consensus/           # Medaka consensus
│   ├── 04_quast/                      # QUAST assembly QC
│   ├── 05_blast/                      # BLASTN results
│   ├── 05_medaka_variant/<REF>/       # Annotated VCF per reference
│   └── sierrapy_result.0.json         # Stanford HIVDB drug resistance
├── multiqc/                           # MultiQC aggregated report
└── pipeline_info/                     # Nextflow execution reports + software versions
```

This layout is a **stable contract** consumed by `nosograph-py`. Do not change paths
without updating that library in lockstep.

## References config

Per-reference variant calling (Phase 2) is configured in `conf/references.config`.
Edit that file to add or modify references (HXB2, CRF01_AE by default).
Each entry requires: `id`, `accession`, `fasta`, `gff`, `snpeff_db`.

## Resource tuning

Override `--max_cpus`, `--max_memory`, `--max_time` to match your infrastructure.
For HPC clusters, use `-profile slurm` and adjust process-level resource requests
in `conf/base.config`.
