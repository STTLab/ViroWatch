# ViroWatch-HIV — Usage

## Introduction

ViroWatch-HIV is a Nextflow DSL2 pipeline for Oxford Nanopore HIV-1 surveillance.
It processes ONT reads through QC → de-novo assembly → consensus polishing →
variant calling and drug-resistance profiling, with aggregated QC reporting.

## Prerequisites

- **Nextflow** ≥ 23.10.0 — <https://www.nextflow.io>
- One of: **conda/micromamba**, **Docker**, or **Singularity**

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
  -profile conda \
  -resume
```

For variant calling, ensure references are configured in `conf/references.config` (HXB2 and CRF01_AE are pre-configured; edit FASTA paths as needed).

For SnpEff annotation, pass the path to your custom SnpEff data directory:

```bash
nextflow run STTLab/ViroWatch \
  --input samplesheet.csv \
  --outdir results/ \
  --snpeff_config /path/to/snpEff.config \
  --snpeff_datadir /path/to/snpeff/data \
  -profile conda \
  -resume
```

## Profiles

| Profile | Description |
|---|---|
| `conda` | Conda environments per process (built on first run) |
| `mamba` | Micromamba solver for conda environments |
| `site` | Pre-built micromamba environments — skips env creation; paths in `conf/site.config` |
| `docker` | Docker containers |
| `singularity` | Singularity/Apptainer containers |
| `test` | Built-in stub samplesheet for topology checks |
| `slurm` | Submit all processes to SLURM |

Combine profiles with commas: `-profile test,docker`.

To use pre-built micromamba environments (fastest startup, no env resolution), use
`-profile site` and edit the env paths in `conf/site.config` to match your installation.

## Topology smoke-test (no bioinformatics tools required)

To verify that the pipeline is installed and configured correctly, run the topology smoke test which Nextflow will simulates task execution (without running real analysis) and generates placeholder outputs.
This provides a fast way to verify pipeline wiring, channel connectivity, process dependencies, and configuration before running on real data.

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
| `--mapping_reference` | QC mapping reference FASTA (CRF01_AE) | `null` |
| `--mapping_reference_gff` | GFF3 annotation for the mapping reference | `null` |
| `--medaka_model` | Medaka basecalling model string | `r1041_e82_400bps_sup_v5.2.0` |
| `--snpeff_config` | Path to custom SnpEff config file | `null` |
| `--snpeff_datadir` | Path to SnpEff data directory (passed as `-dataDir`) | `null` |
| `--publish_dir_mode` | Nextflow publishDir mode | `copy` |
| `--max_cpus` | CPU ceiling per process | `32` |
| `--max_memory` | Memory ceiling per process | `128.GB` |
| `--max_time` | Walltime ceiling per process | `240.h` |

Full schema: [`nextflow_schema.json`](../nextflow_schema.json)

## References configuration

Per-reference variant calling is driven by `conf/references.config`. Two references are
pre-configured (HXB2 K03455.1 and CRF01_AE AF164485.1). Edit the FASTA paths to point
to your local copies, or add additional references in the same format:

```groovy
params {
    references = [
        [ id: 'HXB2', accession: 'K03455.1',
          fasta: '/path/to/K03455.1.fa', gff: null, snpeff_db: 'K03455' ],
        [ id: 'CRF01_AE', accession: 'AF164485.1',
          fasta: '/path/to/AF164485.1.fa', gff: '/path/to/AF164485.1.gff',
          snpeff_db: 'AF164485' ]
    ]
}
```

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
│   ├── 05_blast/                      # BLASTN results (if enabled)
│   ├── 05_medaka_variant/<REF>/       # Annotated VCF per reference
│   └── sierrapy_result.0json          # Stanford HIVDB drug resistance
├── multiqc/                           # MultiQC aggregated report
└── pipeline_info/                     # Nextflow execution reports + software versions
```

This layout is a **stable contract** consumed by `nosograph-py`. Do not change paths
without updating that library in lockstep.

## Filtering and quality thresholds

Default Chopper thresholds (tuned for HIV-1 ONT R10.4.1 sup):

| Parameter | Default | Description |
|---|---|---|
| `params.chopper.q` | `10` | Minimum mean base quality |
| `params.chopper.minlength` | `2000` | Minimum read length (bp) |
| `params.chopper.maxlength` | `6000` | Maximum read length (bp) |

Override via `--chopper.q 12` etc. or by editing `nextflow.config`.

## Resource tuning

Resource labels in `conf/base.config` are sized for viral genome workloads (HIV-1 ~10 kb):

| Label | CPUs | Memory | Time |
|---|---|---|---|
| `process_single` | 1 | 2 GB | 2 h |
| `process_low` | 4 | 6 GB | 4 h |
| `process_medium` | 8 | 12 GB | 8 h |
| `process_high` | 16 | 24 GB | 16 h |

Override `--max_cpus`, `--max_memory`, `--max_time` to match your infrastructure.
For HPC clusters, use `-profile slurm` and adjust process-level resource requests
in `conf/base.config`.

On a single workstation, Flye is serialized (`maxForks = 1` in `conf/site.config`)
to prevent multiple CPU-intensive assemblies from competing for RAM.
