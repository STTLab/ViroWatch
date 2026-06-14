# ViroWatch

ViroWatch is a bioinformatics pipeline and graph database blueprint for real-time molecular
surveillance of HIV-1 genomes from Oxford Nanopore sequencing. It is optimized for clinical
settings and provides rapid insights into viral transmission dynamics and drug resistance.

## Introduction

ViroWatch processes ONT HIV-1 reads end-to-end: quality control → de-novo assembly →
consensus polishing → variant calling → drug resistance profiling, then feeds the results
into the `nosograph-py` graph-database library for Neo4j-based surveillance.

### Key objectives

- Integrating molecular surveillance with clinical data and existing virological databases.
- Scalable, portable, and resumable pipeline deployable in low-resource settings.
- Enable public health authorities and researchers to:
  - Track emergence of drug-resistant HIV-1 strains.
  - Monitor potential viral transmission clusters.

### Features

- **Nextflow DSL2 / nf-core:** portable, reproducible, resumable; validated with 22 processes end-to-end.
- **Multiple references:** parallel variant calling against HXB2 and CRF01_AE (or any configured reference).
- **Stanford HIVdb integration:** direct SierraPy submission for drug-resistance interpretation.
- **Graph database output:** stable `0N_` file layout consumed by `nosograph-py` for Neo4j ingestion.
- **Airflow orchestration:** staged Airflow DAG for incremental execution and monitoring.
- **Portable environments:** conda, micromamba, Docker, and Singularity profiles.

## Nextflow Pipeline

The sequencing analysis pipeline is implemented in **Nextflow DSL2** (nf-core conventions).
It processes ONT HIV-1 reads (R10.4.1 sup) through:

### Stages

| Stage | Tools | Output |
|---|---|---|
| `read_qc` | SeqKit rmdup → Chopper → NanoStat | filtered reads + QC stats |
| `map_qc` | Minimap2 → Qualimap BamQC | mapping metrics and coverage |
| `assembly` | Flye (meta-HQ) | draft assembly (1 contig per genome region) |
| `polish_consensus` | Racon ×3 → Medaka | polished consensus FASTA |
| `variant` | Medaka-variant → bcftools → SnpEff | annotated VCF per reference |
| `sequence_analyses` | SierraPy (Stanford HIVDB) + BLASTN | drug-resistance JSON + BLAST TSV/JSON |
| `aggregate_qc` | QUAST + MultiQC | assembly stats + aggregated QC report |

### Quick Start

```bash
# 1. Install Nextflow (≥23.10)
curl -s https://get.nextflow.io | bash
mv nextflow ~/bin/

# 2. Topology smoke-test (no tools required):
nextflow run STTLab/ViroWatch -profile test -stub-run

# 3. Run the full pipeline
nextflow run STTLab/ViroWatch \
  --input samplesheet.csv \
  --outdir results/ \
  -profile conda \
  -resume
```

**Samplesheet format** (`sample,fastq`):
```csv
sample,fastq
sample_01,/data/sample_01.fastq.gz
sample_02,/data/sample_02.fastq.gz
```

Optional columns: `patient_id`, `specimen_id` (propagated through to outputs).

### Profiles

| Profile | Description |
|---|---|
| `conda` | Conda environments (built on first run) |
| `mamba` | Micromamba solver |
| `site` | Pre-built micromamba environments — edit `conf/site.config` with your env paths |
| `docker` | Docker containers |
| `singularity` | Singularity/Apptainer containers |
| `test` | Built-in stub samplesheet for topology checks |
| `slurm` | SLURM cluster submission |

### References and variant calling

Per-reference variant calling is configured in `conf/references.config`.
HXB2 (K03455.1) and CRF01_AE (AF164485.1) are pre-configured; edit the FASTA paths to
match your local copies or add additional references.

For SnpEff annotation, pass `--snpeff_config` and `--snpeff_datadir` pointing to your
local SnpEff installation.

### Airflow orchestration

`airflow/virowatch_hiv_dag.py` provides a one-`BashOperator`-per-stage DAG that runs
stages with correct parallelism (`map_qc` ‖ `assembly`; `variant` ‖ `sequence_analyses`)
and `-resume` semantics. See `docs/ARCHITECTURE.md` for full documentation.

---

## Pipeline output

All outputs follow the `0N_` per-sample layout under `<outdir>/`:

```
<outdir>/
├── <sample>/
│   ├── <sample>.dedup.fq.gz
│   ├── <sample>.filtered.fq.gz
│   ├── 00_nanostat/<sample>/
│   ├── 00_qualimap/
│   ├── 01_flye/
│   ├── 02_racon/
│   ├── 03_medaka_consensus/
│   ├── 04_quast/
│   ├── 05_blast/
│   ├── 05_medaka_variant/<REF>/
│   └── sierrapy_result.0json
├── multiqc/
└── pipeline_info/
```

This layout is a **stable contract** consumed by `nosograph-py` for graph ingestion.

---

## Neo4j Knowledge Graph

This repository pairs with **`nosograph-py`** — a standalone pip-installable library that
parses pipeline outputs and loads them into a Neo4j knowledge graph.

### Graph schema

The knowledge graph is organized into three domains:

1. **Clinical terminology** — SNOMED-CT controlled vocabulary for disorders and clinical findings.
2. **Patient and clinical metadata** — patients, specimens, viral load and CD4 measurements.
3. **Microbiology and genomics** — isolates, assemblies, variants, drug resistance mutations linked to clinical data.

### Quick Start (Neo4j Desktop)

1. Install [Neo4j Desktop](https://neo4j.com/download/)
2. Create a new local instance
3. Point `nosograph-py` at the pipeline `<outdir>` — importers use `MERGE`-based Cypher and are safe to re-run

> **Disclaimer:** This project is not affiliated with, endorsed by, or sponsored by Neo4j, Inc.

---

## Documentation

- [`docs/usage.md`](docs/usage.md) — full usage guide, parameters, profiles, output layout
- [`docs/ARCHITECTURE.md`](docs/ARCHITECTURE.md) — pipeline architecture, dataflow, design decisions
- [`CHANGELOG.md`](CHANGELOG.md) — version history

## Figure 1 — Pipeline overview

| ![Figure 1: Pipeline overview](./README/Images/figure_1.png?raw=true "Figure 1")
|:--
| *Figure 1:* ONT reads → QC → de-novo assembly → polished consensus → variant calling and drug resistance profiling → graph database ingestion.

## Figure 2 — Knowledge graph schema

| ![Figure 2: Knowledge graph schema](./README/Images/figure_2.png?raw=true "Figure 2")
|:--
| *Figure 2:* Three-domain knowledge graph linking clinical, patient, and genomic data in Neo4j.
