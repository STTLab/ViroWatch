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
| `read_qc` | SeqKit rmdup → Chopper → NanoStat (→ Kraken2, optional) | filtered reads + QC stats |
| `map_qc` | Minimap2 → Qualimap BamQC | mapping metrics and coverage |
| `assembly` | Flye (`--flye_mode meta` default, or `isolate`) | draft assembly (1 contig per genome region) |
| `polish_consensus` | Racon ×3 → Medaka (→ MetaFlye fallback with `--flye_mode isolate`) | polished consensus FASTA |
| `fragment_join` | contig pick or read-seeded consensus → overlap score → join → Medaka, SierraPy, BLASTN | two-fragment samples: joined genome or fragments, verdict |
| `variant` | Medaka-variant → bcftools → SnpEff | annotated VCF per reference |
| `sequence_analyses` | SierraPy (Stanford HIVDB) + BLASTN | drug-resistance JSON + BLAST TSV/JSON |
| `aggregate_qc` | QUAST + MultiQC | assembly stats + aggregated QC report |
| `report` | `bin/virowatch_report.py` | run report: `report/index.html`, one page per sample, `report_data.json` |

### Quick Start

> [!IMPORTANT]
> This pipeline is powered by Nextflow. Before running ViroWatch, make sure Nextflow is installed and available in your PATH.
> ViroWatch needs Nextflow 24.04 or later. If it is not installed, follow the [official installation guide](https://www.nextflow.io/docs/latest/install.html)
>
> Depending on your execution profile, you may also need Java (17+), Conda/Mamba, Docker, Podman, or Apptainer/Singularity.

```bash
# Verify Nextflow installation:
nextflow -version

# 1. Clone and enter the repo
git clone https://github.com/STTLab/ViroWatch && cd ViroWatch

# 2. Make the CLI wrapper executable and (optionally) add it to your PATH
chmod +x bin/virowatch
export PATH="$PWD/bin:$PATH"   # add to ~/.bashrc or ~/.zshrc to make permanent

# 3. Topology smoke-test (no tools required)
nextflow run . -profile test -stub-run

# 4. Run on real samples
virowatch run \
  -i /data/sample_01.fq.gz,/data/sample_02.fq.gz \
  -o results/ \
  --profile conda,site \
  --mapping_reference /path/to/CRF01_AE.fa \
  --mapping_reference_gff /path/to/CRF01_AE.gff \
  --snpeff_config /path/to/snpEff.config \
  --snpeff_datadir /path/to/snpEff/data \
  --blast.los_alamos_db /path/to/LosAlamos_db \
  --blast.core_nt_db /path/to/core_nt \
  --resume
```

`bin/virowatch` accepts one or more FASTQ files (comma-separated), auto-generates a
samplesheet, and forwards all extra flags to `nextflow run`. Use `--dry-run` to preview
the full command without executing, or `virowatch --help` for complete usage.

**Direct `nextflow run` (advanced / Airflow staged invocation):**
```bash
nextflow run . \
  --input samplesheet.csv \
  --outdir results/ \
  --mapping_reference assets/refs/CRF01_AE.fa \
  --mapping_reference_gff assets/refs/CRF01_AE.gff \
  -profile conda \
  -resume
```

**Samplesheet format** (`sample,fastq`, optional `fragment`):
```csv
sample,fastq,fragment
sample_01,/data/sample_01.fastq.gz,
sample_02,/data/sample_02_F1.fastq.gz,F1
sample_02,/data/sample_02_F2.fastq.gz,F2
```

A full-genome sample has one row and no fragment. A sample sequenced as two overlapping
amplicons has one row per fragment of the scheme (`--fragment_scheme`, default
[`assets/schemes/hiv1_2frag.json`](assets/schemes/hiv1_2frag.json): F1 HXB2 525–5211, F2
4900–9612, the overlap primers and the scoring thresholds). Each fragment is assembled on its own
(`<sample>_F1`, `<sample>_F2`); the two are then scored over their overlap with their reads and
joined into one genome, unless they disagree (DISCORDANT: two or more fixed differences), in
which case they are reported separately and drug resistance comes from F1. Both kinds of sample
can be in one run.

### Profiles

| Profile | Description |
|---|---|
| `conda` | Conda environments (built on first run) |
| `mamba` | Micromamba solver |
| `site` | Pre-built micromamba environments — edit `conf/site.config` with your env paths |
| `docker` | Docker containers |
| `singularity` | Singularity/Apptainer containers |
| `test` | Built-in stub samplesheet for topology checks |
| `test_fragments` | The test profile with a mixed samplesheet: one full-genome and two two-fragment samples (simulated from HXB2) |
| `slurm` | SLURM cluster submission |

### References and site-specific parameters

| Parameter | Description |
|---|---|
| `--mapping_reference` | FASTA used for map_qc (Minimap2 → Qualimap), typically CRF01_AE; required for a full run |
| `--mapping_reference_gff` | GFF3 for the mapping reference (Qualimap gene coverage); required for a full run |
| `--snpeff_config` | Path to a `snpEff.config` containing the HIV genome entries |
| `--snpeff_datadir` | Directory containing the SnpEff database files (e.g. `data/K03455/`) |
| `--blast.core_nt_db` | BLAST `core_nt` database prefix (skipped if not set) |
| `--blast.los_alamos_db` | BLAST Los Alamos HIV database prefix (skipped if not set) |
| `--flye_mode` | `meta` (default, `flye --meta`) or `isolate` |
| `--kraken2_db` | Kraken2 database; turns on taxonomic read QC (`--kraken2_confidence`, default 0.0) |
| `--report` / `--report_bandage` | run report at the end of a full run (default on) / Bandage for graph images |

#### Los Alamos BLAST database

Two copies are bundled in `assets/blast/`:

- **Pre-built (recommended):** `LosAlamos_db.tar.gz` has the BLAST index files (66 MB). Extract
  it to a persistent location and point `--blast.los_alamos_db` at the prefix:

  ```bash
  tar -xzf assets/blast/LosAlamos_db.tar.gz -C /path/to/blast_dbs/
  virowatch run ... --blast.los_alamos_db /path/to/blast_dbs/LosAlamos_db
  ```

- **Rebuild from FASTA:** `LosAlamos_db.gz` is the raw sequence file (20 MB compressed), for
  rebuilding with custom taxid mappings (`gunzip -c` then `makeblastdb -dbtype nucl`).

Per-reference variant calling is configured in `conf/references.config`.
HXB2 (K03455.1) and CRF01_AE (AF164485.1) are pre-configured with the sequences bundled in
`assets/refs/`; edit the list to add references or use other copies. Site-specific defaults for all of
the above can be set in `conf/site.config` to avoid repeating them on every invocation.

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
│   ├── 00_kraken2/            (with --kraken2_db)
│   ├── 00_qualimap/
│   ├── 01_flye/
│   ├── 02_racon/
│   ├── 03_medaka_consensus/
│   ├── 04_quast/
│   ├── 05_blast/
│   ├── 05_medaka_variant/<REF>/
│   ├── sierrapy_result.0json
│   └── 01_flye_meta/, 02_racon_meta/, 03_medaka_consensus_meta/   (MetaFlye fallback)
├── <sample>/06_fragment_join/   (two-fragment samples: <sample>_genome.fa, join.json, overlap
│                                 scores, fragment consensus, SierraPy and BLAST of the genome)
├── multiqc/
├── pipeline_info/           (software versions, Nextflow reports, run settings)
├── manifest.json            (NosoGraph run manifest)
└── report/                  (run report: index.html, samples/, report_data.json)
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
- [`docs/REPORT_CONTRACT.md`](docs/REPORT_CONTRACT.md) — run report: inputs, `report_data.json` contract ([types](assets/report/virowatch_report.d.ts)), privacy rule
- [`CHANGELOG.md`](CHANGELOG.md) — version history
- [Wiki](https://github.com/STTLab/ViroWatch/wiki) (also the `wiki/` submodule): [Pipeline Quick-Start](https://github.com/STTLab/ViroWatch/wiki/Pipeline-Tutorial), [Knowledge graph Tutorial](https://github.com/STTLab/ViroWatch/wiki/Knowledge-graph-Tutorial)

## Figure 1 — Pipeline overview

| ![Figure 1: Pipeline overview](./README/Images/figure_1.png?raw=true "Figure 1")
|:--
| *Figure 1:* ONT reads → QC → de-novo assembly → polished consensus → variant calling and drug resistance profiling → graph database ingestion.

## Figure 2 — Knowledge graph schema

| ![Figure 2: Knowledge graph schema](./README/Images/figure_2.png?raw=true "Figure 2")
|:--
| *Figure 2:* Three-domain knowledge graph linking clinical, patient, and genomic data in Neo4j.

---

## Citation

Wattanasombat S, Tongjai S. ViroWatch: HIV-1 Oxford Nanopore Technologies genome surveillance pipeline [computer software]. GitHub; 2026. Available from: https://github.com/STTLab/ViroWatch

## STTLab Members

- Sara Wattanasombat
- Siripong Tongjai (PI)

Department of Microbiology, Faculty of Medicine, Chiang Mai University, Chiang Mai, 50200 Thailand

## License

Mozilla Public License 2.0 — see [`LICENSE`](LICENSE).
