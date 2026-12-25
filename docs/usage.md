# ViroWatch-HIV — Usage

## Introduction

ViroWatch-HIV is a Nextflow DSL2 pipeline for Oxford Nanopore HIV-1 surveillance.
It processes ONT reads through QC → de-novo assembly → consensus polishing →
variant calling and drug-resistance profiling, with aggregated QC reporting.

## Prerequisites

- **Nextflow** ≥ 24.04.0 — <https://www.nextflow.io>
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

Other columns (such as `patient_id` and `specimen_id`) are accepted but not read: the pipeline
handles sample IDs only, and patient data is linked downstream.

A relative `fastq` path is read from the samplesheet's own folder, so the sheet works
whatever folder you launch from. (A path relative to the launch folder, as older sheets
used, is still found when no such file sits next to the sheet.)

### Two-fragment samples

A sample sequenced as two overlapping amplicons has one row per fragment, named in the
optional `fragment` column:

```csv
sample,fastq,fragment
S01,/data/reads/S01.fastq.gz,
S02,/data/reads/S02_F1.fastq.gz,F1
S02,/data/reads/S02_F2.fastq.gz,F2
```

The fragments come from the scheme, `--fragment_scheme` (default
`assets/schemes/hiv1_2frag.json`): F1 and F2, their expected HXB2 spans, the primers inside
their overlap, and the scoring thresholds. A sample is either one row without a fragment or
exactly one row per fragment of the scheme; anything else stops the run before any task, naming
the sample. Reads pooled at library prep must be split by fragment beforehand.

Each fragment goes through the pipeline as `<sample>_<fragment>`, as any sample does. Then, per
sample (`<sample>/06_fragment_join/`):

1. Each fragment's consensus: its usable Flye contig (one covering half its expected span,
   oriented to HXB2, a duplicated end copy cut off), else the MetaFlye contig (with
   `--flye_mode isolate`), else a consensus seeded from one read and polished twice with medaka.
   `fragment_source.tsv` says which.
2. The overlap is found by aligning the two consensus sequences. Outside 100–600 bp, or below
   85% identity, the sample is not joined.
3. Each fragment's reads (`--fragment_subsample` of them, picked with `--fragment_seed`) are
   mapped to the joined candidate and compared column by column between the primers. Two or more
   fixed differences: DISCORDANT, not joined. Otherwise the fragments are joined at a confident
   column and the genome is polished once with all the reads: `<sample>_genome.fa`.
4. SierraPy and BLAST run on the genome; when not joined, SierraPy runs on F1 only (PR, RT and
   IN lie in F1).

`join.json` and `overlap_score.tsv` record the verdict and the numbers behind it. ViroWatch
reports what it did; it does not filter or curate samples.

## Running the full pipeline

```bash
nextflow run STTLab/ViroWatch \
  --input samplesheet.csv \
  --outdir results/ \
  --mapping_reference /path/to/CRF01_AE.fa \
  --mapping_reference_gff /path/to/CRF01_AE.gff \
  -profile conda \
  -resume
```

`--mapping_reference` and `--mapping_reference_gff` are required for a full run. Copies of both
files are in `assets/refs/`.

Variant calling uses the references in `conf/references.config` (HXB2 and CRF01_AE, bundled in
`assets/refs/`).

For SnpEff annotation, pass a SnpEff config that has the reference genomes (`K03455`,
`AF164485`) and its data directory. Without `--snpeff_config`, SnpEff's own config is used:

```bash
nextflow run STTLab/ViroWatch \
  --input samplesheet.csv \
  --outdir results/ \
  --mapping_reference /path/to/CRF01_AE.fa \
  --mapping_reference_gff /path/to/CRF01_AE.gff \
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
| `test_fragments` | Mixed samplesheet: one full-genome and two two-fragment samples (simulated from HXB2), `--flye_mode isolate` |
| `slurm` | Submit all processes to SLURM |

Combine profiles with commas: `-profile test,docker`.

To use pre-built micromamba environments (fastest startup, no env resolution), use
`-profile site` and edit the env paths in `conf/site.config` to match your installation.

## Topology smoke-test (no bioinformatics tools required)

To verify that the pipeline is installed and configured correctly, run the topology smoke test. Nextflow simulates each task (no real analysis) and writes placeholder outputs.
This provides a fast way to verify pipeline wiring, channel connectivity, process dependencies, and configuration before running on real data.

```bash
nextflow run . -profile test -stub-run
nextflow run . -profile test_fragments -stub-run    # with two-fragment samples
```

This exercises the full Nextflow DAG (22 processes; more with `test_fragments`) without
invoking any tools.

## Staged execution (Airflow mode)

Each stage can be run independently using `--stage <name>`.
The stage reads prior outputs from `--outdir` via published path globs.

```bash
OUTDIR=/data/vw_run_001

nextflow run . --stage read_qc          --input samplesheet.csv --outdir $OUTDIR -profile conda -resume
nextflow run . --stage map_qc           --outdir $OUTDIR -profile conda -resume \
  --mapping_reference assets/refs/CRF01_AE.fa --mapping_reference_gff assets/refs/CRF01_AE.gff
nextflow run . --stage assembly         --outdir $OUTDIR -profile conda -resume
nextflow run . --stage polish_consensus --outdir $OUTDIR -profile conda -resume
nextflow run . --stage fragment_join    --outdir $OUTDIR -profile conda -resume
nextflow run . --stage variant          --outdir $OUTDIR -profile conda -resume
nextflow run . --stage sequence_analyses --outdir $OUTDIR -profile conda -resume
nextflow run . --stage aggregate_qc     --outdir $OUTDIR -profile conda -resume
python3 bin/emit_manifest.py            --outdir $OUTDIR
nextflow run . --stage report           --outdir $OUTDIR -profile conda
```

See `airflow/virowatch_hiv_dag.py` for Airflow automation that orchestrates these
stages with proper parallelism (`map_qc` ‖ `assembly`; `variant` ‖ `sequence_analyses` ‖
`fragment_join`). Pass the same settings (e.g. `--flye_mode isolate`) to every stage.

## Key parameters

| Parameter | Description | Default |
|---|---|---|
| `--input` | Samplesheet CSV path | *required* |
| `--outdir` | Published results directory | `./results` |
| `--stage` | Stage selector (see above) | `all` |
| `--mapping_reference` | QC mapping reference FASTA (CRF01_AE) | *required for `all`, `map_qc`* |
| `--mapping_reference_gff` | GFF3 annotation for the mapping reference | *required for `all`, `map_qc`* |
| `--medaka_model` | Medaka model; must match the basecaller model the reads were called with | `r1041_e82_400bps_sup_v5.2.0` |
| `--flye_mode` | `meta` (`flye --meta`) or `isolate` | `meta` |
| `--flye_meta_fallback` | With `--flye_mode isolate`: assemble again with `flye --meta` when the isolate assembly gave no usable contig (a fragment: none covering half its expected span; a full genome: none at all). Published to `01_flye_meta/`, `02_racon_meta/`, `03_medaka_consensus_meta/`; that consensus is then the one SierraPy, BLAST and the manifest use | `true` |
| `--fragment_scheme` | Fragment scheme JSON for two-fragment samples | `assets/schemes/hiv1_2frag.json` |
| `--fragment_subsample` | Reads per fragment for the read-seeded consensus, the overlap scoring and the genome polish | `1000` |
| `--fragment_seed` | Seed for picking those reads | `11` |
| `--kraken2_db` | Kraken2 database; turns on taxonomic read QC | `null` (off) |
| `--kraken2_confidence` | Kraken2 confidence threshold | `0.0` |
| `--skip_sierrapy` | Do not run SierraPy (drug resistance). The manifest then has no `hiv_drug_resistance` artifact and the report says "skipped". Under `--stage`, pass it to every stage | `false` |
| `--blast.core_nt_db` / `--blast.los_alamos_db` | BLAST database prefixes; one that is not set is skipped | `null` |
| `--blast.taxdb` | BLASTDB taxonomy directory (scientific names) | `null` |
| `--report` | Build the run report at the end of a full run | `true` |
| `--report_hxb2` / `--report_blastn` / `--report_bandage` | Run report inputs, see [`REPORT_CONTRACT.md`](REPORT_CONTRACT.md) | `null` |
| `--use_local_python` | Let tasks use Python packages from `~/.local` (`pip install --user`). By default every task runs with `PYTHONNOUSERSITE=1`, so such packages cannot override the versions in the pipeline's environments | `false` |
| `--snpeff_config` | Path to custom SnpEff config file | `null` (SnpEff's own) |
| `--snpeff_datadir` | Path to SnpEff data directory (passed as `-dataDir`) | `null` |
| `--publish_dir_mode` | Nextflow publishDir mode | `copy` |
| `--max_cpus` | CPU ceiling per process | `32` |
| `--max_memory` | Memory ceiling per process | `128.GB` |
| `--max_time` | Walltime ceiling per process | `240.h` |

Full schema: [`nextflow_schema.json`](../nextflow_schema.json)

## References configuration

Per-reference variant calling is driven by `conf/references.config`. Two references are
pre-configured with the bundled sequences (HXB2 K03455.1 and CRF01_AE AF164485.1). To use
other copies or add references, edit the list in the same format:

```groovy
params {
    references = [
        [ id: 'HXB2', accession: 'K03455.1', name: 'HIV-1 HXB2',
          fasta: '/path/to/K03455.1.fa', gff: null, snpeff_db: 'K03455' ],
        [ id: 'CRF01_AE', accession: 'AF164485.1', name: 'HIV-1 CRF01_AE',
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
│   ├── 00_kraken2/                    # Kraken2 report (with --kraken2_db)
│   ├── 00_qualimap/                   # Qualimap BamQC
│   ├── 01_flye/                       # Flye draft assembly
│   ├── 02_racon/                      # Racon polished intermediates
│   ├── 03_medaka_consensus/           # Medaka consensus
│   ├── 04_quast/                      # QUAST assembly QC
│   ├── 05_blast/                      # BLASTN results (per configured database)
│   ├── 05_medaka_variant/<REF>/       # Annotated VCF per reference
│   ├── sierrapy_result.0json          # Stanford HIVDB drug resistance
│   └── 0{1,2,3}_*_meta/               # MetaFlye fallback (--flye_mode isolate)
├── <sample>/06_fragment_join/         # Two-fragment samples (the fragments are <sample>_F1/, _F2/):
│   ├── join.json                      #   status, verdict, fragment sources, overlap numbers
│   ├── overlap_score.tsv, overlap_columns.tsv, overlap_reads.tsv, candidate.fa, F1/F2.bam
│   ├── <sample>_genome.fa             #   joined and polished genome (joined only)
│   ├── <sample>_F1.fa, <sample>_F2.fa, <sample>_fragments.fa, fragment_source.tsv
│   ├── sierrapy_result.0json          #   drug resistance: genome, or F1 when not joined
│   └── 05_blast/                      #   BLAST of the genome
├── multiqc/                           # MultiQC aggregated report
├── pipeline_info/                     # Nextflow execution reports + software versions
├── manifest.json                      # NosoGraph run manifest
└── report/                            # Run report (index.html, samples/, report_data.json)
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

Override one with e.g. `--chopper.q 12` (the others keep their defaults), or edit `nextflow.config`.

## Resource tuning

Resource labels in `conf/base.config` are sized for viral genome workloads (HIV-1 ~10 kb):

| Label | CPUs | Memory | Time |
|---|---|---|---|
| `process_single` | 1 | 2 GB | 2 h |
| `process_low` | 4 | 6 GB | 4 h |
| `process_medium` | 8 | 12 GB | 8 h |
| `process_high` | 16 | 24 GB | 16 h |

`--max_cpus`, `--max_memory` and `--max_time` are ceilings: a larger request is lowered to them.
Set them to what the machine has, e.g. `--max_cpus 8 --max_memory 16.GB` on a laptop.
For HPC clusters, use `-profile slurm` and adjust process-level resource requests
in `conf/base.config`.

On a single workstation, Flye is serialized (`maxForks = 1` in `conf/site.config`)
to prevent multiple CPU-intensive assemblies from competing for RAM.

## Keeping a run going when one sample fails

A Flye failure never stops the run: Flye is set to `errorStrategy 'ignore'` in
`modules/local/flye.nf`, because some samples cannot be assembled. A failure in any other
step stops new tasks from starting, and the run ends once the running ones finish. When
other steps are expected to fail on some samples, for example on fragments with only a
handful of reads, let the other samples finish with a config file passed by `-c`:

```groovy
// keep_going.config
process {
    errorStrategy = 'ignore'
}
```

```bash
nextflow run . -profile site --input samplesheet.csv --outdir results -c keep_going.config
```

The run then ends with exit status 0, so check which tasks failed: the log ends with
`failed=N`, and `pipeline_info/` lists each task. A failed sample has no outputs from the
steps that depend on the failed one. If Flye or Racon fails, for example, the sample has no
consensus, drug-resistance prediction or BLAST hits, but its read QC and its variants
(called from the mapped reads) are still there, in the manifest and the report too.

To ignore failures of one process only, use `withName`, e.g.
`withName: 'RACON' { errorStrategy = 'ignore' }`.
