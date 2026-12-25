# ViroWatch-HIV Changelog

## [0.3.0] - Unreleased

### Added

- **Two-fragment samples.** A sample sequenced as two overlapping amplicons has one samplesheet
  row per fragment, in the new optional `fragment` column; one row without a fragment is a full
  genome, as before, and both kinds can be in one run. The fragments, their expected HXB2 spans,
  the overlap primers and the scoring thresholds come from `--fragment_scheme` (default
  `assets/schemes/hiv1_2frag.json`: F1 HXB2 525–5211, F2 4900–9612). Any other row layout stops
  the run before any task, naming the sample. Each fragment is processed as `<sample>_<fragment>`;
  then the new `fragment_join` stage, ported from the lab's release scripts
  (`one_sample.sh`, `score_overlap.py`, `join_fragments.py`):
  - takes each fragment's usable contig (covering half its expected span, oriented to HXB2, a
    duplicated end copy cut off), else a read-seeded consensus (seed read polished twice with
    medaka), using `--fragment_subsample` reads (1000) picked with `--fragment_seed` (11);
  - scores the overlap with each fragment's reads between the overlap primers;
  - joins the fragments and polishes the genome once with all the reads (`<sample>_genome.fa`),
    then runs SierraPy and BLAST on it;
  - does not join when the overlap has 2 or more fixed differences (DISCORDANT), is outside
    100–600 bp or below 85% identity, or a fragment has no consensus. The fragments are then
    reported separately and SierraPy runs on F1 only.

  Everything is published to `<sample>/06_fragment_join/` (`join.json`, `overlap_score.tsv`,
  `fragment_source.tsv`, ...). The Airflow DAG runs `fragment_join` after `polish_consensus`.
- **MetaFlye fallback** (`--flye_meta_fallback`, default `true`, with `--flye_mode isolate`): an
  id whose isolate assembly gave no usable contig is assembled again with `flye --meta`, published
  to `01_flye_meta/`, `02_racon_meta/`, `03_medaka_consensus_meta/`. Usable: for a fragment a
  contig covering half its expected span, for a full genome any contig. Where the fallback ran,
  its consensus is the one SierraPy, BLAST, QUAST, the manifest and the report use.
- **NosoGraph manifest 1.3.** A two-fragment sample is one `sample_id` with read sets
  `<sample>_<fragment>` (each fragment's own results) and `<sample>_genome`: the joined genome (or,
  when not joined, the fragments) as `assembly_contigs` with `status`, `verdict`,
  `resistance_source`, `fragment_sources` and `overlap_score`, and the genome-level drug
  resistance and BLAST hits. Full-genome samples are unchanged. Checked with nosograph-py 1.3 and
  a Neo4j import.
- **Run report schema 1.2:** one index row per sample, a page per two-fragment sample
  (`report/genomes/<sample>.html`: fragments, overlap, verdict, HXB2 map, drug resistance),
  `genomes[]`, `samples[].fragment` / `sample_group` / `consensus_source`, and the new settings.
- **`test_fragments` profile:** one full-genome and two two-fragment samples, with F1/F2 reads
  simulated from HXB2 (`assets/test_data/simulate_fragments.py`; one has 3 fixed SNVs in the
  overlap and is DISCORDANT).
- New environment `envs/fragment_join.yaml` and its Seqera community container.
- **`--use_local_python`** (default `false`): every task runs with `PYTHONNOUSERSITE=1`, so Python
  packages in the user's `~/.local` are not used. On the lab server they had replaced the pinned
  Biopython (1.87 loaded instead of 1.85). `true` lets tasks use them. Recorded in
  `manifest_inputs.json` settings.

- **`--skip_sierrapy`** (default `false`): do not run SierraPy (Stanford HIVdb drug resistance).
  It is the user's choice only; the pipeline never sets it. When set:
  - it is recorded in `pipeline_info/manifest_inputs.json` (`settings.skip_sierrapy`);
  - `manifest.json` has no `hiv_drug_resistance` artifact (not an empty one), even if an earlier
    run left a SierraPy file in the outdir;
  - the run report says drug resistance was skipped. Report schema 1.1 adds
    `run.settings.skip_sierrapy` and `samples[].drug_resistance_status`.
  - The Airflow DAG has a `skip_sierrapy` param, passed to every stage.

### Fixed

- **NosoGraph import:** `manifest.json` named `consensus.fasta` (contigs `contig_N`) as the
  assembly, so NosoGraph stored contigs without the sample prefix. With two or more samples the
  import stopped ("contig ids must be unique across samples"), and every drug-resistance
  prediction was skipped, because SierraPy names contigs `<SID>_contig_N`. The manifest now
  names `consensus.contig_renamed.fa`; run folders without it still get `consensus.fasta`.
  To fix an existing run, re-run `bin/emit_manifest.py --outdir <outdir>` and import again.
- **Samplesheet paths:** a relative `fastq` path is read from the samplesheet's folder, so
  `-profile test` works from any launch folder. Sheets with paths relative to the launch
  folder still work.
- **Report:** a sample whose Flye failed and whose NanoStat summary could not be read was
  shown as "no output", although it had mapping QC and variants. It now shows "no assembly".
- **Work folder:** `work/` was pinned to the pipeline checkout, so intermediates of every run,
  real data included, landed in the code folder. It is now Nextflow's default, `work/` in the
  launch folder; `-work-dir` still sets it.
- **BLAST:** blastn no longer uses `-mt_mode 1`, which does not help on a database as large as
  core_nt, and the `site` profile runs one BLASTN at a time: two concurrent core_nt searches
  crashed blastn (exit 139), costing over an hour before the retry.
- **`--report false`** on the command line still built the report: Nextflow passes the value as
  the text "false", which counted as true. Boolean flags now accept only true or false.

### Documentation

- How to let the other samples finish when a step other than Flye fails
  (`errorStrategy = 'ignore'` in a `-c` config; Flye failures are already ignored), and that
  `--medaka_model` must match the basecaller.

## [0.2.0] - 2026-12-23

ViroWatch had two lines without shared history, both from `e68fb51`: the published v0.1.0
(one Nextflow process running `bin/virowatch_run.sh`) and the 1.0.0dev nf-core rewrite below.
0.2.0 joins them in one merge commit and continues the nf-core pipeline; v0.1.0's history and
tag are unchanged. Versioning continues from v0.1.0 (1.0.0dev was never released).

### Changed

- **Pipeline:** the nf-core DSL2 pipeline (stages, `0N_` layout, Airflow DAG, NosoGraph run
  manifest) replaces the `bin/virowatch_run.sh` monolith.
- **Output layout differs from v0.1.0:** `00_nanostat/`, `01_flye/`, `03_medaka_consensus/`,
  `05_blast/`, `05_medaka_variant/<REF>/`, `sierrapy_result.0json`. v0.1.0 used `nanostat/`,
  `flye/`, `medaka_consensus/`, `blast/`, `variants/`, `sierrapy.json`, so v0.1.0 outputs need
  path mapping to be read by 0.2.0 tools.
- **References:** `assets/refs/` now holds the real K03455.1 (HXB2) and AF164485.1 (CRF01_AE)
  instead of 139 bp placeholders. `HXB2.gff` is generated from the GenBank CDS features.
- **Default references** (`conf/references.config`) point to `assets/refs/` instead of paths on one
  workstation.
- **Nextflow 24.04 or later** is required (was 23.10), for `process.resourceLimits`.
- **An unknown `--stage`** stops the run; it used to run the full pipeline.
- **Nextflow syntax:** no `nextflow lint` warnings (`channel` factories, no `projectDir` or `when:`
  in processes). `ext.when` is no longer read; use `process.when` in a config.
- **Licence:** MPL-2.0 (from v0.1.0).
- **Folder names** are defined once in `bin/virowatch_layout.py`, used by `emit_manifest.py` and
  the report.

### Added

- **Kraken2 read QC** (from v0.1.0), optional (`--kraken2_db`, `--kraken2_confidence`) → `<SID>/00_kraken2/`.
- **`--flye_mode meta|isolate`** (default meta, unchanged behaviour).
- **Recorded run settings:** `manifest_inputs.json` gains `settings` (medaka model, Flye mode,
  chopper, Kraken2, mapping reference).
- **Run report** (`bin/virowatch_report.py`): `<outdir>/report/` with `index.html`, one page per
  sample and `report_data.json`.
  - Types: `assets/report/virowatch_report.d.ts`; contract: `docs/REPORT_CONTRACT.md`.
  - Runs at the end of a full run, as `--stage report`, and as an Airflow task.
  - Sample IDs only; no patient data.
- **Chopper settings** (`q`, `minlength`, `maxlength`) are described in `nextflow_schema.json`.
- **From v0.1.0:** pre-built Los Alamos BLAST DB (`assets/blast/LosAlamos_db.tar.gz`), wiki
  submodule, citation.

### Fixed

- **Containers:** 10 modules named image tags that do not exist (flye, quast, medaka, bcftools,
  sierrapy, blast, minimap2/racon), and the report image had no Python. All now use
  `quay.io/biocontainers` images.
- **`--max_cpus`, `--max_memory`, `--max_time`** had no effect; they are now ceilings.
- **`--chopper.q 12`** (or any single chopper or blast value) set the others to `null`.
- **BLAST databases and SnpEff config that are not set** were passed on as `NO_DB` and
  `NO_SNPEFF_CONFIG`, which failed the run. BLASTN now skips an unset database; SnpEff uses its own
  config.
- **Failures inside a pipe** (e.g. `chopper | gzip`) were missed; tasks now run with `pipefail`.
- **`00_qualimap/`** lacked `qualimapReport.html` and `comp-counts.counts`, which the output contract lists.
- **`multiqc/` and `software_versions.yml`** ignored an `outdir` set by a profile (`-profile test`
  wrote them to `./results`).
- **BLAST databases, taxonomy folder and SnpEff data folder** could not be seen by the tools under
  docker/singularity; they are now process inputs. A wrong database path stops the run at the start.
- **Medaka** wrote index files next to the reference, where parallel samples could overwrite each
  other's; each task now uses its own copy.
- **`-profile test,docker`** filtered out every test read; the test profile now has its own chopper
  settings, and the run passes with real tools (21 tasks, one BLAST database).
- **Qualimap** ran out of memory on larger samples (seen at 11.5k reads): its launcher gives Java
  1,200 MB whatever the task reserves. It now gets 80% of the task memory.
- **`software_versions.yml`** had no SnpEff entry and an empty Qualimap version.
- **`bin/virowatch` on macOS** rejected every input file (it needed GNU `realpath`).
- **Run report:** a `--hxb2` path that does not exist no longer stops it. A note is added when the
  SnpEff database has no PR/RT/IN genes, where the mutation table would only say "none".

### Not carried over from v0.1.0

- `report/kg_export.py`, `report/meta_kg_export.py` and the Cypher templates (graph CSV export).
  Graph loading goes through the NosoGraph run manifest.
- `report/render.py` with `--vl_csv`/`--cd4_csv`: patient data is not read by the pipeline. The
  clinical report is still to be designed.

## [1.0.0dev] - 2026-06-14

### Added

- Full Nextflow DSL2 / nf-core pipeline (Phases 1–5)
- **Phase 1:** `read_qc` (SeqKit rmdup → Chopper → NanoStat), `map_qc` (Minimap2 → Qualimap BamQC), `assembly` (Flye meta-HQ), `polish_consensus` (Racon ×3 → Medaka)
- **Phase 2:** `variant` (Medaka-variant → BCFTOOLS_PREP → SnpEff per-reference fan-out), `sequence_analyses` (SierraPy Stanford HIVDB + BLASTN single-DB parallel)
- **Phase 3:** `aggregate_qc` (QUAST + MultiQC + software versions manifest); stub-run 22/22 green
- **Phase 4:** Airflow DAG (`airflow/virowatch_hiv_dag.py`) — one `BashOperator` per stage with proper parallelism and `-resume`
- **Phase 5:** nf-core lint clean (0 failures, 133 passed); e2e validated with 5 real ONT HIV-1 samples; `site` profile for pre-built micromamba environments; resource labels right-sized for viral genomes
- `--stage` dispatch (replaces deprecated `-entry`); Airflow uses `--stage <name>`
- Per-sample output layout `0N_` stable contract for `nosograph-py` ingestion
- **NosoGraph Run Manifest emission:** `bin/emit_manifest.py` scans the completed outdir and writes `manifest.json` (organism, references id→accession, per-sample artifacts). Decouples the graph layer from ViroWatch's internal layout; ViroWatch stays graph-unaware and PII-free. `params.organism` added; reference `name` added to `conf/references.config`. Spec owned by NosoGraph (`nosograph-py/docs/MANIFEST.md`)
  - **Orchestrator-agnostic, dual-mode.** The pipeline self-describes the run in `pipeline_info/manifest_inputs.json` (`run_id`, producer name/version from `manifest{}`, organism + references from config), so the emitter needs only `--outdir`. A direct `nextflow run` (stage `all`) emits the manifest itself via `workflow.onComplete`; Airflow runs per-stage tasks (never `all`) and emits via its post-`aggregate_qc` task — the two paths never overlap. Any explicit flag (`--references`/`--organism`/`--run-id`/`--producer-*`) overrides the inputs file, so any orchestrator can inject its own run id
  - `producer.run_id` defaults to the **Nextflow session id** (the common engine in both modes); overridable via `emit_manifest.py --run-id`
  - Organism `taxid`/`sciname` resolved from the reference accession via `blastdbcmd` against the **los_alamos** DB (order: cache → BLAST → configured organism fallback, with a warning); successful lookups memoised to `pipeline_info/taxid_cache.json`. Degrades gracefully (no `--taxid-db`, missing `blastdbcmd`, or unindexed accession → config fallback), so CI/stub runs are unaffected
- nf-core lint configuration (`.nf-core.yml`) suppressing community-pipeline-only infrastructure checks
- `conf/site.config` mapping all 16 processes to pre-built micromamba environments

### Fixed

- **Flye argparse:** `--nano-hq` hardcoded before `${reads}` in `modules/local/flye.nf`; argparse requires reads immediately after the read-type flag — placing `--meta` between them triggered "expected at least one argument"
- **SierraPy output filename:** actual output is `sierrapy_result.0json` (no dot before `json`); SierraPy's `os.path.splitext` on a prefix without extension sets `ext='json'` (no leading dot), producing `<prefix>.<idx>json`
- **Micromamba activation:** `conda.useMicromamba = true` in `site` and `mamba` profiles — `useMamba` calls the `mamba` binary which is not installed
- **Flye OOM:** `process_high` memory label reduced from 72 GB to 24 GB; `process_medium` from 36 GB to 12 GB — generic nf-core defaults sized for eukaryotes far exceeded available RAM for a 5-sample HIV-1 run on a workstation; `maxForks = 1` added to FLYE to serialize CPU-intensive assembly
- **bgzip reindex:** `bgzip --index` → `bgzip -r` in `annotate_genes.nf` (cannot re-index an existing BGZF file with `--index`)
- **SnpEff BCF input:** `bcftools +fill-tags` emits `-Ov` (plaintext VCF) for SnpEff; binary BCF (`-Ob`) caused SnpEff to crash
- **Container coverage:** `SNPEFF`/`ANNOTATE_GENES` split from a problematic combined process into `BCFTOOLS_PREP` (bcftools Wave container) + `SNPEFF` (snpEff container); one tool per process
- **Variant stage silent no-op:** `refsChannel()` now emits `log.warn` when the references list has no non-null fasta entries
- **No-contig samples hard-fail:** `errorStrategy 'ignore'` added to FLYE to match legacy bash skip behaviour for samples with insufficient reads

### Changed

- `conf/base.config` resource labels right-sized for viral genome workloads (HIV-1 ~10 kb)
- `modules/local/flye.nf` — `--nano-hq` hardcoded before reads; `--meta` moved to `ext.args` only
- `lib/Utils.groovy` removed (unused; nf-core 4.x lint requires removal)
