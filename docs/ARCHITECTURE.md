# ViroWatch-HIV — Architecture

> **Status (2026-06-14):** Phases 1–5 complete. Pipeline runs `-stub-run` end-to-end (22
> processes) and per-stage; e2e validated with 5 real ONT HIV-1 samples (CRF01_AE); nf-core lint
> 0 failures (133 passed). See *Phased build plan* below.

---

## What this pipeline is

`virowatch-hiv` is a **Nextflow DSL2** pipeline (nf-core conventions) for HIV-1
surveillance from Oxford Nanopore R10.4.1 sup reads. It replaces four fragmented bash
scripts with a portable, config-driven, resumable pipeline that feeds the `nosograph-py`
graph-database library.

**Input:** a CSV samplesheet (`sample,fastq`; other columns are not read).
**Output:** per-sample `0N_` directories (see *Output contract* below) consumed by
`nosograph-py` for Neo4j graph ingestion.

---

## Repository layout

```
ViroWatch/
├── main.nf                      # single workflow entry; --stage param selects stage
├── nextflow.config              # params + profiles (conda/docker/singularity, local/slurm, test)
├── nextflow_schema.json         # parameter documentation (nf-core schema format)
├── conf/
│   ├── base.config              # per-process resource labels
│   ├── modules.config           # publishDir → 0N_ layout + ext.args per process
│   ├── references.config        # per-reference list (HXB2 K03455.1 + CRF01_AE AF164485.1)
│   ├── site.config              # pre-built micromamba env per process (-profile site)
│   ├── test.config              # tiny test profile (vendored FASTQ + bundled refs)
│   └── test_fragments.config    # test + mixed full-genome / two-fragment samplesheet (0.3.0)
├── bin/
│   ├── virowatch                # CLI wrapper: builds the samplesheet, calls nextflow run
│   ├── virowatch_layout.py      # the 0N_ output paths (single definition)
│   ├── emit_manifest.py         # NosoGraph run manifest
│   ├── fragment_pick.py         # usable contig per id (MetaFlye fallback, fragment consensus)
│   ├── fragment_join.py         # two-fragment overlap score and join
│   └── virowatch_report.py      # run report (report_data.json + HTML)
├── assets/
│   ├── schema_input.json        # samplesheet schema (documentation)
│   ├── samplesheet_test.csv     # test samplesheet
│   ├── samplesheet_test_fragments.csv  # test_fragments samplesheet
│   ├── schemes/hiv1_2frag.json  # two-fragment scheme (F1/F2 spans, overlap primers, thresholds)
│   ├── refs/                    # HXB2 (K03455.1) and CRF01_AE (AF164485.1) FASTA + GFF
│   ├── test_data/               # ~100-read test FASTQ; simulated F1/F2 reads (simulate_fragments.py)
│   ├── blast/                   # Los Alamos BLAST DB (pre-built + FASTA)
│   ├── report/                  # report_data.json types
│   └── gql/                     # sierrapy custom GraphQL queries
├── modules/local/               # one process per tool
│   ├── seqkit_rmdup.nf          # Phase 1
│   ├── chopper.nf               # Phase 1
│   ├── nanostat.nf              # Phase 1
│   ├── kraken2.nf               # 0.2.0    (optional read-set QC)
│   ├── minimap2_align.nf        # Phase 1  (minimap2 + samtools sort/index/stats)
│   ├── qualimap_bamqc.nf        # Phase 1  (bamqc + comp-counts)
│   ├── flye.nf                  # Phase 1
│   ├── racon.nf                 # Phase 1  (3 rounds internally)
│   ├── medaka_consensus.nf      # Phase 1
│   ├── medaka_variant.nf        # Phase 2  (per-reference variant calling)
│   ├── bcftools_prep.nf         # Phase 2  (bcftools reheader + fill-tags)
│   ├── snpeff.nf                # Phase 2  (SnpEff ann)
│   ├── annotate_genes.nf        # Phase 2  (bcftools annotate + bgzip/index)
│   ├── sierrapy.nf              # Phase 2  (Stanford HIVdb HIVDR)
│   ├── blastn.nf                # Phase 2  (core_nt + los_alamos, TSV+JSON)
│   ├── quast.nf                 # Phase 3  (assembly quality assessment)
│   ├── multiqc.nf               # Phase 3  (aggregate QC report)
│   ├── custom_dumpsoftwareversions.nf  # Phase 3  (software versions manifest)
│   ├── virowatch_report.nf      # 0.2.0    (--stage report)
│   ├── fragment_pick.nf         # 0.3.0    (usable contig; MetaFlye fallback decision)
│   ├── fragment_reads.nf        # 0.3.0    (subsampled fragment reads)
│   ├── readseed_seed.nf         # 0.3.0    (seed read for the read-seeded consensus)
│   └── fragment_join.nf         # 0.3.0    (overlap score and join)
├── subworkflows/local/
│   ├── read_qc.nf               # Phase 1
│   ├── map_qc.nf                # Phase 1
│   ├── assembly.nf              # Phase 1
│   ├── polish_consensus.nf      # Phase 1
│   ├── variant.nf               # Phase 2  (per-ref fan-out)
│   ├── sequence_analyses.nf     # Phase 2
│   ├── aggregate_qc.nf          # Phase 3  (QUAST + MULTIQC + versions)
│   ├── meta_fallback.nf         # 0.3.0    (MetaFlye fallback)
│   ├── join_fragments.nf        # 0.3.0    (two-fragment samples)
│   └── stage_io.nf              # Phase 1  (disk-based channel rebuild for --stage mode)
├── envs/                        # 9 conda yamls (see Environments and containers)
├── legacy/                      # original bash scripts (behavioural reference only)
├── airflow/
│   └── virowatch_hiv_dag.py     # Phase 4 — trigger DAG (one BashOperator per --stage)
└── docs/                        # this file, usage.md, REPORT_CONTRACT.md
```

---

## Dataflow

```
samplesheet
    │
    ▼
SEQKIT_RMDUP ──► CHOPPER ──┬──► NANOSTAT, KRAKEN2 (optional)                  (read_qc)
                           │
                           ├──► MINIMAP2_ALIGN ──► QUALIMAP_BAMQC             (map_qc)
                           │
                           ├──► × each reference ──► MEDAKA_VARIANT ──► BCFTOOLS_PREP
                           │                           ──► SNPEFF ──► ANNOTATE_GENES  (variant)
                           │
                           └──► FLYE ──► RACON ──► MEDAKA_CONSENSUS           (assembly, polish_consensus)
                                                        │   └─ --flye_mode isolate, no usable contig:
                                                        │      PICK_ISOLATE ──► FLYE_META ──► RACON_META ──► MEDAKA_CONSENSUS_META
                                                        │
                                                        ├──► two-fragment samples, per fragment:            (fragment_join)
                                                        │      FRAGMENT_PICK (isolate, MetaFlye) or READSEED_SEED ──► medaka ×2
                                                        │      FRAGMENT_READS; per sample: FRAGMENT_JOIN ──► MEDAKA_GENOME
                                                        │      ──► SIERRAPY + BLASTN on the genome (SIERRAPY on F1 when not joined)
                                                        │
                                                        ├──► SIERRAPY         (sequence_analyses)
                                                        ├──► BLASTN × each configured database
                                                        └──► QUAST            (aggregate_qc)

NANOSTAT, KRAKEN2, QUALIMAP, FLYE, QUAST outputs + software versions ──► MULTIQC
published outdir ──► emit_manifest.py ──► manifest.json ──► virowatch_report.py ──► report/
                                               └──► nosograph-py ingest (downstream)
```

---

## Stage dispatch (`--stage`)

Nextflow 26 removed the `-entry` flag. Stages are selected via `params.stage`:

| `--stage` value | Processes | Reads from | Publishes to |
|---|---|---|---|
| `read_qc` | SEQKIT_RMDUP → CHOPPER → NANOSTAT (+ KRAKEN2 with `--kraken2_db`) | `--input` samplesheet | `<SID>/`, `00_nanostat/<SID>/`, `00_kraken2/` |
| `map_qc` | MINIMAP2_ALIGN → QUALIMAP_BAMQC | `outdir/*/*.filtered.fq.gz` | `00_qualimap/` |
| `assembly` | FLYE | `outdir/*/*.filtered.fq.gz` | `01_flye/` |
| `polish_consensus` | RACON ×3 → MEDAKA_CONSENSUS (+ MetaFlye fallback with `--flye_mode isolate`: PICK_ISOLATE → FLYE_META → RACON_META → MEDAKA_CONSENSUS_META) | filtered_fq + `01_flye/` | `02_racon/`, `03_medaka_consensus/` (+ `01_flye_meta/`, `02_racon_meta/`, `03_medaka_consensus_meta/`) |
| `fragment_join` | per fragment FRAGMENT_PICK / READSEED_SEED + medaka ×2, FRAGMENT_READS; per sample FRAGMENT_JOIN → MEDAKA_GENOME → SIERRAPY + BLASTN | fragment ids (`pipeline_info/sample_groups.tsv`): filtered_fq, `01_flye*/assembly_info.txt`, `03_medaka_consensus*/` | `<sample>/06_fragment_join/` |
| `variant` | MEDAKA_VARIANT ×ref → BCFTOOLS_PREP → SNPEFF → ANNOTATE_GENES | `outdir/*/*.filtered.fq.gz` | `05_medaka_variant/<REF>/` |
| `sequence_analyses` | SIERRAPY + BLASTN | `outdir/*/03_medaka_consensus{_meta,}/consensus.contig_renamed.fa` (MetaFlye's where it exists) | `sierrapy_result.0json`, `05_blast/` |
| `aggregate_qc` | QUAST + CUSTOM_DUMPSOFTWAREVERSIONS + MULTIQC | `outdir/*/03_medaka_consensus/consensus.fasta` + full outdir scan | `04_quast/`, `multiqc/`, `pipeline_info/` |
| `report` | VIROWATCH_REPORT | the published outdir (after `emit_manifest.py`) | `report/` |
| `all` (default) | all of the above in one run (manifest and report are built in `workflow.onComplete`) | `--input` samplesheet | everything above |

Any other value stops the run with an error.

**Airflow invocation** (see `airflow/virowatch_hiv_dag.py`):
```bash
nextflow run . --stage read_qc           --outdir <outdir> --input <samplesheet> -resume
nextflow run . --stage map_qc            --outdir <outdir> --mapping_reference <fa> --mapping_reference_gff <gff> -resume
nextflow run . --stage assembly          --outdir <outdir> -resume
nextflow run . --stage polish_consensus  --outdir <outdir> -resume
nextflow run . --stage fragment_join     --outdir <outdir> -resume
nextflow run . --stage variant           --outdir <outdir> -resume
nextflow run . --stage sequence_analyses --outdir <outdir> -resume
nextflow run . --stage aggregate_qc      --outdir <outdir> -resume
python3 bin/emit_manifest.py             --outdir <outdir>
nextflow run . --stage report            --outdir <outdir> -resume
```

Stages communicate through the published `0N_` files on disk (`stage_io.nf` rebuilds input
channels from `params.outdir` globs), not in-memory channels — this is what makes
`-resume` boundaries work across separately-invoked runs.

---

## Output contract (`0N_` layout)

`nosograph-py` locates all inputs by this layout. **Do not drift from it.** The folder names are
defined once in `bin/virowatch_layout.py` (used by `emit_manifest.py` and `virowatch_report.py`);
change that module and this table together.

| Path (under `<outdir>/<SID>/`) | Tool | Key files |
|---|---|---|
| `<SID>.dedup.fq.gz` | seqkit rmdup | deduplicated reads |
| `<SID>.filtered.fq.gz` | chopper | quality/length-filtered reads |
| `00_nanostat/<SID>/` | NanoStat | read-QC text summary |
| `00_kraken2/` | Kraken2 *(optional, 0.2.0; with `--kraken2_db`)* | `<SID>.kraken2.report.txt` |
| `00_qualimap/` | Qualimap BamQC + comp-counts | `genome_results.txt`, `qualimapReport.html`, `comp-counts.counts` |
| `01_flye/` | Flye | `assembly.fasta`, `assembly_info.txt`, `assembly_graph.gfa` |
| `02_racon/` | Racon ×3 | `racon_iter_{1,2,3}.fa`, `final_polished.fa`, `overlap_iter_*.paf` |
| `03_medaka_consensus/` | Medaka | `consensus.fasta`, `consensus.contig_renamed.fa` |
| `04_quast/` | QUAST *(Phase 3)* | `report.{txt,tsv,html}` |
| `05_blast/` | BLAST+ *(Phase 2)* | `medaka_consensus.fa.<db>.blast.{tsv,json}` |
| `05_medaka_variant/<REF>/` | medaka_variant + SnpEff *(Phase 2)* | `medaka.annotated.vcf.gz` |
| `sierrapy_result.0json` | sierrapy (Stanford HIVdb) *(Phase 2)* | HIVDR import source |
| `01_flye_meta/`, `02_racon_meta/`, `03_medaka_consensus_meta/` | MetaFlye fallback *(0.3.0; `--flye_mode isolate`)* | as `01_flye/`, `02_racon/`, `03_medaka_consensus/`; where present, the consensus SierraPy, BLAST, QUAST and the manifest use |

Two-fragment samples *(0.3.0)*: each fragment is a `<SID>` = `<sample>_<fragment>` with the layout
above, and the sample has a folder of its own holding only `06_fragment_join/`:

| Path (under `<outdir>/<sample>/06_fragment_join/`) | Tool | Key files |
|---|---|---|
| `join.json`, `fragment_source.tsv` | `bin/fragment_join.py` | status (`joined`, `not_joined_discordant`, `not_joined_no_overlap`, `missing_fragment`), verdict, per-fragment source (`flye`, `metaflye`, `readseed`) |
| `overlap_score.tsv`, `overlap_columns.tsv`, `overlap_reads.tsv`, `candidate.fa`, `<F>.bam` | `bin/fragment_join.py` | the read-based overlap score |
| `<sample>_<F>.fa`, `<sample>_fragments.fa`, `assembly_info.txt` | `bin/fragment_join.py` | each fragment's consensus; Flye-format info for NosoGraph |
| `joined.fa`, `<sample>_genome.fa` | FRAGMENT_JOIN, MEDAKA_GENOME | the joined genome before and after its polish (joined only) |
| `sierrapy_result.0json`, `05_blast/` | SIERRAPY, BLASTN | the genome's (SierraPy: the drm fragment's when not joined) |

Run-level outputs (not under `<SID>/`):

| Path (under `<outdir>/`) | Tool | Key files |
|---|---|---|
| `multiqc/` | MultiQC *(Phase 3)* | `multiqc_report.html`, `multiqc_data/` |
| `manifest.json` | `bin/emit_manifest.py` | NosoGraph run manifest |
| `report/` | `bin/virowatch_report.py` *(0.2.0)* | `index.html`, `samples/<SID>.html`, `report_data.json` (see `docs/REPORT_CONTRACT.md`) |
| `pipeline_info/` | CUSTOM_DUMPSOFTWAREVERSIONS *(Phase 3)* + NF built-ins | `software_versions.yml`, `execution_timeline.html`, `execution_report.html`, `manifest_inputs.json`, `sample_groups.tsv` (id → sample, fragment, scheme; 0.3.0) |

References: **K03455.1** (HXB2) and **AF164485.1** (CRF01_AE). Both are config-driven via
`conf/references.config`.

---

## Portability

All paths are params, with defaults relative to the pipeline folder. The one exception is
`conf/site.config` (`-profile site`), which holds the environment paths of one workstation and
is meant to be edited.

| Param | Purpose |
|---|---|
| `params.input` | samplesheet CSV path |
| `params.outdir` | output base directory |
| `params.mapping_reference` / `params.mapping_reference_gff` | CRF01_AE fasta + GFF (required for `all` and `map_qc`) |
| `params.references` | list `[{id, accession, name, fasta, gff, snpeff_db}]` for variant fan-out |
| `params.blast.{core_nt_db, los_alamos_db, taxdb}` | BLAST database paths; a database that is not set is skipped |
| `params.snpeff_config` / `params.snpeff_datadir` | SnpEff config + data directory (unset: SnpEff's own) |
| `params.max_{cpus,memory,time}` | ceilings, applied through `process.resourceLimits` |
| `params.medaka_model` | `r1041_e82_400bps_sup_v5.2.0` (match the basecaller) |
| `params.chopper.{q, minlength, maxlength}` | quality filter thresholds |

---

## Environments and containers

Nine conda envs in `envs/` (one per tool group); container images in each module for
docker/singularity profiles:

| Env | Tools |
|---|---|
| `qc_tools` | seqkit, chopper, nanostat, qualimap, multiqc, quast |
| `assemblers` | flye, minimap2, racon, samtools |
| `medaka` | medaka |
| `variants` | bcftools, snpeff, htslib |
| `kraken2` | kraken2 |
| `report` | python, blast+ |
| `blast` | blast+ |
| `sierrapy` | sierrapy, gql |
| `fragment_join` | python 3.12, pysam, biopython, minimap2, samtools, seqkit (0.3.0: contig pick, MetaFlye fallback decision, fragment join). Container built from this file by Seqera Containers: `community.wave.seqera.io/library/python_pysam_biopython_minimap2_pruned:a7627da706a40b41`. `-profile site` expects it as `/mnt/sdb/micromamba/envs/fragment_join` |

For sites with pre-built micromamba environments, use `-profile site`. Edit
`conf/site.config` to map each process name to its absolute environment path — Nextflow
accepts an existing prefix directly and skips env creation entirely.

Versions match between conda and containers except for RACON: no published image pairs racon
1.5.0 with minimap2 2.29, so its container has minimap2 2.26.

---

## Phased build plan

| Phase | Status | Scope |
|---|---|---|
| **1** | **COMPLETE** | Scaffold + read_qc + map_qc + assembly + polish_consensus; `-stub-run` green; 0N_ layout verified |
| **2** | **COMPLETE** | `variant` (MEDAKA_VARIANT → SNPEFF → ANNOTATE_GENES per-ref fan-out) + `sequence_analyses` (SIERRAPY + BLASTN TSV+JSON) |
| **3** | **COMPLETE** | `aggregate_qc` (QUAST + MULTIQC + software versions manifest); stub-run 22/22 green |
| **4** | **COMPLETE** | `airflow/virowatch_hiv_dag.py` — one `BashOperator` per `--stage` with parallelism and `-resume` |
| **5** | **COMPLETE** | nf-core lint 0 failures; e2e validated 5 real samples; resource labels right-sized; `site` profile; runtime bugs fixed (Flye argparse, SierraPy filename, micromamba, memory) |

---

## Design decisions (locked)

- **Nextflow DSL2 / nf-core conventions** — one tool per process, `versions.yml`, `publishDir`
  via `conf/modules.config`, params documented in `nextflow_schema.json`.
- **`--stage` dispatch instead of `-entry`** — Nextflow 26 removed `-entry`; `params.stage`
  selects which subworkflow to run; Airflow uses `--stage <name> -resume`.
- **Stages communicate through disk** — each stage entry-point rebuilds its channel from
  published `0N_` files via `subworkflows/local/stage_io.nf`; no cross-run in-memory state.
- **`vcf2csv` deleted** — dead glue; `nosograph-py` reads VCF.gz and sierrapy JSON directly.
- **Single BLASTN process** — emits both TSV and JSON per DB, eliminating `2_reformat_blast.sh`.
- **Graph loading is downstream** — the pipeline ends at files on disk: the `0N_` outputs,
  `manifest.json` (for `nosograph-py`) and the run report.
- **`nosograph-py` stays independent** — pipeline depends on it one-way (pinned conda/container);
  it is never vendored or forked.

---

## Contributor notes

**Conventions**

- One tool per process; emit `versions.yml`; `publishDir` and `ext.args` defaults live only in
  `conf/modules.config` (module fallbacks are `?: ''`).
- `nextflow lint .` must report no warnings: `channel.of(...)` not `Channel.of(...)`; no
  `projectDir` in a process (use `conda "${moduleDir}/../../envs/<env>.yaml"`); no `when:` section.
  To skip a step use `if` in the workflow (see KRAKEN2 in `read_qc.nf`), or
  `process { withName: X { when = false } }` in a config.
- No reference, database or host paths in the code: always a param.

**Nextflow pitfalls**

- `includeConfig` for `conf/*.config` goes before `profiles {}`, or it overrides the profiles. In
  those files a plain `"${params.x}"` is read before the profiles and misses their values: use a
  closure (`{ "${params.x}" }`), or put the setting after `profiles {}` as `resourceLimits` is.
- Nested params use block syntax. With `chopper = [q: 10, ...]`, `--chopper.q 12` replaces the whole
  map and the other values become `null`; `chopper { q = 10 ... }` merges.
- `publishDir` only publishes files declared in `output:`. For a directory output, `saveAs` receives
  the directory name, not its files, so modules copy key files to the work root (see `flye.nf`).
- `pattern:` in `publishDir` is static (no `${meta.id}`); use a `saveAs` closure.

**Tool pitfalls**

- `bgzip --index` does not re-index an existing BGZF file; use `bgzip -r` (`annotate_genes.nf`).
- SnpEff cannot read binary BCF: give it VCF (`bcftools -Ov` or `-Oz`).
- A host folder a tool needs (database, data directory) must be a process input, not a path in
  `params` used in the script: containers only see the work folder and the inputs.
- medaka writes `.fai`/`.mmi` files next to the reference: give it a copy (`medaka_variant.nf`).
- A container must have every tool its script calls; under docker/singularity the conda env is
  ignored. `-stub-run` does not catch a missing tool or an image tag that does not exist, so check
  a new tag against the registry.

---

## Known issues & review findings (2026-06-14)

A high-effort code review of the Phase 1–2 implementation produced the following. The
`-stub-run` topology check is green (19/19) after all fixes.

**Round 1 applied (correctness + cleanup):**

- **`annotate_genes.nf`** — `.gzi` index now created with `bgzip -r` (was `bgzip --index`,
  which cannot re-index an already-BGZF file → the declared output would never appear).
- **`snpeff.nf`** — `bcftools +fill-tags` now emits VCF (`-Ov tagged.vcf`); SnpEff cannot read
  the binary BCF the previous `-Ob` produced.
- **`map_qc.nf`** — simplified: the single mapping reference is materialised once
  (`ch_mapping_ref.first()`) and passed to both `MINIMAP2_ALIGN` and `QUALIMAP_BAMQC`, replacing
  a `combine` + identity-`map` + double-`.first()` pattern. No behavioural change.
- **`stage_io.nf`** — removed dead `STAGE_IO_RACON` (never imported; not a `--stage`).
- **Modules** — `ext.args` fallbacks reduced to `?: ''` so `conf/modules.config` is the single
  source of truth (chopper/flye/minimap2/medaka).

**Round 2 applied — all open issues resolved (commit `f6a5ca0`):**

1. **Container coverage** → Split `SNPEFF` process into `BCFTOOLS_PREP` (bcftools Wave container,
   reheader + fill-tags) and `SNPEFF` (snpEff container, annotation only). `ANNOTATE_GENES` keeps
   the bcftools Wave container, which includes htslib (`bgzip`/`tabix`). One tool per process;
   no combined image needed.
2. **Variant stage no-op in stock config** → `main.nf::refsChannel()` now emits `log.warn` when
   `params.references` has no non-null fasta entries, so silent no-ops surface immediately.
3. **No-contig samples hard-fail** → `errorStrategy 'ignore'` added to `FLYE` process directive
   section (after `label`, before `conda`); matches legacy bash skip behaviour.
4. **Unused RACON outputs** → Named `emit:` dropped from `racon_iter_{1,2,3}.fa` outputs; 
   `consensus.contig_renamed.fa` wired as input to `SEQUENCE_ANALYSES` in `main.nf` (sample-prefixed
   contig IDs flow into BLAST/sierrapy hits); `stage_io.nf` glob updated to match.
5. **BLASTN sequential DBs** → `BLASTN` refactored to single-DB process; `sequence_analyses.nf`
   fans out via `ch_consensus.combine(ch_dbs)`, so `core_nt` and `los_alamos` run as independent
   parallel Nextflow tasks, each carrying `{db_id, db, tsv_fmt}` in meta.

> **Confirmed-correct (do not change):** `medaka_variant` (valid in medaka 2.1.1, produces
> `medaka.annotated.vcf` + `calls_to_ref.bam`); sierrapy output is `<name>.0json` — no dot
> before `json` because `os.path.splitext` on a no-extension prefix sets `ext='json'` (no leading
> dot), yielding `<prefix>.<idx>json` (confirmed in e2e); SnpEff `snpEff_summary.genes.txt` genes
> file (`-htmlStats` parsed last sets the basename).

---

## E2E validation (2026-06-14)

Validated with 5 real ONT HIV-1 clinical samples (CRF01_AE subtype) on a single workstation
using `-profile site` (pre-built micromamba environments).

All stages completed successfully end-to-end:

| Stage | Result |
|---|---|
| `read_qc` | 5/5 samples — dedup + filtered reads + NanoStat reports |
| `map_qc` | 5/5 samples — Qualimap BamQC; coverage 3.5–105× depending on read count |
| `assembly` (Flye) | 5/5 samples — 1–2 contigs per sample; partial genomes for low-coverage samples |
| `polish_consensus` | 5/5 samples — 3× Racon + Medaka consensus |
| `variant` | 10 tasks (5 samples × 2 refs: HXB2 + CRF01_AE) — annotated VCF + SnpEff HTML/CSV |
| `sequence_analyses` | 5/5 SierraPy (CRF01_AE subtype, 0 DRMs); BLAST run separately |
| `aggregate_qc` | QUAST + MultiQC report covering all samples |

Runtime bugs found and fixed during this run:
- Flye `--nano-hq` argparse ordering (reads must immediately follow the flag)
- SierraPy output filename (`sierrapy_result.0json`, not `.0.json`)
- Micromamba profile (`conda.useMicromamba`, not `conda.useMamba`)
- Memory label OOM (`process_high` 72 GB → 24 GB for viral genome workloads)

---

## Verification

```bash
# Topology (no tools invoked) — 22 processes:
nextflow run . -profile test -stub-run

# Two-fragment samples and the MetaFlye fallback (topology):
nextflow run . -profile test_fragments -stub-run

# Per-stage topology:
nextflow run . -profile test -stub-run --stage read_qc
nextflow run . -profile test -stub-run --stage map_qc
nextflow run . -profile test -stub-run --stage assembly
nextflow run . -profile test -stub-run --stage polish_consensus
nextflow run . -profile test -stub-run --stage variant
nextflow run . -profile test -stub-run --stage sequence_analyses
nextflow run . -profile test -stub-run --stage aggregate_qc
nextflow run . -profile test -stub-run --stage report

# Small real run (100 simulated reads). Variant annotation needs a SnpEff config and data folder
# with K03455 and AF164485; BLAST runs only with a database:
nextflow run . -profile test,docker -resume \
  --snpeff_config /path/to/snpEff.config --snpeff_datadir /path/to/snpeff/data

# Lint:
nextflow lint .
nf-core pipelines lint
```

`assets/refs/` holds the real K03455.1 (HXB2, 9,719 bp) and AF164485.1 (CRF01_AE, 9,738 bp)
sequences. `HXB2.gff` is generated from the K03455.1 GenBank CDS features (gene + CDS per
feature; spliced tat/rev/trs as multi-part CDS); `CRF01_AE.gff` is NCBI's GFF3.
