# Run report contract

`bin/virowatch_report.py` turns a finished ViroWatch outdir into a report in two steps with a
fixed interface between them:

```
collect   <outdir>/                    ->  <outdir>/report/report_data.json
render    report/report_data.json      ->  <outdir>/report/index.html
                                            <outdir>/report/samples/<SID>.html
                                            <outdir>/report/genomes/<sample>.html     (two-fragment samples)
                                            <outdir>/report/assets/graphs/<SID>.png   (with Bandage)
```

`report_data.json` is the contract. Its shape is defined in
[`assets/report/virowatch_report.d.ts`](../assets/report/virowatch_report.d.ts). Anything else
that shows or ingests the report (a web front end, NosoGraph) reads this JSON, not the
pipeline folders.

## How it runs

| Situation | Command |
|---|---|
| Full run (`--stage all`) | automatic, in `workflow.onComplete` after `emit_manifest.py` (`--report false` to skip) |
| Airflow | task `report` (`--stage report`) after `emit_manifest` |
| Re-render any finished outdir | `nextflow run . -profile <p> --stage report --outdir <outdir>` |
| By hand | `bin/virowatch_report.py --outdir <outdir> [--out DIR] [--hxb2 FA] [--blastn PATH] [--bandage PATH]` |
| Only one step | `--collect-only` / `--render-only` |

`--stage report` only reads the outdir. It does not rewrite `pipeline_info/manifest_inputs.json`,
and its own Nextflow trace/timeline/report/DAG files are written with a `report_` prefix.

**Requirements:** Python 3.9+ (standard library only).
- `blastn` places contigs on HXB2; without it the HXB2 map and spans are left out.
- Bandage is optional (graph images); it needs `QT_QPA_PLATFORM=offscreen`, which the script sets.
- The HXB2 FASTA must be the real K03455.1. A file under 9,000 bp is rejected with a warning.

## Inputs each section reads

All paths come from `bin/virowatch_layout.py` (the only place that knows the `0N_` layout).
A section whose input is missing is `null` (or `[]`). A section whose input exists but cannot
be read is also left out, and a line is added to `notes`; the report never fails because of
one bad file.

| Section (`SampleReport` field) | Input under `<outdir>/<SID>/` | Tool output format |
|---|---|---|
| `read_qc` | `00_nanostat/<SID>/<SID>` | NanoStat 1.6 text summary |
| `kraken2` | `00_kraken2/<SID>.kraken2.report.txt` | Kraken2 report (6 columns) |
| `mapping_qc` | `00_qualimap/genome_results.txt` | Qualimap 2.3 bamqc |
| `assembly_qc` | `04_quast/report.tsv` | QUAST 5.3 |
| `contigs` | `03_medaka_consensus/consensus.contig_renamed.fa` (else `consensus.fasta`), `01_flye/assembly_info.txt`; where the MetaFlye fallback ran, `03_medaka_consensus_meta/` and `01_flye_meta/` instead (`consensus_source`) | FASTA; Flye 2.9 assembly_info |
| `contigs[].blast` | `05_blast/*.json` | BLAST+ 2.16 JSON (`-outfmt 15`) |
| `contigs[].hxb2`, `hxb2_map` | consensus FASTA + `01_flye/assembly.fasta`, blasted against HXB2 | blastn dc-megablast, tabular |
| `assembly_graph` | `01_flye/assembly_graph.gfa`, `assembly_info.txt` | GFA 1 |
| `drug_resistance`, `contigs[].subtype` | `sierrapy_result*json` (not read when `settings.skip_sierrapy`) | SierraPy 0.4 (HIVdb GraphQL) JSON |
| `variants` | `05_medaka_variant/<REF>/medaka.annotated.vcf.gz` | medaka 2.1 VCF, INFO/DP, INFO/SR, SnpEff 5 `ANN` |
| `fragment`, `sample_group` | `pipeline_info/sample_groups.tsv` | TSV: id, sample, fragment, scheme |

Two-fragment samples (`genomes[]`, `GenomeReport`), under `<outdir>/<sample>/06_fragment_join/`:

| Field | Input | Format |
|---|---|---|
| `status`, `fragments`, `overlap`, `resistance_source` | `join.json` | written by `bin/fragment_join.py` |
| `fragments[].hxb2` | `<sample>_<F>.fa`, blasted against HXB2 | as `contigs[].hxb2` |
| `genome` | `<sample>_genome.fa` (joined only), `05_blast/*.json` | FASTA; BLAST+ JSON |
| `resistance` | `sierrapy_result*json`: the genome's, or the drm fragment's when not joined | SierraPy JSON |

Run level (`RunInfo`):
- `pipeline_info/manifest_inputs.json`: run_id, producer, organism, references, and `settings`
  (0.2.0+).
- `manifest.json`: fallback for the same fields.
- `pipeline_info/software_versions.yml`: tool versions.
- Runs made before 0.2.0 did not record `settings`. For those the medaka model and Flye mode are
  taken from the launch command in `.nextflow.log` when it has them, and `settings_source` says so.

A change to any of these tool output formats needs a parser update and a contract test
(see Verification).

## Rules

- **Privacy:** sample IDs only. The report never reads or writes patient data (name, HN, birth
  date, viral load, CD4). A clinical report is a separate step, still to be designed. Its
  patient data must not enter the pipeline outdir.
- **HIV-only sections** (`hxb2_map`, `drug_resistance`, PR/RT/IN mutation lists) are present when
  the run organism taxid is 11676 (or not recorded); `organism_sections` is then `"hiv1"`.
- **Skipped drug resistance:** with `--skip_sierrapy`, `run.settings.skip_sierrapy` is `true` and
  each HIV sample has `drug_resistance_status: "skipped"`, `drug_resistance: null` and
  `contigs[].subtype: null`, plus a run-level line in `notes`. A SierraPy file left in the outdir
  by an earlier run is ignored. The HTML says "skipped", never "none". A reader must not treat
  `null` drug resistance as "no resistance"; use `drug_resistance_status`.
- **Two-fragment samples:** each fragment is a `samples[]` entry of its own (`<sample>_<fragment>`,
  with `fragment` and `sample_group`), and the sample is one `genomes[]` entry. A DISCORDANT
  sample (≥ 2 fixed differences in the overlap) is not joined: `genome` is `null` and drug
  resistance comes from the scheme's drm fragment (`resistance_source`, e.g. `"F1"`), as for
  an overlap outside the scheme's limits or a missing fragment. The index shows one row per
  sample. ViroWatch reports what it did (consensus source, verdict, status); it does not
  curate or filter.
- **Conventions:** positions 1-based, inclusive; missing values `null`; contigs sorted by number;
  samples sorted by ID.
- **Wording:** "alternative path" means two or more contigs of one assembly cover the same
  HXB2 region (≥ 500 bp), or graph nodes are linked. It is a flag to look at, not evidence of a
  mixed infection or contamination.

## Versioning

`schema_version` (now `1.2`) is MAJOR.MINOR.
- **MINOR:** a new optional field or a new section.
- **MAJOR:** a field removed or renamed, a type changed, or a value's meaning changed.

Update the `.d.ts`, `SCHEMA_VERSION` in the script, and this file together.

| Version | Change |
|---|---|
| 1.2 | Two-fragment samples: `genomes[]`, `samples[].fragment` / `sample_group`; `samples[].consensus_source` (MetaFlye fallback); `run.settings` `flye_meta_fallback`, `fragment_scheme`, `fragment_subsample`, `fragment_seed`; map segment classes `meta` and `disc` (ViroWatch 0.3.0). |
| 1.1 | `run.settings.skip_sierrapy` and `samples[].drug_resistance_status` (see "Skipped drug resistance"). |
| 1.0 | First version (ViroWatch 0.2.0). |

## Verification

- `nextflow run . -profile test -stub-run` (stage `all`) and `--stage report` must pass, and the
  same with `-profile test_fragments` (two-fragment samples).
- Type check a real `report_data.json` against the `.d.ts`. Embed the JSON in a TypeScript file
  as `const d: ReportData = <json>;` so literal types are checked, then run
  `tsc --noEmit --strict`.
- 0.2.0 was checked on five real 1.0.0dev runs (115 sample folders). Contigs, lengths, Flye
  depth, HXB2 blocks, BLAST top hits and per-drug levels matched an independent parser.
