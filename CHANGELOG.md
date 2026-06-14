# ViroWatch-HIV Changelog

## [1.0.0dev] - 2026-06-14

### Added

- Full Nextflow DSL2 / nf-core pipeline (Phases 1–4)
- **Phase 1:** `read_qc` (SeqKit → Chopper → NanoStat), `map_qc` (Minimap2 → Qualimap), `assembly` (Flye), `polish_consensus` (Racon ×3 → Medaka)
- **Phase 2:** `variant` (Medaka-variant → bcftools → SnpEff per-reference fan-out), `sequence_analyses` (SierraPy Stanford HIVDB + BLASTN)
- **Phase 3:** `aggregate_qc` (QUAST + MultiQC + software versions manifest)
- **Phase 4:** Airflow DAG (`airflow/virowatch_hiv_dag.py`) — one `BashOperator` per stage with proper parallelism and `-resume`
- `--stage` dispatch (replaces deprecated `-entry`); Airflow uses `--stage <name>`
- Per-sample output layout `0N_` stable contract for `nosograph-py` ingestion
- nf-core lint configuration (`.nf-core.yml`)
