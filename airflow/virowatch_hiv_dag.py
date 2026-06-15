"""
ViroWatch-HIV Airflow DAG
=========================
Thin trigger layer for the ViroWatch-HIV Nextflow pipeline. Each task issues
a single ``nextflow run . --stage <name> -resume`` command; Nextflow owns all
bioinformatics logic, parallelism within a stage, and work-directory caching.

DAG topology
------------

  read_qc ──► map_qc ──────────────────────────────────────────┐
          └──► assembly ──► polish_consensus ──► variant ───────┤──► aggregate_qc
                                             └──► sequence_analyses ──┘

* ``map_qc`` and ``assembly`` run in parallel after ``read_qc``.
* ``variant`` and ``sequence_analyses`` run in parallel after ``polish_consensus``.
* ``aggregate_qc`` waits for all three (``map_qc``, ``variant``,
  ``sequence_analyses``) before scanning the outdir for MultiQC.

Configuration
-------------
Set the site defaults below or supply them at trigger time via Airflow's DAG
params UI (Trigger DAG w/ config → JSON params).

Required params (no sensible default — must be supplied at trigger time):
  input               Path to the samplesheet CSV
  outdir              Published results directory
  mapping_reference   CRF01_AE (or site reference) FASTA for map_qc
  mapping_reference_gff  Matching GFF for map_qc

Optional params (defaults usually sufficient):
  pipeline_dir        Path to the ViroWatch/ pipeline root
  work_dir            Nextflow intermediate work directory
  nextflow_bin        nextflow executable (full path or on PATH)
  profile             conda | docker | singularity | slurm
  extra_args          Any additional nextflow flags appended to every stage
"""

from __future__ import annotations

from datetime import datetime, timedelta

from airflow import DAG
from airflow.models.param import Param
from airflow.operators.bash import BashOperator

# ---------------------------------------------------------------------------
# Site defaults — edit these or override at trigger time via DAG params
# ---------------------------------------------------------------------------

_PIPELINE_DIR = "/opt/virowatch/ViroWatch"
_NEXTFLOW_BIN = "nextflow"
_WORK_DIR     = "/scratch/nextflow/virowatch_work"
_PROFILE      = "conda"

# ---------------------------------------------------------------------------
# DAG
# ---------------------------------------------------------------------------

with DAG(
    dag_id="virowatch_hiv",
    description="ViroWatch-HIV: ONT HIV-1 surveillance (Nextflow DSL2, staged)",
    schedule=None,
    start_date=datetime(2026, 1, 1),
    catchup=False,
    default_args={
        "retries":           1,
        "retry_delay":       timedelta(minutes=10),
        "execution_timeout": timedelta(hours=24),
    },
    params={
        # Required at trigger time
        "input": Param(
            "",
            type="string",
            description="Samplesheet CSV path (columns: sample, fastq)",
        ),
        "outdir": Param(
            "",
            type="string",
            description="Published results directory (persists between stages)",
        ),
        "mapping_reference": Param(
            "",
            type="string",
            description="Reference FASTA used by map_qc (e.g. CRF01_AE.fa)",
        ),
        "mapping_reference_gff": Param(
            "",
            type="string",
            description="Matching GFF for map_qc reference",
        ),
        # Site configuration (override defaults above)
        "pipeline_dir": Param(_PIPELINE_DIR, type="string"),
        "work_dir":     Param(_WORK_DIR,     type="string"),
        "nextflow_bin": Param(_NEXTFLOW_BIN, type="string"),
        "profile":      Param(_PROFILE,      type="string"),
        "extra_args":   Param(
            "",
            type="string",
            description="Extra nextflow flags appended to every stage (e.g. --medaka_model r1041_e82_400bps_sup_v5.2.0)",
        ),
        # NosoGraph run-manifest emission (defaults mirror conf/references.config
        # + nextflow.config params.organism; override per site if needed).
        "manifest_references": Param(
            '[{"id":"HXB2","accession":"K03455.1","name":"HIV-1 HXB2"},'
            '{"id":"CRF01_AE","accession":"AF164485.1"}]',
            type="string",
            description="references[] as JSON for the NosoGraph manifest (id→accession)",
        ),
        "manifest_organism": Param(
            '{"taxid":"11676","sciname":"Human immunodeficiency virus 1"}',
            type="string",
            description="organism as JSON for the NosoGraph manifest (config fallback)",
        ),
        # Accession→taxid resolution for the manifest organism block. Empty = skip
        # the lookup and fall back to manifest_organism above.
        "manifest_taxid_db": Param(
            "",
            type="string",
            description="los_alamos BLAST DB for accession→taxid resolution (blastdbcmd)",
        ),
        "manifest_taxdb": Param(
            "",
            type="string",
            description="BLASTDB taxonomy directory (provides scientific names)",
        ),
    },
    tags=["virowatch", "hiv", "nextflow", "ont"],
) as dag:

    # ------------------------------------------------------------------
    # Helper: build the bash_command string for one --stage invocation
    # ------------------------------------------------------------------

    def _nf(stage: str, stage_args: str = "") -> str:
        """Return a nextflow run command string for the given stage."""
        cmd = (
            "{{ params.nextflow_bin }} run {{ params.pipeline_dir }}"
            f" --stage {stage}"
            " --outdir '{{ params.outdir }}'"
            " -work-dir '{{ params.work_dir }}'"
            " -profile {{ params.profile }}"
            " -resume"
        )
        if stage_args:
            cmd += f" {stage_args}"
        cmd += " {{ params.extra_args }}"
        return cmd

    # ------------------------------------------------------------------
    # Stage tasks
    # ------------------------------------------------------------------

    read_qc = BashOperator(
        task_id="read_qc",
        bash_command=_nf("read_qc", "--input '{{ params.input }}'"),
        doc_md="SeqKit rmdup → Chopper → NanoStat. Reads from samplesheet; publishes filtered reads.",
    )

    # map_qc and assembly both consume filtered reads — run in parallel after read_qc
    map_qc = BashOperator(
        task_id="map_qc",
        bash_command=_nf(
            "map_qc",
            "--mapping_reference '{{ params.mapping_reference }}'"
            " --mapping_reference_gff '{{ params.mapping_reference_gff }}'",
        ),
        doc_md="Minimap2 → Qualimap BamQC + comp-counts. Publishes mapping metrics to 00_qualimap/.",
    )

    assembly = BashOperator(
        task_id="assembly",
        bash_command=_nf("assembly"),
        doc_md="Flye (--nano-hq --meta). Publishes draft assembly to 01_flye/.",
    )

    polish_consensus = BashOperator(
        task_id="polish_consensus",
        bash_command=_nf("polish_consensus"),
        doc_md="Racon ×3 → Medaka consensus. Publishes polished consensus to 02_racon/ and 03_medaka_consensus/.",
    )

    # variant and sequence_analyses both consume medaka consensus — run in parallel
    variant = BashOperator(
        task_id="variant",
        bash_command=_nf("variant"),
        doc_md="Medaka-variant → BCFTOOLS_PREP → SnpEff → ANNOTATE_GENES per configured reference. Publishes to 05_medaka_variant/<REF>/.",
    )

    sequence_analyses = BashOperator(
        task_id="sequence_analyses",
        bash_command=_nf("sequence_analyses"),
        doc_md="SierraPy (Stanford HIVDB drug resistance) + BLASTN (core_nt + Los Alamos), in parallel. Publishes sierrapy_result.0.json and 05_blast/.",
    )

    # aggregate_qc runs after map_qc, variant, and sequence_analyses are all done
    # so MultiQC has all QC outputs available when it scans the outdir.
    aggregate_qc = BashOperator(
        task_id="aggregate_qc",
        bash_command=_nf("aggregate_qc"),
        doc_md="QUAST on consensus → software versions manifest → MultiQC over full outdir. Publishes to 04_quast/, multiqc/, pipeline_info/.",
    )

    # emit_manifest scans the *completed* outdir and writes manifest.json (the
    # NosoGraph ingestion contract). Run last, after all publishing is done, so
    # the scan is race-free. This is pure producer work — no graph access, no PII;
    # NosoGraph pulls the manifest separately to load the graph.
    emit_manifest = BashOperator(
        task_id="emit_manifest",
        bash_command=(
            "python3 {{ params.pipeline_dir }}/bin/emit_manifest.py"
            " --outdir '{{ params.outdir }}'"
            " --references '{{ params.manifest_references }}'"
            " --organism '{{ params.manifest_organism }}'"
            " --producer-name virowatch-hiv"
            " --producer-version 1.0.0dev"
            " --run-id-file '{{ params.outdir }}/pipeline_info/nextflow_session.txt'"
            " --software-versions pipeline_info/software_versions.yml"
            " --taxid-db '{{ params.manifest_taxid_db }}'"
            " --taxdb '{{ params.manifest_taxdb }}'"
            " --cache '{{ params.outdir }}/pipeline_info/taxid_cache.json'"
        ),
        doc_md="Scan the published outdir and write manifest.json (NosoGraph Run "
               "Manifest). Producer-side only; downstream graph ingestion is on the "
               "NosoGraph side.",
    )

    # ------------------------------------------------------------------
    # Dependencies
    # ------------------------------------------------------------------

    read_qc >> [map_qc, assembly]
    assembly >> polish_consensus
    polish_consensus >> [variant, sequence_analyses]
    [map_qc, variant, sequence_analyses] >> aggregate_qc
    aggregate_qc >> emit_manifest
