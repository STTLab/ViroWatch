"""ViroWatch published output layout: the one place that knows the ``0N_`` paths.

Used by ``bin/emit_manifest.py`` (NosoGraph run manifest) and ``bin/virowatch_report.py``
(HTML run report), so the two can never disagree about where a file lives. The layout
itself is documented in ``docs/ARCHITECTURE.md`` ("Output contract"); change both together.

Paths are relative to ``<outdir>/<SID>/`` unless they start with ``RUN_``.
"""
from __future__ import annotations

from pathlib import Path

# ── per-sample paths (under <outdir>/<SID>/) ──────────────────────────────────
NANOSTAT_DIR = "00_nanostat"            # 00_nanostat/<SID>/<SID>  (NanoStat text summary)
KRAKEN2_DIR = "00_kraken2"              # 00_kraken2/<SID>.kraken2.report.txt (optional)
QUALIMAP_RESULTS = "00_qualimap/genome_results.txt"
FLYE_DIR = "01_flye"
FLYE_INFO = "01_flye/assembly_info.txt"
FLYE_GRAPH = "01_flye/assembly_graph.gfa"
FLYE_FASTA = "01_flye/assembly.fasta"
RACON_DIR = "02_racon"
CONSENSUS_FASTA = "03_medaka_consensus/consensus.fasta"
CONSENSUS_RENAMED = "03_medaka_consensus/consensus.contig_renamed.fa"   # contigs named <SID>_contig_N
QUAST_REPORT = "04_quast/report.tsv"
BLAST_DIR = "05_blast"                  # medaka_consensus.fa.<db>.blast.{tsv,json}
VARIANT_DIR = "05_medaka_variant"       # 05_medaka_variant/<REF>/medaka.annotated.vcf.gz
SIERRAPY_GLOB = "sierrapy_result*json"  # sierrapy writes "sierrapy_result.0json" (no dot)

# Stage folders: a top-level directory holding at least one of these is a sample directory.
SAMPLE_MARKERS = (NANOSTAT_DIR, KRAKEN2_DIR, "00_qualimap", FLYE_DIR, RACON_DIR,
                  "03_medaka_consensus", "04_quast", BLAST_DIR, VARIANT_DIR)

# ── run-level paths (under <outdir>/) ─────────────────────────────────────────
RUN_PIPELINE_INFO = "pipeline_info"
RUN_MANIFEST_INPUTS = "pipeline_info/manifest_inputs.json"
RUN_SOFTWARE_VERSIONS = "pipeline_info/software_versions.yml"
RUN_MANIFEST = "manifest.json"
RUN_MULTIQC = "multiqc"
RUN_REPORT = "report"                   # bin/virowatch_report.py output


def is_sample_dir(p: Path) -> bool:
    return p.is_dir() and any((p / m).exists() for m in SAMPLE_MARKERS)


def sample_dirs(outdir: Path) -> list[Path]:
    """Published sample directories of a run, sorted by name."""
    return sorted(p for p in Path(outdir).iterdir() if is_sample_dir(p))


def first(paths) -> Path | None:
    paths = sorted(paths)
    return paths[0] if paths else None


def nanostat_file(sample_dir: Path) -> Path:
    sid = sample_dir.name
    return sample_dir / NANOSTAT_DIR / sid / sid


def kraken2_report(sample_dir: Path) -> Path | None:
    return first((sample_dir / KRAKEN2_DIR).glob("*.kraken2.report.txt")) if (sample_dir / KRAKEN2_DIR).is_dir() else None


def sierrapy_json(sample_dir: Path) -> Path | None:
    return first(sample_dir.glob(SIERRAPY_GLOB))


def sierrapy_skipped(settings: dict | None) -> bool:
    """True when the run was started with --skip_sierrapy (the ``settings`` block of
    pipeline_info/manifest_inputs.json). A SierraPy file left in the outdir by an earlier
    run is then ignored, so "not run" is never shown as a result."""
    return (settings or {}).get("skip_sierrapy") is True


def blast_jsons(sample_dir: Path) -> list[Path]:
    d = sample_dir / BLAST_DIR
    return sorted(d.glob("*.json")) if d.is_dir() else []


def blast_db_name(filename: str) -> str:
    """Best-effort BLAST subject DB name from the published filename."""
    for db in ("core_nt", "los_alamos"):
        if db in filename:
            return db
    return "unknown"


def variant_vcfs(sample_dir: Path) -> dict[str, Path]:
    """{reference id: annotated VCF} under 05_medaka_variant/<REF>/."""
    root, out = sample_dir / VARIANT_DIR, {}
    if root.is_dir():
        for ref_dir in sorted(p for p in root.iterdir() if p.is_dir()):
            vcf = first(ref_dir.glob("*.annotated.vcf.gz")) or first(ref_dir.glob("*.annotated.vcf"))
            if vcf is not None:
                out[ref_dir.name] = vcf
    return out
