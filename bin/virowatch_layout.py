"""ViroWatch published output layout: the one place that knows the ``0N_`` paths.

Used by ``bin/emit_manifest.py`` (NosoGraph run manifest) and ``bin/virowatch_report.py``
(HTML run report), so the two can never disagree about where a file lives. The layout
itself is documented in ``docs/ARCHITECTURE.md`` ("Output contract"); change both together.

Paths are relative to ``<outdir>/<SID>/`` unless they start with ``RUN_``.

A two-fragment sample S has one folder per fragment id (``S_F1``, ``S_F2``: the per-id layout
below) and a sample-level folder ``S`` holding only ``06_fragment_join/``. Which folder is which
is recorded in ``pipeline_info/sample_groups.tsv`` (``sample_groups``).
"""
from __future__ import annotations

import csv
import json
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
# MetaFlye fallback (--flye_mode isolate): flye --meta where the isolate assembly gave no usable contig
FLYE_META_DIR = "01_flye_meta"
FLYE_META_INFO = "01_flye_meta/assembly_info.txt"
FLYE_META_GRAPH = "01_flye_meta/assembly_graph.gfa"
FLYE_META_FASTA = "01_flye_meta/assembly.fasta"
RACON_META_DIR = "02_racon_meta"
CONSENSUS_META_FASTA = "03_medaka_consensus_meta/consensus.fasta"
CONSENSUS_META_RENAMED = "03_medaka_consensus_meta/consensus.contig_renamed.fa"
QUAST_REPORT = "04_quast/report.tsv"
BLAST_DIR = "05_blast"                  # medaka_consensus.fa.<db>.blast.{tsv,json}
VARIANT_DIR = "05_medaka_variant"       # 05_medaka_variant/<REF>/medaka.annotated.vcf.gz
SIERRAPY_GLOB = "sierrapy_result*json"  # sierrapy writes "sierrapy_result.0json" (no dot)
# Two-fragment samples, in the sample-level folder <outdir>/<S>/
FRAGMENT_JOIN = "06_fragment_join"      # join.json, overlap_*.tsv, <S>_genome.fa, <S>_<F>.fa,
                                        # <S>_fragments.fa, fragment_source.tsv, assembly_info.txt,
                                        # sierrapy_result.0json, 05_blast/

# Stage folders: a top-level directory holding at least one of these is a sample directory.
SAMPLE_MARKERS = (NANOSTAT_DIR, KRAKEN2_DIR, "00_qualimap", FLYE_DIR, RACON_DIR,
                  "03_medaka_consensus", "04_quast", BLAST_DIR, VARIANT_DIR,
                  FLYE_META_DIR, RACON_META_DIR, "03_medaka_consensus_meta", FRAGMENT_JOIN)

# ── run-level paths (under <outdir>/) ─────────────────────────────────────────
RUN_PIPELINE_INFO = "pipeline_info"
RUN_MANIFEST_INPUTS = "pipeline_info/manifest_inputs.json"
RUN_SAMPLE_GROUPS = "pipeline_info/sample_groups.tsv"   # id → sample, fragment, scheme
RUN_SOFTWARE_VERSIONS = "pipeline_info/software_versions.yml"
RUN_MANIFEST = "manifest.json"
RUN_MULTIQC = "multiqc"
RUN_REPORT = "report"                   # bin/virowatch_report.py output


def is_sample_dir(p: Path) -> bool:
    return p.is_dir() and any((p / m).exists() for m in SAMPLE_MARKERS)


def sample_dirs(outdir: Path) -> list[Path]:
    """Published sample directories of a run, sorted by name."""
    return sorted(p for p in Path(outdir).iterdir() if is_sample_dir(p))


def sample_groups(outdir: Path) -> dict[str, dict]:
    """{id: {sample, fragment, scheme}} from pipeline_info/sample_groups.tsv. Without the table
    (runs before 0.3.0) every id is a full-genome sample of its own."""
    f = Path(outdir) / RUN_SAMPLE_GROUPS
    out = {}
    if f.is_file():
        with f.open(newline="") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                out[row["id"]] = dict(sample=row["sample"], fragment=row.get("fragment") or None,
                                      scheme=row.get("scheme") or None)
    return out


def fragment_groups(outdir: Path) -> dict[str, list[str]]:
    """{sample: [fragment ids in samplesheet order]} for the two-fragment samples."""
    groups: dict[str, list[str]] = {}
    for sid, g in sample_groups(outdir).items():
        if g["fragment"]:
            groups.setdefault(g["sample"], []).append(sid)
    return groups


def is_group_dir(p: Path) -> bool:
    """A two-fragment sample's sample-level folder (only 06_fragment_join/)."""
    return (p / FRAGMENT_JOIN).is_dir() and not any(
        (p / m).exists() for m in SAMPLE_MARKERS if m != FRAGMENT_JOIN)


def consensus_files(sample_dir: Path) -> dict | None:
    """The consensus an id went on with: the MetaFlye fallback's where it ran, else the isolate
    (or default) one, with its Flye files. {renamed, fasta, info, graph, flye_fasta,
    meta_fallback} or None."""
    for renamed, fasta, info, graph, flye_fa, meta in (
            (CONSENSUS_META_RENAMED, CONSENSUS_META_FASTA, FLYE_META_INFO, FLYE_META_GRAPH, FLYE_META_FASTA, True),
            (CONSENSUS_RENAMED, CONSENSUS_FASTA, FLYE_INFO, FLYE_GRAPH, FLYE_FASTA, False)):
        r, f = sample_dir / renamed, sample_dir / fasta
        # As the pipeline (META_FALLBACK, STAGE_IO_MEDAKA): MetaFlye's wherever it exists
        if r.is_file() or f.is_file():
            return dict(renamed=r if r.is_file() else None, fasta=f if f.is_file() else None,
                        info=sample_dir / info, graph=sample_dir / graph,
                        flye_fasta=sample_dir / flye_fa, meta_fallback=meta)
    return None


def join_json(group_dir: Path) -> dict | None:
    f = group_dir / FRAGMENT_JOIN / "join.json"
    try:
        return json.loads(f.read_text())
    except (OSError, json.JSONDecodeError):
        return None


def genome_fasta(group_dir: Path) -> Path:
    return group_dir / FRAGMENT_JOIN / f"{group_dir.name}_genome.fa"


def fragments_fasta(group_dir: Path) -> Path:
    return group_dir / FRAGMENT_JOIN / f"{group_dir.name}_fragments.fa"


def genome_sierrapy_json(group_dir: Path) -> Path | None:
    return first((group_dir / FRAGMENT_JOIN).glob(SIERRAPY_GLOB))


def genome_blast_jsons(group_dir: Path) -> list[Path]:
    d = group_dir / FRAGMENT_JOIN / BLAST_DIR
    return sorted(d.glob("*.json")) if d.is_dir() else []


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
