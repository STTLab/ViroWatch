#!/usr/bin/env python3
"""Emit a NosoGraph Run Manifest for a completed ViroWatch run.

ViroWatch is the *producer*: it scans its own published output directory and
declares what the run produced in a single ``manifest.json`` at the outdir root.
NosoGraph consumes that manifest to load the graph — it never needs to know
ViroWatch's internal ``0N_`` directory layout, which is encoded here (the one
place that knowledge belongs).

The manifest carries **no patient data**; clinical/PII linkage is a separate join
performed downstream by NosoGraph.

Run after the pipeline finishes publishing (e.g. as a post-``aggregate_qc`` step),
so the scan sees the complete outdir. The pipeline self-describes the run in
``<outdir>/pipeline_info/manifest_inputs.json`` (run_id, producer, organism,
references), so the emitter is orchestrator-agnostic — it only needs the outdir:

    emit_manifest.py --outdir results

Any explicit flag (--references/--organism/--run-id/--producer-* /--software-versions)
overrides the inputs file, so a caller (Airflow, the CLI wrapper, a bare nextflow run's
onComplete, or a human) can inject its own run id or metadata. ``--taxid-db``/``--taxdb``
enable accession→taxid resolution for the organism block.

The manifest schema is owned/versioned by NosoGraph; see its ``docs/MANIFEST.md``.
"""
from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import virowatch_layout as L  # noqa: E402  (the 0N_ layout, shared with virowatch_report.py)

MANIFEST_VERSION = "1.0"

def _rel(path: Path, outdir: Path) -> str:
    """Path relative to the outdir root (manifest paths are outdir-relative)."""
    return str(path.relative_to(outdir))


def _sample_artifacts(sample_dir: Path, outdir: Path, ref_ids: set[str],
                      skip_sierrapy: bool = False) -> list[dict]:
    """Discover the importable artifacts in one published sample directory."""
    artifacts: list[dict] = []
    sid = sample_dir.name

    # annotated_vcf — one per reference subdir under 05_medaka_variant/<REF>/
    for ref_id, vcf in L.variant_vcfs(sample_dir).items():
        artifact = {
            "type": "annotated_vcf",
            "path": _rel(vcf, outdir),
            "reference": ref_id,
            "caller": "medaka",
        }
        if ref_id not in ref_ids:
            # Surfaced as a warning; NosoGraph also skips unresolved refs.
            print(f"[emit_manifest] {sid}: reference '{ref_id}' has no "
                  f"accession in --references", file=sys.stderr)
        artifacts.append(artifact)

    # hiv_drug_resistance — sierrapy report at the sample root. sierrapy emits
    # "sierrapy_result.0json" (no dot before json), so match both that and *.json.
    # With --skip_sierrapy there is no artifact at all (not an empty one), so "not run"
    # cannot be read as "no resistance found". A file from an earlier run is ignored.
    sierra = L.sierrapy_json(sample_dir)
    if sierra is not None and skip_sierrapy:
        print(f"[emit_manifest] {sid}: SierraPy was skipped for this run; "
              f"ignoring {sierra.name} left from an earlier run", file=sys.stderr)
    elif sierra is not None:
        artifacts.append({"type": "hiv_drug_resistance",
                          "path": _rel(sierra, outdir), "tool": "sierrapy"})

    # assembly_contigs — medaka consensus FASTA + Flye assembly_info.txt. Use the copy with
    # contigs named <SID>_contig_N: NosoGraph takes contig ids from the FASTA headers, and
    # they must be unique across samples and match the contig names in the SierraPy JSON.
    # consensus.fasta (contig_N) only for run folders that lack the renamed copy.
    consensus = sample_dir / L.CONSENSUS_RENAMED
    if not consensus.is_file():
        consensus = sample_dir / L.CONSENSUS_FASTA
    flye_info = sample_dir / L.FLYE_INFO
    if consensus.is_file() and flye_info.is_file():
        artifacts.append({"type": "assembly_contigs",
                          "fasta": _rel(consensus, outdir),
                          "info": _rel(flye_info, outdir), "assembler": "flye"})

    # blast_hits — one per BLAST JSON under 05_blast/
    for blast_json in L.blast_jsons(sample_dir):
        artifacts.append({"type": "blast_hits",
                          "path": _rel(blast_json, outdir),
                          "database": L.blast_db_name(blast_json.name)})

    return artifacts


def _blastdbcmd_taxid(accession: str, db: str, taxdb: str | None):
    """Look up (taxid, sciname) for an accession via blastdbcmd against `db`.

    Returns a (taxid, sciname) tuple on success, or None on any failure
    (blastdbcmd missing, accession absent, empty output, non-zero exit). The
    scientific name is only populated when a taxonomy DB is on BLASTDB.
    """
    env = os.environ.copy()
    if taxdb:
        env["BLASTDB"] = taxdb
    try:
        proc = subprocess.run(
            ["blastdbcmd", "-db", db, "-entry", accession, "-outfmt", "%T\t%S"],
            capture_output=True, text=True, env=env, check=True,
        )
    except FileNotFoundError:
        print("[emit_manifest] blastdbcmd not on PATH; skipping taxid resolution",
              file=sys.stderr)
        return None
    except subprocess.CalledProcessError as e:
        print(f"[emit_manifest] blastdbcmd failed for {accession}: "
              f"{e.stderr.strip() or e}", file=sys.stderr)
        return None

    line = proc.stdout.strip().splitlines()[0] if proc.stdout.strip() else ""
    if not line:
        return None
    parts = line.split("\t", 1)
    taxid = parts[0].strip()
    sciname = parts[1].strip() if len(parts) > 1 else ""
    # blastdbcmd prints "N/A" for fields it can't fill (e.g. no taxonomy DB on
    # BLASTDB for %S). Treat that as absent so we keep a real value / fallback.
    if taxid in ("", "N/A"):
        return None
    if sciname == "N/A":
        sciname = ""
    return taxid, sciname


def _resolve_organism(references: list[dict], organism_cfg: dict,
                      los_alamos_db: str | None, taxdb: str | None,
                      cache_path: Path | None) -> dict:
    """Resolve the run organism by accession: cache → blastdbcmd → config.

    Looks each reference accession up against the los_alamos DB and stops at the
    first one that resolves (ViroWatch is a single-organism pipeline). Successful
    BLAST lookups are memoised into `cache_path`. Falls back to `organism_cfg`
    (with a warning) when nothing resolves, so the emitted organism block keeps
    the same {taxid, sciname} shape either way.
    """
    cache: dict = {}
    if cache_path and cache_path.is_file():
        try:
            cache = json.loads(cache_path.read_text())
        except (json.JSONDecodeError, OSError) as e:
            print(f"[emit_manifest] ignoring unreadable cache {cache_path}: {e}",
                  file=sys.stderr)

    resolved = None
    cache_dirty = False
    for ref in references:
        accession = ref.get("accession")
        if not accession:
            continue
        hit = cache.get(accession)
        if hit and hit.get("taxid"):
            resolved = hit
            break
        if not los_alamos_db:
            continue
        looked_up = _blastdbcmd_taxid(accession, los_alamos_db, taxdb)
        if looked_up:
            taxid, sciname = looked_up
            resolved = {"taxid": taxid, "sciname": sciname}
            cache[accession] = resolved
            cache_dirty = True
            break

    if cache_path and cache_dirty:
        try:
            cache_path.parent.mkdir(parents=True, exist_ok=True)
            cache_path.write_text(json.dumps(cache, indent=2) + "\n")
        except OSError as e:
            print(f"[emit_manifest] could not write cache {cache_path}: {e}",
                  file=sys.stderr)

    if not resolved or not resolved.get("taxid"):
        print("[emit_manifest] taxid resolution unavailable; "
              "falling back to configured organism", file=sys.stderr)
        return organism_cfg

    # Prefer the resolved sciname; keep the configured one if BLAST gave only a taxid.
    organism = {"taxid": resolved["taxid"],
                "sciname": resolved.get("sciname") or organism_cfg.get("sciname")}
    return {k: v for k, v in organism.items() if v}


def _references_block(references: list[dict]) -> list[dict]:
    """Project ViroWatch's params.references into manifest ReferenceEntry dicts."""
    out: list[dict] = []
    for ref in references:
        rid = ref.get("id")
        accession = ref.get("accession")
        if not rid or not accession:
            print(f"[emit_manifest] skipping reference without id/accession: {ref}",
                  file=sys.stderr)
            continue
        entry = {"id": rid, "accession": accession}
        if ref.get("name"):
            entry["name"] = ref["name"]
        out.append(entry)
    return out


def build_manifest(outdir: Path, references: list[dict], organism: dict,
                   producer: dict, skip_sierrapy: bool = False) -> dict:
    ref_block = _references_block(references)
    ref_ids = {r["id"] for r in ref_block}

    samples = []
    # A sample directory holds at least one 0N_ stage folder, so run-level folders
    # (pipeline_info/, multiqc/, report/, input/, ...) are never listed as samples.
    for sample_dir in L.sample_dirs(outdir):
        artifacts = _sample_artifacts(sample_dir, outdir, ref_ids, skip_sierrapy)
        if not artifacts:
            continue  # not a sample dir (no recognised outputs)
        samples.append({"sample_id": sample_dir.name, "artifacts": artifacts})

    manifest = {
        "manifest_version": MANIFEST_VERSION,
        "producer": producer,
        "samples": samples,
    }
    if organism:
        manifest["organism"] = organism
    if ref_block:
        manifest["references"] = ref_block
    return manifest


def _json_arg(raw: str | None, what: str):
    if not raw:
        return None
    try:
        return json.loads(raw)
    except json.JSONDecodeError as e:
        sys.exit(f"[emit_manifest] invalid JSON for {what}: {e}")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description="Emit a NosoGraph Run Manifest.")
    parser.add_argument("--outdir", required=True, help="Published results directory to scan")
    parser.add_argument("--references", help="params.references as a JSON array")
    parser.add_argument("--organism", help="Organism as JSON, e.g. '{\"taxid\":\"11676\"}'")
    parser.add_argument("--inputs", default=None,
                        help="JSON file the pipeline writes describing this run "
                             "(default: <outdir>/pipeline_info/manifest_inputs.json). "
                             "Supplies references/organism/run_id/producer when present; "
                             "explicit flags below override it.")
    parser.add_argument("--producer-name", default=None)
    parser.add_argument("--producer-version", default=None)
    parser.add_argument("--run-id", default=None,
                        help="Run identifier (any orchestrator's id); overrides the "
                             "run_id recorded in the inputs file")
    parser.add_argument("--software-versions", default=None,
                        help="Outdir-relative path to a software-versions file")
    parser.add_argument("--taxid-db", default=None,
                        help="BLAST DB (los_alamos) for accession→taxid resolution")
    parser.add_argument("--taxdb", default=None,
                        help="BLASTDB directory providing taxonomy names for %%S")
    parser.add_argument("--cache", default=None,
                        help="JSON cache file for accession→taxid lookups")
    parser.add_argument("--output", default=None,
                        help="Where to write the manifest (default: <outdir>/manifest.json)")
    args = parser.parse_args(argv)

    outdir = Path(args.outdir).resolve()
    if not outdir.is_dir():
        sys.exit(f"[emit_manifest] outdir not found: {outdir}")

    # The pipeline self-describes the run; explicit flags override it. This keeps
    # the emitter orchestrator-agnostic — it only needs --outdir after any run.
    inputs_path = Path(args.inputs) if args.inputs else outdir / "pipeline_info" / "manifest_inputs.json"
    inputs = _json_arg(inputs_path.read_text(), f"inputs file {inputs_path}") if inputs_path.is_file() else {}
    inputs = inputs or {}

    # Per field: explicit flag (empty string = unset) → inputs file → default.
    references = (_json_arg(args.references, "--references") if args.references
                  else inputs.get("references")) or []
    organism = (_json_arg(args.organism, "--organism") if args.organism
                else inputs.get("organism")) or {}
    organism = {k: v for k, v in organism.items() if v}  # drop empties

    # Empty strings (Airflow templating renders unset params as '') mean "unset".
    taxid_db = args.taxid_db or None
    taxdb = args.taxdb or None
    cache_path = Path(args.cache) if args.cache else None

    # Resolve organism by reference accession (los_alamos → cache → config fallback).
    organism = _resolve_organism(references, organism, taxid_db, taxdb, cache_path)

    producer_name = args.producer_name or inputs.get("producer_name")
    if not producer_name:
        sys.exit("[emit_manifest] producer name required (--producer-name or inputs file)")

    producer = {"name": producer_name}
    producer_version = args.producer_version or inputs.get("producer_version")
    if producer_version:
        producer["version"] = producer_version
    run_id = args.run_id or inputs.get("run_id")
    if run_id:
        producer["run_id"] = run_id
    software_versions = args.software_versions or inputs.get("software_versions")
    if software_versions:
        producer["software_versions"] = software_versions

    # --skip_sierrapy, as recorded by the pipeline in the inputs file's settings
    skip_sierrapy = L.sierrapy_skipped(inputs.get("settings"))
    if skip_sierrapy:
        print("[emit_manifest] SierraPy was skipped for this run (--skip_sierrapy): "
              "no hiv_drug_resistance artifacts", file=sys.stderr)

    manifest = build_manifest(outdir, references, organism, producer, skip_sierrapy)

    out_path = Path(args.output) if args.output else outdir / "manifest.json"
    out_path.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print(f"[emit_manifest] wrote {out_path} "
          f"({len(manifest['samples'])} sample(s))")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
