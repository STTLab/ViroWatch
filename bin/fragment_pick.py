#!/usr/bin/env python3
"""Pick the usable contig of one ViroWatch id (a fragment or a full-genome sample).

Candidates are tried in order (the isolate assembly, then MetaFlye when it ran); the first
with a usable contig wins. Each candidate is a polished consensus (consensus.contig_renamed.fa,
contigs <id>_contig_N) and its Flye assembly_info.txt.

Full-genome sample (no --fragment): usable = the consensus has any contig. Nothing is
oriented or trimmed; the answer only decides the MetaFlye fallback.

Fragment: usable = a contig that maps to the reference (minimap2 -x asm20) and covers at least
pick.min_span_fraction of the fragment's expected span (scheme). Among the usable contigs the
one with the highest Flye coverage is picked, oriented to the reference, and a duplicated
(concatemer) copy at either end is cut off. That is the contig mode of the lab's
consensus/one_sample.sh: the reference alignment comes in pieces (env is too divergent for
one), the pieces collinear with the longest one are kept, and a piece that covers the same
reference region again is a duplicated copy: the contig is cut just before it. The unaligned
divergent ends of the contig are kept, as they are real sequence.

usage: fragment_pick.py --id ID [--fragment F --scheme scheme.json] --ref ref.fa
                        [--candidate SOURCE CONSENSUS INFO ...] --out-prefix PREFIX
writes PREFIX.tsv (one row) and, for a picked fragment contig, PREFIX.fa
prints "usable" or "none"
"""
import argparse
import json
import subprocess
import sys

COLS = ["id", "fragment", "source", "contig", "coverage", "other_contigs", "contig_bp",
        "kept_start", "kept_end", "strand", "ref_start", "ref_end", "span_fraction", "consensus_bp"]


def read_fasta(path):
    seqs, name = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            elif name is not None:
                seqs[name].append(line)
    return {k: "".join(v).upper() for k, v in seqs.items()}


def flye_coverage(info):
    """{flye contig name: coverage} from assembly_info.txt (columns: name length cov ...)."""
    cov = {}
    try:
        with open(info) as fh:
            for line in fh:
                if line.startswith("#") or not line.strip():
                    continue
                f = line.split("\t")
                cov[f[0]] = float(f[2])
    except (OSError, IndexError, ValueError):
        pass
    return cov


def paf(ref, query_fa):
    out = subprocess.run(["minimap2", "-c", "-x", "asm20", ref, query_fa],
                         capture_output=True, text=True, check=True).stdout
    rows = []
    for line in out.splitlines():
        f = line.split("\t")
        if "tp:A:P" not in f[12:]:
            continue
        rows.append(dict(q=f[0], qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), strand=f[4],
                         ts=int(f[7]), te=int(f[8]), blk=int(f[10])))
    return rows


def collinear(pieces):
    """one_sample.sh's awk, piece for piece: pieces sorted by alignment block length, the
    longest first. Returns (qlen, keep_start, keep_end, strand, ref_start, ref_end)."""
    pieces = sorted(pieces, key=lambda p: -p["blk"])
    b = pieces[0]
    S, bq, bt, be = b["strand"], b["qs"], b["ts"], b["te"]
    ks, ke, ts, te = b["qs"], b["qe"], b["ts"], b["te"]
    cutl = cutr = False
    for p in pieces[1:]:
        if p["strand"] == S:
            if S == "+":
                ok = (p["qs"] < bq and p["te"] <= bt + 100) or (p["qs"] > bq and p["ts"] >= be - 100)
            else:
                ok = (p["qs"] < bq and p["ts"] >= be - 100) or (p["qs"] > bq and p["te"] <= bt + 100)
            if ok:
                ks, ke = min(ks, p["qs"]), max(ke, p["qe"])
                ts, te = min(ts, p["ts"]), max(te, p["te"])
                continue
        if p["qs"] < bq:
            cutl = True
        else:
            cutr = True
    L = b["qlen"]
    return L, (ks if cutl else 0), (ke if cutr else L), S, ts, te


def span_fraction(pieces, span):
    """Share of the expected span (1-based inclusive) covered by the contig's primary pieces."""
    lo, hi = span[0] - 1, span[1]
    iv = sorted((max(p["ts"], lo), min(p["te"], hi)) for p in pieces if p["te"] > lo and p["ts"] < hi)
    covered, cur = 0, None
    for s, e in iv:
        if cur is None or s > cur[1]:
            if cur:
                covered += cur[1] - cur[0]
            cur = [s, e]
        else:
            cur[1] = max(cur[1], e)
    if cur:
        covered += cur[1] - cur[0]
    return covered / (hi - lo)


def revcomp(s):
    return s.translate(str.maketrans("ACGTRYKMBVDHN", "TGCAYRMKVBHDN"))[::-1]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--id", required=True)
    ap.add_argument("--fragment")
    ap.add_argument("--scheme")
    ap.add_argument("--ref", required=True)
    ap.add_argument("--candidate", nargs=3, action="append", default=[],
                    metavar=("SOURCE", "CONSENSUS", "INFO"))
    ap.add_argument("--out-prefix", required=True)
    a = ap.parse_args()

    row = dict.fromkeys(COLS, "")
    row.update(id=a.id, fragment=a.fragment or "", source="none")
    picked = None
    for source, cons, info in a.candidate:
        seqs = read_fasta(cons) if cons else {}
        if not a.fragment:
            if seqs:
                row.update(source=source, other_contigs=max(len(seqs) - 1, 0),
                           consensus_bp=sum(len(s) for s in seqs.values()))
                break
            continue
        scheme = json.load(open(a.scheme))
        span = scheme["expected_span"][a.fragment]
        min_frac = scheme.get("pick", {}).get("min_span_fraction", 0.5)
        if not seqs:
            continue
        cov = flye_coverage(info)
        pieces = {}
        for p in paf(a.ref, cons):
            pieces.setdefault(p["q"], []).append(p)
        usable = []
        for name, ps in pieces.items():
            frac = span_fraction(ps, span)
            if frac >= min_frac:
                flye_name = name[len(a.id) + 1:] if name.startswith(a.id + "_") else name
                usable.append((cov.get(flye_name, 0.0), name, frac, ps))
        if not usable:
            continue
        usable.sort(key=lambda u: (-u[0], u[1]))
        c, name, frac, ps = usable[0]
        L, qs, qe, strand, ts, te = collinear(ps)
        seq = seqs[name][qs:qe]
        if strand == "-":
            seq = revcomp(seq)
        picked = (name, seq)
        row.update(source=source, contig=name, coverage=f"{c:g}", other_contigs=len(seqs) - 1,
                   contig_bp=L, kept_start=qs, kept_end=qe, strand=strand,
                   ref_start=ts + 1, ref_end=te, span_fraction=f"{frac:.3f}", consensus_bp=len(seq))
        break

    with open(a.out_prefix + ".tsv", "w") as fh:
        fh.write("\t".join(COLS) + "\n" + "\t".join(str(row[c]) for c in COLS) + "\n")
    if picked:
        with open(a.out_prefix + ".fa", "w") as fh:
            fh.write(f">{picked[0]}\n{picked[1]}\n")
    print("usable" if row["source"] != "none" else "none")


if __name__ == "__main__":
    sys.exit(main())
