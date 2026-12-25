#!/usr/bin/env python3
"""Score the overlap of a two-fragment sample with its reads and join the fragments.

Ported from the lab's consensus/score_overlap.py and consensus/join_fragments.py. The
constants (primers, thresholds, overlap limits) come from the fragment scheme JSON.

  1. Find the overlap: local alignment of the upstream fragment's last end_window_bp with the
     downstream fragment's first end_window_bp (both oriented to the reference). The sample is
     not joined (not_joined_no_overlap) when the overlap is shorter than overlap.min_bp, longer
     than overlap.max_bp, or below overlap.min_identity.
  2. Candidate genome: upstream up to the overlap midpoint, downstream after it.
  3. Map each fragment's reads to the candidate (minimap2 map-ont; primary, MAPQ >= min_mapq).
  4. Locate the downstream forward primer and the upstream reverse primer in the overlap
     (IUPAC, <= max_mismatches) and score only the viral sequence between them (the inner
     window; 30 bp in from each overlap end when a primer is not found).
  5. Per column of the inner window: the majority allele and its frequency in each read set.
       concordant  same majority in both
       snv_fixed   different majority bases, each essentially absent (< cross) in the other set
       snv_shared  different majority bases, each >= cross in the other set (within-host
                   polymorphism, only the majority flips)
       snv_onesided one >= cross, the other < cross
       indel_disc  different majority where one is an indel (often homopolymer noise)
       low_depth   < min_depth reads in either set
  6. Per read, at the SNV columns: does it carry the upstream or the downstream majority?
  7. Junction: the concordant column (both majorities >= junction_min_freq) nearest the middle
     of the inner window; the genome is upstream up to it and downstream from it.

Verdict: low_depth if more than half the window lacks reads, DISCORDANT if >= discordant_min_fixed
fixed columns, check if 1, else same_virus ("(polymorphic)" with shared/one-sided columns).

Status: joined (same_virus, check, low_depth), not_joined_discordant (DISCORDANT: no genome,
the fragments are reported separately), not_joined_no_overlap, missing_fragment (a fragment has
no consensus). Unjoined samples get drug resistance from the scheme's drm_fragment only.

usage: fragment_join.py --sample S --scheme scheme.json --ref ref.fa --outdir DIR [--threads N]
                        --fragment NAME FASTA READS PICK_TSV ...   (each fragment of the sample)
writes in DIR: <S>_<F>.fa per fragment and <S>_fragments.fa (all of them), fragment_source.tsv,
join.json, assembly_info.txt (Flye format, for NosoGraph: one row per genome-level sequence,
coverage = read bases / sequence length), and when the overlap was scored: overlap_score.tsv,
overlap_columns.tsv, overlap_reads.tsv, candidate.fa, <F>.bam(.bai); when joined: joined.fa (the
genome before its final polish) and joined_reads.fq.gz
"""
import argparse
import csv
import gzip
import json
import os
import subprocess
from collections import Counter
from statistics import median

import pysam
from Bio import SeqIO
from Bio.Align import PairwiseAligner

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "AG", "Y": "CT", "S": "CG", "W": "AT",
         "K": "GT", "M": "AC", "B": "CGT", "D": "AGT", "H": "ACT", "V": "ACG", "N": "ACGT"}


def read1(path):
    return str(next(SeqIO.parse(path, "fasta")).seq).upper()


def find_overlap(a, b, w):
    """Local alignment of a's tail (last w bp) with b's head (first w bp). Returns F1/F2 overlap
    coordinates (0-based, end-exclusive), the aligned blocks in full-length coordinates and the
    identity. (join_fragments.find_overlap)"""
    al = PairwiseAligner(mode="local", match_score=2, mismatch_score=-3, open_gap_score=-5,
                         extend_gap_score=-2)
    aln = al.align(a[-w:], b[:w])[0]
    off = max(len(a) - w, 0)
    # int(): Biopython gives numpy integers, which json cannot write
    a_blocks = [(int(s) + off, int(e) + off) for s, e in aln.aligned[0]]
    b_blocks = [(int(s), int(e)) for s, e in aln.aligned[1]]
    matches = sum(1 for x, y in zip(*aln) if x == y and x != "-")
    return dict(a0=a_blocks[0][0], a1=a_blocks[-1][1], b0=b_blocks[0][0], b1=b_blocks[-1][1],
                a_blocks=a_blocks, b_blocks=b_blocks, matches=matches, cols=int(aln.length))


def a_to_b(ov, pos_a):
    for (sa, ea), (sb, eb) in zip(ov["a_blocks"], ov["b_blocks"]):
        if sa <= pos_a < ea:
            return sb + (pos_a - sa)
    return None


def b_to_a(ov, pos_b):
    for (sa, ea), (sb, eb) in zip(ov["a_blocks"], ov["b_blocks"]):
        if sb <= pos_b < eb:
            return sa + (pos_b - sb)
    return None


def find_primer(seq, primer, lo, hi):
    """Best (fewest mismatches) placement of an IUPAC primer in seq[lo:hi]: (start, mismatches)."""
    best = (None, len(primer) + 1)
    for i in range(max(lo, 0), min(hi, len(seq)) - len(primer) + 1):
        mm = sum(1 for p, s in zip(primer, seq[i:i + len(primer)]) if s not in IUPAC[p])
        if mm < best[1]:
            best = (i, mm)
    return best


def map_reads(ref, reads, bam, threads):
    subprocess.run(f"minimap2 -t {threads} -ax map-ont {ref} {reads} 2>/dev/null"
                   f" | samtools sort -@2 -o {bam} - 2>/dev/null && samtools index {bam}",
                   shell=True, check=True)


def pile(bam, contig, start, end, min_mapq):
    """{pos: Counter(allele)} and {read: {pos: allele}} over [start, end)."""
    cols, per_read = {}, {}
    with pysam.AlignmentFile(bam) as fh:
        for col in fh.pileup(contig, start, end, truncate=True, stepper="nofilter",
                             min_base_quality=0, max_depth=1_000_000, ignore_overlaps=False):
            c = Counter()
            for pr in col.pileups:
                r = pr.alignment
                if r.is_secondary or r.is_supplementary or r.is_unmapped or r.mapping_quality < min_mapq:
                    continue
                if pr.is_refskip:
                    continue
                if pr.is_del:
                    al = "-"
                else:
                    al = r.query_sequence[pr.query_position]
                    if pr.indel > 0:
                        al += "+"
                c[al] += 1
                per_read.setdefault(r.query_name, {})[col.reference_pos] = al
            cols[col.reference_pos] = c
    return cols, per_read


def major(c):
    n = sum(c.values())
    if not n:
        return None, 0.0, 0
    al, k = c.most_common(1)[0]
    return al, k / n, n


def ref_location(ref, fasta):
    """Reference span of a sequence: min start .. max end of its primary minimap2 asm20 pieces
    (1-based inclusive), or None."""
    out = subprocess.run(["minimap2", "-c", "-x", "asm20", ref, fasta],
                         capture_output=True, text=True).stdout
    spans = [(int(f[7]), int(f[8])) for f in (l.split("\t") for l in out.splitlines())
             if "tp:A:P" in f[12:]]
    return [min(s for s, _ in spans) + 1, max(e for _, e in spans)] if spans else None


def read_bases(path):
    """Total bases in a FASTQ (gzipped or not)."""
    op = gzip.open if open(path, "rb").read(2) == b"\x1f\x8b" else open
    n = 0
    with op(path, "rt") as fh:
        for i, line in enumerate(fh):
            if i % 4 == 1:
                n += len(line.strip())
    return n


def read_count(path):
    op = gzip.open if open(path, "rb").read(2) == b"\x1f\x8b" else open
    with op(path, "rt") as fh:
        return sum(1 for _ in fh) // 4


def score(a, b, r1, r2, sample, outdir, sch, threads, names):
    """Steps 2-7 for a usable overlap ov. Returns (verdict, row dict, joined sequence, header)."""
    scoring, ovc = sch["scoring"], sch["overlap"]
    primers = ovc.get("primers", {})
    fwp, rvp = primers.get("downstream_forward", ""), primers.get("upstream_reverse_rc", "")
    max_mm = primers.get("max_mismatches", 4)
    min_depth, min_mapq = scoring["min_depth"], scoring["min_mapq"]
    cross, jfreq = scoring["cross"], scoring["junction_min_freq"]
    up, down = names

    ov = find_overlap(a, b, ovc.get("end_window_bp", 800))
    n_ov = ov["a1"] - ov["a0"]
    mid_a = ov["a0"] + n_ov // 2
    while a_to_b(ov, mid_a) is None:
        mid_a += 1
    mid_b = a_to_b(ov, mid_a)
    cand = a[:mid_a] + b[mid_b:]
    ctg = f"{sample}_candidate"
    cand_fa = f"{outdir}/candidate.fa"
    with open(cand_fa, "w") as fh:
        fh.write(f">{ctg}\n{cand}\n")
    ov_start = ov["a0"]
    ov_end = mid_a + (ov["b1"] - mid_b)

    fw_i, fw_mm = find_primer(cand, fwp, ov_start - 60, ov_start + 80) if fwp else (None, 99)
    rv_i, rv_mm = find_primer(cand, rvp, ov_end - 80, ov_end + 60) if rvp else (None, 99)
    if fw_mm <= max_mm and rv_mm <= max_mm and fw_i + len(fwp) < rv_i:
        w0, w1 = fw_i + len(fwp), rv_i
        prim = f"{down}fw@{fw_i}({fw_mm}mm),{up}rv@{rv_i}({rv_mm}mm)"
    else:
        w0, w1 = ov_start + 30, ov_end - 30
        prim = f"primers not found (fw {fw_mm}mm, rv {rv_mm}mm): 30 bp trim"

    for tag, reads in ((up, r1), (down, r2)):
        map_reads(cand_fa, reads, f"{outdir}/{tag}.bam", threads)
    c1, pr1 = pile(f"{outdir}/{up}.bam", ctg, w0, w1, min_mapq)
    c2, pr2 = pile(f"{outdir}/{down}.bam", ctg, w0, w1, min_mapq)

    rows, snv_cols = [], []
    for p in range(w0, w1):
        m1, q1, d1 = major(c1.get(p, Counter()))
        m2, q2, d2 = major(c2.get(p, Counter()))
        if d1 < min_depth or d2 < min_depth:
            st = "low_depth"
        elif m1 == m2:
            st = "concordant"
        elif m1 in "ACGT" and m2 in "ACGT":
            st = "snv_disc"
            snv_cols.append(p)
        else:
            st = "indel_disc"
        f1_in_2 = c2.get(p, Counter())[m1] / d2 if d2 and m1 else 0.0
        f2_in_1 = c1.get(p, Counter())[m2] / d1 if d1 and m2 else 0.0
        if st == "snv_disc":
            st = ("snv_fixed" if max(f1_in_2, f2_in_1) < cross else
                  "snv_shared" if min(f1_in_2, f2_in_1) >= cross else "snv_onesided")
        rows.append((p, cand[p], d1, m1, q1, d2, m2, q2, f1_in_2, f2_in_1, st))
    with open(f"{outdir}/overlap_columns.tsv", "w") as fh:
        fh.write(f"pos0\tcand_base\t{up}_depth\t{up}_major\t{up}_freq\t{down}_depth\t{down}_major\t"
                 f"{down}_freq\t{up}major_in_{down}reads\t{down}major_in_{up}reads\tstatus\n")
        for r in rows:
            fh.write("\t".join(f"{x:.3f}" if isinstance(x, float) else str(x) for x in r) + "\n")

    maj1 = {r[0]: r[3] for r in rows}
    maj2 = {r[0]: r[6] for r in rows}
    read_rows, typ = [], {up: Counter(), down: Counter()}
    if snv_cols:
        for tag, prd in ((up, pr1), (down, pr2)):
            for q, al in prd.items():
                cov = [p for p in snv_cols if p in al]
                if len(cov) < max(1, len(snv_cols) // 2):
                    continue
                k1 = sum(al[p] == maj1[p] for p in cov)
                k2 = sum(al[p] == maj2[p] for p in cov)
                t = (f"{up}_like" if k1 > 0.7 * len(cov) else
                     f"{down}_like" if k2 > 0.7 * len(cov) else "other")
                typ[tag][t] += 1
                read_rows.append((tag, q, len(cov), k1, k2, t))
    with open(f"{outdir}/overlap_reads.tsv", "w") as fh:
        fh.write(f"set\tread\tsnv_cols_covered\tmatch_{up}major\tmatch_{down}major\ttype\n")
        for r in read_rows:
            fh.write("\t".join(map(str, r)) + "\n")

    good = [r[0] for r in rows if r[10] == "concordant" and r[4] >= jfreq and r[7] >= jfreq
            and r[3] in "ACGT"]
    mid_w = (w0 + w1) // 2
    j = None
    for p in sorted(good, key=lambda p: abs(p - mid_w)):
        if p < mid_a:
            ja, jb = p, a_to_b(ov, p)
        else:
            jb = mid_b + (p - mid_a)
            ja = b_to_a(ov, jb)
        if ja is not None and jb is not None:
            j = (p, ja, jb)
            break
    if j is None:
        j = (mid_a, mid_a, mid_b)
    _, ja, jb = j
    joined = a[:ja] + b[jb:]

    depth1 = [r[2] for r in rows] or [0]
    depth2 = [r[5] for r in rows] or [0]
    n = Counter(r[10] for r in rows)
    if n["low_depth"] > 0.5 * len(rows):
        verdict = "low_depth"
    elif n["snv_fixed"] >= scoring.get("discordant_min_fixed", 2):
        verdict = "DISCORDANT"
    elif n["snv_fixed"] == 1:
        verdict = "check"
    else:
        verdict = "same_virus" + ("(polymorphic)" if snv_cols else "")
    down_uplike = typ[down][f"{up}_like"] / sum(typ[down].values()) if typ[down] else None
    up_downlike = typ[up][f"{down}_like"] / sum(typ[up].values()) if typ[up] else None
    row = dict(window=f"{w0}-{w1}", window_bp=w1 - w0, primers=prim,
               depth_up=round(median(depth1)), depth_down=round(median(depth2)),
               concordant=n["concordant"], fixed=n["snv_fixed"], shared=n["snv_shared"],
               one_sided=n["snv_onesided"], indel_disc=n["indel_disc"], low_depth=n["low_depth"],
               snv_disc_pos=",".join(map(str, snv_cols)) or "-",
               cross_down=down_uplike, cross_up=up_downlike, junction_up=ja, junction_down=jb,
               genome_bp=len(joined))
    header = f"{sample}_genome {up}:1-{ja}+{down}:{jb + 1}-{len(b)} overlap:{verdict}"
    return verdict, row, joined, header, ov


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--scheme", required=True)
    ap.add_argument("--ref", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--threads", default="4")
    ap.add_argument("--fragment", nargs=4, action="append", default=[],
                    metavar=("NAME", "FASTA", "READS", "PICK_TSV"))
    a = ap.parse_args()
    sch = json.load(open(a.scheme))
    order = sch["fragments"]
    os.makedirs(a.outdir, exist_ok=True)
    S, out = a.sample, a.outdir

    frags = {}
    for name, fa, reads, pick in a.fragment:
        if os.path.getsize(fa) == 0:
            continue
        seq = read1(fa)
        src = {}
        with open(pick) as fh:
            src = next(csv.DictReader(fh, delimiter="\t"), {}) or {}
        source = src.get("source") or "none"
        frags[name] = dict(seq=seq, reads=reads, fa=f"{out}/{S}_{name}.fa",
                           source=source if source != "none" else "readseed",
                           contig=src.get("contig", "") if source != "none" else "",
                           coverage=src.get("coverage", "") if source != "none" else "")
        with open(frags[name]["fa"], "w") as fh:
            fh.write(f">{S}_{name}\n{seq}\n")
        frags[name]["location"] = ref_location(a.ref, frags[name]["fa"])

    with open(f"{out}/fragment_source.tsv", "w") as fh:
        fh.write("sample\tfragment\tsource\tcontig\tcoverage\tlength\tref_start\tref_end\n")
        for name in order:
            f = frags.get(name)
            if not f:
                fh.write(f"{S}\t{name}\tmissing\t\t\t\t\t\n")
                continue
            loc = f["location"] or ["", ""]
            fh.write(f"{S}\t{name}\t{f['source']}\t{f['contig']}\t{f['coverage']}\t{len(f['seq'])}\t"
                     f"{loc[0]}\t{loc[1]}\n")

    result = dict(sample=S, scheme=sch["name"], drm_fragment=sch.get("drm_fragment"),
                  fragments=[dict(fragment=n, source=frags[n]["source"] if n in frags else "missing",
                                  contig=(frags[n]["contig"] or None) if n in frags else None,
                                  length=len(frags[n]["seq"]) if n in frags else None,
                                  reads=read_count(frags[n]["reads"]) if n in frags else None,
                                  ref_location=frags[n]["location"] if n in frags else None)
                             for n in order],
                  overlap=None)
    up, down = order[0], order[1]
    if up not in frags or down not in frags:
        result["status"] = "missing_fragment"
    else:
        a_seq, b_seq = frags[up]["seq"], frags[down]["seq"]
        ovc = sch["overlap"]
        ov = find_overlap(a_seq, b_seq, ovc.get("end_window_bp", 800))
        n_ov = ov["a1"] - ov["a0"]
        ident = ov["matches"] / ov["cols"] if ov["cols"] else 0.0
        ends_ok = not (ov["b0"] > 50 or len(a_seq) - ov["a1"] > 50)
        result["overlap"] = dict(bp=n_ov, identity=round(ident, 4), at_fragment_ends=ends_ok)
        if n_ov < ovc["min_bp"] or n_ov > ovc["max_bp"] or ident < ovc["min_identity"]:
            result["status"] = "not_joined_no_overlap"
            result["overlap"]["verdict"] = "not_joined"
        else:
            verdict, row, joined, header, _ = score(a_seq, b_seq, frags[up]["reads"],
                                                    frags[down]["reads"], S, out, sch, a.threads,
                                                    (up, down))
            result["overlap"].update(verdict=verdict, **row)
            if verdict == "DISCORDANT":
                result["status"] = "not_joined_discordant"
            else:
                result["status"] = "joined"
                with open(f"{out}/joined.fa", "w") as fh:
                    fh.write(f">{header}\n{joined}\n")
                with gzip.open(f"{out}/joined_reads.fq.gz", "wb") as dst:
                    for n in order:
                        with open(frags[n]["reads"], "rb") as src:
                            data = src.read()
                            dst.write(gzip.decompress(data) if data[:2] == b"\x1f\x8b" else data)
        ov_ = result["overlap"]
        cols = ["sample", "verdict", "overlap_bp", "identity", "inner_window", "inner_bp", "primers",
                f"{up}_median_depth", f"{down}_median_depth", "concordant", "snv_fixed", "snv_shared",
                "snv_onesided", "indel_disc", "low_depth", "snv_disc_pos", f"{down}reads_{up}like",
                f"{up}reads_{down}like", f"junction_{up}", f"junction_{down}", "genome_bp"]
        keys = [None, "verdict", "bp", "identity", "window", "window_bp", "primers", "depth_up",
                "depth_down", "concordant", "fixed", "shared", "one_sided", "indel_disc", "low_depth",
                "snv_disc_pos", "cross_down", "cross_up", "junction_up", "junction_down", "genome_bp"]
        fmt = lambda v: "NA" if v is None else (f"{v:.3f}" if isinstance(v, float) else str(v))
        with open(f"{out}/overlap_score.tsv", "w") as fh:
            fh.write("\t".join(cols) + "\n")
            fh.write("\t".join([S] + [fmt(ov_.get(k)) for k in keys[1:]]) + "\n")

    with open(f"{out}/{S}_fragments.fa", "w") as fh:
        for n in order:
            if n in frags:
                fh.write(f">{S}_{n}\n{frags[n]['seq']}\n")
    # Flye-format info for the genome-level sequences (NosoGraph reads coverage from it)
    rows = []
    for n in order:
        if n in frags:
            rows.append((f"{S}_{n}", len(frags[n]["seq"]), read_bases(frags[n]["reads"]) / len(frags[n]["seq"])))
    if result["status"] == "joined":
        glen = result["overlap"]["genome_bp"]
        rows.insert(0, (f"{S}_genome", glen, sum(read_bases(frags[n]["reads"]) for n in order) / glen))
    with open(f"{out}/assembly_info.txt", "w") as fh:
        fh.write("#seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\talt_group\tgraph_path\n")
        for name, length, cov in rows:
            fh.write(f"{name}\t{length}\t{cov:.0f}\tN\tN\t1\t*\t*\n")

    result["resistance_source"] = "genome" if result["status"] == "joined" else sch.get("drm_fragment")
    with open(f"{out}/join.json", "w") as fh:
        json.dump(result, fh, indent=2)
        fh.write("\n")
    print(f"{S}: {result['status']}" + (f" ({result['overlap'].get('verdict')}, overlap "
                                       f"{result['overlap']['bp']} bp)" if result["overlap"] else ""))


if __name__ == "__main__":
    main()
