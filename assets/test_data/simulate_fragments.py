#!/usr/bin/env python3
"""Simulated ONT amplicon reads for the test_fragments profile. No patient data: every read is
copied from HXB2 (assets/refs/HXB2.fa, K03455.1).

Each read is one whole amplicon (a few bases lost at either end), on a random strand, with
ONT-like errors (about 2% substitutions, 2% insertions, 2% deletions) and Phred qualities that
are lower on the error bases. The seed makes the files reproducible.

  python3 assets/test_data/simulate_fragments.py      (from the repo root)

writes assets/test_data/:
  frag_F1.fq.gz       F1, HXB2 525-5211           (used by both test samples)
  frag_F2.fq.gz       F2, HXB2 4901-9612          (same virus as F1: joined)
  frag_F2_disc.fq.gz  F2 from an HXB2 copy with 3 fixed SNVs inside the overlap's inner window
                      (HXB2 5000, 5060, 5120): DISCORDANT, not joined
"""
import gzip
import random
from pathlib import Path

HERE = Path(__file__).resolve().parent
REF = HERE.parent / "refs" / "HXB2.fa"
N_READS = 200
SNVS = {5000: None, 5060: None, 5120: None}   # 1-based HXB2 positions, transitions
TRANSITION = {"A": "G", "G": "A", "C": "T", "T": "C"}


def hxb2():
    return "".join(l.strip() for l in REF.open() if not l.startswith(">")).upper()


def revcomp(s):
    return s.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def qchar(q):
    return chr(33 + max(2, min(40, int(round(q)))))


def read(rng, template):
    t = template[rng.randint(0, 8):len(template) - rng.randint(0, 8)]
    if rng.random() < 0.5:
        t = revcomp(t)
    seq, qual = [], []
    for base in t:
        r = rng.random()
        if r < 0.02:                                   # deletion
            continue
        if r < 0.04:                                   # substitution
            seq.append(rng.choice([b for b in "ACGT" if b != base]))
            qual.append(qchar(rng.gauss(6, 2)))
        else:
            seq.append(base)
            qual.append(qchar(rng.gauss(17, 4)))
        if rng.random() < 0.02:                        # insertion (often a homopolymer base)
            seq.append(base if rng.random() < 0.6 else rng.choice("ACGT"))
            qual.append(qchar(rng.gauss(6, 2)))
    return "".join(seq), "".join(qual)


def write(path, rng, template, tag):
    with gzip.open(path, "wt", compresslevel=9) as fh:
        for i in range(N_READS):
            s, q = read(rng, template)
            fh.write(f"@{tag}_{i:04d}\n{s}\n+\n{q}\n")


def main():
    g = hxb2()
    disc = list(g)
    for pos in SNVS:
        disc[pos - 1] = TRANSITION[g[pos - 1]]
    disc = "".join(disc)
    rng = random.Random(20261225)
    write(HERE / "frag_F1.fq.gz", rng, g[524:5211], "simF1")
    write(HERE / "frag_F2.fq.gz", rng, g[4900:9612], "simF2")
    write(HERE / "frag_F2_disc.fq.gz", rng, disc[4900:9612], "simF2disc")


if __name__ == "__main__":
    main()
