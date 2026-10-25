#!/usr/bin/env python3
"""Regenerate tests/data/pacbio/pbS: synthetic PacBio HiFi full-length 16S reads.

Usage: python3 tests/make_pacbio_fixture.py <dir of 16S reference fastas> <out_dir>

Each reference is cut to its 27F..1492R amplicon (primers kept), reads are drawn with
per-sample abundances, 0.1% substitutions, random orientation, HiFi-like qualities (mostly Q93).
"""
import random, re, sys
from pathlib import Path

IUPAC = {"A": "A", "C": "C", "G": "G", "T": "T", "R": "[AG]", "Y": "[CT]", "S": "[GC]", "W": "[AT]",
         "K": "[GT]", "M": "[AC]", "B": "[CGT]", "D": "[AGT]", "H": "[ACT]", "V": "[ACG]", "N": "."}
COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
FWD, REV = "AGRGTTYGATYMTGGCTCAG", "RGYTACCTTGTTACGACTT"
rc = lambda s: s.translate(COMP)[::-1]
pat = lambda p: re.compile("".join(IUPAC[c] for c in p))

def first_record(path):
    seq, started = [], False
    for line in open(path):
        if line.startswith(">"):
            if started: break
            started = True
        elif started:
            seq.append(line.strip().upper())
    return "".join(seq)

def amplicon(seq):
    f = pat(FWD).search(seq); r = pat(rc(REV)).search(seq)
    return seq[f.start():r.end()] if f and r and r.end() > f.start() else None

def main(ref_dir, out_dir):
    random.seed(42)
    amps = {}
    for p in sorted(Path(ref_dir).glob("*_16S.fasta")):
        a = amplicon(first_record(p))
        if a: amps[p.stem.replace(" ", "_")] = a
        if len(amps) == 4: break
    assert len(amps) == 4, f"need 4 references with both primer sites, got {list(amps)}"
    names = list(amps)
    plan = {"sampleA": [400, 300, 200, 100], "sampleB": [100, 200, 300, 400]}
    for sample, counts in plan.items():
        d = Path(out_dir) / sample; d.mkdir(parents=True, exist_ok=True)
        with open(d / f"{sample}.fastq", "w") as fh:
            k = 0
            for name, n in zip(names, counts):
                for _ in range(n):
                    s = list(amps[name]); q = []
                    for i in range(len(s)):            # HiFi-like: mostly Q93, some lower, errors low-Q
                        if random.random() < 0.001:
                            s[i] = random.choice("ACGT".replace(s[i], "") or "A"); q.append(random.randint(5, 25))
                        elif random.random() < 0.05:
                            q.append(random.randint(20, 70))
                        else:
                            q.append(93)
                    s = "".join(s); qs = "".join(chr(33 + x) for x in q)
                    if random.random() < 0.5: s, qs = rc(s), qs[::-1]
                    k += 1
                    fh.write(f"@{sample}_{k} {name}\n{s}\n+\n{qs}\n")
    print("references:", ", ".join(f"{n} ({len(amps[n])} bp)" for n in names))

if __name__ == "__main__":
    main(*sys.argv[1:3])
