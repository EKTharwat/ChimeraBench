#!/usr/bin/env python3
"""Unit tests of lib/diversity.py: reference names, SILVA genera, sample classification (BLAST replaced by fixed hits)
and the paired-Wilcoxon differential abundance (same numbers as scipy and the benchmark's BH)."""
import os
import sys
import tempfile

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "lib"))
import diversity as D  # noqa: E402

fails = 0


def check(name, cond):
    global fails
    print(("  ok    " if cond else "  FAIL  ") + name)
    fails += 0 if cond else 1


check("species_key Genus_species_strain", D.species_key("Staphylococcus_aureus_ATCC_BAA-1718") == "Staphylococcus_aureus")
check("species_key pipe header", D.species_key("NC_010729|Porphyromonas_gingivalis_ATCC_33277|16S_1") == "Porphyromonas_gingivalis")
check("species_key accession", D.species_key("KU900220.1 some text") == "KU900220.1")
check("genus_of_tax", D.genus_of_tax("Bacteria;Bacillota;Bacilli;Lactobacillales;Streptococcaceae;Streptococcus;") == "Streptococcus")
check("genus_of_tax uncultured", D.genus_of_tax("Bacteria;P;C;O;F;uncultured;") == "")

# classification of one sample: ASV1 mock species, ASV2 truth chimera, ASV3 contaminant (other genus),
# ASV4 truth artifact (no mock hit, SILVA genus of the mock), ASV5 low-abundance species missed by tool T2
with tempfile.TemporaryDirectory() as d:
    st = f"{d}/S"; sn = "s1"
    os.makedirs(f"{st}/{sn}"); os.makedirs(f"{st}/Truth/{sn}"); os.makedirs(f"{st}/chimera_calls")
    open(f"{st}/{sn}/{sn}_prechim.fasta", "w").write("".join(f">ASV{i}\nACGT\n" for i in range(1, 6)))
    pd.DataFrame({"Representative_Sequence": [f"ASV{i}" for i in range(1, 6)], "total": [100, 50, 30, 20, 10]}).to_csv(
        f"{st}/{sn}/{sn}_prechim.count_table", sep="\t", index=False)
    pd.DataFrame({"query": [f"ASV{i}" for i in range(1, 6)], "numparents": [1, 2, 1, 1, 1]}).to_csv(
        f"{st}/Truth/{sn}/{sn}_prechim.error.summary", sep="\t", index=False)
    pd.DataFrame({"ASV": [f"ASV{i}" for i in range(1, 6)], "T1": [0, 1, 0, 0, 0], "T2": [0, 0, 0, 0, 1]}).to_csv(
        f"{st}/chimera_calls/{sn}_calls.tsv", sep="\t", index=False)
    hits = {"ref": {"ASV1": ("Escherichia_coli_K12", 100, 100, 500), "ASV5": ("Bacillus_subtilis_168", 99, 100, 480),
                    "ASV2": ("Escherichia_coli_K12", 92, 100, 300)},
            "silva": {"ASV3": ("X1", 99, 100, 500), "ASV4": ("X2", 99, 100, 500)}}
    D.blast_best = lambda q, db, pid, thr, extra=(): hits["ref"] if db == "REF" else hits["silva"]
    tax = {"X1": "Bacteria;P;C;O;F;Pseudomonas;", "X2": "Bacteria;P;C;O;F;Escherichia;"}
    a = type("A", (), {"species_id": 97, "species_cov": 90, "contam_id": 90, "threads": 1})()
    cls, rec, callers, col = D.classify_sample(st, "S", sn, "REF", "SILVA", tax, {"Escherichia", "Bacillus"}, a)
    c = dict(zip(cls.ASV, cls["class"]))
    check("classes", c == {"ASV1": "species", "ASV2": "chimera", "ASV3": "contaminant", "ASV4": "truth_artifact",
                           "ASV5": "species"})
    r = pd.DataFrame(rec, columns=["row", "col", "ab"])
    tr = r[r.col == "Truth|S__s1"].set_index("row").ab.to_dict()
    check("truth keeps the species only", tr == {"Escherichia_coli": 100, "Bacillus_subtilis": 10})
    t1 = r[r.col == "T1|S__s1"].set_index("row").ab.to_dict()
    check("tool keeps species; chimera it removed is gone", t1 == {"Escherichia_coli": 100, "Bacillus_subtilis": 10})
    t2 = r[r.col == "T2|S__s1"].set_index("row").ab.to_dict()
    check("missed chimera = own artifact row, removed species absent",
          t2 == {"Escherichia_coli": 100, "S:ASV2": 50})
    check("sample column carries the study", col == "S__s1")

# differential abundance: equals scipy.stats.wilcoxon per taxon and the benchmark's step-up BH
from scipy.stats import wilcoxon  # noqa: E402
rng = np.random.default_rng(1)
samples = [f"S__r{i}" for i in range(6)]
truth = rng.integers(50, 500, size=(3, 6)).astype(float)
tool = truth * rng.uniform(0.5, 1.5, size=(3, 6))
master = pd.DataFrame(np.vstack([truth, tool]).reshape(6, 6)[:3], index=["A_a", "B_b", "C_c"],
                      columns=[f"Truth|{s}" for s in samples])
for i, s in enumerate(samples):
    master[f"T|{s}"] = tool[:, i]
da = D.paired_da(master, ["T"], samples)
rel = lambda M: M / M.sum(axis=0)
p_ref = [wilcoxon(rel(tool)[k], rel(truth)[k], zero_method="wilcox")[1] for k in range(3)]
check("paired Wilcoxon p = scipy", np.allclose(da.p.values, p_ref))
o = np.argsort(p_ref); n = 3; adj = np.empty(3); prev = 1.0
for rank, idx in enumerate(o[::-1]):
    prev = min(prev, p_ref[idx] * n / (n - rank)); adj[idx] = prev
check("BH as the benchmark", np.allclose(da.padj.values, adj))

print("failed:", fails)
sys.exit(1 if fails else 0)
