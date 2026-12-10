#!/usr/bin/env python3
"""Truth correction for ONE replicate with the paper's Schloss/Quince MAFFT 98.65% rules.
Reuses the original functions (06_Truth_Correction/Schloss_Quince_MAFFT_9865) so the logic is identical:
 1 exact 100% id+cov mock match -> non-chimera
 2 MAFFT joint alignment + mothur seq.error(aligned=true, ignorechimeras=true)
 3a numParents==2 & minMM>=3: MAFFT vs mock reference, eligible if <99%
 3b eligible vs SILVA/RDP/GG2/RefSeq (MAFFT, >=98.65%, 100% qcov): named non-mock -> contaminant (removed),
    unnamed everywhere -> chimera
 4 numParents==2 rules (delta_D>=3, distinct parents, breakPointChi>0, distToBestMera<0.15) -> chimera, else unresolved (removed)
Usage: 33_truth_correct_replicate.py <asv.fasta> <count_table> <mock_ref.fasta> <out_dir> [amplicon=16S]
Output: <out_dir>/truth.tsv (Query_ID, Abundance, Label 1/2/C/U, Truth chimera|non-chimera|excluded)"""
import sys, os, re, subprocess, tempfile
from pathlib import Path
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from run_all_29_mocks_mafft_comparison import load_fasta
from run_all_97_mocks_excl_exact100_seqerror import find_exact100_matches
from filter_all_97_mocks_contaminants_and_write_tables import DBS_BY_AMP, RDP_TAX, STOP_WORDS, get_headers
from run_schloss_guide_step3_4_contam_and_rules import is_named_taxon, matches_mock_genus, load_chimera_table
from run_schloss_guide_mafft_9865 import align_unit_mockref_mafft, mafft_align_vs_db
import run_new_mocks_mafft_9865_and_portable as NM

CUT, MOCKMAX = 98.65, 99.0
fa, ct, ref, out = sys.argv[1:5]; amp = sys.argv[5] if len(sys.argv) > 5 else "16S"
out = Path(out); out.mkdir(parents=True, exist_ok=True); stem = "rep"

# abundance from mothur count table
ab = {}
for l in open(ct):
    p = l.rstrip("\n").split("\t")
    if l.startswith("#") or p[0] == "Representative_Sequence": continue
    ab[p[0]] = p[1]
order, seqs = load_fasta(fa)
ft = pd.DataFrame({"Query_ID": order, "Abundance": [ab.get(q, "1") for q in order]})
ft_path = out / "input_table.tsv"; ft.to_csv(ft_path, sep="\t", index=False)

# steps 1-2: original per-replicate function, redirected to out_dir
NM.SE_ROOT = out.parent
rec = {"platform_folder": out.name, "unit": "", "sample": stem, "orig_table": str(ft_path), "orig_fasta": fa, "ref_fasta": ref}
NM.run_step1_2_rep(rec)
se = out / stem
ex = (se / "exact100_excluded.txt").read_text().strip()
exact = set(order) if ex == "ALL_EXACT100" else {x for x in ex.split() if x}
chim = {} if ex == "ALL_EXACT100" else load_chimera_table(str(se / f"{stem}.error.chimera"))

# mock genera from reference headers (as build_new_unit_genera)
gen = set()
for l in open(ref):
    if l.startswith(">"):
        gen |= {w for w in re.findall(r"[a-z]{4,}", l[1:].strip().lower().replace("_", " ")) if w not in STOP_WORDS}

# step 3a
cand = {q: i for q, i in chim.items() if q not in exact and i["numParents"] == "2" and q in seqs}
mm3 = sorted(q for q, i in cand.items() if i["minMM"] >= 3)
hits = align_unit_mockref_mafft(("u", ref, [(q, seqs[q]) for q in mm3])) if mm3 else {}
elig = [q for q in mm3 if hits.get(("u", q), ("", 100.0))[1] < MOCKMAX]

# step 3b
db = {q: {} for q in elig}
if elig:
    rdp = {p[0]: p[1] for p in (l.rstrip("\n").split("\t") for l in open(RDP_TAX)) if len(p) >= 2} if os.path.exists(RDP_TAX) else {}
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        for q in elig: tf.write(f">{q}\n{seqs[q]}\n")
    for name, dbfa in DBS_BY_AMP[amp].items():
        h = mafft_align_vs_db(tf.name, {q: seqs[q] for q in elig}, dbfa, name, amp)
        desc = rdp if name == "RDP" else get_headers(dbfa, {v[0] for v in h.values()})
        for q in elig:
            db[q][name] = (h[q][1], f"{h[q][0]} {desc.get(h[q][0], '')}".strip()) if q in h else (0.0, "")
    os.remove(tf.name)
drop, enforce, detail = set(), set(), []
prim, sec = "SILVA", [d for d in ("RDP", "RefSeq", "GG2") if d in DBS_BY_AMP[amp]]
for q in elig:
    pid, phit = db[q].get(prim, (0.0, ""))
    act = "KEEP"
    if pid >= CUT and phit:
        if is_named_taxon(phit, prim):
            if not matches_mock_genus(phit, gen): act = "REMOVE_CONTAM"
        else:
            named = [(d, *db[q][d]) for d in sec if db[q].get(d, (0, ""))[0] >= CUT and db[q][d][1] and is_named_taxon(db[q][d][1], d)]
            mock = any(matches_mock_genus(x[2], gen) for x in named)
            act = ("REMOVE_CONTAM" if not mock else "KEEP") if named else "ENFORCE_CHIMERA"
    else:
        for d in sec:
            sid, sh = db[q].get(d, (0.0, ""))
            if sid >= CUT and sh and is_named_taxon(sh, d) and not matches_mock_genus(sh, gen):
                act = "REMOVE_CONTAM"; break
    (drop if act == "REMOVE_CONTAM" else enforce if act == "ENFORCE_CHIMERA" else set()).add(q)
    detail.append({"asv": q, "MockRef_id": hits.get(("u", q), ("", 100.0))[1], "action": act, **{f"{d}_hit": v for d, v in db[q].items()}})
pd.DataFrame(detail).to_csv(out / "contaminant_detail.csv", index=False)

# step 4
lab = []
for q in order:
    i = chim.get(q)
    if q in drop: lab.append("C")
    elif q in exact: lab.append("1")
    elif q in enforce: lab.append("2")
    elif i and i["numParents"] == "2":
        ok = i["delta_D"] >= 3 and i["distinct_parents"] and i["breakPointChi"] > 0 and i["distToBestMera"] < 0.15
        lab.append("2" if ok else "U")
    else: lab.append("1")
ft["Label"] = lab
ft["Truth"] = ft.Label.map({"1": "non-chimera", "2": "chimera", "C": "excluded", "U": "excluded"})
ft.to_csv(out / "truth.tsv", sep="\t", index=False)
print(out / "truth.tsv", ft.Label.value_counts().to_dict())
