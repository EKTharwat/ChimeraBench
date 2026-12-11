#!/usr/bin/env python3
"""AF7 (benchmark method): per replicate and tool, the ASVs the tool keeps (its chimera calls removed) -> mothur
seq.error(aligned=false, ignorechimeras=true|false) vs the corrected-truth mock reference; 'Truth' = all ASVs before removal.
Calls from Technical/feature_tables_full (final tool set). Identical kept sets of one replicate run once (hash-keyed).
Reference: CATCh Mock_Datasets 07_Truth_Correction_Reference fasta; else the ungapped ref.align of the replicate's
truth-correction seq.error_MAFFT run (benchmark PacBio, Revio_ZymoPCRcycles, ZymoGut, Nanopore OTU).
Usage: S07_seqerror_runs.py <procs> [--collect]"""
import sys, re, glob, hashlib, subprocess, pandas as pd
from pathlib import Path
from multiprocessing import Pool
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *

W = TECH / "seqerror_AF7"; W.mkdir(parents=True, exist_ok=True)
MOTHUR = "/home/bioinformatics/miniconda3/envs/dada2_preprocess/bin/mothur"
MD = Path("/media/bioinformatics/HDD/CATCH_25_Final/Final_Paper_Corrected/Mock_Datasets")
FDC = Path("/media/bioinformatics/HDD/CATCH_25_Final/Paper/Final_Data_Construct")
SE_ROOTS = [FDC / "16S_Revio_ZymoPCRcycles_PRJNA1330381/08_Truth_Corrected/seq.error_MAFFT",
            FDC / "16S_PacBio_ZymoGut_PRJNA804004/08_Truth_Corrected/seq.error_MAFFT",
            *FDC.glob("Nanopore_OTU_route/R10_*_autoq_min0002/08_Truth_Corrected/seq.error_MAFFT"),
            ROOT.parent / "Benchmark_corrected_truth/seq.error_MAFFT_SchlossGuide/PacBio"]
ERR = re.compile(r"Overall error rate:\s*([0-9.eE+-]+)")
TOOLS = DN + RF


def ref_catch(platform, study, region, unit):
    c = glob.glob(str(MD / f"{platform}/{study}/{region}/07_Truth_Correction_Reference/{unit}/*.fasta")) or \
        glob.glob(str(MD / f"{platform}/{study}/*/07_Truth_Correction_Reference/{unit}/*.fasta")) or \
        glob.glob(str(MD / f"{platform}/{study}/*/07_Truth_Correction_Reference/*/*.fasta"))
    return sorted(c)[0] if c else None


def ref_from_align(r, idx):
    sample = str(r["sample"]).replace("_prechim", "") if r.source == "CATCh" else r.replicate_id.replace("_prechim", "")
    c = idx.get(sample, [])
    if r.platform == "Nanopore":
        proj = r.study.replace("NanoporeOTU_", "").split("_Mock")[0]
        c = [p for p in c if f"R10_{proj}_autoq" in str(p) and f"Nanopore_OTU_{proj}__" in str(p)]
    elif len(c) > 1:
        c = [p for p in c if r.study in str(p)] or c
    if len(c) != 1: return None
    out = W / "_refs" / f"{r.replicate_id}.ref.fasta"
    if not out.exists():
        out.parent.mkdir(exist_ok=True); seqs, h = {}, None
        for l in open(c[0].parent / "ref.align"):
            l = l.strip()
            if l.startswith(">"): h = l[1:].split()[0]; seqs[h] = []
            elif h: seqs[h].append(l)
        out.write_text("".join(f">{k}\n{''.join(v).replace('-', '').replace('.', '').upper()}\n" for k, v in seqs.items()))
    return str(out)


def run(job):
    fa, ct, ref, ign, log = job
    if Path(log).exists() and ERR.search(Path(log).read_text()): return log
    b = f"#set.dir(output={Path(log).parent});seq.error(fasta={fa}, count={ct}, reference={ref}, aligned=false, ignorechimeras={ign})"
    try:
        r = subprocess.run([MOTHUR, b], capture_output=True, text=True, timeout=21600); out = r.stdout + r.stderr
    except subprocess.TimeoutExpired:
        out = "TIMEOUT"
    Path(log).write_text(out)
    for f in Path(log).parent.glob(f"{Path(fa).stem}.error.*"): f.unlink()   # keep logs only (disk)
    return log


def plan():
    inv = pd.read_csv(ROOT / "raw_data/_inventory/pool_inventory.tsv", sep="\t", keep_default_na=False)
    man = pd.read_csv(ROOT / "raw_data/tool_runs/run_manifest.tsv", sep="\t").set_index("replicate_id")
    ft = pd.read_csv(TECH / "feature_tables_full/index.tsv", sep="\t").set_index("replicate_id")
    idx = {}
    for root in SE_ROOTS:
        for p in root.rglob("*.error.chimera"): idx.setdefault(p.name[:-len(".error.chimera")], []).append(p)
    jobs, meta, noref = [], [], []
    for _, r in inv.iterrows():
        m = man.loc[r.replicate_id]; sn = m.run_sample
        ref = ref_catch(r.platform, r.study, r.region, r.unit) if r.source == "CATCh" else None
        ref = ref or ref_from_align(r, idx)
        if ref is None: noref.append(r.replicate_id); continue
        fa_all = Path(m.input_dir) / f"{sn}_prechim.fasta"; ct_all = Path(m.input_dir) / f"{sn}_prechim.count_table"
        seqs, h = {}, None
        for l in open(fa_all):
            l = l.strip()
            if l.startswith(">"): h = l[1:].split()[0]; seqs[h] = []
            else: seqs[h].append(l)
        cnt = pd.read_csv(ct_all, sep="\t", dtype=str).set_index("Representative_Sequence")["total"]
        t = pd.read_csv(ft.loc[r.replicate_id, "table"], sep="\t", dtype=str, keep_default_na=False)
        sets = {"Truth": set()}   # Truth = all truth-corrected ASVs (chimeras + non-chimeras), nothing removed
        for tl in TOOLS:
            if not t[tl].eq("NA").all(): sets[tl] = set(t.Query_ID[t[tl].eq("chimera")])
        for tl, rm in sets.items():
            keep = [q for q in seqs if q not in rm]
            hsh = hashlib.md5("\n".join(sorted(keep)).encode()).hexdigest()[:12]
            d = W / m.run_study / sn / hsh; d.mkdir(parents=True, exist_ok=True)
            fa, ct = d / f"{sn}.fasta", d / f"{sn}.count_table"
            if not fa.exists():
                fa.write_text("".join(f">{q}\n{''.join(seqs[q])}\n" for q in keep))
                ct.write_text("Representative_Sequence\ttotal\n" + "".join(f"{q}\t{cnt[q]}\n" for q in keep))
            for ign in ("true",):   # 2026-12-10: ignorechimeras = TRUE only (user)
                log = str(d / f"{sn}.ignore_{ign}.seqerror.log")
                jobs.append((str(fa), str(ct), ref, ign, log))
                meta.append(dict(replicate_id=r.replicate_id, category=CAT[r.group], group=r.group, study=r.study, region=r.region,
                                 unit=r.unit, Tool=tl, ignorechimeras=ign, n_kept=len(keep), reference=ref, log=log))
    jobs = list(dict.fromkeys(jobs))
    pd.DataFrame(meta).to_csv(W / "plan.csv", index=False)
    print(len(jobs), "unique seq.error runs;", len(meta), "replicate x tool x ignore rows; no reference:", noref, flush=True)
    return jobs


def collect():
    md = pd.read_csv(W / "plan.csv")
    md["error_rate"] = [float(ERR.search(Path(l).read_text()).group(1)) if Path(l).exists() and ERR.search(Path(l).read_text()) else None
                        for l in md.log]
    md.to_csv(TAB / "AF7_seqerror_per_replicate.csv", index=False)
    print("parsed", md.error_rate.notna().sum(), "/", len(md))


if __name__ == "__main__":
    if "--collect" in sys.argv: collect(); sys.exit()
    jobs = plan()
    jobs.sort(key=lambda j: Path(j[0]).stat().st_size)   # small first
    with Pool(int(sys.argv[1])) as p:
        for i, _ in enumerate(p.imap_unordered(run, jobs, chunksize=2), 1):
            if i % 200 == 0: print("done", i, "/", len(jobs), flush=True)
    collect()
