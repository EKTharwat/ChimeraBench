#!/usr/bin/env python3
"""Final per-replicate tables (full DB and parent-removed DB) with the final tool set.
Truth, Abundance and de novo calls from raw_data/feature_tables_full; reference calls from the runs.
DECIPHER = DECIPHER_RDP (16S) | DECIPHER SILVA Euk (18S) | DECIPHER_UNITE (ITS); CATCh_ref = CATCh_ref_RDP (16S) | CATCh_ref (18S) | NA (ITS).
Benchmark PacBio full DB: 7 reference tools from the benchmark tables, DECIPHER/CATCh_ref from the RDP runs."""
import numpy as np, pandas as pd
from pathlib import Path
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import EXCLUDE_STUDIES

ROOT = Path("/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")
SUB = Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/04_Evaluation_Output")
SRC = ROOT / "raw_data/feature_tables_full"
MAN = pd.read_csv(ROOT / "raw_data/tool_runs/run_manifest.tsv", sep="\t").set_index("replicate_id")
REF = {"UCHIME_ref": "mothur_uchime_ref", "ChimeraSlayer_orig": "ChimeraSlayer_orig",
       "VSEARCH_ref": "vsearch_uchime_ref", "UCHIME2_balanced": "uchime2_balanced", "UCHIME2_high_confidence": "uchime2_high_confidence",
       "UCHIME2_specific": "uchime2_specific", "UCHIME2_sensitive": "uchime2_sensitive", "UCHIME2_denoised": "uchime2_denoised"}
DENOVO = ["DADA2", "vsearch", "uchime", "Uchime3", "Slayer", "Perseus", "CATCh"]   # Bellerophon removed 2026-12-10
# Truth-only de novo reruns (2026-12-09/10): replicates whose truth set is smaller than the DADA2 output (232), Tourlousse2022 (15), Mock4/5 (8).
# RS15 = final commands incl. Slayer numwanted=15 (scripts 39/40/41); AUD = 37 (DADA2/vsearch/uchime/Uchime3/Perseus only; its Slayer used numwanted=5).
AUD = ROOT / "raw_data/audit_rerun"; RS15 = ROOT / "raw_data/audit_rerun_slayer15"
CSFIX = ROOT / "raw_data/fix_20261210/chimeraslayer_cpc"   # ChimeraSlayer_orig: CPC verdict (CPS_to_CPC negative-ECO fix)
RERUN = {"DADA2": ("Reference_Tools_Run/DADA2", "DADA2"), "vsearch": ("Denovo_Tools_Run/VSEARCH", "VSEARCH"),
         "uchime": ("Denovo_Tools_Run/UCHIME", "UCHIME"), "Uchime3": ("Denovo_Tools_Run/UCHIME3", "UCHIME3"),
         "Perseus": ("Denovo_Tools_Run/Perseus", "Perseus"), "Slayer": ("Denovo_Tools_Run/ChimeraSlayer", "ChimeraSlayer"),
         "CATCh": ("Denovo_Tools_Run/CATCh", "CATCh")}
# 2026-12-10: replicates whose truth-only input differs from the DADA2 output the published tools scored (or could not be checked) MUST have
# the rerun (status file, input != same); identical-input replicates use the rerun when complete, else the published calls (same input).
_ST = pd.read_csv(RS15 / "denovo_rerun_status_564.csv")
# 2026-12-10: final de novo calls are real file copies in the final folder (03_Scripts/03_Chimera_Tool_Runs/50_build_denovo_final.py):
# <group>/<study>__<region>/<sample>/denovo/<Tool>/<run_sample>.final.accnos. A tool without that file keeps the published call
# (identical truth-only input). ITS: ChimeraSlayer and CATCh are not run (no alignment database) -> NA.
FINALDIR = Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/03_Chimera_Tools_Output")
TOOLDIR = {"DADA2": "DADA2", "vsearch": "VSEARCH", "uchime": "UCHIME", "Uchime3": "UCHIME3", "Perseus": "Perseus",
           "Slayer": "ChimeraSlayer", "CATCh": "CATCh"}
REPDIR = {f.name.split("_")[0]: f.parent.parent for f in FINALDIR.glob("*/*/*/00_input/r[0-9]*_prechim.fasta")}
ITS_NA = {"Slayer", "CATCh"}
_GRP = dict(zip(_ST.run_sample, _ST.platform))
_has = lambda sn, col: (REPDIR.get(sn) is not None) and (REPDIR[sn] / "denovo" / TOOLDIR[col] / f"{sn}.final.accnos").exists()
_MUST = set(_ST.run_sample[_ST.input != "same"])
_bad = [sn for sn in _MUST for c in DENOVO if not (_GRP.get(sn) == "Illumina_ITS" and c in ITS_NA) and not _has(sn, c)]
assert not _bad, f"final de novo call missing for {sorted(set(_bad))[:10]} ..."
RERUN_LIST = set(_ST.run_sample)


def rerun_calls(o, st, sn, log, group=None):
    """Replace de novo columns with the final truth-only calls (final folder copies); ITS Slayer/CATCh -> NA."""
    for col in DENOVO:
        if group == "Illumina_ITS" and col in ITS_NA:
            o[col] = "NA"; log.append((sn, col, "NA_ITS")); continue
        if _has(sn, col):
            a = REPDIR[sn] / "denovo" / TOOLDIR[col] / f"{sn}.final.accnos"
            o[col] = np.where(o.Query_ID.isin(set(a.read_text().split())), "chimera", "non-chimera"); log.append((sn, col, "final_folder"))
        else:
            log.append((sn, col, "published_same_input"))
REFCOLS = ["ChimeraSlayer_orig", "mothur_uchime_ref", "vsearch_uchime_ref", "uchime2_balanced", "uchime2_denoised",
           "uchime2_high_confidence", "uchime2_specific", "uchime2_sensitive", "CATCh_ref", "DECIPHER"]  # reference ChimeraSlayer = original implementation only (mothur slayer not in paper)


CALL = {"vsearch": lambda t: t.YN_vsearch.str.strip().eq("Y"), "uchime": lambda t: t.YN_uchime.str.strip().eq("Y"),
        "Uchime3": lambda t: t.U3_Class.str.strip().eq("perfect_chimera"), "Slayer": lambda t: t.Flag_slayer.str.strip().str.lower().eq("yes"),
        "Perseus": lambda t: t.TypeOfSequence_perseus.str.strip().str.lower().isin({"chimera", "trimera", "tetramera"}),
        "DADA2": lambda t: t.DADA2_Status.eq("Filtered_by_DADA2")}
BELLE_SKIPPED = {"Revio_ZymoPCRcycles_PRJNA1330381"}


def base_from_inventory(r):
    """Replicates added after the 12-02 merge (Revio_ZymoPCRcycles): same rules as raw 13_merge_full_tables.py."""
    t = pd.read_csv(r.feature_table, sep="\t", dtype=str, keep_default_na=False); t.columns = t.columns.str.strip()
    t["Query_ID"] = t.Query_ID.str.strip()
    o = pd.DataFrame({"Query_ID": t.Query_ID, "Abundance": t.Abundance,
                      "Truth": np.where(pd.to_numeric(t.Truth, errors="coerce").eq(2), "chimera", "non-chimera")})
    for k, f in CALL.items():
        o[k] = np.where(f(t).values, "chimera", "non-chimera")
    m = MAN.loc[r.replicate_id]; sn = m.run_sample
    a = ROOT / f"raw_data/tool_runs/Denovo_Tools_Run/CATCh/{m.run_study}/{sn}/{sn}.accnos"
    o["CATCh"] = np.where(o.Query_ID.isin(set(a.read_text().split())), "chimera", "non-chimera") if a.exists() else "NA"
    return o


def special(group):
    if group == "Illumina_18S": return {"DECIPHER": "DECIPHER", "CATCh_ref": "CATCh_ref"}
    if group == "Illumina_ITS": return {"DECIPHER": "DECIPHER_UNITE", "CATCh_ref": None}
    return {"DECIPHER": "DECIPHER_RDP", "CATCh_ref": "CATCh_ref_RDP"}


def build(mode):
    run = ROOT / ("raw_data/tool_runs" if mode == "full" else "raw_data/parent_removal/runs")
    st = pd.read_csv(run / "run_status.tsv", sep="\t", header=None, names=["s", "n", "tool", "status", "sec"])
    ok = set(zip(st.n[st.status == "ok"], st.tool[st.status == "ok"]))
    out = SUB / f"Technical/feature_tables_{mode}"
    idx = pd.read_csv(SRC / "index.tsv", sep="\t", keep_default_na=False)
    inv = pd.read_csv(ROOT / "raw_data/_inventory/pool_inventory.tsv", sep="\t", keep_default_na=False)
    add = inv[~inv.replicate_id.isin(idx.replicate_id)].assign(table="")
    idx = pd.concat([idx, add[["replicate_id", "group", "study", "region", "unit", "source", "table", "feature_table"]]], ignore_index=True)
    idx = idx[~idx.study.isin(EXCLUDE_STUDIES)]   # excluded studies
    lab = lambda s, ids: np.where(ids.isin(s), "chimera", "non-chimera")
    rows, miss, rlog = [], [], []
    for _, r in idx.iterrows():
        if r.table:
            t = pd.read_csv(r.table, sep="\t", dtype=str, keep_default_na=False)
            o = t[["Query_ID", "Abundance", "Truth"] + DENOVO].copy()
        else:
            t = o = base_from_inventory(r)
        m = MAN.loc[r.replicate_id]; sn = m.run_sample
        rerun_calls(o, m.run_study, sn, rlog, r.group)
        bench_full = r.source == "Benchmark" and mode == "full"

        def calls(tool):
            a = run / f"Reference_Tools_Run/{tool}/{m.run_study}/{sn}/{sn}.accnos"
            if a.exists() and (sn, tool) in ok:
                return lab(set(a.read_text().split()), o.Query_ID)
            miss.append((mode, r.group, r.study, sn, tool)); return "NA"

        for tool, col in REF.items():
            if r.group == "Illumina_ITS" and col in ("ChimeraSlayer_orig",):
                o[col] = "NA"
            elif col == "ChimeraSlayer_orig":   # 2026-12-10: final CPC verdict (51_rerun_chimeraslayer_cpc.py), all replicates incl. benchmark PacBio
                a = CSFIX / mode / m.run_study / sn / f"{sn}.accnos"
                if a.exists() and (a.parent / "ok").exists(): o[col] = lab(set(a.read_text().split()), o.Query_ID)
                else: miss.append((mode, r.group, r.study, sn, tool)); o[col] = "NA"
            elif bench_full:
                o[col] = t[col]
            else:
                o[col] = calls(tool)
        for col, tool in special(r.group).items():
            o[col] = "NA" if tool is None else calls(tool)
        o = o[["Query_ID", "Abundance", "Truth"] + DENOVO + REFCOLS]
        d = out / r.group / f"{r.study}__{r.region}"; d.mkdir(parents=True, exist_ok=True)
        f = d / f"{r.replicate_id}.tsv"; o.to_csv(f, sep="\t", index=False)
        rows.append(dict(replicate_id=r.replicate_id, run_sample=sn, group=r.group, study=r.study, region=r.region, unit=r.unit,
                         source=r.source, n_asv=len(o), n_chimera=int((o.Truth == "chimera").sum()), table=str(f),
                         **{f"NA_{c}": int((o[c] == "NA").all()) for c in DENOVO + REFCOLS}))
    pd.DataFrame(rows).to_csv(out / "index.tsv", sep="\t", index=False)
    pd.DataFrame(miss, columns=["mode", "group", "study", "run_sample", "tool"]).to_csv(out / "missing_calls.tsv", sep="\t", index=False)
    rl = pd.DataFrame(rlog, columns=["run_sample", "tool", "source"]); rl.to_csv(out / "rerun_sources.tsv", sep="\t", index=False)
    print(mode, "rerun replicates", rl.run_sample.nunique(), "| sources:", rl.source.value_counts().to_dict())
    print(mode, len(rows), "tables; missing tool calls:", len(miss))
    if miss: print(pd.DataFrame(miss, columns=["mode", "group", "study", "run_sample", "tool"]).groupby(["group", "tool"]).size().to_string())


if __name__ == "__main__":
    for mode in ("full", "parent"):
        build(mode)
