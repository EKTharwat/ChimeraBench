#!/usr/bin/env python3
"""Final per-replicate tables (full DB and parent-removed DB) with the final tool set.
Truth, Abundance and de novo calls from raw_data/feature_tables_full; reference calls from the runs.
DECIPHER = DECIPHER_RDP (16S) | DECIPHER SILVA Euk (18S) | DECIPHER_UNITE (ITS); CATCh_ref = CATCh_ref_RDP (16S) | CATCh_ref (18S) | NA (ITS).
Benchmark PacBio full DB: 7 reference tools from the benchmark tables, DECIPHER/CATCh_ref from the RDP runs."""
import os; CB_ROOT = os.environ.get("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
import numpy as np, pandas as pd
from pathlib import Path

ROOT = Path((CB_ROOT + ""))
SUB = ROOT / "submission_Editor_Comments"
SRC = ROOT / "raw_data/feature_tables_full"
MAN = pd.read_csv(ROOT / "raw_data/tool_runs/run_manifest.tsv", sep="\t").set_index("replicate_id")
REF = {"UCHIME_ref": "mothur_uchime_ref", "ChimeraSlayer_ref": "mothur_slayer", "ChimeraSlayer_orig": "ChimeraSlayer_orig",
       "VSEARCH_ref": "vsearch_uchime_ref", "UCHIME2_balanced": "uchime2_balanced", "UCHIME2_high_confidence": "uchime2_high_confidence",
       "UCHIME2_specific": "uchime2_specific", "UCHIME2_sensitive": "uchime2_sensitive", "UCHIME2_denoised": "uchime2_denoised"}
DENOVO = ["DADA2", "vsearch", "uchime", "Uchime3", "Slayer", "Perseus", "Bellerophon", "CATCh"]
REFCOLS = ["ChimeraSlayer_orig", "mothur_uchime_ref", "vsearch_uchime_ref", "uchime2_balanced", "uchime2_denoised",
           "uchime2_high_confidence", "uchime2_specific", "uchime2_sensitive", "CATCh_ref", "DECIPHER", "mothur_slayer"]


CALL = {"vsearch": lambda t: t.YN_vsearch.str.strip().eq("Y"), "uchime": lambda t: t.YN_uchime.str.strip().eq("Y"),
        "Uchime3": lambda t: t.U3_Class.str.strip().eq("perfect_chimera"), "Slayer": lambda t: t.Flag_slayer.str.strip().str.lower().eq("yes"),
        "Perseus": lambda t: t.TypeOfSequence_perseus.str.strip().str.lower().isin({"chimera", "trimera", "tetramera"}),
        "Bellerophon": lambda t: t.Belle_Chimera.str.strip().eq("Y"), "DADA2": lambda t: t.DADA2_Status.eq("Filtered_by_DADA2")}
BELLE_SKIPPED = {"Revio_ZymoPCRcycles_PRJNA1330381"}


def base_from_inventory(r):
    """Replicates added after the 12-02 merge (Revio_ZymoPCRcycles): same rules as raw 13_merge_full_tables.py."""
    t = pd.read_csv(r.feature_table, sep="\t", dtype=str, keep_default_na=False); t.columns = t.columns.str.strip()
    t["Query_ID"] = t.Query_ID.str.strip()
    o = pd.DataFrame({"Query_ID": t.Query_ID, "Abundance": t.Abundance,
                      "Truth": np.where(pd.to_numeric(t.Truth, errors="coerce").eq(2), "chimera", "non-chimera")})
    for k, f in CALL.items():
        o[k] = np.where(f(t).values, "chimera", "non-chimera")
    if r.study in BELLE_SKIPPED: o["Bellerophon"] = "NA"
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
    lab = lambda s, ids: np.where(ids.isin(s), "chimera", "non-chimera")
    rows, miss = [], []
    for _, r in idx.iterrows():
        if r.table:
            t = pd.read_csv(r.table, sep="\t", dtype=str, keep_default_na=False)
            o = t[["Query_ID", "Abundance", "Truth"] + DENOVO].copy()
        else:
            t = o = base_from_inventory(r)
        m = MAN.loc[r.replicate_id]; sn = m.run_sample
        bench_full = r.source == "Benchmark" and mode == "full"

        def calls(tool):
            a = run / f"Reference_Tools_Run/{tool}/{m.run_study}/{sn}/{sn}.accnos"
            if a.exists() and (sn, tool) in ok:
                return lab(set(a.read_text().split()), o.Query_ID)
            miss.append((mode, r.group, r.study, sn, tool)); return "NA"

        for tool, col in REF.items():
            if r.group == "Illumina_ITS" and col in ("ChimeraSlayer_orig", "mothur_slayer"):
                o[col] = "NA"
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
    print(mode, len(rows), "tables; missing tool calls:", len(miss))
    if miss: print(pd.DataFrame(miss, columns=["mode", "group", "study", "run_sample", "tool"]).groupby(["group", "tool"]).size().to_string())


if __name__ == "__main__":
    for mode in ("full", "parent"):
        build(mode)
