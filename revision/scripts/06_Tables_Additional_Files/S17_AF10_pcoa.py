#!/usr/bin/env python3
"""AF10 PCoA: per replicate, pairwise distances among callers' communities (Truth, each tool of one approach; ASV level,
count_table reads; Jclass and Canberra); matrices averaged replicate -> mock -> study -> category (and category x region);
classical PCoA (Gower-centred eigen-decomposition) of the averaged matrix -> one point per caller.
Outputs Tables/AF10_pcoa_coordinates.csv, Tables/AF10_pcoa_distances.csv and sheets ST10.5 / ST10.5R in Additional_File_10.xlsx."""
import numpy as np, pandas as pd, openpyxl
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *
from S15_build_AF10_diversity import canberra, jclass

BASE = ["Truth"]
DIST = {"Jclass": jclass, "Canberra": canberra}


def replicate_mats():
    idx = pd.read_csv(TECH / "feature_tables_full/index.tsv", sep="\t")
    man = pd.read_csv(ROOT / "raw_data/tool_runs/run_manifest.tsv", sep="\t").set_index("replicate_id")
    rows = []
    for r in idx.itertuples():
        t = pd.read_csv(r.table, sep="\t", dtype=str, keep_default_na=False); m = man.loc[r.replicate_id]
        c = pd.read_csv(f"{m.input_dir}/{m.run_sample}_prechim.count_table", sep="\t", dtype=str).set_index("Representative_Sequence")["total"].astype(float)
        ab = t.Query_ID.map(c).fillna(0).values
        comm = {"Truth": np.where(t.Truth.values != "chimera", ab, 0.0)}
        for tl in DN + RF:
            if not t[tl].eq("NA").all(): comm[tl] = np.where(t[tl].values != "chimera", ab, 0.0)
        names = [k for k, v in comm.items() if v.sum() > 0]
        for i, a in enumerate(names):
            for b in names[i + 1:]:
                for dn, f in DIST.items():
                    rows.append(dict(replicate_id=r.replicate_id, category=CAT[r.group], study=r.study, region=r.region, unit=r.unit,
                                     a=a, b=b, distance=dn, value=f(comm[a], comm[b])))
    return pd.DataFrame(rows)


def pcoa(D):
    n = len(D); J = np.eye(n) - 1 / n; B = -0.5 * J @ (D ** 2) @ J
    w, v = np.linalg.eigh(B); o = np.argsort(w)[::-1]; w, v = w[o], v[:, o]
    pos = w[w > 1e-12]
    coords = v[:, :2] * np.sqrt(np.clip(w[:2], 0, None))
    return coords, 100 * w[:2] / pos.sum()


if __name__ == "__main__":
    p = replicate_mats()
    k = ["category", "study", "region", "a", "b", "distance"]
    u = p.groupby(k + ["unit"]).value.mean().reset_index().groupby(k).value.mean().reset_index()
    blocks = [(c, "all", u[u.category == c]) for c in CAT_ORDER] + \
             [(c, rg, u[(u.category == c) & (u.region == rg)]) for c in CAT_ORDER for rg in sorted(u[u.category == c].region.unique(), key=region_key)]
    coords, dists = [], []
    for cat, reg, x in blocks:
        g = x.groupby(["a", "b", "distance"]).value.mean().reset_index()
        for app, tools in (("denovo", DN), ("reference", RF)):
            for dn in DIST:
                y = g[(g.distance == dn) & g.a.isin(BASE + tools) & g.b.isin(BASE + tools)]
                names = [t for t in BASE + tools if t in set(y.a) | set(y.b)]
                if len(names) < 3: continue
                D = pd.DataFrame(0.0, index=names, columns=names)
                for q in y.itertuples(): D.loc[q.a, q.b] = D.loc[q.b, q.a] = q.value
                xy, ev = pcoa(D.values)
                for nm, (c1, c2) in zip(names, xy):
                    coords.append(dict(category=cat, region=reg, approach=app, distance=dn, caller=nm, PCoA1=c1, PCoA2=c2,
                                       var1=ev[0], var2=ev[1], dist_to_truth=D.loc[nm, "Truth"],
                                       n_studies=x[["study", "region"]].drop_duplicates().shape[0]))
                dists.append(D.assign(category=cat, region=reg, approach=app, distance=dn).reset_index(names="caller"))
    co = pd.DataFrame(coords); co.to_csv(TAB / "AF10_pcoa_coordinates.csv", index=False)
    pd.concat(dists).to_csv(TAB / "AF10_pcoa_distances.csv", index=False)
    wb = openpyxl.load_workbook(AF / "Additional_File_10.xlsx")
    for s in ("ST10.5", "ST10.5R"):
        if s in wb.sheetnames: del wb[s]
    for s, sel, t in (("ST10.5", co.region == "all", "per sequencing category, all regions pooled"),
                      ("ST10.5R", co.region != "all", "per sequencing category and variable region")):
        ws = wb.create_sheet(s)
        ws["A1"] = (f"Table {s[2:]}: PCoA of the communities left by each caller (Truth and tools), {t}: pairwise Jclass / Canberra "
                    "distances per replicate, averaged replicate -> mock -> study -> mean of studies, then classical PCoA; one point per caller"); ws["A1"].font = TITLE
        H = ["Category", "Region", "Approach", "Distance", "Caller", "PCoA1", "PCoA2", "PCoA1 (% variance)", "PCoA2 (% variance)", "Mean distance to Truth", "n studies"]
        for j, h in enumerate(H): ws.cell(3, 1 + j, h).font = BOLD
        x = co[sel].assign(ck=lambda z: z.category.map(CAT_ORDER.index), rk=lambda z: z.region.map(lambda r: -1 if r == "all" else region_key(r)))
        x = x.sort_values(["ck", "rk", "approach", "distance"], kind="stable")
        for i, q in enumerate(x[["category", "region", "approach", "distance", "caller", "PCoA1", "PCoA2", "var1", "var2", "dist_to_truth", "n_studies"]].itertuples(index=False), 4):
            for j, v in enumerate(q): ws.cell(i, 1 + j, round(v, 5) if isinstance(v, float) else v)
        widths(ws, 16, len(H))
    wb.save(AF / "Additional_File_10.xlsx"); print("PCoA rows", len(co), "| sheets", wb.sheetnames)
