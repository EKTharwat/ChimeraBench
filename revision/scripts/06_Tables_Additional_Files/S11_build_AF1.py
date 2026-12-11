#!/usr/bin/env python3
"""Additional File 1: taxonomic composition of every mock community, one sheet per category (archive ST1.x layout: Mock_ID, Taxa).
Members = distinct taxa of the corrected-truth mock reference(s) of the study (union over its mocks/units; the same references
used for AF6/AF7). Lineage (to genus) = top vsearch hit of the member's longest reference sequence against RDP trainset 19 (16S),
SILVA 138.2 Eukaryota (18S) or UNITE 10.0 (ITS); last field = member name from the reference header."""
import re, subprocess, pandas as pd
from openpyxl import Workbook
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *
from S06_build_AF6 import taxon, VS

W = TECH / "AF1_lineage"; W.mkdir(exist_ok=True)
FCB = ROOT.parent / "Final_Confirmed_Benchmark"
DB = {"16S": (ROOT / "raw_data/decipher_rdp/full/rdp.fasta", ROOT / "raw_data/decipher_rdp/full/rdp.tax"),
      "18S": (FCB / "Reference_Databases/SILVA_138.2/silva_Eukaryota.degapped.fasta", None),
      "ITS": (ROOT / "raw_data/decipher_unite/full/rdp.fasta", ROOT / "raw_data/decipher_unite/full/rdp.tax")}
SUMMARY = Path("/media/bioinformatics/HDD/CATCH_25_Final/Final_Paper_Corrected/CATCH_Notebooks_Portable_MAFFT_9865_split3_v3_20261202/"
               "Mock_Truth_Correction_Schloss_Quince/summaries/All_97_Mocks_SchlossGuide_Per_Dataset_Region.csv")


def read_fa(f):
    s, h = {}, None
    for l in open(f):
        l = l.strip()
        if l.startswith(">"): h = l[1:]; s[h] = []
        elif h is not None: s[h].append(l)
    return {k: "".join(v) for k, v in s.items()}


def lineages(cat, seqs):
    q = W / f"{cat}.q.fasta"; o = W / f"{cat}.b6"
    q.write_text("".join(f">{k}\n{v}\n" for k, v in seqs.items()))
    fa, tax = DB["18S" if cat == "18S" else "ITS" if cat == "ITS" else "16S"]
    subprocess.run([VS, "--usearch_global", str(q), "--db", str(fa), "--id", "0.80", "--strand", "both", "--threads", "4",
                    "--maxaccepts", "16", "--maxrejects", "256", "--blast6out", str(o), "--quiet"], check=True)
    b = pd.read_csv(o, sep="\t", header=None, usecols=[0, 1, 2], names=["q", "s", "pid"]).sort_values("pid", ascending=False).drop_duplicates("q")
    if tax is None:   # SILVA: lineage looked up from the header afterwards (silva_lineage_map)
        b["lin"] = b.s
    else:
        t = pd.read_csv(tax, sep="\t", header=None, names=["id", "lin"]).set_index("id").lin
        b["lin"] = b.s.map(t)
    return dict(zip(b.q, b.lin)), dict(zip(b.q, b.pid))


def silva_lineage_map(ids):
    want, out = set(ids), {}
    for l in open(DB["18S"][0]):
        if l.startswith(">"):
            p = l[1:].rstrip("\n").split("\t")
            if p[0].split()[0] in want: out[p[0].split()[0]] = p[-1]
    return out


if __name__ == "__main__":
    plan = pd.read_csv(TECH / "seqerror_AF7/plan.csv").drop_duplicates("replicate_id")
    plan["reference"] = plan.reference.str.replace("/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth/submission_Editor_Comments/Technical", str(TECH), regex=False)
    plan["category"] = plan.group.map(CAT)
    summ = pd.read_csv(SUMMARY).drop_duplicates("dataset_group").set_index("dataset_group")
    members = []
    for (cat, st), x in plan.groupby(["category", "study"]):
        best = {}
        for f in x.reference.unique():
            for h, s in read_fa(f).items():
                k = taxon(h)
                if k not in best or len(s) > len(best[k][1]): best[k] = (h, s)
        regs = ", ".join(sorted(x.region.unique(), key=region_key))
        for k, (h, s) in best.items(): members.append(dict(category=cat, study=st, regions=regs, member=k, ref_header=h, seq=s))
    m = pd.DataFrame(members); m["qid"] = [f"q{i}" for i in range(len(m))]
    out = []
    for cat, x in m.groupby("category"):
        lin, pid = lineages(cat, dict(zip(x.qid, x.seq)))
        if cat == "18S":
            sm = silva_lineage_map([v.split()[0] for v in lin.values()])
            lin = {q: sm.get(v.split()[0], "") for q, v in lin.items()}
        x = x.assign(lineage=x.qid.map(lin), pid=x.qid.map(pid)); out.append(x)
    m = pd.concat(out)
    def fmt(r):
        l = [p for p in str(r.lineage).split(";") if p and p != "nan"]
        l = [re.sub(r"^[a-z]__", "", p) for p in l]
        return ";".join(l + [r.member]) if l else r.member
    m["Taxa"] = m.apply(fmt, axis=1)
    m.drop(columns="seq").to_csv(TAB / "AF1_mock_composition.csv", index=False)

    wb = Workbook(); wb.remove(wb.active)
    for i, cat in enumerate(CAT_ORDER, 1):
        ws = wb.create_sheet(f"ST1.{i}")
        ws["A1"] = (f"Table 1.{i}: Taxonomic composition of {CAT_TITLE[cat]} mock community datasets used in this benchmarking study "
                    "(lineage to genus from the best reference-database hit; last field = mock member from the mock reference)")
        ws["A1"].font = TITLE
        for j, h in enumerate(["Mock_ID", "Variable_Region", "Reference", "Members", "Taxa"]): ws.cell(2, 1 + j, h).font = BOLD
        r = 3
        for st, x in m[m.category == cat].groupby("study"):
            ref = summ.Reference.get(st, "") if st in summ.index else ""
            ws.cell(r, 1, st); ws.cell(r, 2, x.regions.iloc[0]); ws.cell(r, 3, "" if pd.isna(ref) else ref); ws.cell(r, 4, len(x))
            for t in sorted(x.Taxa): ws.cell(r, 5, t); r += 1
        for c, w in zip("ABCDE", (32, 20, 40, 10, 110)): ws.column_dimensions[c].width = w
    wb.save(AF / "Additional_File_1.xlsx")
    print("wrote AF1;", m.groupby("category").agg(studies=("study", "nunique"), members=("member", "size"),
                                                      no_hit=("lineage", lambda v: v.isna().sum())).to_string())
