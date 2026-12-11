# Bellerophon (truth-only, smallest study per category): per-replicate calls vs corrected truth, sums per study, runtimes.
import os, re, sys, pandas as pd
O = "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth/raw_data/bellerophon_truth_only/"
T = "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/03_Chimera_Tools_Output/FINAL_DENOVO_CALLS.tsv"
lst = pd.read_csv(O + "list_small.tsv", sep="\t")
tr = pd.read_csv(T, sep="\t", usecols=["group", "study", "region", "run_sample", "ASV", "Truth"])
tr = tr[tr.run_sample.isin(lst.run_sample)]
rows = []
for r in lst.itertuples():
    w = f"{O}{r.run_study}/{r.run_sample}/"; acc = w + f"{r.run_sample}.accnos"
    if not os.path.exists(acc):
        rows.append(dict(run_study=r.run_study, run_sample=r.run_sample, status="missing")); continue
    ch = set(open(acc).read().split())
    t = tr[tr.run_sample == r.run_sample]
    call = t.ASV.isin(ch); pos = t.Truth.eq("chimera")
    tm = open(w + "time.txt").read() if os.path.exists(w + "time.txt") else ""
    g = lambda p: (re.search(p, tm) or [None, "nan"])[1]
    wall = g(r"Elapsed \(wall clock\) time \(h:mm:ss or m:ss\): (\S+)")
    ws = sum(float(x) * 60 ** i for i, x in enumerate(reversed(wall.split(":")))) if wall != "nan" else float("nan")
    rows.append(dict(group=r.group, run_study=r.run_study, run_sample=r.run_sample, n_asv=len(t), n_asv_list=r.n_asv,
                     TP=int((call & pos).sum()), FP=int((call & ~pos).sum()), TN=int((~call & ~pos).sum()), FN=int((~call & pos).sum()),
                     not_in_truth=len(ch - set(t.ASV)), cpu_s=float(g(r"User time \(seconds\): (\S+)")),
                     wall_s=ws, peak_mem_mb=float(g(r"Maximum resident set size \(kbytes\): (\S+)")) / 1024, status="done"))
d = pd.DataFrame(rows); d.to_csv(O + "bellerophon_small_per_replicate.tsv", sep="\t", index=False)
ok = d[d.status == "done"].astype({k: int for k in ["TP", "FP", "TN", "FN", "n_asv", "n_asv_list", "not_in_truth"]})
s = ok.groupby(["group", "run_study"])[["TP", "FP", "TN", "FN", "n_asv", "cpu_s"]].sum().reset_index()
s.insert(2, "replicates", ok.groupby(["group", "run_study"]).size().values)
s["Sensitivity"] = (100 * s.TP / (s.TP + s.FN)).round(2); s["Specificity"] = (100 * s.TN / (s.TN + s.FP)).round(2)
s["Accuracy"] = (100 * (s.TP + s.TN) / s.n_asv).round(2)
s.to_csv(O + "bellerophon_small_per_study.tsv", sep="\t", index=False)
print(s.to_string(index=False)); print("missing:", (d.status == "missing").sum(), " ASV mismatches vs list:", int((ok.n_asv != ok.n_asv_list).sum()),
      " calls not in truth:", int(ok.not_in_truth.sum()))
