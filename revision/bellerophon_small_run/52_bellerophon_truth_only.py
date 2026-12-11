#!/usr/bin/env python3
# Bellerophon on the smallest study per category (list_small.tsv; user 2026-12-10) or a given list. mothur 1.48, chimera.bellerophon(fasta=align, filter=f), as published) on the truth-only ASVs of 531
# replicates (ITS NA: no alignment template, as ChimeraSlayer/CATCh), using the final ChimeraSlayer alignments
# (16S SILVA gold, 18S SILVA Eukaryota). Largest first; workers = 11 when no other heavy job runs, else WORKERS_BUSY.
import os, subprocess, time, shutil, pandas as pd
O = "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth/raw_data/bellerophon_truth_only/"
M = os.path.expanduser("~/miniconda3/envs/dada2_preprocess/bin/mothur")
import sys
d = pd.read_csv(O + (sys.argv[1] if len(sys.argv) > 1 else "list_small.tsv"), sep="\t").sort_values("n_asv", ascending=False)
def log(s):
    with open(O + "STATUS.log", "a") as f: f.write(time.strftime("%F %T ") + s + "\n")
def busy():
    return subprocess.run(["pgrep", "-f", "reproduce/run_|tests/run_tests.sh"], capture_output=True).returncode == 0
def start(r):
    w = f"{O}{r.run_study}/{r.run_sample}/"; done = w + f"{r.run_sample}.accnos"
    if os.path.exists(done): return None
    os.makedirs(w, exist_ok=True); a = w + f"{r.run_sample}_prechim.align"; shutil.copyfile(r.align, a)
    cmd = (f"/usr/bin/time -v -o {w}time.txt {M} '#set.logfile(name={w}bellerophon.log);set.dir(output={w});"
           f"chimera.bellerophon(fasta={a}, filter=f)' > /dev/null 2>&1; "
           f"if [ -f {w}{r.run_sample}_prechim.bellerophon.accnos ]; then cp {w}{r.run_sample}_prechim.bellerophon.accnos {done}; fi")
    return subprocess.Popen(cmd, shell=True, start_new_session=True)
q = list(d.itertuples()); run = {}; log(f"START {len(q)} replicates")
while q or run:
    for k, (p, r) in list(run.items()):
        if p.poll() is not None:
            run.pop(k); ok = os.path.exists(f"{O}{r.run_study}/{r.run_sample}/{r.run_sample}.accnos")
            log(f"{'DONE' if ok else 'FAIL'} {r.run_sample} {r.run_study} n_asv={r.n_asv} left={len(q)} running={len(run)}")
    cap = int(os.environ.get("WORKERS_BUSY", 4)) if busy() else int(os.environ.get("WORKERS", 11))
    while q and len(run) < cap:
        r = q.pop(0); p = start(r)
        if p: run[r.run_sample] = (p, r)
    time.sleep(20)
log("ALL_DONE")
