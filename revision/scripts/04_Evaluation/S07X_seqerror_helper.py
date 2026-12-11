#!/usr/bin/env python3
"""Extra workers for S07: run the largest pending seq.error jobs (end of S07's small-first queue). Usage: S07X_seqerror_helper.py <procs> <n_jobs>"""
import sys, os, subprocess, importlib.util
from pathlib import Path
from multiprocessing import Pool
os.chdir(os.path.dirname(os.path.abspath(__file__)))
spec = importlib.util.spec_from_file_location("s07", "S07_seqerror_runs.py"); m = importlib.util.module_from_spec(spec); sys.modules["s07"] = m; spec.loader.exec_module(m)
if __name__ == "__main__":
    jobs = sorted(m.plan(), key=lambda j: Path(j[0]).stat().st_size)
    running = subprocess.run(["ps", "-eo", "args"], capture_output=True, text=True).stdout
    pend = [j for j in jobs if not (Path(j[4]).exists() and m.ERR.search(Path(j[4]).read_text())) and f"fasta={j[0]}," not in running]
    take = pend[::-1][:int(sys.argv[2])]
    print("pending", len(pend), "taking", len(take), flush=True)
    with Pool(int(sys.argv[1])) as p:
        for l in p.imap_unordered(m.run, take): print("done", l, flush=True)
