#!/usr/bin/env python3
"""Residual error runs (S07) with 8 processes; hash-keyed, only changed kept-ASV sets are rerun."""
import runpy, sys, os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.argv = ["S07_seqerror_runs.py", "8"]
runpy.run_path("S07_seqerror_runs.py", run_name="__main__")
