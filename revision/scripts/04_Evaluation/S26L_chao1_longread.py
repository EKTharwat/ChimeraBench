#!/usr/bin/env python3
"""Long-read Chao1 per replicate (S26 longread mode) -> Tables/FigG_chao1_per_replicate_longread.csv (input of S43 PacBio/Nanopore, S33)."""
import runpy, sys, os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.argv = ["S26_chao1_illumina.py", "longread"]
runpy.run_path("S26_chao1_illumina.py", run_name="__main__")
