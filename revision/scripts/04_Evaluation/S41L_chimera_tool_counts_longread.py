#!/usr/bin/env python3
"""S41 in longread mode -> Tables/FigH_chimera_toolcounts_longread.csv (RUN_ALL step; before 2026-12-10 only the Illumina mode was run)."""
import sys, runpy, os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.argv = ["S41_chimera_tool_counts.py", "longread"]
runpy.run_path("S41_chimera_tool_counts.py", run_name="__main__")
