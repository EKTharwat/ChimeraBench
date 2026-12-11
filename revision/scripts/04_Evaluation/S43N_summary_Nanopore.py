#!/usr/bin/env python3
"""S43 Nanopore mode -> Tables/Fig3_summary_table_Nanopore.csv (Table 4 input)."""
import runpy, sys, os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.argv = ["S43_fig2_summary_table.py", "Nanopore"]
runpy.run_path("S43_fig2_summary_table.py", run_name="__main__")
