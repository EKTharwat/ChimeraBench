#!/usr/bin/env python3
"""S22_figE_inputs.py in longread mode (RUN_ALL step added 2026-12-10; before, only the default mode ran and the longread outputs were stale)."""
import sys, runpy, os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.argv = ["S22_figE_inputs.py", "longread"]
runpy.run_path("S22_figE_inputs.py", run_name="__main__")
