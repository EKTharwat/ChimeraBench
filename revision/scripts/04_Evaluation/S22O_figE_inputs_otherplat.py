#!/usr/bin/env python3
"""S22_figE_inputs.py in otherplat mode (RUN_ALL step added 2026-12-10; before, only the default mode ran and the otherplat outputs were stale)."""
import sys, runpy, os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.argv = ["S22_figE_inputs.py", "otherplat"]
runpy.run_path("S22_figE_inputs.py", run_name="__main__")
