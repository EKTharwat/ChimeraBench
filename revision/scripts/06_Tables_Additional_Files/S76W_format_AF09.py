#!/usr/bin/env python3
"""Format Additional File 9 (S76) into Final_Numbered."""
import runpy, sys, os
os.chdir(os.path.dirname(os.path.abspath(__file__)))
sys.argv = ["S76_format_AF09_residual_error.py", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/04_Evaluation_Output/Additional_Files/Additional_File_9_Residual_Error.xlsx", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/04_Evaluation_Output/Final_Numbered/Additional_Files/Additional_File_09_Residual_Sequencing_Error.xlsx"]
runpy.run_path("S76_format_AF09_residual_error.py", run_name="__main__")
