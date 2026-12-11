#!/usr/bin/env python3
"""Copy the rebuilt diversity figures (S16 scatter, S18 PCoA: Additional_Files/Additional_File_10_Figures/AF10_Diversity_*)
into Final_Numbered/Additional_Files/Additional_File_04_Diversity_Figures/Diversity_* (real copies, pdf + svg)."""
import shutil
from pathlib import Path
SUB = Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/04_Evaluation_Output")
src = SUB / "Additional_Files/Additional_File_10_Figures"; dst = SUB / "Final_Numbered/Additional_Files/Additional_File_04_Diversity_Figures"
dst.mkdir(parents=True, exist_ok=True); n = 0
for f in sorted(src.glob("AF10_Diversity_*")):
    if f.suffix not in (".pdf", ".svg"): continue
    shutil.copyfile(f, dst / f.name.replace("AF10_", "", 1)); n += 1
print("copied", n, "diversity figures ->", dst)
