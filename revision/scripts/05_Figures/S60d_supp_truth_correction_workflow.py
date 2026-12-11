#!/usr/bin/env python3
"""Supplementary figure: ground-truth correction workflow, same box / oval / arrow theme as Figure 1 (S60c); one replicate at a time."""
import os
import subprocess
from PIL import Image

OUT_DIR = "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/04_Evaluation_Output/Supplementary_Figures/Supplementary_Figure_Truth_Correction_Workflow"
os.makedirs(OUT_DIR, exist_ok=True)
NAME = "Supplementary_Figure_Truth_Correction_Workflow"
SVG_PATH, PDF_PATH, PNG_PATH, TIFF_PATH = (os.path.join(OUT_DIR, NAME + e) for e in (".svg", ".pdf", ".png", ".tiff"))
W, H = 2900, 1010

def box(x, y, w, h, lines, font_size=26, sub_size=20, bold_first=False):
    """Draw a thick-bordered white rectangle with centered text."""
    out = [f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="#ffffff" stroke="#000000" stroke-width="8"/>']
    cx = x + w / 2
    # Compute vertical centering
    line_heights = []
    in_sub = False
    sub_flags = []
    for i, ln in enumerate(lines):
        if ln.startswith("("):
            in_sub = True
        is_sub = in_sub
        if ln.endswith(")"):
            in_sub = False
        sub_flags.append(is_sub)
        line_heights.append(sub_size * 1.25 if is_sub else font_size * 1.25)
    total_h = sum(line_heights)
    cy = y + (h - total_h) / 2
    for i, ln in enumerate(lines):
        is_sub = sub_flags[i]
        fs = sub_size if is_sub else font_size
        fw = "bold" if (bold_first and i == 0) else "normal"
        fill = "#222222" if is_sub else "#000000"
        lh = line_heights[i]
        ty = cy + lh * 0.78
        out.append(
            f'<text x="{cx}" y="{ty:.1f}" text-anchor="middle" font-family="Arial, Helvetica, sans-serif" '
            f'font-size="{fs}" font-weight="{fw}" fill="{fill}">{ln}</text>'
        )
        cy += lh
    return "\n".join(out)

def oval(cx, cy, rx, ry, lines, fill="#ffffff", text_fill="#000000", font_size=25, bold=False):
    """Draw a thick-bordered ellipse with centered text."""
    out = [f'<ellipse cx="{cx}" cy="{cy}" rx="{rx}" ry="{ry}" fill="{fill}" stroke="#000000" stroke-width="8"/>']
    fw = "bold" if bold else "normal"
    lh = font_size * 1.22
    total_h = lh * len(lines)
    y0 = cy - total_h / 2
    for i, ln in enumerate(lines):
        ty = y0 + (i + 0.78) * lh
        out.append(
            f'<text x="{cx}" y="{ty:.1f}" text-anchor="middle" font-family="Arial, Helvetica, sans-serif" '
            f'font-size="{font_size}" font-weight="{fw}" fill="{text_fill}">{ln}</text>'
        )
    return "\n".join(out)

def path(d, arrow=True, sw=2.6):
    marker = ' marker-end="url(#arr)"' if arrow else ''
    return f'<path d="{d}" fill="none" stroke="#000000" stroke-width="{sw}" stroke-linejoin="miter"{marker}/>'



def label(x, y, t, size=20, anchor="middle", style="italic"):
    return (f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="Arial, Helvetica, sans-serif" font-size="{size}" '
            f'font-style="{style}" fill="#222222">{t}</text>')

P = [f'''<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">
  <defs>
    <marker id="arr" viewBox="0 0 12 12" refX="10" refY="6" markerWidth="9" markerHeight="9" orient="auto-start-reverse">
      <path d="M 0 1 L 11 6 L 0 11 L 2.5 6 z" fill="#000000"/>
    </marker>
  </defs>
  <rect x="0" y="0" width="{W}" height="{H}" fill="#ffffff"/>''']
A, B = 80, 420          # row tops (box height 140)
# inputs
P.append(box(60, A, 330, 140, ["Denoised ASVs / OTUs", "(DADA2; OTU-Consensus", "for Nanopore; per replicate)"], font_size=25, sub_size=19))
P.append(box(60, B, 330, 140, ["Curated Mock", "References", "(IUPAC repaired, full amplicon,", "operon copies kept)"], font_size=25, sub_size=18))
# steps
P.append(box(520, A, 320, 140, ["Exact 100% Match", "(identity and coverage", "vs references)"], font_size=25, sub_size=19))
P.append(box(520, B, 320, 140, ["Joint MAFFT", "Alignment", "(references + non-exact", "ASVs, one per replicate)"], font_size=25, sub_size=18))
P.append(box(980, B, 320, 140, ["mothur seq.error", "vs References", "(best reference or two-", "parent model; numparents)"], font_size=25, sub_size=18))
P.append(box(1440, B, 280, 140, ["Classification", "Rules"], font_size=25))
# rules (white ovals)
RC, RX, RY = 2000, 215, 62
rules = [(250, ["1 parent", "(+ sequencing errors)"]), (400, ["2 parents,", "same species (operon copies)"]),
         (550, ["2 parents, different species:", "Schloss checks pass, or no", "named public-DB match"]),
         (700, ["≥ 98.65% to a named non-mock", "taxon (contaminant), or 2 parents", "failing checks (unresolved)"])]   # = run_schloss_guide_mafft_9865.py
for cy, t in rules:
    P.append(oval(RC, cy, RX, RY, t, font_size=21))
# outcomes
OC, ORX, ORY = 2600, 225, 72
P.append(oval(OC, 150, ORX, ORY, ["Non-chimera", "(Truth = 1)"], font_size=24, bold=True))
P.append(oval(OC, 550, ORX, ORY, ["Chimera", "(Truth = 2)"], font_size=24, bold=True))
P.append(oval(OC, 700 + 60, ORX, ORY - 6, ["Excluded", "(not given to the tools)"], font_size=24))
# final
P.append(box(2350, 870, 500, 110, ["Ground-Truth Table per Replicate", "(the only ASVs given to the 9 tools)"], font_size=24, sub_size=19))
# arrows
P.append(path(f"M 390 150 L 516 150"))                                   # ASVs -> exact
P.append(path(f"M 390 {B + 50} L 450 {B + 50} L 450 190 L 516 190"))      # refs -> exact
P.append(path(f"M 390 {B + 100} L 516 {B + 100}"))                       # refs -> MAFFT
P.append(path(f"M 680 {A + 140} L 680 {B - 4}"))                          # no match
P.append(label(695, A + 205, "no exact match", anchor="start"))
P.append(path(f"M 840 150 L {OC - ORX - 4} 150"))                         # exact -> non-chimera
P.append(label(1500, 138, "exact match: 100% identity and coverage"))
P.append(path(f"M 840 490 L 976 490"))
P.append(path(f"M 1300 490 L 1436 490"))
P.append(path(f"M 1720 490 L 1745 490", arrow=False))
P.append(path(f"M 1745 250 L 1745 700", arrow=False))
for cy, _ in rules:
    P.append(path(f"M 1745 {cy} L {RC - RX - 4} {cy}"))
P.append(path(f"M {RC + RX} 250 L 2300 250", arrow=False))               # rule1, rule2 -> non-chimera
P.append(path(f"M {RC + RX} 400 L 2300 400 L 2300 200 L 2415 200"))
P.append(path(f"M {RC + RX} 550 L {OC - ORX - 4} 550"))                  # rule3 -> chimera
P.append(path(f"M {RC + RX} 700 L 2300 700 L 2300 760 L {OC - ORX - 4} 760"))  # rule4 -> excluded
P.append(path(f"M {OC + ORX} 150 L 2875 150 L 2875 925 L 2854 925"))     # truth 1 -> table
P.append(path(f"M {OC + ORX} 550 L 2875 550", arrow=False))              # truth 2 -> table
P.append("</svg>\n")
with open(SVG_PATH, "w", encoding="utf-8") as f:
    f.write("\n".join(P))
subprocess.run(["inkscape", SVG_PATH, "--export-type=pdf", f"--export-filename={PDF_PATH}"], check=True)
subprocess.run(["inkscape", SVG_PATH, "--export-type=png", f"--export-width={W}", f"--export-height={H}", f"--export-filename={PNG_PATH}"], check=True)
Image.open(PNG_PATH).convert("RGB").save(TIFF_PATH, format="TIFF", compression="tiff_lzw", dpi=(200.0, 200.0))
os.remove(PNG_PATH)
print("Saved:", SVG_PATH, PDF_PATH, TIFF_PATH)
