#!/usr/bin/env python3
"""Figure 1 workflow with the ground-truth correction drawn inline (same box / oval / arrow style); from make_fig1.py."""
import os; CB_ROOT = os.environ.get("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
import os
import subprocess
from PIL import Image

OUT_DIR = (CB_ROOT + "/submission_Editor_Comments/Figures/Figure_1_truth_correction")
os.makedirs(OUT_DIR, exist_ok=True)
SVG_PATH = os.path.join(OUT_DIR, "Figure_1.svg")
PDF_PATH = os.path.join(OUT_DIR, "Figure_1.pdf")
PNG_PATH = os.path.join(OUT_DIR, "Figure_1.png")
TIFF_PATH = os.path.join(OUT_DIR, "Figure_1.tiff")

DY = 570   # truth-correction band height
W, H = 2877, 1792 + DY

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


# ======================== GROUND-TRUTH CORRECTION BAND ========================
def label(x, y, t, size=19, anchor="middle", style="italic"):
    return (f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="Arial, Helvetica, sans-serif" font-size="{size}" '
            f'font-style="{style}" fill="#222222">{t}</text>')
Y0 = 430
T = []
T.append(f'<rect x="40" y="{Y0}" width="2205" height="{DY - 40}" rx="22" fill="none" stroke="#000000" stroke-width="3" stroke-dasharray="16 10"/>')
T.append(label(70, Y0 + 40, "Ground-truth correction (per replicate)", size=24, anchor="start", style="normal"))
ra, rb = Y0 + 80, Y0 + 300          # row tops
# inputs
T.append(box(90, ra, 290, 140, ["Curated Mock", "References", "(IUPAC repaired,", "full amplicon)"], font_size=24, sub_size=18))
T.append(box(500, ra, 290, 140, ["Exact 100% Match", "(ASV vs references)"], font_size=24, sub_size=18))
T.append(box(500, rb, 290, 140, ["Joint MAFFT", "Alignment", "(references +", "non-exact ASVs)"], font_size=24, sub_size=18))
T.append(box(910, rb, 290, 140, ["seq.error vs", "References", "(identity, numparents)"], font_size=24, sub_size=18))
T.append(box(1320, rb, 290, 140, ["Classification", "Rules"], font_size=24))
# outcomes (same oval style as the evaluation criteria)
oc = 1880
T.append(oval(oc, ra + 70, 175, 62, ["Non-chimera (Truth = 1)", "exact / same species / 1 parent"], font_size=20))
T.append(oval(oc, rb + 30, 175, 62, ["Chimera (Truth = 2)", "2 species parents, ≥ 98.65%"], font_size=20))
T.append(oval(oc, rb + 170 - 20, 175, 52, ["Excluded", "&lt; 98.65% / contaminant"], font_size=20))
# arrows: DADA2 output (via Ground-Truth Correction box) -> exact match
T.append(path(f"M 1945 286 L 1945 {Y0 - 20} L 645 {Y0 - 20} L 645 {ra - 4}"))
T.append(label(1300, Y0 - 32, "denoised ASVs / OTUs"))
T.append(path(f"M 380 {ra + 70} L 496 {ra + 70}"))                                   # refs -> exact
T.append(path(f"M 235 {ra + 140} L 235 {rb + 70} L 496 {rb + 70}"))                  # refs -> MAFFT
T.append(path(f"M 645 {ra + 140} L 645 {rb - 4}"))                                   # exact (no) -> MAFFT
T.append(label(660, ra + 200, "no match", anchor="start"))
T.append(path(f"M 790 {ra + 70} L {oc - 180} {ra + 70}"))                            # exact -> non-chimera
T.append(label(1250, ra + 58, "100% identity and coverage"))
T.append(path(f"M 790 {rb + 70} L 906 {rb + 70}"))
T.append(path(f"M 1200 {rb + 70} L 1316 {rb + 70}"))
T.append(path(f"M 1610 {rb + 70} L 1650 {rb + 70}", arrow=False))
T.append(path(f"M 1650 {ra + 104} L 1650 {rb + 150}", arrow=False))
T.append(path(f"M 1650 {ra + 104} L {oc - 160} {ra + 104}"))
T.append(path(f"M 1650 {rb + 30} L {oc - 180} {rb + 30}"))
T.append(path(f"M 1650 {rb + 150} L {oc - 180} {rb + 150}"))
TRUTH = "\n".join(T)

parts = []
parts.append(f'''<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">
  <defs>
    <marker id="arr" viewBox="0 0 12 12" refX="10" refY="6" markerWidth="9" markerHeight="9" orient="auto-start-reverse">
      <path d="M 0 1 L 11 6 L 0 11 L 2.5 6 z" fill="#000000"/>
    </marker>
  </defs>
  <rect x="0" y="0" width="{W}" height="{H}" fill="#ffffff"/>
''')

# ======================== TOP PIPELINE ROW ========================
# Obtaining Input Data
parts.append(box(14, 152, 245, 130, ["Obtaining Input Data"], font_size=24))

# Short Reads & Long Reads (with platform subtitles)
parts.append(box(370, 50, 290, 140, ["Short Reads", "(Illumina, Ion Torrent,", "BGISEQ/MGISEQ)"], font_size=26, sub_size=19))
parts.append(box(370, 240, 290, 140, ["Long Reads", "(PacBio, Nanopore)"], font_size=26, sub_size=19))

# Arrows: Input -> Short / Long
parts.append(path("M 259 217 L 312 217 L 312 120 L 366 120"))
parts.append(path("M 312 217 L 312 310 L 366 310"))

# 3 Marker boxes: 18S, ITS, 16S
parts.append(box(770, 20, 230, 102, ["18S Data"], font_size=26))
parts.append(box(770, 154, 230, 102, ["ITS Data"], font_size=26))
parts.append(box(770, 288, 230, 102, ["16S Data"], font_size=26))

# Arrows: Short Reads -> 18S, ITS, 16S; Long Reads -> 16S
parts.append(path("M 660 120 L 712 120 L 712 71 L 766 71"))
parts.append(path("M 712 120 L 712 205 L 766 205"))
parts.append(path("M 712 205 L 712 318 L 766 318"))
parts.append(path("M 660 310 L 690 310 L 690 362 L 766 362"))

# Quality Control -> DADA2 / OTU-Consensus -> Evaluation of 10 Chimera Detection Tools
parts.append(box(1105, 152, 245, 130, ["Quality Control"], font_size=26))
parts.append(box(1445, 152, 275, 130, ["DADA2 Denoiser", "(OTU-Consensus", "for Nanopore)"], font_size=24, sub_size=18))
parts.append(box(1815, 152, 260, 130, ["Ground-Truth", "Correction"], font_size=25))
parts.append(box(2185, 152, 260, 130, ["Evaluation of 10", "Chimera Detection", "Tools"], font_size=24))

# Arrows: 18S/ITS/16S -> QC -> DADA2 -> Eval 10
parts.append(path("M 1000 71 L 1052 71 L 1052 217 L 1101 217"))
parts.append(path("M 1000 205 L 1052 205", arrow=False))
parts.append(path("M 1000 339 L 1052 339 L 1052 217", arrow=False))
parts.append(path("M 1350 217 L 1441 217"))
parts.append(path("M 1720 217 L 1811 217"))
parts.append(path("M 2075 217 L 2181 217"))
parts.append(TRUTH)
parts.append(f'<g transform="translate(0,{DY})">')

# ======================== MIDDLE: 10 CHIMERA TOOLS ========================
# Reference-based Tools & Denovo-based Tools
parts.append(box(1340, 595, 250, 130, ["Reference-based", "Tools"], font_size=26))
parts.append(box(2290, 595, 250, 130, ["Denovo-based Tools"], font_size=25))

# Arrow from Eval 10 -> Reference-based & Denovo-based
parts.append(path(f"M 2315 {282 - DY} L 2315 445 L 1465 445 L 1465 591"))
parts.append(path("M 2315 445 L 2415 445 L 2415 591"))

# UCHIME2 hub + 5 modes (exact original colors & staggered layout)
parts.append(oval(845, 660, 96, 54, ["UCHIME2"], fill="#ffffff", text_fill="#000000", font_size=25, bold=True))
parts.append(path("M 1340 660 L 945 660"))

# 5 UCHIME2 modes
parts.append(oval(530, 888, 96, 54, ["Sensitive"], fill="#a81448", text_fill="#ffffff", font_size=24, bold=True))
parts.append(oval(698, 1068, 96, 54, ["Denoised"], fill="#1e3a8a", text_fill="#ffffff", font_size=24, bold=True))
parts.append(oval(845, 898, 96, 54, ["Balanced"], fill="#b83804", text_fill="#ffffff", font_size=24, bold=True))
parts.append(oval(1010, 1068, 96, 54, ["Specific"], fill="#e89cb5", text_fill="#ffffff", font_size=24, bold=True))
parts.append(oval(1162, 898, 96, 54, ["High", "Confidence"], fill="#6f8fb3", text_fill="#ffffff", font_size=23, bold=True))

# Arrows from UCHIME2 to its 5 modes
parts.append(path("M 845 714 L 845 840"))
parts.append(path("M 845 765 L 530 765 L 530 830"))
parts.append(path("M 845 765 L 1162 765 L 1162 840"))
parts.append(path("M 845 805 L 698 805 L 698 1010"))
parts.append(path("M 845 805 L 1010 805 L 1010 1010"))

# DECIPHER under Reference-based Tools
parts.append(oval(1465, 928, 96, 54, ["DECIPHER"], fill="#7f3f98", text_fill="#ffffff", font_size=24, bold=True))
parts.append(path("M 1465 725 L 1465 870"))

# Shared bar between Reference-based Tools and Denovo-based Tools
parts.append(path("M 1590 660 L 2290 660", arrow=False))

# 4 dual-mode tools hanging off the shared bar (exact original staggered positions & colors)
parts.append(oval(1715, 918, 96, 54, ["UCHIME"], fill="#56b4e9", text_fill="#ffffff", font_size=24, bold=True))
parts.append(path("M 1715 660 L 1715 860"))

parts.append(oval(1902, 815, 96, 54, ["CATCh"], fill="#999999", text_fill="#ffffff", font_size=24, bold=True))
parts.append(path("M 1902 660 L 1902 757"))

parts.append(oval(2036, 982, 96, 54, ["ChimeraSlayer"], fill="#f0e442", text_fill="#ffffff", font_size=22, bold=True))
parts.append(path("M 2036 660 L 2036 924"))

parts.append(oval(2182, 795, 96, 54, ["VSEARCH"], fill="#e69f00", text_fill="#ffffff", font_size=24, bold=True))
parts.append(path("M 2182 660 L 2182 737"))

# 4 de novo-only tools on far right (exact original colors)
parts.append(oval(2715, 382, 96, 54, ["UCHIME3"], fill="#009e73", text_fill="#ffffff", font_size=24, bold=True))
parts.append(oval(2715, 526, 96, 54, ["Bellerophon"], fill="#cc79a7", text_fill="#ffffff", font_size=24, bold=True))
parts.append(oval(2715, 660, 96, 54, ["Perseus"], fill="#d55e00", text_fill="#ffffff", font_size=24, bold=True))
parts.append(oval(2715, 795, 96, 54, ["DADA2"], fill="#0072b2", text_fill="#ffffff", font_size=24, bold=True))

# Arrows from Denovo-based Tools -> 4 de novo tools
parts.append(path("M 2540 660 L 2615 660", arrow=False))
parts.append(path("M 2582 660 L 2582 382 L 2615 382"))
parts.append(path("M 2582 526 L 2615 526"))
parts.append(path("M 2540 660 L 2615 660"))
parts.append(path("M 2582 660 L 2582 795 L 2615 795"))

# ======================== CURLY BRACE ========================
brace_y = 1190
parts.append(
    f'<path d="M 442 {brace_y-16} Q 442 {brace_y} 465 {brace_y} '
    f'L 1585 {brace_y} Q 1605 {brace_y} 1605 {brace_y+18} '
    f'Q 1605 {brace_y} 1625 {brace_y} '
    f'L 2775 {brace_y} Q 2798 {brace_y} 2798 {brace_y-16}" '
    f'fill="none" stroke="#000000" stroke-width="2.6"/>'
)

# ======================== BOTTOM EVALUATION BRANCHES (5 BRANCHES) ========================
# Horizontal distribution bar at y = 1260
bar_y = 1260
parts.append(path(f"M 1605 {brace_y+18} L 1605 {bar_y}", arrow=False))
parts.append(path(f"M 760 {bar_y} L 2685 {bar_y}", arrow=False))

# 1. Calculate Evaluation Criteria (x=635..885, cx=760)
parts.append(path(f"M 760 {bar_y} L 760 1288"))
parts.append(box(635, 1292, 250, 126, ["Calculate Evaluation", "Criteria"], font_size=24))

# 5 criteria ovals (Sensitivity, Specificity, Accuracy, Precision, F1 Score)
parts.append(oval(400, 1588, 96, 52, ["Sensitivity"], fill="#ffffff", text_fill="#000000", font_size=24))
parts.append(oval(580, 1712, 96, 52, ["Specificity"], fill="#ffffff", text_fill="#000000", font_size=24))
parts.append(oval(760, 1588, 96, 52, ["Accuracy"], fill="#ffffff", text_fill="#000000", font_size=24))
parts.append(oval(940, 1712, 96, 52, ["Precision"], fill="#ffffff", text_fill="#000000", font_size=24))
parts.append(oval(1120, 1588, 96, 52, ["F1 Score"], fill="#ffffff", text_fill="#000000", font_size=24))

parts.append(path("M 635 1355 L 400 1355 L 400 1532"))
parts.append(path("M 700 1418 L 700 1480 L 580 1480 L 580 1656"))
parts.append(path("M 760 1418 L 760 1532"))
parts.append(path("M 820 1418 L 820 1480 L 940 1480 L 940 1656"))
parts.append(path("M 885 1355 L 1120 1355 L 1120 1532"))

# 2. Computational Analysis (cx=1395)
parts.append(path(f"M 1395 {bar_y} L 1395 1288"))
parts.append(box(1270, 1292, 250, 126, ["Computational", "Analysis"], font_size=24))

# 3. Sequencing Challenges (cx=1875)
parts.append(path(f"M 1875 {bar_y} L 1875 1288"))
parts.append(box(1750, 1292, 250, 126, ["Sequencing", "Challenges"], font_size=24))

parts.append(oval(1665, 1650, 96, 54, ["Divergence"], fill="#ffffff", text_fill="#000000", font_size=24))
parts.append(oval(1875, 1650, 96, 54, ["Chimeric Range"], fill="#ffffff", text_fill="#000000", font_size=22))
parts.append(oval(2085, 1650, 96, 54, ["Sequencing", "Error"], fill="#ffffff", text_fill="#000000", font_size=23))

parts.append(path("M 1750 1355 L 1665 1355 L 1665 1592"))
parts.append(path("M 1875 1418 L 1875 1592"))
parts.append(path("M 2000 1355 L 2085 1355 L 2085 1592"))

# 4. Reference DB Completeness (Parent-Removed DB) — NEW (cx=2315)
parts.append(path(f"M 2315 {bar_y} L 2315 1288"))
parts.append(box(2190, 1292, 250, 126, ["Reference DB", "Completeness", "(Parent Removal)"], font_size=23, sub_size=18))

# 5. Diversity Analysis (cx=2685)
parts.append(path(f"M 2685 {bar_y} L 2685 1288"))
parts.append(box(2560, 1292, 250, 126, ["Diversity Analysis"], font_size=24))

parts.append("</g>")
parts.append("</svg>\n")

with open(SVG_PATH, "w", encoding="utf-8") as f:
    f.write("\n".join(parts))

subprocess.run(["inkscape", SVG_PATH, "--export-type=pdf", f"--export-filename={PDF_PATH}"], check=True)
subprocess.run(["inkscape", SVG_PATH, "--export-type=png", f"--export-width={W}", f"--export-height={H}", f"--export-filename={PNG_PATH}"], check=True)

im = Image.open(PNG_PATH).convert("RGB")
im.save(TIFF_PATH, format="TIFF", compression="tiff_lzw", dpi=(200.0, 200.0))
print("Saved:", SVG_PATH, PDF_PATH, PNG_PATH, TIFF_PATH, im.size)
