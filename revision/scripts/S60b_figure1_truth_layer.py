#!/usr/bin/env python3
"""Figure 1 workflow with the ground-truth correction drawn as its own second layer; tool evaluation = third layer (same box / oval / arrow style); from make_fig1.py."""
import os; CB_ROOT = os.environ.get("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
import os
import subprocess
from PIL import Image

OUT_DIR = (CB_ROOT + "/submission_Editor_Comments/Figures/Figure_1_truth_layer")
os.makedirs(OUT_DIR, exist_ok=True)
SVG_PATH = os.path.join(OUT_DIR, "Figure_1.svg")
PDF_PATH = os.path.join(OUT_DIR, "Figure_1.pdf")
PNG_PATH = os.path.join(OUT_DIR, "Figure_1.png")
TIFF_PATH = os.path.join(OUT_DIR, "Figure_1.tiff")

FL, PAD = 30, 40               # dashed layer frames start at FL; content starts PAD inside
XL, XR = FL + PAD, FL + PAD + 2515   # common content span of all layers
FR = XR + PAD; W = FR + FL; CX = W / 2
TOP = 85                       # space above layer 1 frame (viewBox starts at -TOP)
L1T, L1B = -40, 420            # layer 1 frame
Y0 = 500; BH = 600             # layer 2 frame top / height
SX = XL - 300                  # layer-3 shift: its natural span 300..2815 -> XL..XR
DY = Y0 + BH + 150 - 152       # layer-3 shift (Evaluation box top 150 px below layer 2)
L3T, L3B = DY + 152 - 80, DY + 1160          # layer 3: tool runs
L4T = L3B + 80; DY4 = L4T + 80 - 1292; L4B = DY4 + 1800   # layer 4: evaluation (branch boxes top 80 px below frame)
H = L4B + 30 + TOP
EX = 1945 + SX                 # Evaluation box centre (layer 3)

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


# ======================== GROUND-TRUTH CORRECTION LAYER ========================
# all three layers share one span [XL, XR], centred on the canvas
def label(x, y, t, size=19, anchor="middle", style="italic"):
    return (f'<text x="{x}" y="{y}" text-anchor="{anchor}" font-family="Arial, Helvetica, sans-serif" font-size="{size}" '
            f'font-style="{style}" fill="#222222">{t}</text>')
T = []
def frame(y0, y1, title):
    return (f'<rect x="{FL}" y="{y0}" width="{FR - FL}" height="{y1 - y0}" rx="22" fill="none" stroke="#000000" stroke-width="3"/>\n'
            + stage(y0, title))
def stage(y0, title):   # stage name: white bold text in a blue rectangle straddling the frame top
    w = 15.5 * len(title) + 60
    return (f'<rect x="{FL + 40}" y="{y0 - 28}" width="{w:.0f}" height="56" rx="8" fill="#1F4E79" stroke="#1F4E79" stroke-width="3"/>\n'
            f'<text x="{FL + 40 + w / 2:.1f}" y="{y0 + 10}" text-anchor="middle" font-family="Arial, Helvetica, sans-serif" font-size="28" '
            f'font-weight="bold" fill="#ffffff">{title}</text>')
T.append(frame(L1T, L1B, "Input Data and Preprocessing"))
T.append(frame(Y0, Y0 + BH, "Ground-Truth Correction (per replicate)"))
T.append(frame(L3T, L3B, "Chimera Detection Tools"))
T.append(frame(L4T, L4B, "Evaluation"))
ra, rb = Y0 + 110, Y0 + 350
O = XL - 42
x1, x2, x3, x4 = 100 + O, 490 + O, 880 + O, 1270 + O        # box left edges (w 290)
sx, oc, jx, gx = 1620 + O, 1850 + O, 2100 + O, 2200 + O     # split, outcome centre, join, final box left
T.append(box(x1, ra, 290, 140, ["Curated Mock", "References", "(IUPAC repaired,", "full amplicon)"], font_size=24, sub_size=18))
T.append(box(x2, ra, 290, 140, ["Exact 100% Match", "(ASV vs references)"], font_size=24, sub_size=18))
T.append(box(x2, rb, 290, 140, ["Joint MAFFT", "Alignment", "(references +", "non-exact ASVs)"], font_size=24, sub_size=18))
T.append(box(x3, rb, 290, 140, ["seq.error vs", "References", "(identity, numparents)"], font_size=24, sub_size=18))
T.append(box(x4, rb, 290, 140, ["Classification", "Rules"], font_size=24))
T.append(oval(oc, ra + 70, 175, 62, ["Non-chimera (Truth = 1)", "exact / same species / 1 parent"], font_size=20))
T.append(oval(oc, rb + 30, 175, 62, ["Chimera (Truth = 2)", "2 species parents, ≥ 98.65%"], font_size=20))
T.append(oval(oc, rb + 150, 175, 52, ["Excluded", "&lt; 98.65% / contaminant"], font_size=20))
T.append(box(gx, rb - 110, 290, 140, ["Final Ground", "Truth", "(Truth = 1 / 2 per ASV)"], font_size=24, sub_size=18))
T.append(path(f"M {CX} {L1B} L {CX} {Y0 - 4}"))          # layer 1 -> layer 2 (frame middles)
T.append(path(f"M {x1 + 290} {ra + 70} L {x2 - 4} {ra + 70}"))
T.append(path(f"M {x1 + 145} {ra + 140} L {x1 + 145} {rb + 70} L {x2 - 4} {rb + 70}"))
T.append(path(f"M {x2 + 145} {ra + 140} L {x2 + 145} {rb - 4}"))
T.append(label(x2 + 160, ra + 200, "no match", anchor="start"))
T.append(path(f"M {x2 + 290} {ra + 70} L {oc - 180} {ra + 70}"))
T.append(label((x2 + 290 + oc - 180) / 2, ra + 58, "100% identity and coverage"))
T.append(path(f"M {x2 + 290} {rb + 70} L {x3 - 4} {rb + 70}"))
T.append(path(f"M {x3 + 290} {rb + 70} L {x4 - 4} {rb + 70}"))
T.append(path(f"M {x4 + 290} {rb + 70} L {sx} {rb + 70}", arrow=False))
T.append(path(f"M {sx} {ra + 104} L {sx} {rb + 150}", arrow=False))
T.append(path(f"M {sx} {ra + 104} L {oc - 160} {ra + 104}"))
T.append(path(f"M {sx} {rb + 30} L {oc - 180} {rb + 30}"))
T.append(path(f"M {sx} {rb + 150} L {oc - 180} {rb + 150}"))
T.append(path(f"M {oc + 175} {ra + 70} L {jx} {ra + 70} L {jx} {rb + 30}", arrow=False))
T.append(path(f"M {oc + 175} {rb + 30} L {jx} {rb + 30}", arrow=False))
T.append(path(f"M {jx} {rb - 40} L {gx - 4} {rb - 40}"))
T.append(path(f"M {CX} {Y0 + BH} L {CX} {L3T - 4}"))      # layer 2 -> layer 3 (frame middles)
T.append(path(f"M {CX} {L3B} L {CX} {L4T - 4}"))          # layer 3 -> layer 4
TRUTH = "\n".join(T)

parts = []
parts.append(f'''<?xml version="1.0" encoding="UTF-8"?>
<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 {-TOP} {W} {H}">
  <defs>
    <marker id="arr" viewBox="0 0 12 12" refX="10" refY="6" markerWidth="9" markerHeight="9" orient="auto-start-reverse">
      <path d="M 0 1 L 11 6 L 0 11 L 2.5 6 z" fill="#000000"/>
    </marker>
  </defs>
  <rect x="0" y="{-TOP}" width="{W}" height="{H}" fill="#ffffff"/>
''')

# ======================== LAYER 1: INPUT -> DADA2 (spread over [XL, XR]) ========================
bw = [260, 300, 240, 260, 290]; gap = ((XR - XL) - sum(bw)) / 4
bx = [XL]; [bx.append(bx[-1] + bw[k] + gap) for k in range(4)]
a, b, c, d, e = bx
parts.append(box(a, 152, bw[0], 130, ["Obtaining Input Data"], font_size=24))
parts.append(box(b, 50, bw[1], 140, ["Short Reads", "(Illumina, Ion Torrent,", "BGISEQ/MGISEQ)"], font_size=26, sub_size=19))
parts.append(box(b, 240, bw[1], 140, ["Long Reads", "(PacBio, Nanopore)"], font_size=26, sub_size=19))
m1 = a + bw[0] + gap / 2
parts.append(path(f"M {a + bw[0]} 217 L {m1} 217 L {m1} 120 L {b - 4} 120"))
parts.append(path(f"M {m1} 217 L {m1} 310 L {b - 4} 310"))
parts.append(box(c, 20, bw[2], 102, ["18S Data"], font_size=26))
parts.append(box(c, 154, bw[2], 102, ["ITS Data"], font_size=26))
parts.append(box(c, 288, bw[2], 102, ["16S Data"], font_size=26))
ms, ml = b + bw[1] + gap * 0.62, b + bw[1] + gap * 0.38
parts.append(path(f"M {b + bw[1]} 120 L {ms} 120 L {ms} 71 L {c - 4} 71"))
parts.append(path(f"M {ms} 120 L {ms} 205 L {c - 4} 205"))
parts.append(path(f"M {ms} 205 L {ms} 318 L {c - 4} 318"))
parts.append(path(f"M {b + bw[1]} 310 L {ml} 310 L {ml} 362 L {c - 4} 362"))
parts.append(box(d, 152, bw[3], 130, ["Quality Control"], font_size=26))
parts.append(box(e, 50, bw[4], 130, ["DADA2 Denoiser"], font_size=25))
parts.append(box(e, 250, bw[4], 130, ["VSEARCH Clustering", "(Nanopore)"], font_size=24, sub_size=19))
mq = c + bw[2] + gap / 2
parts.append(path(f"M {c + bw[2]} 71 L {mq} 71 L {mq} 217 L {d - 4} 217"))
parts.append(path(f"M {c + bw[2]} 205 L {mq} 205", arrow=False))
parts.append(path(f"M {c + bw[2]} 339 L {mq} 339 L {mq} 217", arrow=False))
mz = d + bw[3] + gap / 2
parts.append(path(f"M {d + bw[3]} 217 L {mz} 217 L {mz} 115 L {e - 4} 115"))
parts.append(path(f"M {mz} 217 L {mz} 315 L {e - 4} 315"))
parts.append(TRUTH)
parts.append(f'<g transform="translate({SX},{DY})">')
EC = CX - SX                  # tools box centred at the layer top
parts.append(box(EC - 130, 152, 260, 130, ["Running 10", "Chimera Detection", "Tools"], font_size=24))

# ======================== MIDDLE: 10 CHIMERA TOOLS ========================
# Reference-based Tools & Denovo-based Tools
parts.append(box(1340, 595, 250, 130, ["Reference-based", "Tools"], font_size=26))
parts.append(box(2290, 595, 250, 130, ["Denovo-based Tools"], font_size=25))

# Arrow from Eval 10 -> Reference-based & Denovo-based
parts.append(path(f"M {EC} 282 L {EC} 445", arrow=False))
parts.append(path("M 1465 445 L 1465 591"))
parts.append(path("M 1465 445 L 2415 445 L 2415 591"))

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

# ======================== LAYER 4: EVALUATION (own frame; no brace / bar) ========================
parts.append("</g>")
parts.append(f'<g transform="translate({SX},{DY4})">')
# 1. Calculate Evaluation Criteria (x=635..885, cx=760)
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
parts.append(box(1270, 1292, 250, 126, ["Computational", "Analysis"], font_size=24))

# 3. Sequencing Challenges (cx=1875)
parts.append(box(1750, 1292, 250, 126, ["Sequencing", "Challenges"], font_size=24))

parts.append(oval(1665, 1650, 96, 54, ["Divergence"], fill="#ffffff", text_fill="#000000", font_size=24))
parts.append(oval(1875, 1650, 96, 54, ["Chimeric Range"], fill="#ffffff", text_fill="#000000", font_size=22))
parts.append(oval(2085, 1650, 96, 54, ["Sequencing", "Error"], fill="#ffffff", text_fill="#000000", font_size=23))

parts.append(path("M 1750 1355 L 1665 1355 L 1665 1592"))
parts.append(path("M 1875 1418 L 1875 1592"))
parts.append(path("M 2000 1355 L 2085 1355 L 2085 1592"))

# 4. Reference DB Completeness (Parent-Removed DB) — NEW (cx=2315)
parts.append(box(2190, 1292, 250, 126, ["Reference DB", "Completeness", "(Parent Removal)"], font_size=23, sub_size=18))

# 5. Diversity Analysis (cx=2685)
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
