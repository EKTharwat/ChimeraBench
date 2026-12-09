#!/usr/bin/env python3
"""Truth-correction workflow, vertical flow (user sketch 2026-12-06), concept of Truth_Correction_Pipeline (Supp Fig 10).
Every sequence rectangle is sized to its text (no empty space); boxes fitted to content; light fills."""
import os; CB_ROOT = os.environ.get("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
import subprocess
from pathlib import Path
OUT = Path((CB_ROOT + "/submission_Editor_Comments/Figures/Truth_Correction_Workflow_Vertical"))
A1, A2, B, ER, CT, INK, GR = "#9cc3e8", "#d8e8f7", "#f7c6a3", "#f2a7a7", "#e3e6ea", "#1f2937", "#4b5563"
BOXF, HDRF = "#f7fafd", "#e6eef8"
SANS, MONO = "Arial, Helvetica, sans-serif", "DejaVu Sans Mono, Courier New, monospace"
CW, PAD, BH = 7.85, 4, 22            # monospace 13 px char width, padding per side, bar height
S = []
esc = lambda s: s.replace("&", "&amp;").replace("<", "&lt;").replace(">", "&gt;")
def t(x, y, s, size=14, w="normal", a="start", c=INK, f=SANS):
    S.append(f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{a}" font-family="{f}" font-size="{size}" font-weight="{w}" fill="{c}">{esc(s)}</text>')
def box(x, y, w, h, title, dash=False, fill=BOXF, ts=16):
    d = ' stroke-dasharray="9 6"' if dash else ""
    S.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" rx="5" fill="{fill}" stroke="{INK}" stroke-width="2.2"{d}/>')
    S.append(f'<rect x="{x+1.1}" y="{y+1.1}" width="{w-2.2}" height="{31-1.1}" rx="4" fill="{HDRF}"/>')
    S.append(f'<line x1="{x}" y1="{y+31}" x2="{x+w}" y2="{y+31}" stroke="{INK}" stroke-width="1.4"{d}/>'); t(x + w / 2, y + 21.5, title, ts, "bold", "middle")
def sw(s): return len(s) * CW + 2 * PAD
def bar(x, y, parts, lab=None):
    x0 = x
    for col, s in parts:
        w = sw(s)
        S.append(f'<rect x="{x:.1f}" y="{y}" width="{w:.1f}" height="{BH}" rx="2.5" fill="{col}" stroke="{INK}" stroke-width="1"/>')
        t(x + w / 2, y + 15.5, s, 13, "bold", "middle", INK, MONO); x += w
    if lab: t(x0 - 8, y + 15.5, lab, 13, "bold", "end")
    return x
def line(x1, y1, x2, y2, arrow=True, w=2.2):
    S.append(f'<line x1="{x1}" y1="{y1}" x2="{x2}" y2="{y2}" stroke="{INK}" stroke-width="{w}"' + (' marker-end="url(#arr)"' if arrow else "") + "/>")
L, LW, R, RW = 20, 400, 450, 380   # left / right column
t((L + R + RW) / 2, 24, "Ground-truth correction workflow for mock-community ASVs / OTUs", 19, "bold", "middle")
# 1 input
box(L, 38, LW, 196, "1. Denoised ASVs / OTUs")
S.append(f'<circle cx="{L+36}" cy="126" r="26" fill="#ffffff" stroke="{INK}" stroke-width="1.8"/>')
for i, s in enumerate(["16S", "18S", "ITS"]): t(L + 36, 114 + i * 14, s, 11, "bold", "middle")
rows = [("ASV 1", [(A1, "ATGCTAGACGTATCA")], "exact · non-chimera"), ("ASV 2", [(CT, "TTACGGGCTAAT")], "contaminant"),
        ("ASV 3", [(A1, "ATGCTAG"), (ER, "AG"), (A1, "CGTATCA")], "+ error"), ("ASV 4", [(A1, "ATGCTAGA"), (B, "TAGCGAT")], "chimera A₁ × B"),
        ("ASV 5", [(A1, "ATGCTAGA"), (A2, "CGTATCA")], "same species A₁ × A₂")]
for i, (n, p, lab) in enumerate(rows):
    y = 78 + i * 30; e = bar(L + 118, y, p, n); t(e + 8, y + 15.5, lab, 12.5)
CX = L + LW / 2
# exact match
line(CX, 234, CX, 352, arrow=False); line(CX, 262, R - 2, 262)
box(R, 228, RW, 120, "2. Exact 100% match")
bar(R + 92, 268, [(A1, "ATGCTAGACGTATCA")], "ASV 1"); bar(R + 92, 294, [(A1, "ATGCTAGACGTATCA")], "Sp. A₁")
t(R + RW / 2, 336, "Non-chimera (Truth = 1) · bypasses alignment", 12.5, "bold", "middle")
# fork
line(CX, 352, L + 160, 376); line(CX, 352, R + RW / 2, 376)
box(L, 380, LW, 286, "3. Joint MAFFT alignment", ts=15)
al = [("Sp. A₁", [(A1, "ATGCTAG--"), (A1, "ACGTATCA")]), ("Sp. A₂", [(A2, "ATGCTAG--"), (A2, "GCGTATCA")]), ("Sp. B", [(B, "CGTTAGC--"), (B, "CTAGCGAT")]),
      None, ("ASV 3", [(A1, "ATGCTAG--"), (ER, "AG"), (A1, "CGTATCA")]), ("ASV 4", [(A1, "ATGCTAG--"), (B, "CTAGCGAT")]),
      ("ASV 5", [(A1, "ATGCTAG--"), (A2, "GCGTATCA")]), ("ASV 2", [(CT, "TTACG----GGCTAATT")])]
y = 422; X3 = L + 92; bp = X3 + sw("ATGCTAG--")
for r in al:
    if r is None: S.append(f'<line x1="{X3}" y1="{y+4}" x2="{X3+175}" y2="{y+4}" stroke="{GR}" stroke-width="1.4" stroke-dasharray="5 4"/>'); y += 12; continue
    bar(X3, y, r[1], r[0]); y += 27
S.append(f'<line x1="{bp:.1f}" y1="414" x2="{bp:.1f}" y2="{y}" stroke="{INK}" stroke-width="1.6" stroke-dasharray="4 4"/>'); t(bp, y + 16, "breakpoint", 11.5, "bold", "middle")
t(L + 330, 520, "references +", 12, "normal", "middle", GR); t(L + 330, 535, "non-exact ASVs;", 12, "normal", "middle", GR); t(L + 330, 550, "one MSA per", 12, "normal", "middle", GR); t(L + 330, 565, "replicate", 12, "normal", "middle", GR)
box(R, 380, RW, 222, "Curated mock references", ts=15)
bar(R + 92, 422, [(A1, "ATGCTAG"), (ER, "N"), (A1, "CGT"), (ER, "R"), (A1, "TCA")], "Raw")
line(R + 152, 447, R + 152, 470); t(R + 162, 464, "repair IUPAC", 11.5, "normal", "start", GR)
bar(R + 92, 476, [(A1, "ATGCTAGACGTATCA")], "Sp. A₁"); bar(R + 92, 503, [(A2, "ATGCTAGGCGTATCA")], "Sp. A₂"); bar(R + 92, 530, [(B, "CGTTAGCCTAGCGAT")], "Sp. B")
t(R + RW / 2, 572, "full amplicon, IUPAC-free;", 12, "normal", "middle", GR); t(R + RW / 2, 588, "operon copies kept", 12, "normal", "middle", GR)
line(R, 500, L + LW + 2, 500)
# seq.error
line(CX, 666, CX, 790, arrow=False); line(CX, 700, R - 2, 700)
box(R, 666, RW, 80, "4. seq.error vs references", ts=15)
t(R + RW / 2, 718, "best single reference or two-parent", 12.5, "normal", "middle"); t(R + RW / 2, 736, "recombinant model; identity, numparents", 12.5, "normal", "middle")
# fork: rules | contaminant
line(CX, 790, L + 160, 814); line(CX, 790, R + RW / 2, 814)
box(L, 818, LW, 150, "5. Classification rules", ts=15)
S.append(f'<ellipse cx="{CX}" cy="872" rx="{LW/2-8}" ry="22" fill="#fff6d6" stroke="{INK}" stroke-width="1.6"/>')
e = bar(L + 16, 861, [(A1, "Sp. A₁"), (B, "Sp. B")]); t(e + 10, 869, "2 species, ≥ 98.65% to recombinant", 12, "bold"); t(e + 10, 884, "→ Chimera (Truth = 2)", 12, "bold")
e = bar(L + 16, 904, [(A1, "Sp. A₁"), (A2, "Sp. A₂")]); t(e + 10, 920, "same species (2 → 1) → Non-chimera (1)", 12)
e = bar(L + 16, 934, [(A1, "ATG"), (ER, "err"), (A1, "TCA")]); t(e + 10, 950, "1 parent + errors → Non-chimera (1)", 12)
box(R, 818, RW, 120, "Contaminant / < 98.65%", dash=True, fill="#fbfbfc", ts=15)
x0 = R + 92; e = bar(x0, 860, [(CT, "TTACG---GGCTAAT")], "ASV 2"); S.append(f'<line x1="{x0-3}" y1="{884}" x2="{e+3:.1f}" y2="{858}" stroke="{INK}" stroke-width="2"/>')
t(R + RW / 2, 908, "Excluded (C / U)", 14, "bold", "middle"); t(R + RW / 2, 926, "removed before metrics", 12, "normal", "middle", GR)
# final ground truth
line(L + 160, 968, L + 160, 996)
box(L, 1000, R + RW - L, 196, "6. Final ground truth", ts=15)
gx = L + 92
e1 = bar(gx, 1042, [(A1, "ATGCTAGA"), (B, "TAGCGAT")], "ASV 4")
e2 = bar(gx, 1074, [(A1, "ATGCTAGACGTATCA")], "Parent A"); bar(gx, 1100, [(B, "CGTTAGCCTAGCGAT")], "Parent B")
e3 = bar(gx, 1138, [(A1, "ATGCTAGA"), (A2, "CGTATCA")], "ASV 5"); bar(gx, 1164, [(A1, "ATGCTAGACGTATCA")], "ASV 1, 3")
bx = max(e1, e2, e3) + 10
S.append(f'<path d="M {bx} 1085 L {bx+14} 1085 L {bx+14} 1111 L {bx} 1111" fill="none" stroke="{INK}" stroke-width="2"/>')
S.append(f'<path d="M {bx+14} 1098 L {bx+42} 1098 L {bx+42} 1053 L {e1+4:.1f} 1053" fill="none" stroke="{INK}" stroke-width="2" marker-end="url(#arr)"/>')
t(bx + 54, 1103, "parents = mock references at 100%", 12.5, "bold"); t(bx + 54, 1058, "Truth = 2 (true chimera; true positive if called)", 12.5, "bold")
S.append(f'<path d="M {bx} 1175 L {bx+42} 1175 L {bx+42} 1149 L {e3+4:.1f} 1149" fill="none" stroke="{INK}" stroke-width="2" marker-end="url(#arr)"/>')
t(bx + 54, 1166, "Truth = 1 (non-chimera; true negative if not called)", 12.5, "bold")
# legend
x = L
for c, s in [(A1, "Sp. A copy 1"), (A2, "Sp. A copy 2 (operon)"), (B, "Sp. B"), (ER, "Error / IUPAC"), (CT, "Contaminant / < 98.65%")]:
    S.append(f'<rect x="{x}" y="1212" width="26" height="16" rx="2" fill="{c}" stroke="{INK}" stroke-width="1"/>'); t(x + 32, 1225, s, 12); x += 32 + len(s) * 6.6 + 22
W, H = R + RW + 20, 1240
svg = (f'<?xml version="1.0" encoding="UTF-8"?>\n<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">\n<defs><marker id="arr" viewBox="0 0 12 12" refX="10" refY="6" '
       f'markerWidth="7" markerHeight="7" orient="auto-start-reverse"><path d="M 0 1 L 11 6 L 0 11 L 2.5 6 z" fill="{INK}"/></marker></defs>\n'
       f'<rect x="0" y="0" width="{W}" height="{H}" fill="#ffffff"/>\n' + "\n".join(S) + "\n</svg>\n")
f = OUT / "Truth_Correction_Workflow_Vertical.svg"; f.write_text(svg)
subprocess.run(["inkscape", str(f), "--export-type=pdf", f"--export-filename={OUT / 'Truth_Correction_Workflow_Vertical.pdf'}"], check=True, capture_output=True)
print("wrote", f, W, H)
