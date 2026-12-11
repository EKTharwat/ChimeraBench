#!/usr/bin/env python3
"""Tool-parameter additional file (working AF3 = final AF8): commands and parameters of every chimera-detection tool (archive ST3.1 rows)
+ DADA2, CATCh_ref, DECIPHER rows, execution column (per replicate / DADA2 consensus) and notes; ST.2 reference databases per category.
Writes working Additional_File_3.xlsx (Table 3.x) and final-folder Additional_File_8.xlsx (Table 8.x, final cross-references)."""
import openpyxl
from openpyxl import Workbook
from openpyxl.styles import Alignment
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *

FINAL = Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/04_Evaluation_Output/Final_Numbered") / "Additional_Files/Additional_File_08_Tool_Parameters.xlsx"
PER_REP = ("per replicate (sample): run independently on that replicate's truth-corrected ASVs (chimera + non-chimera; contaminant, "
           "excluded and unresolved ASVs removed) and count table; no pooling across samples")
old = openpyxl.load_workbook(OLD_AF / "Additional_File_3.xlsx")["ST3.1"]
rows = [tuple(r[:4]) + (PER_REP,) for r in old.iter_rows(min_row=3, values_only=True)
        if r[0] and r[0] != "Bellerophon" and not (r[0] == "VSEARCH" and r[1] == "mothur")]   # Bellerophon removed; "VSEARCH" duplicates "VSEARCH Denovo mode"
PER_REP_REF = ("per replicate (sample): each ASV is checked against the reference database independently of the other ASVs; "
               "calls evaluated on the replicate's truth-corrected ASVs")
isref = lambda t: "Reference" in t or t.startswith("UCHIME2") or t in ("CATCh_ref", "DECIPHER")
SLAYER_DN = ("numwanted = 15; reference = self on the replicate's ASVs aligned with mothur align.seqs to SILVA gold (16S) or "
             "SILVA 138.2 Eukaryota (18S); not run for ITS (no alignment database; ITS cannot be aligned across fungi)")
CATCH_DN = "on UCHIME, ChimeraSlayer and Perseus de novo output (as above); not run for ITS (needs the ChimeraSlayer feature)"
rows = [(t, a, c, SLAYER_DN if t == "ChimeraSlayer Denovo mode" else CATCH_DN if t == "CATCh" else d, PER_REP_REF if isref(t) else e) for t, a, c, d, e in rows]


def build(num, af_pre, af_par):
    r = rows + [
        ("DADA2", "DADA2 (R package)", "removeBimeraDenovo",
         f"method = 'consensus'; minFoldParentOverAbundance = 1.5 (DADA2 default) for short reads, 3.5 for long reads (PacBio, Nanopore) ({af_pre})", PER_REP),
        ("CATCh_ref", "original Implementation (CATCh.pl, WEKA model, cutoff 0.62)", "./CATCh.pl _m r",
         "features: UCHIME (gold.fa), mothur chimera.slayer, DECIPHER (as below); no Pintail (Pintail supports 16S rRNA only, so it was omitted for "
         "all markers to keep one configuration; the Pintail feature is a missing value for the WEKA model); 16S: DECIPHER feature on RDP trainset 19; "
         "18S: SILVA 138.2 Eukaryota; not applicable for ITS (the ChimeraSlayer feature needs an aligned reference; ITS cannot be aligned across fungi)",
         PER_REP_REF),
        ("DECIPHER", "DECIPHER 3.6.0 (R/Bioconductor)", "FindChimeras",
         "minLength = 40, minSuspectFragments = 2; query genus group by mothur classify.seqs (Wang, cutoff = 0) on the same reference; "
         "16S: RDP trainset 19 (07/2023); 18S: SILVA 138.2 Eukaryota; ITS: UNITE 10.0 (Fungi, dynamic)", PER_REP_REF)]
    dbs = [("16S (Illumina, Ion Torrent, BGISEQ/MGISEQ, PacBio, Nanopore)",
            "SILVA gold: mothur silva.gold.bacteria = the ChimeraSlayer 'Gold' set (5,181 chimera-checked full-length 16S sequences; Haas et al. 2011) "
            "aligned to the SILVA reference alignment ('v138.2' = SILVA alignment release, not a SILVA subset)",
            "UCHIME / ChimeraSlayer features: SILVA gold; DECIPHER feature: RDP trainset 19 (07/2023)", "RDP trainset 19 (07/2023)"),
           ("18S", "SILVA 138.2 Eukaryota (no curated 18S gold set exists)", "SILVA 138.2 Eukaryota", "SILVA 138.2 Eukaryota"),
           ("ITS", "UCHIME / VSEARCH / UCHIME2: UNITE 10.0 Fungi (sh_general_release_dynamic_s_all_19.02.2025); ChimeraSlayer and CATCh (de novo and reference): not applicable",
            "not applicable", "UNITE 10.0 Fungi")]
    notes = ["Notes",
             "Execution: every de novo tool (DADA2 removeBimeraDenovo, UCHIME, VSEARCH, UCHIME3, Perseus, ChimeraSlayer, CATCh) was run "
             "independently per replicate (sample) on that replicate's truth-corrected ASVs (labelled chimera or non-chimera; contaminant, excluded "
             "and unresolved ASVs removed) and count table; no data were pooled across samples. Reference-based tools check each ASV against the "
             "database independently of the other ASVs; their calls were evaluated on the same truth-corrected ASVs.",
             "DADA2: removeBimeraDenovo, method = 'consensus', minFoldParentOverAbundance = 1.5 (short reads) or 3.5 (PacBio, Nanopore), rerun on each replicate's truth-corrected ASVs.",
             f"Reference databases per category: Table {num}.2."]
    wb = Workbook(); ws = wb.active; ws.title = f"ST{num}.1"
    ws["A1"] = f"Table {num}.1: Parameters and commands used in each chimera detection algorithm"; ws["A1"].font = TITLE
    for j, h in enumerate(["Tool", "Plugin/ original Implementation", "Command/Parameter", "default parameters/specific modes", "Execution"]):
        ws.cell(2, 1 + j, h).font = BOLD
    for i, x in enumerate(r, 3):
        for j, v in enumerate(x): ws.cell(i, 1 + j, v).alignment = Alignment(wrap_text=True, vertical="top")
    n = 3 + len(r) + 1
    for k, t in enumerate(notes):
        c = ws.cell(n + k, 1, t)
        if k == 0: c.font = BOLD
    for c, w in zip("ABCDE", (32, 45, 40, 90, 60)): ws.column_dimensions[c].width = w
    ws = wb.create_sheet(f"ST{num}.2")
    ws["A1"] = (f"Table {num}.2: Reference databases of the reference-based tools per category. Original = full database; parent-removed = one "
                "database per mock community with sequences 100% identical (over the shorter sequence) to a mock parent of the same species "
                f"(genus when the parent is named to genus only) removed ({af_par})"); ws["A1"].font = TITLE
    for j, h in enumerate(["Category", "UCHIME / VSEARCH / UCHIME2 / ChimeraSlayer reference", "CATCh_ref", "DECIPHER"]): ws.cell(2, 1 + j, h).font = BOLD
    for i, x in enumerate(dbs, 3):
        for j, v in enumerate(x): ws.cell(i, 1 + j, v).alignment = Alignment(wrap_text=True, vertical="top")
    for c, w in zip("ABCD", (45, 80, 45, 40)): ws.column_dimensions[c].width = w
    return wb


build("3", "Additional File 2", "Additional File 9").save(AF / "Additional_File_3.xlsx")
build("8", "Additional file 7", "Additional file 5").save(FINAL)
print("wrote AF3 (working) and AF8 (final):", len(rows) + 3, "tools")
