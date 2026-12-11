"""Shared constants for the submission_Editor_Comments builders (corrected truth, final tool set)."""
from pathlib import Path
from openpyxl.styles import Font

ROOT = Path("/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")
SUB = Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/04_Evaluation_Output")
TAB = SUB / "Tables"; AF = SUB / "Additional_Files"; TECH = SUB / "Technical"
OLD_AF = ROOT.parent / "Final_Confirmed_Benchmark/Additional_Files"

CAT = {"Illumina_16S": "16S", "Illumina_16S_MultiRegion": "16S", "Illumina_18S": "18S", "Illumina_ITS": "ITS",
       "IonTorrent": "IonTorrent", "BGISEQ_MGISEQ": "BGISEQ_MGISEQ", "PacBio": "PacBio", "Nanopore": "Nanopore"}
CAT_ORDER = ["16S", "18S", "ITS", "IonTorrent", "BGISEQ_MGISEQ", "PacBio", "Nanopore"]
CAT_TITLE = {"16S": "16S rRNA Illumina", "18S": "18S rRNA Illumina", "ITS": "ITS Illumina", "IonTorrent": "16S rRNA Ion Torrent",
             "BGISEQ_MGISEQ": "16S rRNA BGISEQ / MGISEQ", "PacBio": "16S rRNA PacBio (full length)", "Nanopore": "16S rRNA Nanopore (full length)"}
REGION_ORDER = ["V1-V2", "V1-V3", "V2", "V3", "V3-V4", "V4", "V4-V5", "V6-V7", "V6-V8", "V7-V8", "V7-V9", "V8", "V8-V9", "V9",
                "V1-V9", "ITS1", "ITS2"]
DN = ["CATCh", "DADA2", "Perseus", "Slayer", "Uchime3", "uchime", "vsearch"]
RF = ["ChimeraSlayer_orig", "mothur_uchime_ref", "uchime2_balanced", "uchime2_denoised", "uchime2_high_confidence", "uchime2_specific",
      "vsearch_uchime_ref", "uchime2_sensitive", "CATCh_ref", "DECIPHER"]
MET = ["Sensitivity", "Specificity", "Accuracy"]   # precision and F1 dropped from the paper (user 2026-12-10)
MLAB = ["Sensitivity", "Specificity", "Accuracy"]
DB_NOTE = ("Corrected truth (Schloss/Quince MAFFT 98.65%). DECIPHER: RDP trainset 19 (16S), SILVA 138.2 Eukaryota (18S), UNITE 10.0 (ITS); "
           "CATCh_ref: RDP (16S), SILVA 138.2 Eukaryota (18S), not applicable (ITS); ChimeraSlayer not applicable for ITS; "
           "De novo tools run on the truth-corrected ASVs only. NA = not applicable.")
EXCLUDE_STUDIES = set()   # Tourlousse2022 re-added 2026-12-10 (all tools except Bellerophon)
DROP_TOOLS = {"Bellerophon"}   # removed from the paper 2026-12-10 (runtime)
TITLE = Font(bold=True, size=12); BOLD = Font(bold=True)


def region_key(r):
    return REGION_ORDER.index(r) if r in REGION_ORDER else 99


def widths(ws, w, ncol=27):
    from openpyxl.utils import get_column_letter
    for c in range(1, ncol + 1):
        ws.column_dimensions[get_column_letter(c)].width = w
