"""Shared constants for the submission_Editor_Comments builders (corrected truth, final tool set)."""
import os; CB_ROOT = os.environ.get("CB_REVISION_ROOT", "/media/bioinformatics/HDD/Benchmark_Paper/Final_Corrected_truth")   # data root (set CB_REVISION_ROOT to rerun elsewhere)
from pathlib import Path
from openpyxl.styles import Font

ROOT = Path((CB_ROOT + ""))
SUB = ROOT / "submission_Editor_Comments"
TAB = SUB / "Tables"; AF = SUB / "Additional_Files"; TECH = SUB / "Technical"
OLD_AF = ROOT.parent / "Final_Confirmed_Benchmark/Additional_Files"

CAT = {"Illumina_16S": "16S", "Illumina_16S_MultiRegion": "16S", "Illumina_18S": "18S", "Illumina_ITS": "ITS",
       "IonTorrent": "IonTorrent", "BGISEQ_MGISEQ": "BGISEQ_MGISEQ", "PacBio": "PacBio", "Nanopore": "Nanopore"}
CAT_ORDER = ["16S", "18S", "ITS", "IonTorrent", "BGISEQ_MGISEQ", "PacBio", "Nanopore"]
CAT_TITLE = {"16S": "16S rRNA Illumina", "18S": "18S rRNA Illumina", "ITS": "ITS Illumina", "IonTorrent": "16S rRNA Ion Torrent",
             "BGISEQ_MGISEQ": "16S rRNA BGISEQ / MGISEQ", "PacBio": "16S rRNA PacBio (full length)", "Nanopore": "16S rRNA Nanopore (full length)"}
REGION_ORDER = ["V1-V2", "V1-V3", "V2", "V3", "V3-V4", "V4", "V4-V5", "V6-V7", "V6-V8", "V7-V8", "V7-V9", "V8", "V8-V9", "V9",
                "V1-V9", "ITS1", "ITS2"]
DN = ["Bellerophon", "CATCh", "DADA2", "Perseus", "Slayer", "Uchime3", "uchime", "vsearch"]
RF = ["ChimeraSlayer_orig", "mothur_uchime_ref", "uchime2_balanced", "uchime2_denoised", "uchime2_high_confidence", "uchime2_specific",
      "vsearch_uchime_ref", "uchime2_sensitive", "CATCh_ref", "DECIPHER"]
MET = ["Sensitivity", "Specificity", "Accuracy", "Precision", "F1"]
MLAB = ["Sensitivity", "Specificity", "Accuracy", "Precision", "F1 Score"]
DB_NOTE = ("Corrected truth (Schloss/Quince MAFFT 98.65%). DECIPHER: RDP trainset 19 (16S), SILVA 138.2 Eukaryota (18S), UNITE 10.0 (ITS); "
           "CATCh_ref: RDP (16S), SILVA 138.2 Eukaryota (18S), not applicable (ITS); ChimeraSlayer not applicable for ITS; "
           "Bellerophon not run for Revio_ZymoPCRcycles_PRJNA1330381. NA = not applicable.")
TITLE = Font(bold=True, size=12); BOLD = Font(bold=True)


def region_key(r):
    return REGION_ORDER.index(r) if r in REGION_ORDER else 99


def widths(ws, w, ncol=27):
    from openpyxl.utils import get_column_letter
    for c in range(1, ncol + 1):
        ws.column_dimensions[get_column_letter(c)].width = w
