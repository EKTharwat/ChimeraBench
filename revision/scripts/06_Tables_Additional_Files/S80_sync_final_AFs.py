#!/usr/bin/env python3
"""Copy rebuilt working additional files into the final-folder numbering, sheet by sheet (other final sheets kept):
working AF4 (S03) -> final AF02 (ST4.x -> ST2.x), working AF5 (S05) -> final AF03 (ST5.x -> ST3.x), working AF10 (S15) -> final AF04
(ST10.x -> ST4.x). Sheet names and 'Table a.' titles renumbered; values, styles, merges, widths and freeze panes copied.
Sheets added later in the final files (ST2.5-2.9 S48/S63/S77, ST3.8-3.13 S49/S68) are rebuilt by those scripts afterwards."""
import copy, re
from openpyxl import load_workbook
import sys; sys.path[:0] = ["/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/04_Evaluation", "/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/03_Scripts/06_Tables_Additional_Files"]   # S-modules (S00_common, S02, S03, S06, S15, S65)
from S00_common import *
import os; FIN = Path(os.environ.get("S80_FIN", Path("/media/bioinformatics/HDD/Benchmark_Paper/BMC_Benchmark_Final/02_Technical_Run/04_Evaluation_Output/Final_Numbered") / "Additional_Files"))
JOBS = [(SUB / "Additional_Files/Additional_File_4.xlsx", FIN / "Additional_File_02_Performance_Metrics.xlsx", "4", "2"),
        (SUB / "Additional_Files/Additional_File_5.xlsx", FIN / "Additional_File_03_Statistical_Tests.xlsx", "5", "3"),
        (SUB / "Additional_Files/Additional_File_10.xlsx", FIN / "Additional_File_04_Diversity.xlsx", "10", "4"),
        (SUB / "Additional_Files/Additional_File_9.xlsx", FIN / "Additional_File_05_Parent_Removed_Reference_DB.xlsx", "9", "5")]   # AF01 / AF07 final files carry manual edits: not synced
XREF = [("AF4 ST4.", "Additional file 2 ST2."), ("ST4.2R", "ST2.2R"), ("ST4.1R", "ST2.1R")]   # cross-references in final numbering
for src, dst, a, b in JOBS:
    ws_src = load_workbook(src); wb = load_workbook(dst); order = wb.sheetnames
    for s in ws_src:
        if not s.title.startswith(f"ST{a}."): continue
        new = f"ST{b}." + s.title[len(f"ST{a}."):]
        if new in ("ST2.5", "ST2.6", "ST3.8"): continue        # rebuilt in the final files by S48 / S63 / S49
        pos = order.index(new) if new in order else len(wb.sheetnames)
        if new in wb.sheetnames: del wb[new]
        t = wb.create_sheet(new, pos)
        for row in s.iter_rows():
            for c in row:
                v = c.value
                if isinstance(v, str):
                    v = re.sub(rf"^Table {a}\.", f"Table {b}.", v)
                    for o, r in XREF: v = v.replace(o, r)
                n = t.cell(c.row, c.column, v)
                if c.has_style: n.font, n.fill, n.border, n.alignment, n.number_format = (copy.copy(c.font), copy.copy(c.fill), copy.copy(c.border), copy.copy(c.alignment), c.number_format)
        for m in s.merged_cells.ranges: t.merge_cells(str(m))
        for k, d in s.column_dimensions.items(): t.column_dimensions[k].width = d.width
        for k, d in s.row_dimensions.items(): t.row_dimensions[k].height = d.height
        t.freeze_panes = s.freeze_panes
    wb.save(dst); print(dst.name, wb.sheetnames)
