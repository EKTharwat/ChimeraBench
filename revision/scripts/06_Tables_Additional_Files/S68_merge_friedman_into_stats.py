#!/usr/bin/env python3
"""Append the Friedman / paired Wilcoxon sheets (F.1-F.5, S65/S66) to the statistics additional file as ST3.9-ST3.13 (final folder)."""
import copy, sys
from openpyxl import load_workbook
src, dst = sys.argv[1], sys.argv[2]
ws_src = load_workbook(src); wb = load_workbook(dst)
for i, name in enumerate(["F.1", "F.2", "F.3", "F.4", "F.5"], 9):
    s = ws_src[name]; new = f"ST3.{i}"
    if new in wb.sheetnames: del wb[new]
    t = wb.create_sheet(new)
    for row in s.iter_rows():
        for c in row:
            v = c.value
            if isinstance(v, str) and v.startswith(f"Table {name}"): v = v.replace(f"Table {name}", f"Table 3.{i}", 1)
            n = t.cell(c.row, c.column, v)
            if c.has_style:
                n.font, n.alignment, n.number_format, n.border = copy.copy(c.font), copy.copy(c.alignment), c.number_format, copy.copy(c.border)
    for k, d in s.column_dimensions.items(): t.column_dimensions[k].width = d.width
    for k, d in s.row_dimensions.items(): t.row_dimensions[k].height = d.height
    for m in s.merged_cells.ranges: t.merge_cells(str(m))
    t.freeze_panes = s.freeze_panes
wb.save(dst); print(wb.sheetnames)
