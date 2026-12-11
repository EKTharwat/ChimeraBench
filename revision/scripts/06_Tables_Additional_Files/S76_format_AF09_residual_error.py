#!/usr/bin/env python3
"""Format the residual sequencing error file as Additional file 9: number formats per column type, widths, frozen header."""
import sys, openpyxl
from openpyxl.utils import get_column_letter
src, dst = sys.argv[1], sys.argv[2]
wb = openpyxl.load_workbook(src)
for ws in wb:
    hdr = next(r for r in range(1, 12) if ws.cell(r, 1).value in ("Approach", "Category"))
    names = [str(ws.cell(hdr, j).value or "") for j in range(1, ws.max_column + 1)]
    for j, n in enumerate(names, 1):
        f = "0.0" if n.startswith("Kept ASVs") else "0.0000" if (n.startswith("Error rate") or n in ("SD", "Delta vs Truth")) else "0.0000" if n.startswith("p (BH)") else None
        if f:
            for r in range(hdr + 1, ws.max_row + 1):
                c = ws.cell(r, j)
                if isinstance(c.value, (int, float)): c.number_format = f
        ws.column_dimensions[get_column_letter(j)].width = 44 if n == "Replicate" else 24 if n in ("Approach", "Study") else 16
    ws.freeze_panes = ws.cell(hdr + 1, 3)
wb.save(dst); print(dst, wb.sheetnames)
