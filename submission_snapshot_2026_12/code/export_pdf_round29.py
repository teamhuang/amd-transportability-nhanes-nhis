"""Export DOCX -> PDF via Word COM, then render pages to PNG for inspection."""
import subprocess
import sys
from pathlib import Path

import win32com.client

OUT = Path(r"C:\Users\Admin\.qoderworkcn\workspace\mvs2di6b7792q6ts\outputs")
FILES = ["题目4手稿.docx", "Supplementary_Information.docx"]

word = win32com.client.Dispatch("Word.Application")
word.Visible = False
try:
    for f in FILES:
        src = OUT / f
        dst = OUT / (src.stem + ".pdf")
        doc = word.Documents.Open(str(src))
        doc.ExportAsFixedFormat(str(dst), 17)  # wdExportDocumentPDF=17
        doc.Close(0)
        print(f"exported {dst}")
finally:
    word.Quit()
