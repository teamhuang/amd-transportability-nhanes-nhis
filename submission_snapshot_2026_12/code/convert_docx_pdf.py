# -*- coding: utf-8 -*-
"""Convert submission docx files to PDF via MS Word COM."""
import os, sys
import pythoncom
import win32com.client

BASE = r"H:\眼科论文\题目4\manuscript"
FILES = ["题目4手稿_v2.docx", "Supplementary_Information_v2.docx",
         "Cover_Letter_v2.docx", "TRIPOD_AI_checklist.docx", "STROBE_checklist.docx"]

pythoncom.CoInitialize()
word = win32com.client.DispatchEx("Word.Application")
word.Visible = False
word.DisplayAlerts = 0
try:
    for f in FILES:
        src = os.path.join(BASE, f)
        dst = os.path.join(BASE, f.replace(".docx", ".pdf"))
        if not os.path.exists(src):
            print("SKIP (missing):", f)
            continue
        doc = word.Documents.Open(src, ReadOnly=True)
        doc.ExportAsFixedFormat(dst, 17)  # 17 = wdExportFormatPDF
        doc.Close(False)
        print("PDF OK:", os.path.basename(dst), os.path.getsize(dst), "bytes")
finally:
    word.Quit()
print("DONE")
