"""Render PDF pages to PNG for visual inspection."""
import fitz
from pathlib import Path

OUT = Path(r"C:\Users\Admin\.qoderworkcn\workspace\mvs2di6b7792q6ts\outputs")
RENDERS = OUT / "round29_renders"
RENDERS.mkdir(exist_ok=True)

for f in ["题目4手稿.pdf", "Supplementary_Information.pdf"]:
    pdf = OUT / f
    doc = fitz.open(pdf)
    print(f"{f}: {doc.page_count} pages")
    stem = pdf.stem
    for i in range(doc.page_count):
        page = doc[i]
        pix = page.get_pixmap(dpi=110)
        outp = RENDERS / f"{stem}_p{i+1:02d}.png"
        pix.save(outp)
    doc.close()
