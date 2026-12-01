"""Build Cover_Letter.docx from Cover_Letter.md (A4 letter, Times New Roman 11)."""
import re
from pathlib import Path
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH

ROOT = Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript"
MD = MS / "Cover_Letter.md"
OUT = Path(r"C:\Users\Admin\.qoderworkcn\workspace\mvs2di6b7792q6ts\outputs")

lines = [ln.rstrip() for ln in MD.read_text(encoding="utf-8").splitlines()]
lines = [ln for ln in lines if ln.strip()]

doc = Document()
sec = doc.sections[0]
sec.page_width = Cm(21.0); sec.page_height = Cm(29.7)
sec.left_margin = Cm(2.4); sec.right_margin = Cm(2.4)
sec.top_margin = Cm(2.0); sec.bottom_margin = Cm(2.0)
st = doc.styles["Normal"]
st.font.name = "Times New Roman"; st.font.size = Pt(10.2)
st.paragraph_format.line_spacing = 1.0
st.paragraph_format.space_after = Pt(4)

def add(text, align=WD_ALIGN_PARAGRAPH.LEFT, bold_all=False, size=10.2, space_after=4):
    p = doc.add_paragraph()
    p.alignment = align
    p.paragraph_format.space_after = Pt(space_after)
    for part in re.split(r"(\*\*[^*]+\*\*)", text):
        if not part:
            continue
        bold = bold_all or (part.startswith("**") and part.endswith("**"))
        r = p.add_run(part[2:-2] if part.startswith("**") else part)
        r.bold = bold
        r.font.name = "Times New Roman"; r.font.size = Pt(size)
    return p

# date
add(lines[0], align=WD_ALIGN_PARAGRAPH.LEFT, size=10.2, space_after=12)
# editor block
add(lines[1], align=WD_ALIGN_PARAGRAPH.LEFT, space_after=0)
add(lines[2], align=WD_ALIGN_PARAGRAPH.LEFT, space_after=14)
# salutation
add(lines[3], align=WD_ALIGN_PARAGRAPH.LEFT, space_after=10)

# body: stop before Yours sincerely
body = lines[4:]
sig_index = next(i for i, ln in enumerate(body) if ln.strip().lower().startswith("yours sincerely"))
for ln in body[:sig_index]:
    add(ln)
# closing
add(body[sig_index], align=WD_ALIGN_PARAGRAPH.LEFT, space_after=10)
for ln in body[sig_index+1:]:
    add(ln, align=WD_ALIGN_PARAGRAPH.LEFT, space_after=0)

out = OUT / "Cover_Letter.docx"
doc.save(out)
print("saved", out)
