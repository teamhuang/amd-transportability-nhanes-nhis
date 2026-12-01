"""Build submission checklist DOCX files (TRIPOD+AI and STROBE) from the markdown
sources, using the same three-line (booktabs) table style as the manuscript.

Reads:
  manuscript/TRIPOD_AI_checklist.md
  manuscript/STROBE_checklist.md
Writes:
  manuscript/TRIPOD_AI_checklist.docx
  manuscript/STROBE_checklist.docx
"""
import re
from pathlib import Path
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

MS = Path(r"H:\眼科论文\题目4\manuscript")
BODY_FONT = "Times New Roman"
HEAD_FONT = "Arial"


def _set_cell_border_bottom(cell, sz="6"):
    tcPr = cell._tc.get_or_add_tcPr()
    borders = tcPr.find(qn("w:tcBorders"))
    if borders is None:
        borders = OxmlElement("w:tcBorders")
        tcPr.append(borders)
    el = OxmlElement("w:bottom")
    el.set(qn("w:val"), "single")
    el.set(qn("w:sz"), sz)
    el.set(qn("w:space"), "0")
    el.set(qn("w:color"), "000000")
    borders.append(el)


def _set_table_top_bottom(table):
    tbl = table._tbl
    tblPr = tbl.tblPr
    borders = OxmlElement("w:tblBorders")
    for edge, sz in [("top", "12"), ("bottom", "12")]:
        el = OxmlElement(f"w:{edge}")
        el.set(qn("w:val"), "single")
        el.set(qn("w:sz"), sz)
        el.set(qn("w:space"), "0")
        el.set(qn("w:color"), "000000")
        borders.append(el)
    for edge in ("left", "right", "insideH", "insideV"):
        el = OxmlElement(f"w:{edge}")
        el.set(qn("w:val"), "none")
        el.set(qn("w:sz"), "0")
        el.set(qn("w:space"), "0")
        el.set(qn("w:color"), "auto")
        borders.append(el)
    tblPr.append(borders)


def _repeat_header(row):
    trPr = row._tr.get_or_add_trPr()
    el = OxmlElement("w:tblHeader")
    el.set(qn("w:val"), "true")
    trPr.append(el)


def parse_md(md_text):
    """Return (title, intro_paragraphs, header_cells, rows)."""
    lines = md_text.splitlines()
    title = ""
    intro = []
    table_lines = []
    in_table = False
    for ln in lines:
        s = ln.strip()
        if s.startswith("# ") and not title:
            title = s[2:].strip()
            continue
        if s.startswith("|"):
            in_table = True
            table_lines.append(s)
            continue
        if not in_table and s:
            intro.append(s)
    header = None
    rows = []
    def cells(line):
        return [c.strip() for c in line.strip().strip("|").split("|")]
    # drop separator row (---)
    tbl = [t for t in table_lines if not re.match(r"^\|[\s:|-]+\|$", t)]
    header = cells(tbl[0])
    rows = [cells(r) for r in tbl[1:]]
    return title, intro, header, rows


def add_clean(par, text, size=10.5):
    """Add text to a paragraph, stripping markdown emphasis/backticks."""
    p = text.replace("**", "").replace("`", "")
    r = par.add_run(p)
    r.bold = False
    r.font.name = BODY_FONT
    r.font.size = Pt(size)


def build(md_path, out_path):
    title, intro, header, rows = parse_md(md_path.read_text(encoding="utf-8"))
    doc = Document()
    sec = doc.sections[0]
    sec.page_width = Cm(21.0); sec.page_height = Cm(29.7)
    sec.left_margin = Cm(2.0); sec.right_margin = Cm(2.0)
    sec.top_margin = Cm(2.0); sec.bottom_margin = Cm(2.0)

    # Title
    p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.LEFT
    r = p.add_run(title); r.bold = True; r.font.name = HEAD_FONT; r.font.size = Pt(15)
    p.paragraph_format.space_after = Pt(8)

    # Intro paragraphs (strip ** and `)
    for para in intro:
        pp = doc.add_paragraph(); pp.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
        pp.paragraph_format.space_after = Pt(6)
        add_clean(pp, para, size=10.5)

    # Table
    table = doc.add_table(rows=1, cols=len(header))
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = False
    widths = [Cm(1.3), Cm(8.6), Cm(7.1)]  # #, Item, Where reported
    hdr = table.rows[0].cells
    for j, htxt in enumerate(header):
        hdr[j].text = ""
        cp = hdr[j].paragraphs[0]
        rr = cp.add_run(htxt.replace("**", ""))
        rr.bold = False; rr.font.name = HEAD_FONT; rr.font.size = Pt(10)
    _repeat_header(table.rows[0])
    for row in rows:
        cells = table.add_row().cells
        for j, val in enumerate(row):
            cells[j].text = ""
            cp = cells[j].paragraphs[0]
            cp.paragraph_format.space_after = Pt(1)
            cp.paragraph_format.space_before = Pt(1)
            add_clean(cp, val, size=9.5)
    # apply widths + three-line borders
    for row in table.rows:
        for j, c in enumerate(row.cells):
            if j < len(widths):
                c.width = widths[j]
    _set_table_top_bottom(table)
    # header bottom rule
    for c in table.rows[0].cells:
        _set_cell_border_bottom(c, sz="8")

    doc.save(out_path)
    print(f"saved {out_path.name}  rows={len(rows)}")


if __name__ == "__main__":
    build(MS / "TRIPOD_AI_checklist.md", MS / "TRIPOD_AI_checklist.docx")
    build(MS / "STROBE_checklist.md", MS / "STROBE_checklist.docx")
