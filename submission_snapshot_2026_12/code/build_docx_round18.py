"""Round-18: build the submission Word files from the final Markdown.

Outputs
  outputs/题目4手稿.docx                main manuscript (text, references, figure legends + Figures 1-3, Tables 1-5)
  outputs/Supplementary_Information.docx  Supplementary Tables S1-S14 and Supplementary Figs S1-S5

Formatting
  A4, 2.0 cm side margins; Times New Roman 11 pt body, 1.15 spacing, justified.
  Bold only in title/section headings, table titles and figure titles.
  Tables: 8 pt, no vertical rules, shaded header row, repeated header.
  Figures embedded at their final widths (5.0 or 6.5 cm).
  Page numbers in the footer.
"""
import re
from pathlib import Path
from docx import Document
from docx.shared import Pt, Cm, RGBColor
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_LINE_SPACING
from docx.enum.section import WD_SECTION
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.enum.text import WD_BREAK

ROOT = Path(__file__).resolve().parents[2]
MS = ROOT / "manuscript"
FIG = ROOT / "figures"
OUT = Path(r"C:\Users\Admin\.qoderworkcn\workspace\mvs2di6b7792q6ts\outputs")
OUT.mkdir(exist_ok=True)

BODY_FONT = "Times New Roman"
HEAD_FONT = "Arial"

FIG_FILES = {
    "1": ("FigSR1_transportability.png", 6.5),
    "2": ("FigSR3_calibration.png", 5.0),
    "3": ("FigSR2_model_comparison.png", 5.0),
    "4": ("FigSR9_crossyear_recalibration.png", 6.5),
}
SI_FIG_FILES = {
    "S1": ("FigSR6_weighted_calibration.png", 6.5),
    "S2": ("FigSR5_objective.png", 6.5),
    "S3": ("FigSR8_calibration_objective.png", 6.5),
    "S4": ("FigSR7_calibration_selfreport.png", 6.5),
    "S5": ("FigSR4_DCA.png", 6.5),
}

def set_cell_shading(cell, fill):
    tcPr = cell._tc.get_or_add_tcPr()
    shd = OxmlElement("w:shd")
    shd.set(qn("w:val"), "clear")
    shd.set(qn("w:color"), "auto")
    shd.set(qn("w:fill"), fill)
    tcPr.append(shd)

def set_table_borders(table):
    """Classic three-line (booktabs) table: top rule, rule under the header, bottom rule."""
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
    for edge in ["left", "right", "insideV", "insideH"]:
        el = OxmlElement(f"w:{edge}")
        el.set(qn("w:val"), "nil")
        borders.append(el)
    tblPr.append(borders)

def set_header_bottom_border(cell):
    tcPr = cell._tc.get_or_add_tcPr()
    tcB = OxmlElement("w:tcBorders")
    el = OxmlElement("w:bottom")
    el.set(qn("w:val"), "single")
    el.set(qn("w:sz"), "6")
    el.set(qn("w:space"), "0")
    el.set(qn("w:color"), "000000")
    tcB.append(el)
    tcPr.append(tcB)

def set_repeat_header(row):
    trPr = row._tr.get_or_add_trPr()
    el = OxmlElement("w:tblHeader")
    el.set(qn("w:val"), "true")
    trPr.append(el)

def add_page_number(section):
    p = section.footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run()
    fld1 = OxmlElement("w:fldChar"); fld1.set(qn("w:fldCharType"), "begin")
    instr = OxmlElement("w:instrText"); instr.set(qn("xml:space"), "preserve"); instr.text = "PAGE"
    fld2 = OxmlElement("w:fldChar"); fld2.set(qn("w:fldCharType"), "end")
    run._r.append(fld1); run._r.append(instr); run._r.append(fld2)
    run.font.name = BODY_FONT; run.font.size = Pt(9)

def style_doc(doc):
    st = doc.styles["Normal"]
    st.font.name = BODY_FONT; st.font.size = Pt(11)
    st.paragraph_format.line_spacing = 1.15
    st.paragraph_format.space_after = Pt(4)
    st.paragraph_format.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    for name, size in [("Heading 1", 13), ("Heading 2", 11.5), ("Heading 3", 10.5)]:
        h = doc.styles[name]
        h.font.name = HEAD_FONT; h.font.size = Pt(size); h.font.bold = True
        h.font.color.rgb = RGBColor(0, 0, 0)
        h.paragraph_format.space_before = Pt(10 if name != "Heading 3" else 8)
        h.paragraph_format.space_after = Pt(4)
        h.paragraph_format.keep_with_next = True

def add_inline(p, text, bold_allowed=False):
    text = text.replace("`", "").replace(">=", "≥").replace("<=", "≤").replace("->", "→")
    # split **bold** and *italic*; lone asterisks used as author markers stay literal
    for part in re.split(r"(\*\*[^*]+\*\*|\*[A-Za-z][^*]*?[A-Za-z]\*)", text):
        if not part:
            continue
        if part.startswith("**") and part.endswith("**") and len(part) > 4:
            r = p.add_run(part[2:-2]); r.bold = bold_allowed
        elif part.startswith("*") and part.endswith("*") and len(part) > 2:
            r = p.add_run(part[1:-1]); r.italic = True
        else:
            p.add_run(part.replace("**", ""))

def add_para(doc, text, size=11, italic=False, align=WD_ALIGN_PARAGRAPH.JUSTIFY,
             space_before=0, space_after=4, keep_next=False):
    p = doc.add_paragraph()
    p.alignment = align
    p.paragraph_format.space_before = Pt(space_before)
    p.paragraph_format.space_after = Pt(space_after)
    p.paragraph_format.keep_with_next = keep_next
    add_inline(p, text)
    for r in p.runs:
        r.font.name = BODY_FONT; r.font.size = Pt(size)
        if italic: r.italic = True
    return p

def add_table_title(doc, text):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(10)
    p.paragraph_format.space_after = Pt(3)
    p.paragraph_format.keep_with_next = True
    r = p.add_run(text.replace("`", "")); r.bold = True
    r.font.name = HEAD_FONT; r.font.size = Pt(9.5)

def add_table(doc, header, rows):
    ncols = len(header)
    table = doc.add_table(rows=1, cols=ncols)
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = True
    set_table_borders(table)
    hdr = table.rows[0]
    set_repeat_header(hdr)
    def clean(x):
        return (x.replace("`", "").replace(">=", "≥").replace("<=", "≤")
                 .replace("->", "→"))
    for i, text in enumerate(header):
        cell = hdr.cells[i]
        cell.text = ""
        p = cell.paragraphs[0]
        p.alignment = WD_ALIGN_PARAGRAPH.LEFT
        p.paragraph_format.keep_with_next = True
        r = p.add_run(clean(text)); r.font.name = BODY_FONT; r.font.size = Pt(8)
        set_header_bottom_border(cell)
    fsize = 7.5 if ncols >= 8 else 8
    for row in rows:
        tr = table.add_row()
        trPr = tr._tr.get_or_add_trPr()
        trPr.append(OxmlElement("w:cantSplit"))
        cells = tr.cells
        for i, text in enumerate(row):
            if i >= ncols: break
            cells[i].text = ""
            p = cells[i].paragraphs[0]
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT
            r = p.add_run(clean(text)); r.font.name = BODY_FONT; r.font.size = Pt(fsize)
    # compact cell margins
    tblPr = table._tbl.tblPr
    mar = OxmlElement("w:tblCellMar")
    for side in ["top", "left", "bottom", "right"]:
        el = OxmlElement(f"w:{side}")
        el.set(qn("w:w"), "60" if side in ("top", "bottom") else "70")
        el.set(qn("w:type"), "dxa")
        mar.append(el)
    tblPr.append(mar)
    return table

def add_figure(doc, filename, width_cm):
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(4)
    p.paragraph_format.space_after = Pt(8)
    p.add_run().add_picture(str(FIG / filename), width=Cm(width_cm))

def parse_table_block(lines, start):
    """Return (header, rows, next_index)."""
    block = []
    i = start
    while i < len(lines) and lines[i].strip().startswith("|"):
        block.append(lines[i].strip()); i += 1
    def cells(line):
        return [c.strip() for c in line.strip().strip("|").split("|")]
    header = cells(block[0])
    rows = [cells(x) for x in block[2:]]
    return header, rows, i

def build_main():
    md = (MS / "题目4手稿.md").read_text(encoding="utf-8")
    lines = md.splitlines()
    doc = Document()
    sec = doc.sections[0]
    sec.page_width = Cm(21.0); sec.page_height = Cm(29.7)
    sec.left_margin = Cm(2.0); sec.right_margin = Cm(2.0)
    sec.top_margin = Cm(2.2); sec.bottom_margin = Cm(2.2)
    add_page_number(sec)
    style_doc(doc)

    i = 0
    in_tables = False
    last_table = False
    while i < len(lines):
        line = lines[i].rstrip()
        s = line.strip()
        if not s or s.startswith("<!--"):
            i += 1; continue
        if s.startswith("# "):
            p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.LEFT
            p.paragraph_format.space_after = Pt(8)
            r = p.add_run(s[2:]); r.bold = True; r.font.name = HEAD_FONT; r.font.size = Pt(16)
            i += 1; continue
        if s.startswith("## "):
            title = s[3:].strip()
            if title.lower().startswith("supplementary information"):
                break
            if title == "Tables":
                in_tables = True
                doc.add_page_break()
                p = doc.add_heading("Tables", level=1)
            elif title == "Figure legends":
                doc.add_heading(title, level=1)
            else:
                doc.add_heading(title, level=1)
            i += 1; continue
        if s.startswith("### "):
            title = s[4:].strip()
            if re.match(r"Table \d+\.", title):
                if in_tables and not title.startswith("Table 1."):
                    doc.add_page_break()
                add_table_title(doc, title)
            else:
                doc.add_heading(title, level=2)
            i += 1; continue
        if s.startswith("|") and i + 1 < len(lines) and re.match(r"^\|[\s:|-]+\|$", lines[i+1].strip()):
            header, rows, i = parse_table_block(lines, i)
            add_table(doc, header, rows)
            last_table = True
            continue
        if s.startswith("- **Figure ") or s.startswith("- **Supplementary Fig."):
            m = re.match(r"^- \*\*(.+?)\*\*\s*(.*)$", s)
            p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            p.paragraph_format.keep_with_next = True
            p.paragraph_format.space_before = Pt(6)
            title = re.sub(r"\s*\(FigSR[^)]*\)", "", m.group(1))
            r = p.add_run(title); r.bold = True; r.font.name = HEAD_FONT; r.font.size = Pt(9.5)
            if m.group(2):
                p.add_run(" ")
                add_inline(p, m.group(2))
                for rr in p.runs[1:]:
                    rr.font.name = BODY_FONT; rr.font.size = Pt(9.5)
            key = re.search(r"Figure (\d)", m.group(1))
            if key and key.group(1) in FIG_FILES:
                add_figure(doc, *FIG_FILES[key.group(1)])
            i += 1; continue
        if s.startswith("- "):
            if s.startswith("- Supplementary figure legends"):
                add_para(doc, s[2:], size=9.5, align=WD_ALIGN_PARAGRAPH.LEFT)
            else:
                p = doc.add_paragraph(style="List Bullet")
                p.paragraph_format.space_after = Pt(2)
                add_inline(p, s[2:])
                for r in p.runs: r.font.name = BODY_FONT; r.font.size = Pt(11)
            i += 1; continue
        if re.match(r"^\d+\.\s", s):
            p = doc.add_paragraph()
            p.paragraph_format.left_indent = Cm(0.6)
            p.paragraph_format.first_line_indent = Cm(-0.6)
            p.paragraph_format.space_after = Pt(1)
            p.alignment = WD_ALIGN_PARAGRAPH.LEFT
            add_inline(p, s)
            for r in p.runs: r.font.name = BODY_FONT; r.font.size = Pt(9.5)
            i += 1; continue
        # ordinary paragraph
        if last_table:
            add_para(doc, s, size=9.0, align=WD_ALIGN_PARAGRAPH.LEFT, space_after=2)
            last_table = False
            i += 1
            continue
        size = 9.5 if (s.startswith("Article type:") or s.startswith("Authors:") or
                       s.startswith("Affiliations:") or s.startswith("ORCID:") or
                       s.startswith("Corresponding")) else 11
        align = WD_ALIGN_PARAGRAPH.LEFT if size < 11 else WD_ALIGN_PARAGRAPH.JUSTIFY
        add_para(doc, s, size=size, align=align)
        i += 1

    doc.save(OUT / "题目4手稿.docx")
    return doc


def format_si(doc):
    """Supplementary file typography: 12 pt (小四), 1.5 line spacing for text;
    table cells 10.5 pt single-spaced so wide tables fit A4."""
    for p in doc.paragraphs:
        p.paragraph_format.line_spacing = 1.5
        p.paragraph_format.space_after = Pt(6)
        if p.style.name.startswith("Heading"):
            continue
        p.alignment = WD_ALIGN_PARAGRAPH.LEFT
        for r in p.runs:
            if r.font.size and r.font.size >= Pt(14):
                continue
            r.font.size = Pt(12)
    for tbl in doc.tables:
        for row in tbl.rows:
            for cell in row.cells:
                for p in cell.paragraphs:
                    p.paragraph_format.line_spacing = 1.0
                    p.paragraph_format.space_before = Pt(0)
                    p.paragraph_format.space_after = Pt(0)
                    for r in p.runs:
                        r.font.size = Pt(10.5)

def build_si():
    md = (MS / "Supplementary_Information.md").read_text(encoding="utf-8")
    lines = md.splitlines()
    doc = Document()
    sec = doc.sections[0]
    sec.page_width = Cm(21.0); sec.page_height = Cm(29.7)
    sec.left_margin = Cm(2.0); sec.right_margin = Cm(2.0)
    sec.top_margin = Cm(2.2); sec.bottom_margin = Cm(2.2)
    add_page_number(sec); style_doc(doc)

    i = 0
    last_table = False
    while i < len(lines):
        line = lines[i].rstrip(); s = line.strip()
        if not s:
            i += 1; continue
        if s.startswith("# "):
            p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.LEFT
            r = p.add_run(s[2:]); r.bold = True; r.font.name = HEAD_FONT; r.font.size = Pt(15)
            i += 1; continue
        if s.startswith("## "):
            doc.add_heading(s[3:].strip(), level=1); i += 1; continue
        if s.startswith("### "):
            title = s[4:].strip()
            if re.match(r"Supplementary Table S\d+\.", title):
                add_table_title(doc, title)
            else:
                doc.add_heading(title, level=2)
            i += 1; continue
        if s.startswith("|") and i + 1 < len(lines) and re.match(r"^\|[\s:|-]+\|$", lines[i+1].strip()):
            header, rows, i = parse_table_block(lines, i)
            add_table(doc, header, rows)
            last_table = True
            continue
        if s.startswith("- **Supplementary Fig."):
            m = re.match(r"^- \*\*(.+?)\*\*\s*(.*)$", s)
            p = doc.add_paragraph(); p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
            p.paragraph_format.keep_with_next = True
            p.paragraph_format.space_before = Pt(6)
            title = re.sub(r"\s*\(FigSR[^)]*\)", "", m.group(1))
            r = p.add_run(title); r.bold = True; r.font.name = HEAD_FONT; r.font.size = Pt(9.5)
            if m.group(2):
                p.add_run(" ")
                add_inline(p, m.group(2))
                for rr in p.runs[1:]:
                    rr.font.name = BODY_FONT; rr.font.size = Pt(9.5)
            key = re.search(r"Supplementary Fig\. (S\d)", m.group(1))
            if key and key.group(1) in SI_FIG_FILES:
                add_figure(doc, *SI_FIG_FILES[key.group(1)])
            i += 1; continue
        if s.startswith("- "):
            p = doc.add_paragraph(style="List Bullet"); add_inline(p, s[2:])
            for r in p.runs: r.font.name = BODY_FONT; r.font.size = Pt(11)
            i += 1; continue
        if last_table:
            add_para(doc, s, size=9.0, align=WD_ALIGN_PARAGRAPH.LEFT, space_after=2)
            last_table = False
        elif s.startswith("S1 Part B"):
            add_para(doc, s, size=9.5, align=WD_ALIGN_PARAGRAPH.LEFT, space_before=4)
        else:
            add_para(doc, s)
        i += 1
    format_si(doc)
    doc.save(OUT / "Supplementary_Information.docx")
    return doc

if __name__ == "__main__":
    build_main()
    build_si()
    print("saved main and SI docx")