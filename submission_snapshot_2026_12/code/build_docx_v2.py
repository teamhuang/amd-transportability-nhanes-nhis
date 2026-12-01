# -*- coding: utf-8 -*-
"""Build Word versions of the revised manuscript and Supplementary Information (v2).
Converter handles: #/##/### headings, pipe tables, **bold**, *italic*, `code`,
bullet lists, HTML comments (dropped). 【KNHANES-PENDING...】 markers get yellow highlight.
Usage: python build_docx_v2.py <input.md> <output.docx>
"""
import sys, re, os
import docx
from PIL import Image
from docx.shared import Pt, RGBColor, Inches
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn

def add_runs(par, text):
    """Add inline text; manuscript body emphasis is intentionally not bold."""
    tokens = re.split(r"(\*\*.*?\*\*|\*[^*]+?\*|`[^`]+`|【[^】]*】)", text)
    for tok in tokens:
        if not tok:
            continue
        if tok.startswith("**") and tok.endswith("**") and len(tok) > 4:
            par.add_run(tok[2:-2])
        elif tok.startswith("*") and tok.endswith("*") and len(tok) > 2:
            r = par.add_run(tok[1:-1]); r.italic = True
        elif tok.startswith("`") and tok.endswith("`") and len(tok) > 2:
            par.add_run(tok[1:-1])
        elif tok.startswith("【") and tok.endswith("】"):
            r = par.add_run(tok)
            r.font.highlight_color = docx.enum.text.WD_COLOR_INDEX.YELLOW
            r.font.color.rgb = RGBColor(0xC0, 0x00, 0x00)
        else:
            par.add_run(tok)

def set_table_borders(table):
    tblPr = table._tbl.tblPr
    borders = OxmlElement("w:tblBorders")
    for edge in ("top", "bottom"):
        el = OxmlElement(f"w:{edge}")
        el.set(qn("w:val"), "single"); el.set(qn("w:sz"), "10")
        el.set(qn("w:space"), "0"); el.set(qn("w:color"), "000000")
        borders.append(el)
    for edge in ("left", "right", "insideH", "insideV"):
        el = OxmlElement(f"w:{edge}")
        el.set(qn("w:val"), "nil")
        borders.append(el)
    tblPr.append(borders)

def set_header_bottom_border(cell):
    tcPr = cell._tc.get_or_add_tcPr()
    borders = OxmlElement("w:tcBorders")
    el = OxmlElement("w:bottom")
    el.set(qn("w:val"), "single"); el.set(qn("w:sz"), "6")
    el.set(qn("w:space"), "0"); el.set(qn("w:color"), "000000")
    borders.append(el)
    tcPr.append(borders)

def parse_table(lines):
    rows = []
    for ln in lines:
        cells = [c.strip() for c in ln.strip().strip("|").split("|")]
        if all(re.fullmatch(r":?-{3,}:?", c) for c in cells if c != ""):
            continue  # separator row
        rows.append(cells)
    return rows

def next_content_line(lines, start):
    for j in range(start + 1, len(lines)):
        s = lines[j].strip()
        if s and not s.startswith("<!--"):
            return s
    return ""

def build(md_path, docx_path):
    lines = open(md_path, encoding="utf-8").read().splitlines()
    d = docx.Document()
    st = d.styles["Normal"]; st.font.name = "Times New Roman"; st.font.size = Pt(11)
    st.paragraph_format.line_spacing = 1.0
    st.paragraph_format.space_after = Pt(6)
    i = 0
    while i < len(lines):
        ln = lines[i]
        s = ln.strip()
        if not s or s.startswith("<!--"):
            i += 1; continue
        image = re.match(r"^!\[[^\]]*\]\(([^)]+)\)$", s)
        if image:
            path = image.group(1)
            if not os.path.isabs(path):
                path = os.path.join(os.path.dirname(os.path.abspath(md_path)), path)
            with Image.open(path) as im:
                width_px, height_px = im.size
            max_w, max_h = 6.3, 7.2
            scale = min(max_w / width_px, max_h / height_px)
            p = d.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            p.paragraph_format.keep_together = True
            p.add_run().add_picture(path, width=Inches(width_px * scale), height=Inches(height_px * scale))
            i += 1
            continue
        if s.startswith("|"):
            tbl_lines = []
            while i < len(lines) and lines[i].strip().startswith("|"):
                tbl_lines.append(lines[i]); i += 1
            rows = parse_table(tbl_lines)
            if not rows:
                continue
            ncols = max(len(r) for r in rows)
            t = d.add_table(rows=len(rows), cols=ncols)
            set_table_borders(t)
            header = t.rows[0]._tr.get_or_add_trPr()
            header.append(OxmlElement("w:tblHeader"))
            for ri, row in enumerate(rows):
                row_pr = t.rows[ri]._tr.get_or_add_trPr()
                row_pr.append(OxmlElement("w:cantSplit"))
                for ci in range(ncols):
                    cell = t.cell(ri, ci)
                    cell.text = ""
                    p = cell.paragraphs[0]
                    txt = row[ci] if ci < len(row) else ""
                    add_runs(p, txt)
                    p.paragraph_format.space_after = Pt(0)
                    p.paragraph_format.space_before = Pt(0)
                    for r in p.runs:
                        r.font.size = Pt(8.5)
                    if ri == 0:
                        set_header_bottom_border(cell)
            d.add_paragraph("")
            continue
        m = re.match(r"^(#{1,4})\s+(.*)$", s)
        if m:
            level = len(m.group(1))
            h = d.add_heading("", level=min(level, 4))
            add_runs(h, m.group(2))
            for r in h.runs:
                r.bold = True
                r.font.color.rgb = RGBColor(0, 0, 0)
            i += 1; continue
        if s.startswith("- "):
            p = d.add_paragraph(style="List Bullet")
            text = s[2:]
            title = re.match(r"^\*\*((?:Figure \d+\.|Supplementary Fig\. S\d+).*?)\*\*\s*(.*)$", text)
            if title:
                r = p.add_run(title.group(1)); r.bold = True
                r.font.color.rgb = RGBColor(0, 0, 0)
                add_runs(p, title.group(2))
            else:
                add_runs(p, text)
            next_line = next_content_line(lines, i)
            if re.match(r"^!\[[^\]]*\]\(([^)]+)\)$", next_line):
                p.paragraph_format.keep_with_next = True
            i += 1; continue
        panel = re.match(r"^\*\*(Panel [A-Z]\..*?)\*\*$", s)
        if panel:
            p = d.add_paragraph()
            p.paragraph_format.keep_with_next = True
            r = p.add_run(panel.group(1))
            r.bold = True
            r.font.color.rgb = RGBColor(0, 0, 0)
            i += 1
            continue
        p = d.add_paragraph()
        add_runs(p, s)
        next_line = next_content_line(lines, i)
        if next_line.startswith("|") or re.match(r"^!\[[^\]]*\]\(([^)]+)\)$", next_line):
            p.paragraph_format.keep_with_next = True
        i += 1
    d.save(docx_path)
    print("built", docx_path)

if __name__ == "__main__":
    src, dst = sys.argv[1], sys.argv[2]
    build(src, dst)
    # verification
    d = docx.Document(dst)
    words = sum(len(p.text.split()) for p in d.paragraphs)
    print(f"verify: paragraphs={len(d.paragraphs)}, tables={len(d.tables)}, images={len(d.inline_shapes)}, ~words={words}")
