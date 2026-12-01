"""
Round 29 (v2): after moving Methods before Results, renumber main tables and
supplementary tables/figures strictly by first-appearance order.

Fix vs v1: no double mapping on SI (prose rewrites are skipped since the SI
body contains no supplementary cross-references besides the heading lines).
"""
import re
from pathlib import Path

ROOT = Path(r"H:\眼科论文\题目4\manuscript")
MS = ROOT / "题目4手稿.md"
SI = ROOT / "Supplementary_Information.md"

# ---------------------------------------------------------------
# Mappings derived from first-appearance scan of the reordered manuscript.
# ---------------------------------------------------------------
TBL_MAP = {
    16: 1, 17: 2, 18: 3,
    3: 4, 1: 5, 2: 6,
    12: 7, 13: 8, 19: 9,
    4: 10, 14: 11,
    8: 12, 9: 13, 10: 14,
    5: 15, 6: 16, 7: 17,
    11: 18,
    15: 19,
}
FIG_MAP = {2: 1, 4: 2, 5: 3, 1: 4, 3: 5}
MAIN_TBL_MAP = {1: 2, 2: 1, 3: 3, 4: 4}

RANGE_TBL = "Supplementary Tables S1\u2013S19"
RANGE_FIG = "Supplementary Figs S1\u2013S5"
PH_RANGE_TBL = "@@RANGE_TBL@@"
PH_RANGE_FIG = "@@RANGE_FIG@@"


def remap_body_supplementary(text: str) -> str:
    """Rewrite every Supplementary Table[s]/Fig[s] citation using the maps.
    Applied ONCE to the manuscript body (previously unnumbered)."""
    text = text.replace(RANGE_TBL, PH_RANGE_TBL)
    text = text.replace(RANGE_FIG, PH_RANGE_FIG)

    def _sub_tables(m: re.Match) -> str:
        head = m.group("head")
        nums = re.findall(r"\bS(\d+)\b", m.group("tail"))
        new_nums = [TBL_MAP[int(n)] for n in nums]
        return head + " " + ", ".join(f"S{n}" for n in new_nums)

    text = re.sub(
        r"(?P<head>Supplementary Tables?)(?P<tail>\s+S\d+(?:\s*,\s*S\d+)*)",
        _sub_tables,
        text,
    )

    def _sub_figs(m: re.Match) -> str:
        head = m.group("head")
        tail = m.group("tail")
        tokens = re.findall(r"\bS(\d+)([A-Z]?)\b", tail)
        rebuilt = [f"S{FIG_MAP[int(n)]}{letter}" for n, letter in tokens]
        return head + " " + ", ".join(rebuilt)

    text = re.sub(
        r"(?P<head>Supplementary\s+Fig(?:s)?\.?)(?P<tail>\s+S\d+[A-Z]?(?:\s*,\s*S\d+[A-Z]?)*)",
        _sub_figs,
        text,
    )

    # bare continuation "and S5B for ..." (one occurrence in the current draft)
    def fix_bare(m: re.Match) -> str:
        old = int(m.group(1))
        letter = m.group(2)
        return f"and S{FIG_MAP[old]}{letter} for"

    text = re.sub(r"\band S(\d+)([A-Z]) for\b", fix_bare, text)

    text = text.replace(PH_RANGE_TBL, RANGE_TBL)
    text = text.replace(PH_RANGE_FIG, RANGE_FIG)
    return text


def remap_main_tables_in_body(text: str) -> str:
    """Swap 'Table 1' <-> 'Table 2' in prose (uses placeholders for safety)."""
    text = re.sub(r"\bTable 1\b", "@@MT1@@", text)
    text = re.sub(r"\bTable 2\b", "@@MT2@@", text)
    text = text.replace("@@MT1@@", "Table 2")
    text = text.replace("@@MT2@@", "Table 1")
    return text


def swap_main_table_blocks(tables_section: str) -> str:
    """Renumber + physically reorder Table 1/2 blocks in the Tables section.
    Titles and content stay with their original block; only the numeral changes."""
    parts = re.split(r"(?=### Table \d\.)", tables_section)
    prefix = parts[0]
    tail = parts[1:]
    by_old = {}
    for p in tail:
        m = re.match(r"### Table (\d)\. (.*?)\n", p)
        old = int(m.group(1))
        title = m.group(2)
        rest = p[m.end():]
        new = MAIN_TBL_MAP[old]
        by_old[new] = f"### Table {new}. {title}\n" + rest
    return prefix + "".join(by_old[n] for n in sorted(by_old))


def split_si_into_blocks(si_text: str):
    parts = re.split(r"(?=^### Supplementary Table S\d+\.)", si_text, flags=re.MULTILINE)
    prefix = parts[0]
    rest = parts[1:]
    tbl_blocks = {}
    for p in rest:
        m = re.match(r"### Supplementary Table S(\d+)\.", p)
        tbl_blocks[int(m.group(1))] = p
    last_key = max(tbl_blocks)
    fig_legends = tbl_blocks[last_key]
    idx = fig_legends.find("\n## Supplementary figure legends")
    if idx != -1:
        tbl_blocks[last_key] = fig_legends[:idx]
        fig_legends_section = fig_legends[idx:]
    else:
        fig_legends_section = ""
    return prefix, tbl_blocks, fig_legends_section


def renumber_si_tables(si_text: str) -> tuple[str, str]:
    """Return (ordered table body without legends, legends section)."""
    prefix, tbl_blocks, fig_legends_section = split_si_into_blocks(si_text)
    renumbered = {}
    for old_n, block in tbl_blocks.items():
        new_n = TBL_MAP[old_n]
        new_block = re.sub(
            r"^### Supplementary Table S\d+\.",
            f"### Supplementary Table S{new_n}.",
            block,
            count=1,
            flags=re.MULTILINE,
        )
        renumbered[new_n] = new_block
    ordered = prefix + "".join(renumbered[n] for n in sorted(renumbered))
    return ordered, fig_legends_section


def renumber_si_fig_legends(legends: str) -> str:
    parts = re.split(r"(?=^- \*\*Supplementary Fig\. S\d+)", legends, flags=re.MULTILINE)
    header = parts[0]
    blocks = {}
    for p in parts[1:]:
        m = re.match(r"- \*\*Supplementary Fig\. S(\d+)", p)
        old = int(m.group(1))
        new = FIG_MAP[old]
        p2 = re.sub(
            r"\*\*Supplementary Fig\. S\d+",
            f"**Supplementary Fig. S{new}",
            p,
            count=1,
        )
        blocks[new] = p2
    ordered = "".join(blocks[n] for n in sorted(blocks))
    return header + ordered


def rewrite_manuscript():
    text = MS.read_text(encoding="utf-8")
    idx_tbl = text.find("\n## Tables\n")
    idx_si = text.find("\n## Supplementary information\n")
    body = text[:idx_tbl]
    tables = text[idx_tbl:idx_si]
    tail = text[idx_si:]
    # main-table swap: prose refs + block reorder/renumber
    body = remap_main_tables_in_body(body)
    tables = swap_main_table_blocks(tables)
    # supplementary renumber (single pass)
    body = remap_body_supplementary(body)
    tables = remap_body_supplementary(tables)
    tail = remap_body_supplementary(tail)
    MS.write_text(body + tables + tail, encoding="utf-8")


def rewrite_si():
    text = SI.read_text(encoding="utf-8")
    ordered_tbl, legends = renumber_si_tables(text)
    legends_new = renumber_si_fig_legends(legends)
    # Contents bullet-list mentions ranges — unchanged.
    final = ordered_tbl + legends_new
    SI.write_text(final, encoding="utf-8")


if __name__ == "__main__":
    rewrite_manuscript()
    rewrite_si()
    print("done")
