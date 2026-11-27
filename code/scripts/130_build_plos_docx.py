#!/usr/bin/env python
# =============================================================================
# 130_build_plos_docx.py — 按 PLOS ONE 格式要求重建投稿稿件
#   与 120（阅读版）的区别（全部来自官方 submission-guidelines）：
#     1. 图**不嵌入**正文；图注插在"首次引用该图的那一段"之后
#     2. 表格插在"首次引用它的那一段"之后
#     3. 章节顺序：Title page → Abstract → Introduction → Methods → Results →
#        Discussion → Declarations(无 Funding) → References → Supporting information
#     4. 双倍行距 + 连续行号 + 页码
#     5. 不输出内部附录（变更清单/待办）
#     6. 短标题（≤100 字符）与全标题（≤250）写在标题页
#   用法：python scripts/130_build_plos_docx.py [--out PATH]
# =============================================================================
from __future__ import annotations

import argparse
import re
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

ROOT = Path(__file__).resolve().parents[1]
MD = ROOT / "docs/07_manuscript_v2.md"
DEFAULT_OUT = ROOT / "submission/PLOS_ONE/01_Manuscript/Manuscript_PLOS_v2.docx"

TOKEN = re.compile(r"(\*\*.+?\*\*|\*[^*]+?\*|`[^`]+?`)")


def add_runs(par, text: str, size: float | None = None, bold: bool = False,
             italic: bool | None = None, colour: RGBColor | None = None) -> None:
    text = text.replace("\\*", "\u0001")
    for chunk in TOKEN.split(text):
        if not chunk:
            continue
        b, i, mono, body = bold, italic, False, chunk
        if chunk.startswith("**") and chunk.endswith("**") and len(chunk) > 4:
            body, b = chunk[2:-2], True
        elif chunk.startswith("*") and chunk.endswith("*") and len(chunk) > 2:
            body, i = chunk[1:-1], True
        elif chunk.startswith("`") and chunk.endswith("`") and len(chunk) > 2:
            body, mono = chunk[1:-1], True
        run = par.add_run(body.replace("\u0001", "*"))
        run.bold = b
        if i is not None:
            run.italic = i
        run.font.name = "Consolas" if mono else "Times New Roman"
        if size:
            run.font.size = Pt(size)
        if colour is not None:
            run.font.color.rgb = colour


def para(doc, text, size=12, bold=False, align=WD_ALIGN_PARAGRAPH.LEFT,
         space_after=6, spacing=2.0, italic=None):
    p = doc.add_paragraph()
    p.alignment = align
    pf = p.paragraph_format
    pf.line_spacing = spacing
    pf.space_after = Pt(space_after)
    add_runs(p, text, size=size, bold=bold, italic=italic)
    return p


def heading(doc, text, level=1):
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(12)
    p.paragraph_format.space_after = Pt(6)
    add_runs(p, text, size=13 if level == 1 else 12, bold=True)
    return p


def add_line_numbers(doc):
    sect = doc.sections[0]
    ln = OxmlElement("w:lnNumType")
    ln.set(qn("w:countBy"), "1")
    ln.set(qn("w:restart"), "continuous")
    ln.set(qn("w:distance"), "360")
    sect._sectPr.append(ln)


def add_page_numbers(doc):
    footer = doc.sections[0].footer
    p = footer.paragraphs[0]
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run()
    fld = run._element.makeelement(qn("w:fldSimple"), {qn("w:instr"): "PAGE"})
    run._element.append(fld)
    run.font.size = Pt(10)


def split_sections(md: str) -> dict[str, str]:
    parts = re.split(r"^## ", md, flags=re.M)
    out = {}
    for p in parts:
        lines = p.split("\n", 1)
        key = lines[0].strip()
        out[key] = lines[1] if len(lines) > 1 else ""
    return out


def parse_figures(legends: str) -> dict[int, str]:
    figs = {}
    for blk in re.split(r"\n\*\*Figure ", legends)[1:]:
        num = int(re.match(r"(\d+)", blk).group(1))
        body = re.sub(r"\s+", " ", blk.replace("\n", " ")).strip()
        m = re.match(r"(\d+)\s*\|\s*(.+?)\*\*\s*(.*)$", body)
        if m:
            title = m.group(2).strip().rstrip(".")
            legend = m.group(3).strip()
            figs[num] = f"Fig {num}. {title}. {legend}".strip()
    return figs


def parse_table(tables_md: str) -> tuple[str, list[list[str]], str]:
    lines = [l.strip() for l in tables_md.strip().splitlines() if l.strip()]
    title = re.sub(r"^\*\*|\*\*$", "", lines[0]).strip()
    rows = []
    note = ""
    for l in lines[1:]:
        if l.startswith("|"):
            cells = [c.strip() for c in l.strip("|").split("|")]
            if re.match(r"^[\s:|-]+$", "".join(cells)):
                continue
            rows.append(cells)
        elif l.startswith(">"):
            note = l.lstrip("> ").strip()
    return title, rows, note


def add_table_block(doc, title, rows, note):
    para(doc, title, size=11, bold=True, space_after=3, spacing=1.0)
    table = doc.add_table(rows=0, cols=len(rows[0]))
    table.style = "Table Grid"
    for r_i, row in enumerate(rows):
        cells = table.add_row().cells
        for c_i, txt in enumerate(row):
            cells[c_i].text = ""
            p = cells[c_i].paragraphs[0]
            p.paragraph_format.space_after = Pt(1)
            p.paragraph_format.line_spacing = 1.0
            add_runs(p, txt, size=8.5, bold=(r_i == 0))
    if note:
        para(doc, note, size=9, italic=True, space_after=8, spacing=1.0)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    ap.add_argument("--md", default=str(MD))
    args = ap.parse_args()

    md = Path(args.md).read_text(encoding="utf-8")
    sec = split_sections(md)
    figs = parse_figures(sec.get("Figure legends", ""))
    t_title, t_rows, t_note = parse_table(sec.get("Tables", ""))

    doc = Document()
    s = doc.sections[0]
    s.page_width, s.page_height = Cm(21.0), Cm(29.7)
    s.left_margin = s.right_margin = Cm(2.5)
    s.top_margin = s.bottom_margin = Cm(2.5)
    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(12)
    normal.element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
    add_line_numbers(doc)
    add_page_numbers(doc)

    # ---------- 标题页 ----------
    title_block = sec.get("Title", "")
    full = re.search(r"\*\*(.+?)\*\*", title_block, re.S).group(1).replace("\n", " ").strip()
    short = re.search(r"\*Running title\*:\s*(.+)", title_block).group(1).strip()
    para(doc, full, size=15, bold=True, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=12)
    para(doc, f"Short title: {short}", size=11, align=WD_ALIGN_PARAGRAPH.CENTER, space_after=24)

    authors_md = sec.get("Authors, affiliations, and corresponding author", "")
    for line in [l.strip() for l in authors_md.splitlines() if l.strip() and l.strip() != "---"]:
        is_meta = line.startswith("**") or re.match(r"^\d+\.", line)
        pr = doc.add_paragraph()
        pr.alignment = WD_ALIGN_PARAGRAPH.CENTER
        pr.paragraph_format.space_after = Pt(3)
        size = 11 if is_meta else 10
        for k, seg in enumerate(line.split("^")):
            if not seg:
                continue
            clean = seg.replace("\\*", "*")
            if k % 2 == 1:                      # ^...^ → 上标
                run = pr.add_run(clean)
                run.font.superscript = True
                run.font.size = Pt(size)
            else:
                add_runs(pr, clean, size=size)
    doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE)

    # ---------- 摘要 ----------
    heading(doc, "Abstract")
    abs_md = sec.get("Abstract", "").split("**Keywords**")[0]
    for blk in [b.strip() for b in abs_md.split("\n\n") if b.strip()]:
        para(doc, re.sub(r"\s+", " ", blk))

    # ---------- 正文章节（图注/表插在首次引用处）----------
    fig_done, table_done = set(), False
    cite_re = re.compile(r"Fig(?:ure)?\.?\s*(\d+)")

    def emit(text_block: str):
        nonlocal table_done
        for blk in [b.strip() for b in text_block.split("\n\n") if b.strip()]:
            if blk.startswith("### "):
                heading(doc, blk[4:].strip(), level=2)
                continue
            para(doc, re.sub(r"\s+", " ", blk))
            joined = re.sub(r"\s+", " ", blk)
            for m in cite_re.finditer(joined):
                n = int(m.group(1))
                if n in figs and n not in fig_done:
                    fig_done.add(n)
                    para(doc, figs[n], size=10, space_after=10)
            if (not table_done) and re.search(r"Table\s*1\b", joined):
                table_done = True
                add_table_block(doc, t_title, t_rows, t_note)

    for name in ("Introduction", "Methods", "Results", "Discussion"):
        heading(doc, name)
        emit(sec.get(name, ""))

    # ---------- Declarations（去掉 Funding：PLOS 要求只填系统字段）----------
    heading(doc, "Declarations")
    dec = sec.get("Declarations", "")
    for blk in [b.strip() for b in dec.split("\n\n") if b.strip()]:
        if re.match(r"^\*\*Funding", blk):
            continue
        para(doc, re.sub(r"\s+", " ", blk))

    # ---------- References ----------
    heading(doc, "References")
    refs = sec.get("References", "")
    for line in [l.strip() for l in refs.splitlines() if re.match(r"^\d+\.\s", l.strip())]:
        p = doc.add_paragraph()
        p.paragraph_format.left_indent = Cm(0.8)
        p.paragraph_format.first_line_indent = Cm(-0.8)
        p.paragraph_format.line_spacing = 1.5
        p.paragraph_format.space_after = Pt(2)
        add_runs(p, line, size=10)

    # ---------- Supporting information（PLOS 要求放在最后）----------
    heading(doc, "Supporting information")
    si = sec.get("Supporting information", "")
    for blk in [b.strip() for b in si.split("\n\n") if b.strip()]:
        para(doc, re.sub(r"\s+", " ", blk), size=10, space_after=6)

    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(out))
    print("已生成:", out)
    print("图注内联:", sorted(fig_done), "| 表内联:", table_done)
    print("章节顺序: Title page → Abstract → Introduction → Methods → Results → Discussion → Declarations → References → Supporting information")


if __name__ == "__main__":
    main()
