#!/usr/bin/env python
# =============================================================================
# 120_build_manuscript_docx.py — 由 Markdown 单一来源生成投稿预览版 Word
#   设计原则：**md 是唯一真源**；改稿只改 md，然后重跑本脚本 → 新的 docx
#   用法：
#     python scripts/120_build_manuscript_docx.py
#     python scripts/120_build_manuscript_docx.py --md docs/07_manuscript_v2.md \
#            --out docs/build/Manuscript_v2.2.docx
#   生成内容：标题页 → 摘要 → 引言 → 方法 → 结果 → 讨论 → 图（图 + 图注）→
#             参考文献 → 附录（内部备注：变更清单/待办）
# =============================================================================
from __future__ import annotations

import argparse
import re
from pathlib import Path

from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.table import WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH, WD_BREAK
from docx.oxml.ns import qn
from docx.shared import Cm, Pt, RGBColor

ROOT = Path(__file__).resolve().parents[1]
FIGDIR = ROOT / "results/figures/prp_nature"
DEFAULT_MD = ROOT / "docs/07_manuscript_v2.md"
DEFAULT_OUT = ROOT / "docs/build/Manuscript_v2.2.docx"

MONO = "Consolas"
BODY_FONT = "Times New Roman"
CJK_FONT = "宋体"


# ----------------------------------------------------------------------------
# 行内格式：**bold** / *italic* / `code`，支持 \* 转义
# ----------------------------------------------------------------------------
TOKEN = re.compile(r"(\*\*.+?\*\*|\*[^*]+?\*|`[^`]+?`)")


UNI = re.compile(r"\\u([0-9a-fA-F]{4})")


def unescape_uni(text: str) -> str:
    """把 md 里残留的 \\uXXXX 还原成真实字符（ρ、μ、≥ 等）。"""
    return UNI.sub(lambda m: chr(int(m.group(1), 16)), text)


def add_runs(par, text: str, size: float | None = None, base_bold: bool = False,
             colour: RGBColor | None = None, italic: bool | None = None) -> None:
    text = unescape_uni(text).replace("\\*", "\u0001").replace("\u0001\u0001", "\u0001")
    text = re.sub(r"[ \t]{2,}", " ", text)
    for chunk in TOKEN.split(text):
        if not chunk:
            continue
        bold, ital, mono = base_bold, italic, False
        body = chunk
        if chunk.startswith("**") and chunk.endswith("**") and len(chunk) > 4:
            body, bold = chunk[2:-2], True
        elif chunk.startswith("*") and chunk.endswith("*") and len(chunk) > 2:
            body, ital = chunk[1:-1], True
        elif chunk.startswith("`") and chunk.endswith("`") and len(chunk) > 2:
            body, mono = chunk[1:-1], True
        body = body.replace("\u0001", "*")
        run = par.add_run(body)
        run.bold = bold
        if ital is not None:
            run.italic = ital
        if mono:
            run.font.name = MONO
            run._element.rPr.rFonts.set(qn("w:eastAsia"), MONO)
        if size:
            run.font.size = Pt(size)
        if colour is not None:
            run.font.color.rgb = colour


# ----------------------------------------------------------------------------
# 文档骨架
# ----------------------------------------------------------------------------
def new_document() -> Document:
    doc = Document()
    sec = doc.sections[0]
    sec.page_width, sec.page_height = Cm(21.0), Cm(29.7)
    for attr in ("left_margin", "right_margin"):
        setattr(sec, attr, Cm(2.2))
    sec.top_margin, sec.bottom_margin = Cm(2.2), Cm(2.0)

    normal = doc.styles["Normal"]
    normal.font.name = BODY_FONT
    normal.font.size = Pt(11)
    normal.element.rPr.rFonts.set(qn("w:eastAsia"), CJK_FONT)
    pf = normal.paragraph_format
    pf.line_spacing = 1.15
    pf.space_after = Pt(4)
    pf.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY

    for name, size, before, after in (("Heading 1", 14, 14, 6), ("Heading 2", 12, 10, 4)):
        st = doc.styles[name]
        st.font.name = BODY_FONT
        st.font.size = Pt(size)
        st.font.bold = True
        st.font.color.rgb = RGBColor(0, 0, 0)
        st.element.rPr.rFonts.set(qn("w:eastAsia"), CJK_FONT)
        st.paragraph_format.space_before = Pt(before)
        st.paragraph_format.space_after = Pt(after)
        st.paragraph_format.keep_with_next = True
    return doc


def add_page_number_footer(doc: Document) -> None:
    footer = doc.sections[0].footer
    par = footer.paragraphs[0]
    par.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = par.add_run()
    for instr in ("PAGE",):
        fld = run._element.makeelement(qn("w:fldSimple"), {qn("w:instr"): instr})
        run._element.append(fld)
    par.runs[0].font.size = Pt(9)


# ----------------------------------------------------------------------------
# Markdown → 文档块
# ----------------------------------------------------------------------------
def is_table_start(lines: list[str], i: int) -> bool:
    return (lines[i].lstrip().startswith("|") and i + 1 < len(lines)
            and re.match(r"^\s*\|[\s:|-]+\|\s*$", lines[i + 1]) is not None)


def add_table(doc: Document, rows: list[list[str]]) -> None:
    if not rows:
        return
    ncol = max(len(r) for r in rows)
    table = doc.add_table(rows=0, cols=ncol)
    table.style = "Table Grid"
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    table.autofit = True
    for r_i, row in enumerate(rows):
        cells = table.add_row().cells
        for c_i in range(ncol):
            txt = row[c_i] if c_i < len(row) else ""
            cells[c_i].text = ""
            par = cells[c_i].paragraphs[0]
            par.paragraph_format.space_after = Pt(1)
            par.paragraph_format.line_spacing = 1.0
            add_runs(par, txt, size=8.5, base_bold=(r_i == 0))
    doc.add_paragraph()


def figure_file(n: int) -> Path | None:
    hits = sorted(FIGDIR.glob(f"Fig{n}_*.png"))
    return hits[0] if hits else None


def add_figure_page(doc: Document, n: int, caption_lines: list[str], new_page: bool = True) -> None:
    img = figure_file(n)
    if new_page:
        doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE)
    if img is not None:
        # 宽高双约束：宽 <= 16.2 cm，高 <= 17 cm，保证图注能与图同页
        try:
            from PIL import Image as _Img
            w_px, h_px = _Img.open(str(img)).size
            max_w, max_h = Cm(16.2), Cm(15.0)
            scale = min(max_w / w_px, max_h / h_px)
            pic_w = int(w_px * scale)
        except Exception:
            pic_w = Cm(16.2)
        par = doc.add_paragraph()
        par.alignment = WD_ALIGN_PARAGRAPH.CENTER
        par.paragraph_format.space_after = Pt(6)
        par.add_run().add_picture(str(img), width=pic_w)
    else:
        warn = doc.add_paragraph()
        add_runs(warn, f"[缺少图文件 Fig{n}_*.png]", italic=True, colour=RGBColor(0xC0, 0, 0))
    # 图注按整段渲染：跨行的 **粗体** 必须先合并，否则星号会露出来
    par = doc.add_paragraph()
    par.paragraph_format.space_after = Pt(3)
    par.paragraph_format.line_spacing = 1.05
    par.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    add_runs(par, " ".join(x.strip() for x in caption_lines), size=9)


def split_extras(lines: list[str]) -> tuple[list[str], list[list[str]]]:
    """把「变更清单」与「待办」两节从正文剥离，返回 (正文, 附录块列表)。"""
    body, extras = [], []
    i, n = 0, len(lines)
    while i < n:
        if lines[i].startswith("## ") and (lines[i][3:].strip() == "待办"
                                           or lines[i][3:].strip().startswith("变更清单")):
            j = i + 1
            block = []
            while j < n and not lines[j].startswith("## "):
                block.append(lines[j])
                j += 1
            extras.append(block)
            i = j
            continue
        body.append(lines[i])
        i += 1
    return body, extras


def build(md_path: Path, out_path: Path, appendix: bool = True) -> Path:
    all_lines = md_path.read_text(encoding="utf-8").splitlines()
    lines, extras = split_extras(all_lines)
    n = len(lines)
    doc = new_document()
    add_page_number_footer(doc)

    i = 0
    # ---------- 标题页 ----------
    doc_version = next((l[2:].strip() for l in lines if l.startswith("# ")), "Manuscript")
    meta = [l[2:].strip() for l in lines if l.startswith("> ")]
    # 论文标题与 running title 取自 "## Title" 段
    title_lines: list[str] = []
    if any(l.strip() == "## Title" for l in lines):
        k = next(idx for idx, l in enumerate(lines) if l.strip() == "## Title") + 1
        while k < len(lines) and not lines[k].startswith("## "):
            if lines[k].strip() and lines[k].strip() != "---":
                title_lines.append(lines[k].strip())
            k += 1
    # 作者与单位段（若 md 中存在）
    author_lines: list[str] = []
    if any(l.startswith("## Authors") for l in lines):
        k = next(idx for idx, l in enumerate(lines) if l.startswith("## Authors")) + 1
        while k < len(lines) and not lines[k].startswith("## "):
            if lines[k].strip() and lines[k].strip() != "---":
                author_lines.append(lines[k].strip())
            k += 1

    paper_title, running = "", ""
    buf = []
    for tl in title_lines:
        if tl.lower().startswith("*running title*"):
            running = re.sub(r"^\*[^*]+\*:\s*", "", tl)
            continue
        buf.append(tl)
    paper_title = " ".join(buf).replace("**", "")

    par = doc.add_paragraph()
    par.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    add_runs(par, f"内部版本：{doc_version}", size=8, colour=RGBColor(0x80, 0x80, 0x80))

    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.paragraph_format.space_before = Pt(90)
    p.paragraph_format.space_after = Pt(10)
    p.paragraph_format.line_spacing = 1.3
    add_runs(p, paper_title, size=17, base_bold=True)

    if running:
        par = doc.add_paragraph()
        par.alignment = WD_ALIGN_PARAGRAPH.CENTER
        par.paragraph_format.space_after = Pt(40)
        add_runs(par, "Running title: " + running, size=11, italic=True)

    # 正文字数与摘要词数
    def _wc(text: str) -> int:
        return len(re.findall(r"[A-Za-z0-9][A-Za-z0-9'’\-]*", text))

    body_txt, cur = [], ""
    for l in lines:
        if l.startswith("## "):
            cur = l[3:].strip()
        if cur in ("Introduction", "Methods", "Results", "Discussion"):
            if not l.startswith(("|", "#", ">", "```")):
                body_txt.append(l)
    main_words = _wc(" ".join(body_txt))
    abs_txt, in_abs = [], False
    for l in lines:
        if l.startswith("## ") and "Abstract" in l:
            in_abs = True
            continue
        if in_abs and l.startswith("## "):
            break
        if in_abs:
            abs_txt.append(l)
    abs_words = _wc(" ".join(abs_txt))

    for al in author_lines:
        par = doc.add_paragraph()
        par.alignment = WD_ALIGN_PARAGRAPH.CENTER
        par.paragraph_format.space_after = Pt(2)
        size = 10.5 if al.startswith("**") or al[0].isdigit() else 9.5
        # ^...^ 渲染为上标（作者序号）
        for k, seg in enumerate(al.split("^")):
            if not seg:
                continue
            clean = seg.replace("\\*", "*")
            if k % 2 == 1:
                run = par.add_run(clean)
                run.font.superscript = True
                run.font.size = Pt(size)
            else:
                add_runs(par, clean, size=size)

    par = doc.add_paragraph()
    par.alignment = WD_ALIGN_PARAGRAPH.CENTER
    par.paragraph_format.space_before = Pt(14)
    par.paragraph_format.space_after = Pt(3)
    add_runs(par, f"正文约 {main_words:,} 词；摘要约 {abs_words} 词（自动统计）", size=9,
             colour=RGBColor(0x80, 0x80, 0x80))

    # 标题页结束，另起一页进入正文
    doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE)

    in_figures = False
    in_code = False
    fig_count = 0
    appendix_mode = False
    code_buf: list[str] = []

    def flush_code():
        nonlocal code_buf
        if not code_buf:
            return
        par = doc.add_paragraph()
        par.paragraph_format.left_indent = Cm(0.4)
        par.paragraph_format.space_after = Pt(6)
        run = par.add_run("\n".join(code_buf))
        run.font.name = MONO
        run._element.rPr.rFonts.set(qn("w:eastAsia"), MONO)
        run.font.size = Pt(8.5)
        code_buf = []

    while i < n:
        raw = lines[i]
        line = raw.rstrip()

        # 代码块
        if line.startswith("```"):
            in_code = not in_code
            i += 1
            if not in_code:
                flush_code()
            continue
        if in_code:
            code_buf.append(line)
            i += 1
            continue

        # 分隔线 / 空行
        if line.strip() in ("---", "***"):
            i += 1
            continue
        if not line.strip():
            i += 1
            continue

        # 标题
        if line.startswith("## "):
            head = line[3:].strip()
            if head.startswith("Authors"):
                i += 1
                while i < len(lines) and not lines[i].startswith("## "):
                    i += 1
                continue
            if head == "Title":
                i += 1
                while i < len(lines) and not lines[i].startswith("## "):
                    i += 1
                continue
            if head == "Tables":
                doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE)
                doc.add_heading(head, level=1)
                i += 1
                continue
            if head == "Figure legends":
                in_figures = True
                doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE)
                doc.add_heading("Figures", level=1)
                i += 1
                continue
            in_figures = False
            if head in ("待办",) or head.startswith("变更清单"):
                appendix_mode = True
                i += 1
                continue
            # References 之后是新章节，恢复正文
            doc.add_heading(head, level=1)
            i += 1
            continue
        if line.startswith("### "):
            doc.add_heading(line[4:].strip(), level=2)
            i += 1
            continue
        if line.startswith("# "):
            i += 1
            continue

        # 表格
        if is_table_start(lines, i):
            rows = []
            while i < n and lines[i].lstrip().startswith("|"):
                cells = [c.strip() for c in lines[i].strip().strip("|").split("|")]
                if not re.match(r"^[\s:|-]+$", "".join(cells)):
                    rows.append(cells)
                i += 1
            add_table(doc, rows)
            continue

        # 图：图注标题行 **Figure N | ...**
        if in_figures and line.startswith("**Figure"):
            m = re.match(r"\*\*Figure\s+(\d+)\s*\|", line)
            if m:
                num = int(m.group(1))
                cap = [line]
                i += 1
                while i < n and lines[i].strip() and not lines[i].startswith("**Figure") \
                        and not lines[i].startswith("## "):
                    cap.append(lines[i].strip())
                    i += 1
                fig_count += 1
                add_figure_page(doc, num, cap, new_page=(fig_count > 1))
                continue

        # 编号参考文献
        m = re.match(r"^(\d+)\.\s+(.*)$", line)
        if m and not in_figures:
            par = doc.add_paragraph()
            par.paragraph_format.left_indent = Cm(0.8)
            par.paragraph_format.first_line_indent = Cm(-0.8)
            par.paragraph_format.space_after = Pt(2)
            par.alignment = WD_ALIGN_PARAGRAPH.LEFT
            add_runs(par, f"{m.group(1)}. {m.group(2)}", size=9.5)
            i += 1
            continue

        # 列表
        m = re.match(r"^[-*]\s+(.*)$", line)
        if m:
            par = doc.add_paragraph(style="List Bullet")
            par.paragraph_format.space_after = Pt(2)
            add_runs(par, m.group(1), size=9.5 if appendix_mode else None)
            i += 1
            continue

        # 引用块（元信息）
        if line.startswith("> "):
            par = doc.add_paragraph()
            par.paragraph_format.left_indent = Cm(0.6)
            add_runs(par, line[2:], size=9, colour=RGBColor(0x59, 0x59, 0x59), italic=True)
            i += 1
            continue

        # 普通段落（合并连续非空行）
        buf = [line]
        i += 1
        while i < n and lines[i].strip() and not lines[i].startswith(("#", "|", "```", "> ")) \
                and not re.match(r"^[-*]\s+", lines[i]) and not lines[i].strip() == "---" \
                and not re.match(r"^\d+\.\s+", lines[i]) \
                and not (in_figures and lines[i].startswith("**Figure")):
            buf.append(lines[i].strip())
            i += 1
        par = doc.add_paragraph()
        add_runs(par, " ".join(buf))

    # ---------- 附录：内部备注 ----------
    if extras and appendix:
        doc.add_paragraph().add_run().add_break(WD_BREAK.PAGE)
        doc.add_heading("附录：内部备注（不属于投稿正文）", level=1)
        for m in meta:
            par = doc.add_paragraph()
            par.paragraph_format.space_after = Pt(1)
            add_runs(par, m.replace("`", ""), size=8.5, colour=RGBColor(0x59, 0x59, 0x59))
        for block in extras:
            j = 0
            while j < len(block):
                bl = block[j].rstrip()
                if not bl.strip() or bl.strip() == "---":
                    j += 1
                    continue
                if is_table_start(block, j):
                    rows = []
                    while j < len(block) and block[j].lstrip().startswith("|"):
                        cells = [c.strip() for c in block[j].strip().strip("|").split("|")]
                        if not re.match(r"^[\s:|-]+$", "".join(cells)):
                            rows.append(cells)
                        j += 1
                    add_table(doc, rows)
                    continue
                m = re.match(r"^[-*]\s+(.*)$", bl)
                if m:
                    item = m.group(1)
                    item = re.sub(r"^\[ \]\s*", "\u2610 ", item)
                    item = re.sub(r"^\[x\]\s*", "\u2611 ", item, flags=re.I)
                    par = doc.add_paragraph(style="List Bullet")
                    par.paragraph_format.space_after = Pt(2)
                    add_runs(par, item, size=9.5)
                    j += 1
                    continue
                par = doc.add_paragraph()
                add_runs(par, bl, size=9.5)
                j += 1

    out_path.parent.mkdir(parents=True, exist_ok=True)
    doc.save(str(out_path))
    return out_path


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--md", default=str(DEFAULT_MD))
    ap.add_argument("--out", default=str(DEFAULT_OUT))
    ap.add_argument("--no-appendix", action="store_true", help="生成投稿版（不含内部备注附录）")
    args = ap.parse_args()
    out = build(Path(args.md), Path(args.out), appendix=not args.no_appendix)
    print("已生成:", out)
    print("大小: %.1f KB" % (out.stat().st_size / 1024))


if __name__ == "__main__":
    main()
