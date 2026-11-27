# =============================================================================
# 113_supp_append_sheets.py
#   背景：submission/supplementary/Supplementary_Tables.xlsx 的每个 sheet rels 都
#         引用了不存在的 drawing1.xml / printerSettings / vmlDrawing，
#         导致 openpyxl 正常打开时报 KeyError: 'xl/drawings/drawing1.xml'
#   做法：(1) 备份原件；(2) 重建包，剔除指向缺失部件的 Relationship 与对应元素；
#         (3) 用 openpyxl 打开验证；(4) 追加 S6 / S7 两张表并保存
#   用法：python scripts/113_supp_append_sheets.py
# =============================================================================
import os
import shutil
import zipfile
from pathlib import Path

from lxml import etree

ROOT = Path("F:/deepseek harness data/工作台/projects/hs-bioinfo")
XLSX = ROOT / "submission/supplementary/Supplementary_Tables.xlsx"
BAK = ROOT / "submission/supplementary/Supplementary_Tables.orig.bak.xlsx"

NS_REL = "http://schemas.openxmlformats.org/package/2006/relationships"
NS_MAIN = "http://schemas.openxmlformats.org/spreadsheetml/2006/main"
DROP_ELEMS = {"drawing", "legacyDrawing", "legacyDrawingHF", "picture", "oleObjects"}


def repair(src: Path, dst: Path) -> None:
    with zipfile.ZipFile(src) as zin:
        names = set(zin.namelist())
        with zipfile.ZipFile(dst, "w", zipfile.ZIP_DEFLATED) as zout:
            for item in zin.infolist():
                data = zin.read(item.filename)
                if item.filename.endswith(".rels"):
                    root = etree.fromstring(data)
                    dropped = 0
                    for rel in list(root):
                        target = rel.get("Target", "")
                        # 相对路径解析到包内绝对路径
                        base = os.path.dirname(os.path.dirname(item.filename))
                        if target.startswith("/"):
                            resolved = target.lstrip("/")
                        else:
                            resolved = os.path.normpath(os.path.join(base, target)).replace("\\", "/")
                        if rel.get("TargetMode") == "External":
                            continue
                        if resolved not in names:
                            root.remove(rel)
                            dropped += 1
                    if dropped:
                        data = etree.tostring(root, xml_declaration=True,
                                              encoding="UTF-8", standalone=True)
                elif item.filename.startswith("xl/worksheets/sheet") and item.filename.endswith(".xml"):
                    root = etree.fromstring(data)
                    changed = False
                    for tag in DROP_ELEMS:
                        for el in root.iter("{%s}%s" % (NS_MAIN, tag)):
                            el.getparent().remove(el)
                            changed = True
                    if changed:
                        data = etree.tostring(root, xml_declaration=True,
                                              encoding="UTF-8", standalone=True)
                zout.writestr(item, data)


def main() -> None:
    if not BAK.exists():
        shutil.copy2(XLSX, BAK)
        print("已备份原件 ->", BAK.name)
    import openpyxl
    from openpyxl.styles import Alignment, Font

    # 若文件本身已能正常打开（上一轮已修好），跳过修复步骤
    try:
        wb = openpyxl.load_workbook(XLSX)
        print("文件结构正常，跳过修复")
    except Exception as exc:  # noqa: BLE001
        print("检测到包结构缺陷，开始修复:", type(exc).__name__)
        tmp = XLSX.with_suffix(".repaired.xlsx")
        repair(XLSX, tmp)
        wb = openpyxl.load_workbook(tmp)
        wb.save(XLSX)
        tmp.unlink()
    print("修复后 sheet 数:", len(wb.sheetnames), wb.sheetnames)

    def add_csv(path: Path, title: str, note_row: str | None = None) -> None:
        if title in wb.sheetnames:
            del wb[title]
        ws = wb.create_sheet(title)
        rows = path.read_text(encoding="utf-8-sig").strip().splitlines()
        reader = __import__("csv").reader(rows)
        for r, row in enumerate(reader, start=1):
            ws.append(row)
            if r == 1:
                for c in ws[r]:
                    c.font = Font(bold=True)
                    c.alignment = Alignment(wrap_text=False, vertical="center")
        ws.freeze_panes = "A2"
        for i, width in enumerate(
            [max(10, min(38, max(len(str(x)) for x in col) + 2))
             for col in zip(*[[c.value for c in row] for row in ws.iter_rows()])], start=1):
            ws.column_dimensions[openpyxl.utils.get_column_letter(i)].width = width
        print("  追加", title, "->", ws.max_row - 1, "行")

    add_csv(ROOT / "results/tables/prp/il17_family_compartment.csv", "S6_IL17_family_compartment")
    add_csv(ROOT / "results/tables/prp/spatial_compartment_class.csv", "S4d_spatial_class")
    add_csv(ROOT / "results/tables/prp/spatial_psoriasis_compartment_auc.csv",
            "S7_spatial_compartment_auc")
    add_csv(ROOT / "results/tables/prp/ligand_compartment_gaps.csv", "S8a_ligand_gaps")
    add_csv(ROOT / "results/tables/prp/ligand_selectivity_test.csv", "S8b_ligand_selectivity")
    add_csv(ROOT / "results/tables/prp/composition_adjustment_summary.csv",
            "S9_composition_adjustment")
    add_csv(ROOT / "results/tables/prp/endotype_groups.csv", "S10a_endotype_groups")
    add_csv(ROOT / "results/tables/prp/endotype_programs.csv", "S10b_endotype_programs")
    add_csv(ROOT / "results/tables/prp/endotype_genes.csv", "S10c_endotype_genes")
    add_csv(ROOT / "results/tables/prp/endotype_hallmark_gsea.csv", "S10d_endotype_gsea")
    add_csv(ROOT / "results/tables/prp/endotype_tf_regulon.csv", "S10e_endotype_tf")
    add_csv(ROOT / "results/tables/prp/endotype_replication.csv", "S10f_endotype_replication")
    add_csv(ROOT / "results/tables/prp/coverage_model.csv", "S11a_coverage_model")
    add_csv(ROOT / "results/tables/prp/coverage_ligand_abs.csv", "S11b_coverage_ligand_abs")

    # README 里补一行说明（若存在 S0_README 则追加）
    if "S0_README" in wb.sheetnames:
        ws = wb["S0_README"]
        last = ws.max_row + 2
        ws.cell(row=last, column=1,
                value="S6 = IL-17 family x compartment (limma, PRP vs control, baseline); "
                      "S7 = compartment AUC in GSE206391 Visium (psoriasis / lichen planus / "
                      "atopic dermatitis) plus single genes")

    wb.save(XLSX)
    if Path(str(XLSX).replace(".xlsx", ".repaired.xlsx")).exists():
        Path(str(XLSX).replace(".xlsx", ".repaired.xlsx")).unlink()
    print("已保存:", XLSX.name)

    # 验证
    wb2 = openpyxl.load_workbook(XLSX)
    print("最终 sheet 数:", len(wb2.sheetnames))
    for nm in wb2.sheetnames:
        print("  ", nm, wb2[nm].max_row, "行 x", wb2[nm].max_column, "列")


if __name__ == "__main__":
    main()
