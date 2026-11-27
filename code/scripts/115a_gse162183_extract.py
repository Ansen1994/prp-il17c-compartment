# =============================================================================
# 115a_gse162183_extract.py
#   目的：GSE162183（银屑病全层皮肤 scRNA，3 例病变 + 3 例健康，24,234 细胞）
#         的矩阵是 基因 × 细胞 的稠密文本（约 20k × 24k），R 里整体读入要 3–4 GB。
#         这里只流式扫一遍：抽出一个"细胞类型标记基因面板"，同时算出每个细胞的
#         总 counts 与检出基因数。后续注释与 IL-17 定量在 R 里做。
#   输出：
#     results/tables/prp/GSE162183_panel_counts.tsv.gz   面板基因 × 细胞（原始 counts）
#     results/tables/prp/GSE162183_cellmeta.csv          细胞元数据（样本/疾病/文库大小）
# =============================================================================
import csv
import gzip
from pathlib import Path

import numpy as np

ROOT = Path("F:/deepseek harness data/工作台/projects/hs-bioinfo")
SRC = ROOT / "data/geo/GSE162183/GSE162183_Raw_gene_counts_matrix.tab.gz"
OUT_PANEL = ROOT / "results/tables/prp/GSE162183_panel_counts.tsv.gz"
OUT_META = ROOT / "results/tables/prp/GSE162183_cellmeta.csv"

PANEL = [
    # 角质形成细胞：基底层 / 棘层 / 颗粒层 / 增殖
    "KRT5", "KRT14", "KRT1", "KRT10", "KRT2", "KRT6A", "KRT16", "KRT17",
    "LOR", "FLG", "IVL", "SPRR1A", "SPRR2A", "TGM1", "DSC1", "CDSN",
    "KRTDAP", "DMKN", "SBSN", "MKI67", "TOP2A",
    # T 细胞 / NK
    "CD3D", "CD3E", "CD2", "CD8A", "CD4", "IL7R", "TRAC", "CCL5", "NKG7", "GZMB",
    # B / 浆细胞
    "CD79A", "MS4A1", "MZB1", "JCHAIN", "IGHG1",
    # 髓系
    "LYZ", "CD68", "CD163", "ITGAX", "FCGR3A", "S100A8", "S100A9", "CD1C", "CLEC9A",
    "LAMP3", "HLA-DRA", "TPSAB1", "CPA3", "KIT",
    # 成纤维 / 内皮 / 周细胞 / 黑素细胞 / 施万
    "COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA", "FAP",
    "PECAM1", "VWF", "CDH5", "ACTA2", "RGS5", "PMEL", "TYRP1", "MLANA", "SOX10", "S100B",
    # 目标基因 + 通路
    "IL17A", "IL17C", "IL17F", "IL17RE", "IL17RA", "IL17RC",
    "CCL20", "DEFB4A", "S100A7", "IL36A", "IL36G", "IL36RN", "IL37", "TNF",
    "IL23A", "IL12B",
]
PANEL = list(dict.fromkeys(PANEL))


def main() -> None:
    with gzip.open(SRC, "rt", encoding="utf-8", errors="replace") as f:
        header = f.readline().rstrip("\n").split("\t")
        cells = header[1:]
        n_cells = len(cells)
        print("细胞数:", n_cells)

        totals = np.zeros(n_cells, dtype=np.int64)
        ngenes = np.zeros(n_cells, dtype=np.int32)
        panel_rows = {}
        panel_seen = set()
        n_row = 0
        for line in f:
            p = line.rstrip("\n").split("\t")
            gene = p[0]
            n_row += 1
            # 面板外基因只需要总量与检出数
            vals = None
            if gene in PANEL and gene not in panel_seen:
                vals = np.array([int(x) if x else 0 for x in p[1:]], dtype=np.int32)
                totals += vals
                ngenes += (vals > 0).astype(np.int32)
                panel_rows[gene] = vals
                panel_seen.add(gene)
                continue
            # 非面板基因：逐值累加（避免构造整行数组的内存峰值）
            row = np.array([int(x) if x else 0 for x in p[1:]], dtype=np.int32)
            totals += row
            ngenes += (row > 0).astype(np.int32)

    print("基因行数:", n_row, " 命中的面板基因:", len(panel_rows))

    # 元数据：细胞名形如 Psor1_10x_ACGT...
    meta = []
    for c in cells:
        parts = c.split("_")
        sample = parts[0]
        disease = "Psoriasis" if sample.lower().startswith("psor") else "Control"
        meta.append((c, sample, disease))
    with OUT_META.open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["cell", "sample", "disease", "total_counts", "n_genes"])
        for (c, s, d), t, g in zip(meta, totals, ngenes):
            w.writerow([c, s, d, int(t), int(g)])

    order = [g for g in PANEL if g in panel_rows]
    with gzip.open(OUT_PANEL, "wt", encoding="utf-8", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["gene"] + cells)
        for g in order:
            w.writerow([g] + panel_rows[g].tolist())
    print("面板基因写入:", len(order))
    print("缺失的面板基因:", [g for g in PANEL if g not in panel_rows])
    print("写出:", OUT_PANEL.name, OUT_META.name)


if __name__ == "__main__":
    main()
