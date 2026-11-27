# =============================================================================
# 115b_gse162183_cellorigin.R — 银屑病全层皮肤 scRNA：IL-17C 到底由哪些细胞产生
#   数据：GSE162183（3 例银屑病病变 + 3 例健康全层皮肤，10x，24,234 细胞）
#   做法：
#     1) 只读标记基因面板（81 基因，由 115a 抽出）+ 每细胞文库大小
#     2) log1p(CPM) 归一化，逐基因 z 标准化，按标记集均值打分指派细胞类型
#        （argmax 且与次高者差 > 0.25，否则判为 Ambiguous）
#     3) 统计各细胞类型中 IL17C / IL17A / IL17F 的检出率与平均表达，按疾病分层
#   判读规则预先固定：检出 = 该细胞内 counts > 0；比较用 Fisher 精确检验
# =============================================================================
source("R/utils.R"); source("R/theme_nature.R")
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr) })
out <- "results/tables/prp"; fig <- "results/figures/prp"; ensure_dir(out); ensure_dir(fig)

# ---------------- 1. 读入 ----------------
panel <- as.matrix(utils::read.delim(gzfile(file.path(out, "GSE162183_panel_counts.tsv.gz")),
                                    check.names = FALSE, row.names = 1))
meta <- utils::read.csv(file.path(out, "GSE162183_cellmeta.csv"), stringsAsFactors = FALSE)
stopifnot(identical(colnames(panel), meta$cell))
cat("面板:", nrow(panel), "基因 ×", ncol(panel), "细胞\n")
print(table(meta$disease, meta$sample))

# ---------------- 2. 归一化与 QC ----------------
qc <- meta$n_genes >= 200 & meta$total_counts >= 500
cat(sprintf("QC：保留 %d / %d 细胞（n_genes>=200 且 total>=500）\n", sum(qc), length(qc)))
panel <- panel[, qc, drop = FALSE]; meta <- meta[qc, , drop = FALSE]

cpm <- sweep(panel, 2, pmax(meta$total_counts, 1), "/") * 1e6
expr <- log1p(cpm)

zrow <- function(m) t(apply(m, 1, function(x) {
  s <- stats::sd(x); if (!is.finite(s) || s == 0) rep(0, length(x)) else (x - mean(x)) / s
}))
z <- zrow(expr); colnames(z) <- colnames(expr)

# ---------------- 3. 细胞类型指派 ----------------
markers <- list(
  KC_basal      = c("KRT5", "KRT14"),
  KC_spinous    = c("KRT1", "KRT10", "KRT2"),
  KC_stress     = c("KRT6A", "KRT16", "KRT17"),
  KC_granular   = c("LOR", "FLG", "IVL", "TGM1", "CDSN", "KRTDAP", "DMKN", "SBSN"),
  KC_cycling    = c("MKI67", "TOP2A"),
  T_cell        = c("CD3D", "CD3E", "CD2", "CD4", "CD8A", "IL7R", "CCL5", "NKG7", "GZMB"),
  B_plasma      = c("CD79A", "MS4A1", "MZB1", "JCHAIN"),
  Myeloid       = c("LYZ", "CD68", "CD163", "ITGAX", "S100A8", "S100A9", "FCGR3A"),
  DC            = c("CD1C", "CLEC9A", "LAMP3", "HLA-DRA"),
  Mast          = c("TPSAB1", "CPA3", "KIT"),
  Fibroblast    = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA", "FAP"),
  Endothelial   = c("PECAM1", "VWF", "CDH5"),
  Pericyte_SMC  = c("ACTA2", "RGS5"),
  Melanocyte    = c("PMEL", "TYRP1", "MLANA", "SOX10", "S100B")
)
score <- sapply(markers, function(gs) {
  g <- intersect(gs, rownames(z))
  if (length(g) < 2) return(rep(NA_real_, ncol(z)))
  colMeans(z[g, , drop = FALSE])
})
best <- colnames(score)[max.col(score, ties.method = "first")]
second <- apply(score, 1, function(v) sort(v, decreasing = TRUE)[2])
margin <- apply(score, 1, max) - second
meta$celltype <- ifelse(margin > 0.25, best, "Ambiguous")
cat("\n细胞类型分布：\n"); print(sort(table(meta$celltype), decreasing = TRUE))
cat("\n按疾病：\n"); print(table(meta$celltype, meta$disease))

# ---------------- 4. IL-17 配体在各细胞类型中的表达 ----------------
lig <- intersect(c("IL17A", "IL17C", "IL17F", "IL17RE", "CCL20", "DEFB4A", "IL36G", "IL36A"),
                 rownames(panel))
res <- list()
for (g in lig) {
  for (ct in unique(meta$celltype)) {
    for (dz in c("Psoriasis", "Control")) {
      k <- meta$celltype == ct & meta$disease == dz
      if (sum(k) < 10) next
      res[[length(res) + 1]] <- data.frame(
        gene = g, celltype = ct, disease = dz, n_cells = sum(k),
        pct_detected = 100 * mean(panel[g, k] > 0),
        mean_log = mean(expr[g, k]), mean_cpm = mean(cpm[g, k]),
        stringsAsFactors = FALSE)
    }
  }
}
res <- do.call(rbind, res)
utils::write.csv(res, file.path(out, "GSE162183_ligand_by_celltype.csv"), row.names = FALSE)

# 全细胞汇总（哪个细胞类型贡献了最多的 IL17C+ 细胞）
pos <- meta
pos$IL17C_pos <- panel["IL17C", ] > 0
pos$IL17A_pos <- panel["IL17A", ] > 0
pos$IL17F_pos <- panel["IL17F", ] > 0
summ <- pos %>%
  group_by(celltype, disease) %>%
  summarise(n = n(),
            IL17C_pct = 100 * mean(IL17C_pos),
            IL17A_pct = 100 * mean(IL17A_pos),
            IL17F_pct = 100 * mean(IL17F_pos),
            .groups = "drop")
utils::write.csv(summ, file.path(out, "GSE162183_il17_detection_summary.csv"), row.names = FALSE)

cat("\n=== IL17C 检出率（% 细胞，按细胞类型 × 疾病）===\n")
w <- summ %>% select(celltype, disease, n, IL17C_pct) %>%
  pivot_wider(names_from = disease, values_from = IL17C_pct)
print(as.data.frame(w[order(-w$Psoriasis), ]), row.names = FALSE, digits = 2)

# 份额：IL17C+ 细胞里各类型占比（银屑病）
shares <- pos %>% filter(disease == "Psoriasis", IL17C_pos) %>%
  count(celltype, name = "n_IL17C_pos") %>%
  mutate(pct_of_IL17C_pos = 100 * n_IL17C_pos / sum(n_IL17C_pos)) %>%
  arrange(-n_IL17C_pos)
cat("\n=== 银屑病 IL17C+ 细胞的类型构成 ===\n")
print(as.data.frame(shares), row.names = FALSE, digits = 2)
utils::write.csv(shares, file.path(out, "GSE162183_il17c_pos_composition.csv"), row.names = FALSE)

# 角质形成细胞亚群里 IL17C 检出：银屑病 vs 健康（Fisher）
kc <- pos %>% filter(grepl("^KC_", celltype))
kct <- do.call(rbind, lapply(split(kc, kc$celltype), function(d) {
  a <- sum(d$IL17C_pos & d$disease == "Psoriasis"); b <- sum(!d$IL17C_pos & d$disease == "Psoriasis")
  cc <- sum(d$IL17C_pos & d$disease == "Control"); dd <- sum(!d$IL17C_pos & d$disease == "Control")
  if (a + b < 10 || cc + dd < 10) return(NULL)
  ft <- stats::fisher.test(matrix(c(a, b, cc, dd), nrow = 2, byrow = TRUE))
  data.frame(celltype = d$celltype[1],
             pct_psoriasis = 100 * a / (a + b), n_psoriasis = a + b,
             pct_control = 100 * cc / (cc + dd), n_control = cc + dd,
             OR = unname(ft$estimate), p = ft$p.value, stringsAsFactors = FALSE)
}))
if (!is.null(kct)) {
  kct$padj <- stats::p.adjust(kct$p, "BH")
  cat("\n=== 角质形成细胞亚群：IL17C 检出率 银屑病 vs 健康 ===\n")
  print(kct[order(kct$p), ], row.names = FALSE, digits = 3)
  utils::write.csv(kct, file.path(out, "GSE162183_il17c_kc_subsets.csv"), row.names = FALSE)
}

# ---------------- 5. 图：IL17C 检出率点图 ----------------
pd <- summ %>% filter(n >= 20, celltype != "Ambiguous")
pd$celltype <- factor(pd$celltype, levels = rev(names(sort(tapply(pd$IL17C_pct, pd$celltype, max)))))
pd$disease <- factor(pd$disease, levels = c("Control", "Psoriasis"))
p <- ggplot(pd, aes(.data$IL17C_pct, .data$celltype, colour = .data$disease)) +
  geom_point(aes(size = .data$n), position = position_dodge(width = 0.55)) +
  scale_size_continuous(name = "cells", range = c(0.6, 3.5), trans = "sqrt") +
  scale_colour_manual(values = c(Control = NATURE_PAL[["mid_blue"]],
                                 Psoriasis = NATURE_PAL[["pink"]]), name = NULL) +
  labs(x = "% of cells with detectable IL17C", y = NULL,
       title = "IL-17C is produced by keratinocytes, not T cells",
       subtitle = "GSE162183 whole-skin scRNA-seq (3 psoriasis lesions vs 3 healthy donors)") +
  theme_nature(base_size = 6.5) +
  theme(legend.position = "right", plot.subtitle = element_text(size = 5.4))
save_nature(p, file.path("results/figures/prp_nature", "Fig10_il17c_cell_origin.png"),
            width_mm = 120, height_mm = 70, dpi = 600)
cat("\n已出图：Fig10_il17c_cell_origin.png\n")
