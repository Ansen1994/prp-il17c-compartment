# =============================================================================
# 109_spatial_psoriasis_control.R — 方向 2：银屑病空间数据做区室结构的阴性对照
#   数据：GSE206391（Visium 66 切片 / 59,319 spot，含银屑病 24、AD 20、扁平苔藓 24）
#   做法：spot 级打分 + 规则化区室指派（表皮样 / 免疫样），再算每个程序的区室 AUC
#   规则（预先固定，不随结果调整）：
#     - 只用活检 = lesional；疾病标签含歧义（"a, b"）的切片一律剔除
#     - 区室指派：keratinocyte 结构基因 z 均值 - 免疫细胞 z 均值 > 0.5 -> 表皮样；
#                 < -0.5 -> 免疫样；其间 -> 中间态，剔除
#     - 打分：程序内基因 z 值（跨本次纳入的 spot）取均值（不用 ssGSEA，5.9 万 spot 太慢）
#     - AUC = Mann-Whitney U / (n1*n2)，= P(表皮样 spot 得分 > 免疫样 spot 得分)
#   输出：与 PRP GeoMx（GSE264192）同一口径的 AUC 对照表
# =============================================================================
source("R/utils.R"); source("R/hs_programs.R")
suppressPackageStartupMessages({ library(rhdf5); library(ggplot2) })
out <- "results/tables/prp"; fig <- "results/figures/prp"; ensure_dir(out); ensure_dir(fig)

f <- "data/geo/GSE206391/GSE206391_Preprocessed_data.h5"

# ---------------- 1. 元数据 ----------------
samp_codes <- h5read(f, "obs/sample")
samp_cats  <- as.character(h5read(f, "obs/__categories/sample"))
sf         <- h5read(f, "obs/size_factors")
gene_name  <- as.character(h5read(f, "var/gene_name"))
spot_key   <- samp_cats[samp_codes + 1]

ph <- utils::read.csv("results/tables/prp/spatial_sample_pheno.csv", stringsAsFactors = FALSE)
ph$bracket <- gsub("[][]", "", regmatches(ph$title, regexpr("\\[[^]]+\\]", ph$title)))
ph$tail <- sub(".*_", "", ph$bracket)
# obs 类别的尾段（P21093_21L008960 -> 21L008960）
spot_tail <- sub(".*_", "", spot_key)
m <- match(spot_tail, ph$tail)
cat("spot -> pheno 命中率:", sprintf("%.1f%%", 100 * mean(!is.na(m))), "\n")
disease <- ph$disease[m]; tissue <- ph$tissue_type[m]
cat("命中后疾病分布：\n"); print(table(disease, useNA = "ifany"))

# ---------------- 2. 基因面板与计数读取 ----------------
panel <- unique(c(unlist(HS_PROGRAMS, use.names = FALSE),
                  "IL17B", "IL17D", "IL25", "IL17RB", "IL17RD", "IL17RE",
                  "IL36B", "IL36RN", "IL37", "IL1B", "IL1RN", "TNF",
                  "PTPRC", "CD68", "LYZ", "CD163", "IGHG1", "MZB1", "MS4A1"))
panel <- intersect(panel, gene_name)
rows <- match(panel, gene_name)
cat("面板基因:", length(panel), "/", length(unique(c(unlist(HS_PROGRAMS, use.names = FALSE)))), "\n")

cat("读取计数矩阵（基因 × spot）…\n")
t0 <- Sys.time()
cnt <- h5read(f, "layers/counts", index = list(rows, NULL))
rownames(cnt) <- panel
cat(sprintf("  完成，用时 %.1f 秒；维度 %s\n",
            as.numeric(difftime(Sys.time(), t0, units = "secs")),
            paste(dim(cnt), collapse = " x ")))
h5closeAll()

# 归一化：log1p(counts / size_factor)，与原作者 layers/matrix 口径一致
norm <- log1p(sweep(cnt, 2, pmax(sf, 1e-6), "/"))
rm(cnt); gc()

# ---------------- 3. 筛选：仅 lesional、仅无歧义疾病 ----------------
keep_dz <- c("psoriasis", "atopic dermatitis", "lichen planus")
sel <- !is.na(disease) & disease %in% keep_dz & !is.na(tissue) & tissue == "lesional" & sf > 0
cat(sprintf("\n纳入 spot: %d / %d（lesional、非歧义、size_factor>0）\n", sum(sel), length(sel)))
print(table(disease[sel]))

norm <- norm[, sel, drop = FALSE]
disease <- disease[sel]

# ---------------- 4. 区室指派 ----------------
# 逐基因 z 标准化（跨本次纳入的 spot），得到 spot × gene 的 z 矩阵
zrow <- function(m) {
  out <- t(apply(m, 1, function(x) {
    s <- stats::sd(x)
    if (!is.finite(s) || s == 0) rep(0, length(x)) else (x - mean(x)) / s
  }))
  dimnames(out) <- dimnames(m); out
}
zmat <- t(zrow(norm))                            # spot × gene
struct <- intersect(c("KRT1", "KRT10", "KRT14", "KRT5", "FLG", "LOR", "IVL", "TGM1", "DSC1",
                      "KRTDAP", "DMKN", "SBSN", "CDSN"), colnames(zmat))
immune <- intersect(c("PTPRC", "CD3D", "CD3E", "CD2", "CD68", "LYZ", "CD163", "IGHG1", "MZB1", "MS4A1"),
                    colnames(zmat))
cat("\n区室指派用基因数：结构 ", length(struct), " / 免疫 ", length(immune), "\n")
ker_score <- rowMeans(zmat[, struct, drop = FALSE])
imm_score <- rowMeans(zmat[, immune, drop = FALSE])
stopifnot(length(ker_score) == length(imm_score), length(ker_score) == ncol(norm))
delta <- unname(ker_score) - unname(imm_score)
comp <- ifelse(delta > 0.5, "Epidermis-like",
               ifelse(delta < -0.5, "Immune-like", "Intermediate"))
cat("区室指派分布：\n"); print(table(comp))
print(table(disease, comp))

# ---------------- 5. 程序打分（基因 z 均值） ----------------
score <- sapply(HS_PROGRAMS, function(gs) {
  g <- intersect(gs, colnames(zmat))
  if (length(g) < 5) return(rep(NA_real_, nrow(zmat)))
  rowMeans(zmat[, g, drop = FALSE])
})
single <- zmat[, intersect(c("IL17A", "IL17C", "IL17F", "IL36A", "IL36G", "IL36B",
                             "CCL20", "DEFB4A", "TNF"), colnames(zmat)), drop = FALSE]

# ---------------- 6. 区室 AUC（每个疾病 × 每个程序）----------------
auc_rows <- list()
for (dz in keep_dz) {
  is_dz <- disease == dz
  for (nm in c(colnames(score), colnames(single))) {
    v <- if (nm %in% colnames(score)) score[, nm] else single[, nm]
    a <- v[is_dz & comp == "Epidermis-like"]; b <- v[is_dz & comp == "Immune-like"]
    if (length(a) < 20 || length(b) < 20) next
    w <- suppressWarnings(stats::wilcox.test(a, b, exact = FALSE))
    auc_rows[[length(auc_rows) + 1]] <- data.frame(
      disease = dz, feature = nm,
      type = ifelse(nm %in% colnames(score), "program", "gene"),
      n_epi = length(a), n_imm = length(b),
      mean_epi = mean(a), mean_imm = mean(b),
      auc = unname(w$statistic) / (length(a) * length(b)),
      p = w$p.value, stringsAsFactors = FALSE)
  }
}
auc <- do.call(rbind, auc_rows)
auc$padj <- stats::p.adjust(auc$p, "BH")
auc$skew <- ifelse(auc$auc >= 0.65, "Epidermis-skewed",
                   ifelse(auc$auc <= 0.35, "Immune-skewed", "No preference"))
utils::write.csv(auc, file.path(out, "spatial_psoriasis_compartment_auc.csv"), row.names = FALSE)

cat("\n=== 银屑病（GSE206391，Visium）区室 AUC ===\n")
print(auc[auc$disease == "psoriasis", c("feature", "type", "mean_epi", "mean_imm", "auc", "padj", "skew")],
      row.names = FALSE, digits = 3)

# ---------------- 7. 与 PRP GeoMx 合并对照 ----------------
geo <- utils::read.csv(file.path(out, "spatial_compartment_comparison.csv"), stringsAsFactors = FALSE)
# GeoMx 里 control = 免疫区（CD3/CD68），case = 表皮
prp <- data.frame(feature = geo$program, PRP_GeoMx = geo$auc, PRP_padj = geo$padj,
                  stringsAsFactors = FALSE)
wide <- reshape(auc[, c("disease", "feature", "auc")], idvar = "feature",
                timevar = "disease", direction = "wide")
names(wide) <- sub("^auc\\.", "", names(wide))
cmp <- merge(prp, wide, by = "feature", all = TRUE, sort = FALSE)
num <- sapply(cmp[, -1], is.numeric)
cmp[order(-cmp$PRP_GeoMx), ]
utils::write.csv(cmp, file.path(out, "spatial_prp_vs_psoriasis_compartments.csv"), row.names = FALSE)
cat("\n=== PRP(GeoMx) vs 银屑病(Visium) 区室 AUC 对照 ===\n")
print(cmp[, c("feature", "PRP_GeoMx", "psoriasis", "atopic dermatitis", "lichen planus")], row.names = FALSE, digits = 3)

# ---------------- 8. 图：AUC 点图 ----------------
pd <- auc[auc$type == "program", ]
pd$feature <- factor(pd$feature, levels = pd$feature[order(pd$auc[pd$disease == "psoriasis"])])
pd$disease <- factor(pd$disease, levels = c("psoriasis", "atopic dermatitis", "lichen planus"))
p <- ggplot(pd, aes(x = auc, y = feature, colour = disease)) +
  geom_vline(xintercept = c(0.35, 0.65), linetype = "dashed", colour = "grey60") +
  geom_vline(xintercept = 0.5, linetype = "dotted", colour = "grey40") +
  geom_point(size = 2.6, position = position_dodge(width = 0.6)) +
  scale_colour_manual(values = c("#B2182B", "#2166AC", "#4D9221")) +
  labs(x = "AUC（表皮样 spot 高于免疫样 spot 的概率）", y = NULL,
       title = "GSE206391 Visium: 各疾病的区室偏向（lesional spot）",
       subtitle = "虚线 0.65 / 0.35 为预设判读阈值；Keratinocyte 程序参与区室指派，属循环论证") +
  theme_bw(base_size = 11) + theme(legend.position = "top", legend.title = element_blank())
ggsave(file.path(fig, "fig_spatial_psoriasis_compartment.png"), p, width = 7.2, height = 4.6, dpi = 300)

pg <- auc[auc$type == "gene", ]
pg$feature <- factor(pg$feature, levels = c("IL17A", "IL17C", "IL17F", "IL36A", "IL36G", "IL36B", "CCL20", "DEFB4A", "TNF"))
p2 <- ggplot(pg, aes(x = disease, y = auc, fill = disease)) +
  geom_col(width = 0.7) + geom_hline(yintercept = 0.5, linetype = "dotted") +
  facet_wrap(~feature, nrow = 2) +
  scale_fill_manual(values = c("#B2182B", "#2166AC", "#4D9221")) +
  labs(x = NULL, y = "区室 AUC", title = "单基因层面的区室偏向（Visium）") +
  theme_bw(base_size = 10) + theme(legend.position = "none",
                                   axis.text.x = element_text(angle = 20, hjust = 1))
ggsave(file.path(fig, "fig_spatial_ligand_auc.png"), p2, width = 8, height = 4.6, dpi = 300)

cat("\n完成：spatial_psoriasis_compartment_auc.csv / spatial_prp_vs_psoriasis_compartments.csv\n")
cat("图：fig_spatial_psoriasis_compartment.png / fig_spatial_ligand_auc.png\n")
