# =============================================================================
# 106_il17c_compartment.R — 方向 1 主线分析：IL-17C 的区室限定性
#   (1) IL-17 家族配体 / 受体 / 下游 × 表皮-真皮：logFC + padj 汇总表
#   (2) 热图（logFC，两区室并排，显著性与方向标注）
#   (3) IL17C 与 IL36A/G、CCL20、DEFB4A 的区室内 Spearman 相关
#   (4) 探索性：基线 IL17C 在应答者 / 无应答者间的差异
#   规则预先固定：显著 = padj < 0.05 且 |logFC| > 1
#   区室判定：仅表皮显著 -> Epidermis-restricted；仅真皮 -> Dermis-restricted；
#             两侧均显著且同向 -> Both；均不显著 -> Neither
# =============================================================================
source("R/utils.R"); source("R/prp_data.R"); source("R/de.R"); source("R/hs_programs.R")
suppressPackageStartupMessages({ library(yaml); library(ggplot2) })
set.seed(20261124)
out <- "results/tables/prp"; fig <- "results/figures/prp"; ensure_dir(out); ensure_dir(fig)

# ---------------- 基因面板（按"轴"分组，顺序即热图行序）----------------
panel <- list(
  `IL-17 ligand` = c("IL17A", "IL17B", "IL17C", "IL17D", "IL17F", "IL25"),
  `IL-17 receptor` = c("IL17RA", "IL17RB", "IL17RC", "IL17RD", "IL17RE"),
  `IL-23 axis` = c("IL23A", "IL12B", "IL23R"),
  `IL-17 downstream` = c("DEFB4A", "DEFB4B", "CCL20", "S100A7", "S100A8", "S100A9",
                         "LCN2", "KRT16", "KRT17"),
  `IL-1 family` = c("IL1B", "IL1RN", "IL36A", "IL36B", "IL36G", "IL36RN", "IL37")
)
panel_df <- data.frame(family = rep(names(panel), lengths(panel)),
                       gene = unlist(panel, use.names = FALSE),
                       stringsAsFactors = FALSE)

# ---------------- 载入与基线样本 ----------------
cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$data$geo_dir <- "data/geo"
d <- load_prp_main(cfg)
expr_all <- counts_to_logcpm(d$expr)     # NA 安全（见 ISSUE-002）
meta <- d$meta
base_sel <- is.na(meta$visit) | meta$visit == "V1"
cat(sprintf("\n基因 %d × 样本 %d（基线 %d）\n", nrow(expr_all), ncol(expr_all), sum(base_sel)))

# ---------------- (1) 两区室 limma ----------------
res <- list()
for (comp in c("Epidermis", "Dermis")) {
  sel <- base_sel & meta$compartment == comp
  e <- expr_all[, sel, drop = FALSE]; m <- meta[sel, , drop = FALSE]
  m$grp <- factor(ifelse(m$cohort == "PRP", "PRP", "Control"), levels = c("Control", "PRP"))
  stopifnot(identical(colnames(e), rownames(m)))
  cat(sprintf("-- %s：PRP %d vs 对照 %d --\n", comp, sum(m$grp == "PRP"), sum(m$grp == "Control")))
  res[[comp]] <- run_limma(e, m, "grp", "PRP", "Control")
}
saveRDS(list(res = res, expr = expr_all, meta = meta, base_sel = base_sel, panel_df = panel_df),
        file.path(out, "_il17c_cache.rds"))

pick <- function(de, genes, col) {
  de[[col]][match(genes, de$gene)]
}
tab <- data.frame(
  family = panel_df$family, gene = panel_df$gene,
  epi_logFC = pick(res$Epidermis, panel_df$gene, "logFC"),
  epi_padj  = pick(res$Epidermis, panel_df$gene, "padj"),
  der_logFC = pick(res$Dermis, panel_df$gene, "logFC"),
  der_padj  = pick(res$Dermis, panel_df$gene, "padj"),
  stringsAsFactors = FALSE
)
sig <- function(lfc, padj) !is.na(lfc) & !is.na(padj) & padj < 0.05 & abs(lfc) > 1
tab$epi_sig <- sig(tab$epi_logFC, tab$epi_padj)
tab$der_sig <- sig(tab$der_logFC, tab$der_padj)
tab$class <- with(tab, ifelse(epi_sig & der_sig, "Both",
                       ifelse(epi_sig, "Epidermis-restricted",
                       ifelse(der_sig, "Dermis-restricted", "Neither"))))
tab$delta <- tab$epi_logFC - tab$der_logFC     # 正值 = 表皮更强
tab <- tab[order(match(tab$gene, panel_df$gene)), ]
utils::write.csv(tab, file.path(out, "il17_family_compartment.csv"), row.names = FALSE)

cat("\n=== IL-17 家族 × 区室（显著 = padj<0.05 且 |logFC|>1）===\n")
print(tab[!is.na(tab$epi_logFC) | !is.na(tab$der_logFC),
          c("family", "gene", "epi_logFC", "epi_padj", "der_logFC", "der_padj", "class")],
      row.names = FALSE, digits = 3)
cat("\n缺失（未测到或未过表达过滤）：",
    ifelse(sum(is.na(tab$epi_logFC) & is.na(tab$der_logFC)) > 0,
           paste(tab$gene[is.na(tab$epi_logFC) & is.na(tab$der_logFC)], collapse = ", "), "无"), "\n")

# ---------------- (2) 热图 ----------------
hm <- tab[!is.na(tab$epi_logFC) | !is.na(tab$der_logFC), ]
lab_family <- setNames(hm$family, hm$gene)
mat <- as.matrix(hm[, c("epi_logFC", "der_logFC")]); rownames(mat) <- hm$gene
colnames(mat) <- c("Epidermis", "Dermis")
star <- function(padj) {
  ifelse(is.na(padj), "", ifelse(padj < 0.001, "***", ifelse(padj < 0.01, "**",
         ifelse(padj < 0.05, "*", ""))))
}
num <- mat
num[, 1] <- paste0(formatC(mat[, 1], format = "f", digits = 1), star(hm$epi_padj))
num[, 2] <- paste0(formatC(mat[, 2], format = "f", digits = 1), star(hm$der_padj))
png(file.path(fig, "fig_il17_family_heatmap.png"), width = 1500, height = 2100, res = 220)
pheatmap::pheatmap(mat, cluster_rows = FALSE, cluster_cols = FALSE,
                   gaps_row = which(diff(match(hm$family, unique(hm$family))) != 0),
                   display_numbers = num, number_color = "black", fontsize_number = 7,
                   color = colorRampPalette(c("#2166AC", "white", "#B2182B"))(100),
                   breaks = seq(-6, 6, length.out = 101),
                   legend_breaks = c(-6, -3, 0, 3, 6), legend_labels = c("-6", "-3", "0", "3", "6"),
                   main = "PRP vs healthy: log2FC by compartment (* padj<0.05)",
                   fontsize_row = 8, fontsize_col = 10, angle_col = 0, border_color = "grey90")
dev.off()
cat("\n已出热图：", file.path(fig, "fig_il17_family_heatmap.png"), "\n")

# ---------------- (3) 区室内 Spearman 相关 ----------------
targets <- c("IL17A", "IL17F", "IL36A", "IL36B", "IL36G", "IL36RN", "CCL20", "DEFB4A", "KRT16")
cor_rows <- list()
for (comp in c("Epidermis", "Dermis")) {
  sel <- base_sel & meta$compartment == comp & meta$cohort == "PRP"
  e <- expr_all[, sel, drop = FALSE]
  if (!"IL17C" %in% rownames(e)) next
  x <- as.numeric(e["IL17C", ])
  for (g in targets) {
    if (!g %in% rownames(e)) next
    y <- as.numeric(e[g, ])
    ct <- suppressWarnings(stats::cor.test(x, y, method = "spearman", exact = FALSE))
    cor_rows[[length(cor_rows) + 1]] <- data.frame(
      compartment = comp, gene = g, n = length(x),
      rho = unname(ct$estimate), p = ct$p.value, stringsAsFactors = FALSE)
  }
}
cors <- do.call(rbind, cor_rows)
cors$padj <- stats::p.adjust(cors$p, method = "BH")
utils::write.csv(cors, file.path(out, "il17c_correlations.csv"), row.names = FALSE)
cat("\n=== IL17C 区室内 Spearman 相关（仅 PRP 基线样本）===\n")
print(cors[order(cors$compartment, -abs(cors$rho)),
           c("compartment", "gene", "n", "rho", "padj")], row.names = FALSE, digits = 3)

# ---------------- (4) 探索性：IL17C 与应答 ----------------
resp_rows <- list()
for (comp in c("Epidermis", "Dermis")) {
  sel <- base_sel & meta$compartment == comp & meta$cohort == "PRP" &
    meta$treatment %in% c("responder", "nonresponder")
  e <- expr_all[, sel, drop = FALSE]; m <- meta[sel, , drop = FALSE]
  if (!"IL17C" %in% rownames(e) || length(unique(m$treatment)) < 2) next
  x <- as.numeric(e["IL17C", ]); g <- factor(m$treatment, levels = c("nonresponder", "responder"))
  wt <- stats::wilcox.test(x ~ g, exact = FALSE)
  resp_rows[[length(resp_rows) + 1]] <- data.frame(
    compartment = comp, gene = "IL17C",
    n_resp = sum(g == "responder"), n_nonresp = sum(g == "nonresponder"),
    mean_resp = mean(x[g == "responder"]), mean_nonresp = mean(x[g == "nonresponder"]),
    p = wt$p.value, stringsAsFactors = FALSE)
}
resp <- do.call(rbind, resp_rows)
if (!is.null(resp)) {
  resp$padj <- stats::p.adjust(resp$p, method = "BH")
  utils::write.csv(resp, file.path(out, "il17c_by_response.csv"), row.names = FALSE)
  cat("\n=== 探索性：基线 IL17C 与古塞奇尤单抗应答（Wilcoxon）===\n")
  print(resp, row.names = FALSE, digits = 3)
}

cat("\n完成。输出：il17_family_compartment.csv / il17c_correlations.csv / il17c_by_response.csv\n")
