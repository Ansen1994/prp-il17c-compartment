# =============================================================================
# 127_endotype_replication.R — 内型的两条外部旁证 + 发现集内加固
#   预注册判读规则（写在前面，避免事后挑结果）：
#     - 每一条外部数据里，IL17C 与 IL36G / CCL20 / IL36A / KRT16 的秩相关方向
#       与发现集一致（IL36 与 CCL20 为正、KRT16 为负）
#     - 若 ≥3/4 同号 → 记为"方向一致"；否则 → 内型降级为 bulk 层面观察
#   数据：
#     A. GSE262954（司库奇尤单抗试验，45 样本全层皮肤）——患者级旁证（注意配体在检测限）
#     B. GSE264192（GeoMx，EPI ROI 13 个，其中基线 7 个、来自 2 例）——区室级旁证
#     C. GSE235570 内加固：连续 Spearman + 留一法切分稳定性
# =============================================================================
source("R/utils.R"); source("R/prp_data.R"); source("R/theme_nature.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
out <- "results/tables/prp"; ensure_dir(out)
GENES <- c("IL36G", "CCL20", "IL36A", "KRT16")
EXPECT <- c(IL36G = 1, CCL20 = 1, IL36A = 1, KRT16 = -1)   # 预期方向

sp <- function(x, y) {
  ok <- is.finite(x) & is.finite(y)
  if (sum(ok) < 5) return(c(rho = NA, p = NA, n = sum(ok)))
  ct <- suppressWarnings(stats::cor.test(x[ok], y[ok], method = "spearman", exact = FALSE))
  c(rho = unname(ct$estimate), p = ct$p.value, n = sum(ok))
}

rows <- list()

# ============ A. GSE262954：患者级旁证 ============
cat("\n===== A. GSE262954（全层皮肤，45 样本）=====\n")
f <- "data/geo/GSE262954/GSE262954_PRP_merged_gene_count_rpkm_by_gene.tsv.gz"
dat <- utils::read.delim(gzfile(f), check.names = FALSE, stringsAsFactors = FALSE)
cnt_cols <- grep("_count$", names(dat), value = TRUE)
mat <- as.matrix(dat[, cnt_cols, drop = FALSE]); storage.mode(mat) <- "double"
colnames(mat) <- sub("_count$", "", colnames(mat))
sym <- dat$GeneName; ok <- !is.na(sym) & nzchar(sym)
mat <- mat[ok, , drop = FALSE]; sym <- sym[ok]
o <- order(sym, -rowMeans(mat)); mat <- mat[o, ]; sym <- sym[o]
keep <- !duplicated(sym); mat <- mat[keep, ]; rownames(mat) <- sym[keep]
# 这是靶向分析：放宽 CPM 过滤，否则 IL17C（全层皮肤 CPM≈0.2）会被丢掉
cpm_a <- sweep(mat, 2, colSums(mat), "/") * 1e6
expr_a <- log2(cpm_a + 1)
ph <- read.csv(file.path(out, "GSE262954_pheno.csv"), stringsAsFactors = FALSE)
prp_samples <- ph$sample[ph$group == "PRP"]
cat("样本:", ncol(expr_a), "；PRP 样本:", length(intersect(prp_samples, colnames(expr_a))), "\n")
if ("IL17C" %in% rownames(expr_a)) {
  for (subset in c("all", "PRP")) {
    cols <- if (subset == "all") colnames(expr_a) else intersect(prp_samples, colnames(expr_a))
    for (g in GENES) {
      if (!g %in% rownames(expr_a)) next
      r <- sp(as.numeric(expr_a["IL17C", cols]), as.numeric(expr_a[g, cols]))
      rows[[length(rows)+1]] <- data.frame(dataset = paste0("GSE262954 (", subset, ")"),
        comparison = paste0("IL17C ~ ", g), rho = r["rho"], p = r["p"], n = r["n"],
        expect = EXPECT[[g]], stringsAsFactors = FALSE)
      cat(sprintf("  %-6s %-5s rho=%+.2f p=%.3g n=%d\n", subset, g, r["rho"], r["p"], r["n"]))
    }
  }
} else cat("  IL17C 不在矩阵中，跳过\n")

# ============ B. GSE264192：EPI ROI 旁证 ============
cat("\n===== B. GSE264192（GeoMx EPI ROI）=====\n")
f2 <- "data/geo/GSE264192/GSE264192_raw_counts.csv.gz"
dat2 <- utils::read.csv(gzfile(f2), check.names = FALSE, stringsAsFactors = FALSE)  # 该文件是逗号分隔
g2 <- dat2[[1]]
m2 <- as.matrix(dat2[, -1, drop = FALSE]); storage.mode(m2) <- "double"
rownames(m2) <- g2
colnames(m2) <- trimws(colnames(m2))
o2 <- order(rownames(m2), -rowMeans(m2)); m2 <- m2[o2, ]
keep2 <- !duplicated(rownames(m2)); m2 <- m2[keep2, ]
cpm_b <- sweep(m2, 2, colSums(m2), "/") * 1e6
expr_b <- log2(cpm_b + 1)
dimnames(expr_b) <- list(rownames(m2), colnames(m2))
cat("  矩阵:", nrow(expr_b), "x", ncol(expr_b), "| 列名示例:", colnames(expr_b)[1], "\n")
parts <- strsplit(colnames(expr_b), "_")
roi <- data.frame(sample = colnames(expr_b),
                  patient = vapply(parts, `[`, "", 1),
                  region  = vapply(parts, function(x) if (length(x) > 2) x[3] else NA_character_, ""),
                  tp      = vapply(parts, function(x) if (length(x) > 3) x[4] else NA_character_, ""),
                  stringsAsFactors = FALSE)
epi <- roi$region == "EPI"
cat("EPI ROI 总数:", sum(epi), "（基线", sum(epi & roi$tp == "BEFORE"), "）\n")
for (subset in c("EPI all", "EPI baseline")) {
  cols <- if (subset == "EPI all") roi$sample[epi] else roi$sample[epi & roi$tp == "BEFORE"]
  for (g in GENES) {
    if (!g %in% rownames(expr_b)) next
    r <- sp(as.numeric(expr_b["IL17C", cols]), as.numeric(expr_b[g, cols]))
    rows[[length(rows)+1]] <- data.frame(dataset = paste0("GSE264192 (", subset, ")"),
      comparison = paste0("IL17C ~ ", g), rho = r["rho"], p = r["p"], n = r["n"],
      expect = EXPECT[[g]], stringsAsFactors = FALSE)
    cat(sprintf("  %-12s %-6s rho=%+.2f p=%.3g n=%d\n", subset, g, r["rho"], r["p"], r["n"]))
  }
}

# ============ C. 发现集内加固 ============
cat("\n===== C. GSE235570 内加固 =====\n")
cache <- readRDS(file.path(out, "_il17c_cache.rds"))
expr <- cache$expr; meta <- cache$meta; base_sel <- cache$base_sel
sel <- base_sel & meta$compartment == "Epidermis" & meta$cohort == "PRP"
e <- expr[, sel, drop = FALSE]
il17c <- as.numeric(e["IL17C", ])
for (g in GENES) {
  r <- sp(il17c, as.numeric(e[g, ]))
  rows[[length(rows)+1]] <- data.frame(dataset = "GSE235570 (discovery)",
    comparison = paste0("IL17C ~ ", g), rho = r["rho"], p = r["p"], n = r["n"],
    expect = EXPECT[[g]], stringsAsFactors = FALSE)
  cat(sprintf("  %-6s rho=%+.2f p=%.3g n=%d\n", g, r["rho"], r["p"], r["n"]))
}
# T 细胞得分相关（内型的关键特征）
cs <- read.csv(file.path(out, "composition_scores_bulk.csv"), stringsAsFactors = FALSE)
cs <- cs[cs$sample %in% colnames(e), ]
r_t <- sp(il17c, cs$T_cell[match(colnames(e), cs$sample)])
rows[[length(rows)+1]] <- data.frame(dataset = "GSE235570 (discovery)",
  comparison = "IL17C ~ T-cell score", rho = r_t["rho"], p = r_t["p"], n = r_t["n"],
  expect = -1, stringsAsFactors = FALSE)
cat(sprintf("  T-cell score rho=%+.2f p=%.3g\n", r_t["rho"], r_t["p"]))

# 留一法：每次去掉 1 例重新按中位数切分，看该样本是否翻转
loo <- vapply(seq_along(il17c), function(i) {
  cut_i <- stats::median(il17c[-i])
  (il17c[i] > cut_i) != (il17c[i] > stats::median(il17c))
}, logical(1))
cat(sprintf("\n留一法：%d/%d 个样本在去掉自己后分组翻转（%s 为边界样本）\n",
            sum(loo), length(loo), paste(colnames(e)[loo], collapse = ", ")))

rep_tab <- do.call(rbind, rows)
rep_tab$same_direction <- sign(rep_tab$rho) == rep_tab$expect
write.csv(rep_tab, file.path(out, "endotype_replication.csv"), row.names = FALSE)

cat("\n===== 判读（预注册：≥3/4 基因同号）=====\n")
for (ds in unique(rep_tab$dataset)) {
  sub <- rep_tab[rep_tab$dataset == ds & rep_tab$comparison != "IL17C ~ T-cell score", ]
  k <- sum(sub$same_direction, na.rm = TRUE)
  cat(sprintf("  %-26s %d/%d 同号%s\n", ds, k, nrow(sub), ifelse(k >= 3, "  → 方向一致", "  → 不一致")))
}

# ============ 面板：三套数据的 rho 对照 ============
pd <- rep_tab[rep_tab$comparison != "IL17C ~ T-cell score", ]
pd$gene <- sub("^IL17C ~ ", "", pd$comparison)
pd$gene <- factor(pd$gene, levels = c("IL36A", "IL36G", "CCL20", "KRT16"))
pd$dataset <- factor(pd$dataset,
  levels = c("GSE235570 (discovery)", "GSE262954 (all)", "GSE262954 (PRP)",
             "GSE264192 (EPI all)", "GSE264192 (EPI baseline)"))
stopifnot(!any(is.na(pd$dataset)))
p_rep <- ggplot(pd, aes(.data$rho, .data$gene, colour = .data$dataset)) +
  geom_vline(xintercept = 0, linewidth = .22, colour = "grey45") +
  geom_point(size = 1.6, position = position_dodge(width = .6)) +
  scale_colour_manual(values = c(`GSE235570 (discovery)` = "black",
                                 `GSE262954 (all)` = NATURE_PAL[["pink"]],
                                 `GSE262954 (PRP)` = "#C2185B",
                                 `GSE264192 (EPI all)` = NATURE_PAL[["mid_blue"]],
                                 `GSE264192 (EPI baseline)` = NATURE_PAL[["blue_grey_d"]]),
                      name = NULL) +
  labs(x = "Spearman \u03c1 with IL17C", y = NULL, tag = "e",
       title = "Direction consistency across datasets") +
  theme_nature(base_size = 6) +
  theme(plot.title = element_text(size = 6.2), legend.position = "right",
        legend.text = element_text(size = 4.6), legend.key.size = unit(5, "pt"),
        axis.text.y = element_text(face = "italic", size = 5.2))

saveRDS(list(p_rep = p_rep), file.path(out, "panels_127.rds"))
cat("\n已导出 panels_127.rds\n")
