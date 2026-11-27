# =============================================================================
# 116_composition_adjustment.R — 区室效应是否只是"细胞组成不同"的重述？
#   背景：第二轮审稿最致命的一句话是"你的表皮/真皮差异不过是细胞组成差异"。
#         IL-17 配体在 Visium 与 scRNA 层面都测不到（ISSUE-007），因此无法用
#         单细胞直接归因；这里改用**标记基因得分**在 bulk 层面估计组成并做校正。
#   数据：GSE235570 基线，表皮 14 PRP + 13 对照，真皮 11 PRP + 14 对照（logCPM）
#   分析：
#     (1) 各区室的组成得分（角质形成细胞 / T / 髓系 / 成纤维 / 内皮…）
#     (2) 表皮内 IL17C 与角质形成细胞得分的关系
#     (3) 偏 Spearman：IL17C ~ CCL20，扣除 KC 与 T 细胞得分后是否仍成立
#     (4) 线性模型：IL17C ~ 区室 + KC + T，区室项是否仍显著
# =============================================================================
source("R/utils.R")
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr) })
out <- "results/tables/prp"; ensure_dir(out)

cache <- readRDS(file.path(out, "_il17c_cache.rds"))
expr <- cache$expr; meta <- cache$meta; base_sel <- cache$base_sel
sel <- base_sel
e <- expr[, sel, drop = FALSE]; m <- meta[sel, , drop = FALSE]
cat("样本:", ncol(e), "（", paste(names(table(m$compartment)), table(m$compartment), collapse = "; "), "）\n")

# ---------------- 1. 组成得分 ----------------
markers <- list(
  KC          = c("KRT5", "KRT14", "KRT1", "KRT10", "KRT2", "LOR", "FLG", "IVL", "TGM1", "CDSN", "KRTDAP"),
  KC_stress   = c("KRT6A", "KRT16", "KRT17"),
  T_cell      = c("CD3D", "CD3E", "CD2", "CD4", "CD8A", "IL7R", "CCL5", "NKG7"),
  Myeloid     = c("LYZ", "CD68", "CD163", "ITGAX", "S100A8", "S100A9"),
  DC          = c("CD1C", "CLEC9A", "LAMP3", "HLA-DRA"),
  B_plasma    = c("CD79A", "MS4A1", "MZB1", "JCHAIN"),
  Fibroblast  = c("COL1A1", "COL1A2", "COL3A1", "DCN", "LUM", "PDGFRA"),
  Endothelial = c("PECAM1", "VWF", "CDH5"),
  Melanocyte  = c("PMEL", "TYRP1", "MLANA", "SOX10")
)
zrow <- function(x) { s <- stats::sd(x); if (!is.finite(s) || s == 0) rep(0, length(x)) else (x - mean(x)) / s }
score <- sapply(markers, function(gs) {
  g <- intersect(gs, rownames(e))
  if (length(g) < 2) return(rep(NA_real_, ncol(e)))
  colMeans(t(apply(e[g, , drop = FALSE], 1, zrow)))
})
rownames(score) <- colnames(e)
sc <- data.frame(sample = colnames(e), compartment = m$compartment, cohort = m$cohort,
                 score, stringsAsFactors = FALSE)
utils::write.csv(sc, file.path(out, "composition_scores_bulk.csv"), row.names = FALSE)

cat("\n=== 组成得分：表皮 vs 真皮（全部基线样本）===\n")
cmp <- sc %>% group_by(compartment) %>%
  summarise(across(all_of(names(markers)), mean), n = n(), .groups = "drop")
print(as.data.frame(cmp), row.names = FALSE, digits = 2)

# ---------------- 2. 表皮内 IL17C 与 KC 得分 ----------------
prpE <- sc$compartment == "Epidermis" & sc$cohort == "PRP"
prpD <- sc$compartment == "Dermis" & sc$cohort == "PRP"
il17c <- as.numeric(e["IL17C", ]); ccl20 <- as.numeric(e["CCL20", ])
sp <- function(a, b) { ct <- suppressWarnings(stats::cor.test(a, b, method = "spearman", exact = FALSE))
                       c(rho = unname(ct$estimate), p = ct$p.value) }
r_kc_E <- sp(il17c[prpE], sc$KC[prpE])
r_kc_D <- sp(il17c[prpD], sc$KC[prpD])
cat(sprintf("\nIL17C vs KC 得分：表皮 rho=%.3f (P=%.3g, n=%d)；真皮 rho=%.3f (P=%.3g, n=%d)\n",
            r_kc_E[1], r_kc_E[2], sum(prpE), r_kc_D[1], r_kc_D[2], sum(prpD)))

# ---------------- 3. 偏 Spearman：IL17C ~ CCL20 | KC, T ----------------
partial_spearman <- function(x, y, covs) {
  rx <- rank(x); ry <- rank(y)
  C <- as.data.frame(lapply(covs, rank))
  res_x <- stats::residuals(stats::lm(rx ~ ., data = C))
  res_y <- stats::residuals(stats::lm(ry ~ ., data = C))
  ct <- suppressWarnings(stats::cor.test(res_x, res_y, method = "spearman", exact = FALSE))
  c(rho = unname(ct$estimate), p = ct$p.value)
}
covs <- list(KC = sc$KC[prpE], T_cell = sc$T_cell[prpE])
raw_E <- sp(il17c[prpE], ccl20[prpE])
par_E <- partial_spearman(il17c[prpE], ccl20[prpE], covs)
cat(sprintf("\n表皮 IL17C~CCL20：原始 rho=%.3f (P=%.3g) → 扣除 KC/T 后 rho=%.3f (P=%.3g)\n",
            raw_E[1], raw_E[2], par_E[1], par_E[2]))

# ---------------- 4. 线性模型：区室效应是否独立于组成 ----------------
d <- data.frame(IL17C = il17c, CCL20 = ccl20,
                compartment = factor(m$compartment, levels = c("Dermis", "Epidermis")),
                cohort = m$cohort, sc[, names(markers)])
fit1 <- stats::lm(IL17C ~ compartment, data = d)
fit2 <- stats::lm(IL17C ~ compartment + KC + T_cell + Fibroblast, data = d)
cat("\n=== IL17C ~ 区室 ===\n"); print(summary(fit1)$coefficients, digits = 3)
cat("\n=== IL17C ~ 区室 + 组成（KC/T/成纤维）===\n"); print(summary(fit2)$coefficients, digits = 3)
cat(sprintf("R²: 未校正 %.3f → 校正后 %.3f\n",
            summary(fit1)$r.squared, summary(fit2)$r.squared))

# 同样看 CCL20（下游效应）与 IL36G（真皮更强）
for (g in c("CCL20", "IL36G", "DEFB4A")) {
  dd <- d; dd$y <- as.numeric(e[g, ])
  f1 <- stats::lm(y ~ compartment, data = dd)
  f2 <- stats::lm(y ~ compartment + KC + T_cell + Fibroblast, data = dd)
  cat(sprintf("\n%s：区室系数 未校正=%.2f (P=%.3g) → 校正后=%.2f (P=%.3g)\n", g,
              stats::coef(f1)[2], summary(f1)$coefficients[2, 4],
              stats::coef(f2)[2], summary(f2)$coefficients[2, 4]))
}

rows <- data.frame(
  analysis = c("IL17C~KC score (epidermis)", "IL17C~KC score (dermis)",
               "IL17C~CCL20 raw (epidermis)", "IL17C~CCL20 partial |KC,T (epidermis)",
               "IL17C compartment coef (unadjusted)", "IL17C compartment coef (adjusted)",
               "CCL20 compartment coef (unadjusted)", "CCL20 compartment coef (adjusted)"),
  value = c(r_kc_E[1], r_kc_D[1], raw_E[1], par_E[1],
            stats::coef(fit1)[2], stats::coef(fit2)[2],
            NA, NA),
  p = c(r_kc_E[2], r_kc_D[2], raw_E[2], par_E[2],
        summary(fit1)$coefficients[2, 4], summary(fit2)$coefficients[2, 4], NA, NA),
  stringsAsFactors = FALSE)
utils::write.csv(rows, file.path(out, "composition_adjustment_summary.csv"), row.names = FALSE)
cat("\n已写出 composition_scores_bulk.csv / composition_adjustment_summary.csv\n")

# ---------------- 5. 共线性检查（区室与组成几乎不可分）----------------
cat("\n=== 共线性：区室指示变量与各组成得分的相关 ===\n")
d$isEpi <- as.integer(d$compartment == "Epidermis")
for (ct in names(markers)) {
  ct_r <- suppressWarnings(stats::cor.test(d$isEpi, d[[ct]], method = "spearman", exact = FALSE))
  cat(sprintf("  %-12s rho = %+.2f (P=%.2g)\n", ct, ct_r$estimate, ct_r$p.value))
}
cat("\n=== 单一协变量模型（避免多变量共线性）===\n")
for (cv in c("KC", "T_cell", "Fibroblast", "Myeloid")) {
  f <- stats::lm(stats::as.formula(paste("IL17C ~ compartment +", cv)), data = d)
  cc <- summary(f)$coefficients
  cat(sprintf("  IL17C ~ 区室 + %-10s 区室系数=%+.2f (P=%.3g)\n", cv, cc[2, 1], cc[2, 4]))
}
vif <- sapply(c("KC", "T_cell", "Fibroblast"), function(v) {
  f <- stats::lm(stats::as.formula(paste("IL17C ~ compartment +", v)), data = d)
  1 / (1 - summary(f)$r.squared)
})
cat("\n粗略 VIF（含区室时的模型 R²）：\n"); print(round(vif, 2))
