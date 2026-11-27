# =============================================================================
# 23_cross_cohort.R — 跨队列重复性验证（论文的核心论据）
#   3 套带健康对照的 HS 数据集，各自独立计算程序评分，看结论是否可重复
#   GSE154773 (22 HS vs 10 HC) / GSE213761 (基线病损 vs 无对照→用非病变) /
#   GSE315442 (40 隧道 vs 8 HC)
# =============================================================================
source("R/utils.R"); source("R/hs_data.R"); source("R/hs_programs.R"); source("R/de.R")
suppressPackageStartupMessages({library(yaml); library(dplyr)})
set.seed(20261112)
out <- "results/tables"; ensure_dir(out)

cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")

to_logcpm <- function(mat, min_cpm = 1, min_samples = 3) {
  cpm <- sweep(mat, 2, colSums(mat), "/") * 1e6
  keep <- rowSums(cpm >= min_cpm) >= min_samples
  log2(cpm[keep, , drop = FALSE] + 1)
}

#' 单个队列内计算 HS vs 对照 的程序差异
run_cohort <- function(expr, meta, group_col, case, control, label) {
  e <- to_logcpm(expr)
  e <- id_to_symbol(e)
  keep <- meta[[group_col]] %in% c(case, control)
  e <- e[, keep, drop = FALSE]
  m <- meta[keep, , drop = FALSE]
  s <- score_programs(e)
  r <- compare_groups(s, m[[group_col]], case, control)
  r$cohort <- label
  log_info(label, "：", sum(m[[group_col]] == case), " vs ",
           sum(m[[group_col]] == control))
  list(res = r, scores = s, meta = m)
}

results <- list()

# ---------- 队列 1：GSE154773 ----------
d1 <- load_hs_discovery(cfg)
results$GSE154773 <- run_cohort(d1$expr, d1$meta, "disease", "HS", "Healthy", "GSE154773")

# ---------- 队列 2：GSE315442（病损 vs 健康）----------
d3 <- load_hs_lesions(cfg)
m3 <- d3$meta
m3$group <- ifelse(m3$lesion_type == "Healthy", "Healthy", "HS")
results$GSE315442 <- run_cohort(d3$expr, m3, "group", "HS", "Healthy", "GSE315442")

# ---------- 队列 3：GSE213761（病损 LS vs 非病损 NL，无健康对照）----------
d2 <- load_hs_tnf(cfg)
m2 <- d2$meta
m2$group <- ifelse(m2$site == "LS", "HS", "Nonlesional")
results$GSE213761 <- run_cohort(d2$expr, m2, "group", "HS", "Nonlesional", "GSE213761_LS_vs_NL")

# ---------- 汇总 ----------
all_res <- do.call(rbind, lapply(results, `[[`, "res"))
write_table(all_res, file.path(out, "cross_cohort_programs.csv"))

cat("\n", strrep("=", 70), "\n跨队列一致性（AUC，越高表示 HS 中越激活）\n", sep = "")
auc_tab <- reshape2::dcast(all_res, program ~ cohort, value.var = "auc")
print(auc_tab, row.names = FALSE)

p_tab <- reshape2::dcast(all_res, program ~ cohort, value.var = "padj")
cat("\n", strrep("=", 70), "\n各队列的 BH 校正 p 值\n", sep = "")
print(p_tab, row.names = FALSE)

# 一致性评分：三个队列 AUC 是否都 > 0.6（或都 < 0.4）
wide <- reshape2::dcast(all_res, program ~ cohort, value.var = "auc")
cohort_cols <- setdiff(names(wide), "program")
wide$n_consistent_up <- rowSums(wide[, cohort_cols, drop = FALSE] > 0.6, na.rm = TRUE)
wide$n_consistent_down <- rowSums(wide[, cohort_cols, drop = FALSE] < 0.4, na.rm = TRUE)
wide$mean_auc <- rowMeans(wide[, cohort_cols, drop = FALSE], na.rm = TRUE)
wide <- wide[order(-wide$mean_auc), ]
write_table(wide, file.path(out, "cross_cohort_consistency.csv"))
cat("\n", strrep("=", 70), "\n一致性汇总（mean AUC 与方向一致队列数）\n", sep = "")
print(wide[, c("program", cohort_cols, "mean_auc", "n_consistent_up")], row.names = FALSE)

cat("\n完成\n")
