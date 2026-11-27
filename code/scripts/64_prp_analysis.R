# =============================================================================
# 64_prp_analysis.R — PRP 核心分析
#   (1) PRP vs 健康：分层（表皮 / 真皮）差异表达，用基线样本避免治疗干扰
#   (2) 炎症程序打分：treatment × compartment 四格比较
#   (3) 基线程序打分预测古塞奇尤单抗应答
#   (4) 治疗前后配对变化（V1 -> V6）
# =============================================================================
source("R/utils.R"); source("R/prp_data.R"); source("R/de.R"); source("R/hs_programs.R")
suppressPackageStartupMessages({library(yaml); library(dplyr)})
set.seed(20261112)
out <- "results/tables/prp"; ensure_dir(out)

cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")
cfg$data$geo_dir <- "data/geo"

to_logcpm <- function(mat, min_cpm = 1, min_samples = 3) {
  cpm <- sweep(mat, 2, colSums(mat), "/") * 1e6
  keep <- rowSums(cpm >= min_cpm) >= min_samples
  log2(cpm[keep, , drop = FALSE] + 1)
}

d <- load_prp_main(cfg)
expr_all <- to_logcpm(d$expr)
meta <- d$meta
cat("过滤后:", nrow(expr_all), "基因 ×", ncol(expr_all), "样本\n")

# ============ (1) PRP vs 健康，分层 DE（仅基线 V1）============
cat("\n", strrep("=", 66), "\n(1) 分层差异表达（基线样本）\n", sep = "")
base_sel <- is.na(meta$visit) | meta$visit == "V1"
res_de <- list()
for (comp in c("Epidermis", "Dermis")) {
  sel <- base_sel & meta$compartment == comp
  e <- expr_all[, sel, drop = FALSE]
  m <- meta[sel, , drop = FALSE]
  m$grp <- factor(ifelse(m$cohort == "PRP", "PRP", "Control"),
                  levels = c("Control", "PRP"))
  cat(sprintf("\n-- %s：PRP %d vs 对照 %d --\n", comp,
              sum(m$grp == "PRP"), sum(m$grp == "Control")))
  if (min(table(m$grp)) < 3) { cat("  样本不足，跳过\n"); next }
  de <- run_limma(e, m, "grp", "PRP", "Control")
  de <- de[order(de$pvalue), ]
  write_table(de, file.path(out, paste0("de_PRP_vs_control_", tolower(comp), ".csv")))
  sig <- filter_deg(de, cfg$de$padj_cut, cfg$de$lfc_cut)
  write_table(sig, file.path(out, paste0("deg_PRP_vs_control_", tolower(comp), ".csv")))
  cat(sprintf("  DEG: %d（上调 %d / 下调 %d）\n", nrow(sig),
              sum(sig$logFC > 0), sum(sig$logFC < 0)))
  if (nrow(sig)) {
    cat("  Top8 上调:", paste(utils::head(sig$gene[sig$logFC > 0], 8), collapse = ", "), "\n")
    cat("  Top8 下调:", paste(utils::head(sig$gene[sig$logFC < 0], 8), collapse = ", "), "\n")
  }
  res_de[[comp]] <- sig
}

# 表皮 vs 真皮的 DEG 重叠
if (length(res_de) == 2) {
  v <- list(Epidermis = res_de$Epidermis$gene, Dermis = res_de$Dermis$gene)
  cat("\n-- 表皮 vs 真皮 DEG 重叠 --\n")
  cat("  仅表皮:", length(setdiff(v$Epidermis, v$Dermis)),
      " 仅真皮:", length(setdiff(v$Dermis, v$Epidermis)),
      " 共有:", length(intersect(v$Epidermis, v$Dermis)), "\n")
  shared <- intersect(v$Epidermis, v$Dermis)
  write_table(data.frame(gene = shared), file.path(out, "deg_shared_Epidermis_Dermis.csv"))
}

# ============ (2) 程序打分：treatment × compartment ============
cat("\n", strrep("=", 66), "\n(2) 炎症程序打分（全样本）\n", sep = "")
s <- score_programs(expr_all)
meta_s <- meta[rownames(s), , drop = FALSE]
stopifnot(identical(rownames(meta_s), rownames(s)))
write_table(cbind(data.frame(sample = rownames(s), meta_s), as.data.frame(s)),
            file.path(out, "program_scores.csv"))

cat("\n-- 各格程序均值（treatment × compartment）--\n")
for (pg in colnames(s)) {
  cat(sprintf("%-14s", pg))
  for (tr in c("control", "responder", "nonresponder")) {
    for (cp in c("Epidermis", "Dermis")) {
      v <- s[meta_s$treatment == tr & meta_s$compartment == cp, pg]
      cat(sprintf("  %s/%s=%5.2f", substr(tr, 1, 4), substr(cp, 1, 3), mean(v)))
    }
  }
  cat("\n")
}

# 统计：PRP(基线) vs 对照，分层
cat("\n-- 程序层面 PRP vs 对照（基线，分层）--\n")
for (comp in c("Epidermis", "Dermis")) {
  sel <- base_sel & meta_s$compartment == comp
  sc <- s[sel, , drop = FALSE]
  grp <- ifelse(meta_s$cohort[sel] == "PRP", "PRP", "Control")
  if (min(table(grp)) < 3) next
  r <- compare_groups(sc, grp, "PRP", "Control")
  r$compartment <- comp
  write_table(r, file.path(out, paste0("program_PRP_vs_control_", tolower(comp), ".csv")))
  cat(sprintf("\n  %s（PRP %d vs 对照 %d）：\n", comp, sum(grp == "PRP"), sum(grp == "Control")))
  print(r[, c("program", "mean_case", "mean_control", "auc", "p", "padj")], row.names = FALSE)
}

# ============ (3) 基线预测应答 ============
cat("\n", strrep("=", 66), "\n(3) 基线程序打分预测应答\n", sep = "")
for (comp in c("Epidermis", "Dermis")) {
  sel <- base_sel & meta_s$compartment == comp &
    meta_s$treatment %in% c("responder", "nonresponder")
  if (sum(sel) < 6) { cat("\n", comp, "：样本不足（", sum(sel), "），跳过\n", sep = ""); next }
  sc <- s[sel, , drop = FALSE]
  tr <- meta_s$treatment[sel]
  cat(sprintf("\n  %s：应答 %d vs 不答 %d\n", comp,
              sum(tr == "responder"), sum(tr == "nonresponder")))
  if (min(table(tr)) < 2) { cat("  每组不足 2，跳过\n"); next }
  r <- compare_groups(sc, tr, "responder", "nonresponder")
  r$compartment <- comp
  write_table(r, file.path(out, paste0("program_response_baseline_", tolower(comp), ".csv")))
  print(r[, c("program", "mean_case", "mean_control", "auc", "p", "padj")], row.names = FALSE)
}

# ============ (4) 治疗前后配对（V1 -> V6）============
cat("\n", strrep("=", 66), "\n(4) 治疗前后配对（V1 -> V6）\n", sep = "")
for (comp in c("Epidermis", "Dermis")) {
  sub <- meta_s[meta_s$compartment == comp &
                  meta_s$visit %in% c("V1", "V6"), , drop = FALSE]
  pts <- names(which(table(sub$patient) == 2))
  if (!length(pts)) { cat("\n  ", comp, "：无完整配对\n", sep = ""); next }
  b <- s[rownames(sub)[match(pts, sub$patient) + 0], , drop = FALSE]  # 占位
  # 更稳的写法：逐个患者取 V1 与 V6
  idx1 <- vapply(pts, function(p) which(sub$patient == p & sub$visit == "V1")[1], integer(1))
  idx6 <- vapply(pts, function(p) which(sub$patient == p & sub$visit == "V6")[1], integer(1))
  sb <- s[rownames(sub)[idx1], , drop = FALSE]
  sa <- s[rownames(sub)[idx6], , drop = FALSE]
  rownames(sb) <- rownames(sa) <- pts
  r <- compare_paired(sb, sa)
  r$compartment <- comp
  r$n_pairs <- length(pts)
  write_table(r, file.path(out, paste0("program_visit_change_", tolower(comp), ".csv")))
  cat(sprintf("\n  %s（%d 对）：\n", comp, length(pts)))
  print(r, row.names = FALSE)
}

cat("\n完成\n")
