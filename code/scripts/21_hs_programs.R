# =============================================================================
# 21_hs_programs.R — 程序层面分析（小样本的正确做法）
#   (1) HS vs 健康：哪些炎症程序激活
#   (2) 基线：应答者 vs 不答者，程序打分的差异  ← 核心问题
#   (3) 治疗效应：V1 -> V12 程序打分变化（配对）
#   (4) IL-17 阻断（GSE189266）：基线 -> 12 周
# =============================================================================
source("R/utils.R"); source("R/hs_data.R"); source("R/hs_programs.R")
suppressPackageStartupMessages({library(yaml); library(dplyr); library(ggplot2)})
set.seed(20261112)
out <- "results/tables"; ensure_dir(out)
figdir <- "results/figures"; ensure_dir(figdir)

cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")

to_logcpm <- function(mat, min_cpm = 1, min_samples = 3) {
  cpm <- sweep(mat, 2, colSums(mat), "/") * 1e6
  keep <- rowSums(cpm >= min_cpm) >= min_samples
  log2(cpm[keep, , drop = FALSE] + 1)
}

# ============ (1) HS vs 健康 ============
cat("\n", strrep("=", 62), "\n(1) HS vs 健康（GSE154773）\n", sep = "")
d <- load_hs_discovery(cfg)
e1 <- to_logcpm(d$expr)
s1 <- score_programs(e1)
r1 <- compare_groups(s1, d$meta$disease, "HS", "Healthy")
write_table(cbind(data.frame(sample = rownames(s1)), as.data.frame(s1)),
            file.path(out, "program_scores_discovery.csv"))
write_table(r1, file.path(out, "program_HS_vs_healthy.csv"))
cat("程序差异（HS vs 健康）：\n")
print(utils::head(r1, 10), row.names = FALSE)

# ============ (2) 基线应答预测 ============
cat("\n", strrep("=", 62), "\n(2) 基线：应答 vs 不答（GSE213761, V1+LS）\n", sep = "")
t1 <- load_hs_tnf(cfg)
m <- t1$meta
sel <- m$visit == "V1" & m$site == "LS"
e2 <- to_logcpm(t1$expr[, sel, drop = FALSE])
e2 <- entrez_to_symbol(e2)
s2 <- score_programs(e2)
resp <- m$responder[sel]
names(resp) <- rownames(m)[sel]
stopifnot(identical(rownames(s2), names(resp)))
r2 <- compare_groups(s2, resp, "YES", "NO")
write_table(cbind(data.frame(sample = rownames(s2)), as.data.frame(s2)),
            file.path(out, "program_scores_baseline_tnf.csv"))
write_table(r2, file.path(out, "program_responder_baseline.csv"))
cat("基线程序差异（应答 vs 不答）：\n")
print(r2[, c("program", "n_case", "n_control", "mean_case", "mean_control",
             "auc", "p", "padj")], row.names = FALSE)

# ============ (3) 治疗效应（配对）============
cat("\n", strrep("=", 62), "\n(3) 阿达木单抗：V1 -> V12（病变皮肤，配对）\n", sep = "")
sel3 <- m$site == "LS"
e3 <- exprs3 <- to_logcpm(t1$expr[, sel3, drop = FALSE])
e3 <- entrez_to_symbol(e3)
s3 <- score_programs(e3)
meta3 <- m[sel3, , drop = FALSE]
pairs_ok <- names(which(table(meta3$subject) == 2))
b_idx <- vapply(pairs_ok, function(s) which(meta3$subject == s & meta3$visit == "V1")[1], integer(1))
a_idx <- vapply(pairs_ok, function(s) which(meta3$subject == s & meta3$visit == "V12")[1], integer(1))
sb <- s3[b_idx, , drop = FALSE]; rownames(sb) <- pairs_ok
sa <- s3[a_idx, , drop = FALSE]; rownames(sa) <- pairs_ok
# 两者均为「配对 x 程序」
r3 <- compare_paired(sb, sa)
write_table(r3, file.path(out, "program_treatment_tnf_paired.csv"))
cat("治疗前后变化（配对 t，n =", length(pairs_ok), "）：\n")
print(r3, row.names = FALSE)

# 应答者 vs 不答者的变化幅度
resp_pair <- meta3$responder[match(pairs_ok, meta3$subject)]
delta_resp <- as.data.frame(sa - sb, check.names = FALSE)
delta_resp$subject <- pairs_ok
delta_resp$responder <- resp_pair
write_table(delta_resp, file.path(out, "program_delta_by_responder.csv"))
if (length(unique(resp_pair)) == 2) {
  cmp <- do.call(rbind, lapply(names(HS_PROGRAMS), function(pg) {
    if (!pg %in% names(delta_resp)) return(NULL)
    a <- delta_resp[[pg]][resp_pair == "YES"]
    b <- delta_resp[[pg]][resp_pair == "NO"]
    if (length(a) < 2 || length(b) < 2) return(NULL)
    w <- suppressWarnings(stats::wilcox.test(a, b))
    data.frame(program = pg, n_resp = length(a), n_non = length(b),
               delta_resp = mean(a), delta_non = mean(b),
               diff = mean(a) - mean(b), p = w$p.value, stringsAsFactors = FALSE)
  }))
  cmp$padj <- stats::p.adjust(cmp$p, "BH")
  cmp <- cmp[order(cmp$p), ]
  write_table(cmp, file.path(out, "program_delta_responder_vs_non.csv"))
  cat("\n应答者 vs 不答者的治疗诱导变化差异：\n")
  print(cmp, row.names = FALSE)
}

# ============ (4) IL-17RA 阻断（GSE189266）============
cat("\n", strrep("=", 62), "\n(4) 布罗达鲁单抗：Baseline -> Week12\n", sep = "")
t2 <- load_hs_il17(cfg)
m2 <- t2$meta
sel4 <- m2$subtype == "Lesional" & m2$timepoint %in% c("Baseline", "Week12")
cat("纳样本:", sum(sel4), "（",
    paste(names(table(m2$timepoint[sel4])), as.integer(table(m2$timepoint[sel4])),
          sep = "=", collapse = ", "), "）\n")
e4 <- to_logcpm(t2$expr[, sel4, drop = FALSE])
e4 <- entrez_to_symbol(e4)
s4 <- score_programs(e4)
meta4 <- m2[sel4, , drop = FALSE]
# GSE189266 的样本名里没有患者编号（samX11 等），无法配对 -> 做非配对比较
r4 <- compare_groups(s4, meta4$timepoint, "Week12", "Baseline")
write_table(cbind(data.frame(sample = rownames(s4)), as.data.frame(s4)),
            file.path(out, "program_scores_il17.csv"))
write_table(r4, file.path(out, "program_il17_baseline_vs_week12.csv"))
cat("\nIL-17RA 阻断前后（非配对）：\n")
print(r4, row.names = FALSE)

cat("\n完成\n")
