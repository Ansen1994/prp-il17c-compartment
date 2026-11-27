# =============================================================================
# 20_hs_de.R — HS 核心差异表达
#   (1) 发现集：HS vs 健康（GSE154773）
#   (2) 基线预测：应答者 vs 不答者（GSE213761，仅 V1 + LS）
#   (3) 治疗效应：V1 vs V12（GSE213761，配对）
# =============================================================================
source("R/utils.R"); source("R/hs_data.R"); source("R/de.R")
suppressPackageStartupMessages({library(yaml); library(dplyr)})
set.seed(20261112)
out <- "results/tables"; ensure_dir(out)

cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")

# ---------- 工具：counts -> log2 CPM 过滤低表达 ----------
to_logcpm <- function(mat, min_cpm = 1, min_samples = 3) {
  cpm <- sweep(mat, 2, colSums(mat), "/") * 1e6
  keep <- rowSums(cpm >= min_cpm) >= min_samples
  log2(cpm[keep, , drop = FALSE] + 1)
}

# ============ (1) HS vs 健康 ============
cat("\n", strrep("=", 60), "\n(1) HS vs 健康（发现集 GSE154773）\n", sep = "")
d <- load_hs_discovery(cfg)
expr <- to_logcpm(d$expr)
cat("过滤后:", nrow(expr), "基因 x", ncol(expr), "样本\n")
de1 <- run_limma(expr, d$meta, group_col = "disease", case = "HS", control = "Healthy")
de1 <- de1[order(de1$pvalue), ]
write_table(de1, file.path(out, "de_HS_vs_healthy.csv"))
sig1 <- filter_deg(de1, cfg$de$padj_cut, cfg$de$lfc_cut)
write_table(sig1, file.path(out, "deg_HS_vs_healthy.csv"))
cat(sprintf("DEG: %d（上调 %d / 下调 %d）\n", nrow(sig1),
            sum(sig1$logFC > 0), sum(sig1$logFC < 0)))
cat("Top10 上调:", paste(utils::head(sig1$gene[sig1$logFC > 0], 10), collapse = ", "), "\n")
cat("Top10 下调:", paste(utils::head(sig1$gene[sig1$logFC < 0], 10), collapse = ", "), "\n")

# ============ (2) 基线：应答 vs 不答 ============
cat("\n", strrep("=", 60), "\n(2) 基线预测：responder vs non-responder\n", sep = "")
t1 <- load_hs_tnf(cfg)
m <- t1$meta
# 只用基线（V1）+ 病变皮肤（LS），每个患者一个样本
sel <- m$visit == "V1" & m$site == "LS"
cat("纳入样本:", sum(sel), "（应答",
    sum(m$responder[sel] == "YES"), "/ 不答", sum(m$responder[sel] == "NO"), "）\n")
expr2 <- to_logcpm(t1$expr[, sel, drop = FALSE])
meta2 <- m[sel, , drop = FALSE]
meta2$resp <- factor(meta2$responder, levels = c("NO", "YES"))
de2 <- run_limma(expr2, meta2, group_col = "resp", case = "YES", control = "NO")
de2 <- de2[order(de2$pvalue), ]
write_table(de2, file.path(out, "de_responder_baseline.csv"))
sig2 <- filter_deg(de2, cfg$de$padj_cut, cfg$de$lfc_cut)
write_table(sig2, file.path(out, "deg_responder_baseline.csv"))
cat(sprintf("基线可区分应答的 DEG: %d（padj<%.2f, |log2FC|>%s）\n",
            nrow(sig2), cfg$de$padj_cut, cfg$de$lfc_cut))
if (nrow(sig2)) {
  cat("Top10:", paste(utils::head(sig2$gene[order(sig2$pvalue)], 10), collapse = ", "), "\n")
} else {
  cat("前 10 个最显著（未过阈值）:\n")
  print(utils::head(de2[, c("gene", "logFC", "pvalue", "padj")], 10), row.names = FALSE)
}

# ============ (3) 治疗效应 V1 -> V12（配对，病变皮肤）============
cat("\n", strrep("=", 60), "\n(3) 治疗效应：V1 vs V12（配对）\n", sep = "")
sel3 <- m$site == "LS"
expr3 <- to_logcpm(t1$expr[, sel3, drop = FALSE])
meta3 <- m[sel3, , drop = FALSE]
# 配对的 patient 用 limma 的 duplicateCorrelation 或直接按 responder 分组看变化
# 这里做：每个患者 Δlog2CPM（V12 - V1），再按 responder 分组比较
common_genes <- rownames(expr3)
pairs_ok <- names(which(table(meta3$subject) == 2))
cat("有完整 V1+V12 的患者:", length(pairs_ok), "\n")
delta <- sapply(pairs_ok, function(s) {
  v1 <- expr3[common_genes, which(meta3$subject == s & meta3$visit == "V1")[1]]
  v12 <- expr3[common_genes, which(meta3$subject == s & meta3$visit == "V12")[1]]
  v12 - v1
})
resp_of <- meta3$responder[match(pairs_ok, meta3$subject)]
delta_meta <- data.frame(subject = pairs_ok, responder = resp_of,
                         row.names = pairs_ok, stringsAsFactors = FALSE)
delta_meta$resp <- factor(delta_meta$responder, levels = c("NO", "YES"))
write_table(data.frame(gene = rownames(delta), delta, check.names = FALSE),
            file.path(out, "treatment_delta_per_patient.csv"))
# 应答者治疗前后是否变化（单样本 t，BH 校正）
t_res <- apply(delta[, delta_meta$resp == "YES", drop = FALSE], 1, function(v)
  tryCatch(stats::t.test(v)$p.value, error = function(e) NA))
t_non <- apply(delta[, delta_meta$resp == "NO", drop = FALSE], 1, function(v)
  tryCatch(stats::t.test(v)$p.value, error = function(e) NA))
res3 <- data.frame(
  gene = rownames(delta),
  mean_delta_responder = rowMeans(delta[, delta_meta$resp == "YES", drop = FALSE]),
  mean_delta_nonresponder = rowMeans(delta[, delta_meta$resp == "NO", drop = FALSE]),
  p_responder = t_res, p_nonresponder = t_non, stringsAsFactors = FALSE
)
res3$padj_responder <- stats::p.adjust(res3$p_responder, "BH")
res3$padj_nonresponder <- stats::p.adjust(res3$p_nonresponder, "BH")
res3$interaction <- res3$mean_delta_responder - res3$mean_delta_nonresponder
res3 <- res3[order(res3$p_responder), ]
write_table(res3, file.path(out, "treatment_response_effect.csv"))
cat(sprintf("应答者治疗前后显著变化基因: %d\n", sum(res3$padj_responder < 0.05, na.rm = TRUE)))
cat(sprintf("不答者显著变化基因: %d\n", sum(res3$padj_nonresponder < 0.05, na.rm = TRUE)))
cat("\n完成\n")
