# =============================================================================
# 22_hs_lesion_types.R — GSE315442（未发表）：引流隧道 vs 非引流隧道 vs 健康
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

x <- load_hs_lesions(cfg)
e <- to_logcpm(x$expr)
e <- id_to_symbol(e)
cat("过滤后:", nrow(e), "基因 x", ncol(e), "样本\n")
s <- score_programs(e)
meta <- x$meta[rownames(s), , drop = FALSE]
write_table(cbind(data.frame(sample = rownames(s)), as.data.frame(s)),
            file.path(out, "program_scores_lesion_types.csv"))

cat("\n=== 三组比较（Kruskal-Wallis）===\n")
res <- do.call(rbind, lapply(colnames(s), function(pg) {
  v <- s[, pg]; g <- meta$lesion_type
  kw <- stats::kruskal.test(v ~ g)
  data.frame(program = pg,
             mean_draining = mean(v[g == "Draining tunnel"]),
             mean_nondraining = mean(v[g == "Non-draining tunnel"]),
             mean_healthy = mean(v[g == "Healthy"]),
             p_kw = kw$p.value, stringsAsFactors = FALSE)
}))
res$padj <- stats::p.adjust(res$p_kw, "BH")
res <- res[order(res$p_kw), ]
write_table(res, file.path(out, "program_lesion_type_comparison.csv"))
print(res, row.names = FALSE)

# 引流 vs 非引流（去掉健康）
cat("\n=== 引流 vs 非引流（Wilcoxon）===\n")
res2 <- do.call(rbind, lapply(colnames(s), function(pg) {
  v <- s[, pg]; g <- meta$lesion_type
  keep <- g %in% c("Draining tunnel", "Non-draining tunnel")
  a <- v[keep & g == "Draining tunnel"]; b <- v[keep & g == "Non-draining tunnel"]
  w <- suppressWarnings(stats::wilcox.test(a, b))
  auc <- mean(outer(a, b, ">")) + 0.5 * mean(outer(a, b, "=="))
  data.frame(program = pg, n_drain = length(a), n_nondrain = length(b),
             mean_drain = mean(a), mean_nondrain = mean(b),
             diff = mean(a) - mean(b), auc = auc, p = w$p.value,
             stringsAsFactors = FALSE)
}))
res2$padj <- stats::p.adjust(res2$p, "BH")
res2 <- res2[order(res2$p), ]
write_table(res2, file.path(out, "program_draining_vs_nondraining.csv"))
print(res2, row.names = FALSE)

# 单细胞层面的差异基因（引流 vs 非引流）
cat("\n=== 引流 vs 非引流：基因层面 DE ===\n")
meta2 <- meta
meta2$grp <- factor(meta2$lesion_type,
                    levels = c("Non-draining tunnel", "Draining tunnel"))
keep2 <- !is.na(meta2$grp)
de <- run_limma(e[, keep2, drop = FALSE], meta2[keep2, , drop = FALSE],
                group_col = "grp", case = "Draining tunnel",
                control = "Non-draining tunnel")
de <- de[order(de$pvalue), ]
write_table(de, file.path(out, "de_draining_vs_nondraining.csv"))
sig <- filter_deg(de, 0.05, 1)
write_table(sig, file.path(out, "deg_draining_vs_nondraining.csv"))
cat("DEG:", nrow(sig), "（上调", sum(sig$logFC > 0), "/ 下调", sum(sig$logFC < 0), "）\n")
cat("Top10:", paste(utils::head(sig$gene, 10), collapse = ", "), "\n")
cat("\n完成\n")
