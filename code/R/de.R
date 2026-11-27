# =============================================================================
# R/de.R — limma 差异表达
# =============================================================================

#' 通用 limma DE
#' @param expr genes x samples（log2 尺度）
#' @param meta 样本元数据，行顺序与 expr 列一致
#' @param group_col 分组列名
#' @param case 实验组标签（可为多个，合并为一组）
#' @param control 对照组标签
#' @return tibble：gene, logFC, AveExpr, t, P.Value, adj.P.Val, B
run_limma <- function(expr, meta, group_col = "group", case, control) {
  if (!all(colnames(expr) == rownames(meta))) {
    stop("expr 列顺序与 meta 行顺序不一致", call. = FALSE)
  }
  grp <- as.character(meta[[group_col]])
  keep <- grp %in% c(case, control)
  expr <- expr[, keep, drop = FALSE]
  grp <- grp[keep]
  y <- factor(ifelse(grp %in% case, "Case", "Control"), levels = c("Control", "Case"))
  if (min(table(y)) < 3) {
    log_warn("每组样本数 < 3，DE 结果不稳定：", paste(names(table(y)), table(y), sep = "=",
                                                 collapse = ", "))
  }
  design <- stats::model.matrix(~y)
  fit <- limma::lmFit(expr, design)
  fit <- limma::eBayes(fit, trend = TRUE, robust = TRUE)
  tt <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "P")
  tibble::tibble(
    gene = rownames(tt), logFC = tt$logFC, AveExpr = tt$AveExpr,
    t = tt$t, pvalue = tt$P.Value, padj = tt$adj.P.Val, B = tt$B
  )
}

#' 按阈值筛选显著基因
filter_deg <- function(de, padj_cut = 0.05, lfc_cut = 1) {
  de[!is.na(de$padj) & de$padj < padj_cut & abs(de$logFC) > lfc_cut, , drop = FALSE]
}

#' 主分析：整体 + 各亚型 vs 健康
run_de_main <- function(data, cfg) {
  expr <- data$expr; meta <- data$meta
  dcfg <- cfg$de
  out <- list()
  out$rosacea_vs_healthy <- run_limma(expr, meta, "disease", "Rosacea", "Healthy")
  for (s in c("ETR", "PPR", "PhR")) {
    out[[paste0(s, "_vs_healthy")]] <- run_limma(expr, meta, "group", s, "Healthy")
  }
  out
}
