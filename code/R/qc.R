# =============================================================================
# R/qc.R — 质控与样本水平检查（PCA、表达分布、离群样本）
# =============================================================================

#' 样本表达分布（boxplot）
qc_boxplot <- function(expr, meta) {
  df <- as.data.frame(expr)
  long <- tidyr::pivot_longer(cbind(gene = rownames(df), df), -gene,
                              names_to = "sample", values_to = "expr")
  long$group <- meta$group[match(long$sample, rownames(meta))]
  ggplot2::ggplot(long, ggplot2::aes(x = sample, y = expr, fill = group)) +
    ggplot2::geom_boxplot(outlier.size = 0.2, linewidth = 0.25) +
    ggplot2::scale_fill_manual(values = c(Healthy = "#4C9BE8", ETR = "#E8A33D",
                                          PPR = "#D9534F", PhR = "#7B5EA7")) +
    ggplot2::labs(x = NULL, y = "log2 expression", fill = NULL, title = "Sample expression distribution") +
    ggplot2::theme_bw(base_size = 9) +
    ggplot2::theme(axis.text.x = ggplot2::element_blank(), axis.ticks.x = ggplot2::element_blank())
}

#' PCA（取方差最大的 n_top 个基因）
qc_pca <- function(expr, meta, n_top = 2000) {
  v <- apply(expr, 1, stats::var, na.rm = TRUE)
  top <- names(sort(v, decreasing = TRUE))[seq_len(min(n_top, length(v)))]
  pca <- stats::prcomp(t(expr[top, , drop = FALSE]), scale. = TRUE)
  ve <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
  df <- data.frame(PC1 = pca$x[, 1], PC2 = pca$x[, 2],
                   group = meta$group, sample = rownames(meta))
  ggplot2::ggplot(df, ggplot2::aes(PC1, PC2, colour = group)) +
    ggplot2::geom_point(size = 2.2, alpha = 0.85) +
    ggplot2::scale_colour_manual(values = c(Healthy = "#4C9BE8", ETR = "#E8A33D",
                                            PPR = "#D9534F", PhR = "#7B5EA7")) +
    ggplot2::labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]),
                  title = "PCA of samples", colour = NULL) +
    ggplot2::theme_bw(base_size = 11)
}

#' 样本间相关性热图（检查离群样本）
qc_cor_heatmap <- function(expr, meta) {
  v <- apply(expr, 1, stats::var, na.rm = TRUE)
  top <- names(sort(v, decreasing = TRUE))[seq_len(min(2000, length(v)))]
  cm <- stats::cor(expr[top, , drop = FALSE], method = "pearson")
  ann <- data.frame(Group = meta$group, row.names = rownames(meta))
  pheatmap::pheatmap(
    cm, annotation_col = ann, annotation_row = ann,
    show_rownames = FALSE, show_colnames = FALSE,
    annotation_colors = list(Group = c(Healthy = "#4C9BE8", ETR = "#E8A33D",
                                       PPR = "#D9534F", PhR = "#7B5EA7")),
    color = grDevices::colorRampPalette(c("#FFFFFF", "#FDD49E", "#B30000"))(100),
    legend = TRUE, annotation_legend = TRUE,
    main = "Sample-sample correlation (top 2,000 variable genes)", silent = TRUE
  )$gtable
}
