# =============================================================================
# R/plots.R — DE 相关图（火山图、热图）
# =============================================================================

theme_pub <- function(base_size = 11) {
  ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                   plot.title = ggplot2::element_text(face = "bold"))
}

#' 火山图
plot_volcano <- function(de, title, padj_cut = 0.05, lfc_cut = 1, n_label = 12) {
  d <- de[!is.na(de$padj) & is.finite(de$logFC), , drop = FALSE]
  d$status <- ifelse(d$padj < padj_cut & d$logFC >= lfc_cut, "Up",
                     ifelse(d$padj < padj_cut & d$logFC <= -lfc_cut, "Down", "NS"))
  d$status <- factor(d$status, levels = c("Up", "Down", "NS"))
  d$neglog10 <- -log10(pmax(d$pvalue, 1e-300))

  lab <- d[d$status != "NS", , drop = FALSE]
  lab <- utils::head(lab[order(lab$padj), , drop = FALSE], n_label)

  p <- ggplot2::ggplot(d, ggplot2::aes(.data$logFC, .data$neglog10, colour = .data$status)) +
    ggplot2::geom_point(size = 0.8, alpha = 0.75) +
    ggplot2::scale_colour_manual(values = c(Up = "#D73027", Down = "#4575B4", NS = "grey80"),
                                 drop = FALSE) +
    ggplot2::geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed",
                        linewidth = 0.3, colour = "grey40") +
    ggplot2::geom_hline(yintercept = -log10(padj_cut), linetype = "dashed",
                        linewidth = 0.3, colour = "grey40") +
    ggplot2::labs(x = "log2 fold change", y = "-log10(P)", colour = NULL, title = title,
                  subtitle = sprintf("padj < %.2f, |log2FC| > %s", padj_cut, lfc_cut)) +
    theme_pub()

  if (nrow(lab) && requireNamespace("ggrepel", quietly = TRUE)) {
    p <- p + ggrepel::geom_text_repel(data = lab, ggplot2::aes(label = .data$gene),
                                      size = 2.6, max.overlaps = 30, seed = 1,
                                      show.legend = FALSE)
  }
  p
}

#' top DEG 热图（按行 z-score）
plot_deg_heatmap <- function(expr, meta, degs, n = 50, title = "Top DEGs") {
  genes <- utils::head(degs$gene[order(degs$padj)], n)
  genes <- intersect(genes, rownames(expr))
  if (!length(genes)) return(NULL)
  mat <- expr[genes, , drop = FALSE]
  mat <- t(scale(t(mat)))
  ann <- data.frame(Group = meta$group, row.names = rownames(meta))
  pheatmap::pheatmap(
    mat, annotation_col = ann, cluster_cols = TRUE, cluster_rows = TRUE,
    show_colnames = FALSE, fontsize_row = 6,
    annotation_colors = list(Group = c(Healthy = "#4C9BE8", ETR = "#E8A33D",
                                       PPR = "#D9534F", PhR = "#7B5EA7")),
    color = grDevices::colorRampPalette(c("#2166AC", "#F7F7F7", "#B2182B"))(100),
    main = title, silent = TRUE
  )$gtable
}
