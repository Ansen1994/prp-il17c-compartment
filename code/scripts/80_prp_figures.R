# =============================================================================
# 80_prp_figures.R — PRP 论文主图（Nature 标准 + 指定配色）
#   Fig 1  研究设计与样本结构（PCA + 分组计数）
#   Fig 2  分层差异表达（表皮/真皮火山图 + DEG 重叠）
#   Fig 3  炎症程序评分（区室 × 分组热图 + 箱线图）
#   Fig 4  WGCNA 模块-性状相关（双区室）
#   Fig 5  基线程序评分预测应答（AUC）
#   Fig 6  古塞奇尤单抗治疗前后配对变化
# =============================================================================
source("R/utils.R"); source("R/prp_data.R"); source("R/hs_programs.R")
source("R/theme_nature.R")
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(dplyr); library(tidyr); library(yaml)
})
set.seed(20261112)
figdir <- "results/figures/prp_nature"; ensure_dir(figdir)
tdir <- "results/tables/prp"

cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")
cfg$data$geo_dir <- "data/geo"

d <- load_prp_main(cfg)
expr <- counts_to_logcpm(d$expr)
meta <- d$meta

# ============================ Fig 1：设计与结构 ============================
cat("\nFig 1 ...\n")
v <- apply(expr, 1, stats::var, na.rm = TRUE)
top <- names(sort(v, decreasing = TRUE))[seq_len(2000)]
pca <- stats::prcomp(t(expr[top, , drop = FALSE]), scale. = TRUE)
ve <- round(100 * pca$sdev^2 / sum(pca$sdev^2), 1)
df_pca <- data.frame(
  PC1 = pca$x[, 1], PC2 = pca$x[, 2],
  treatment = factor(meta$treatment, levels = c("control", "responder", "nonresponder")),
  compartment = factor(meta$compartment, levels = c("Epidermis", "Dermis"))
)
p_pca <- ggplot(df_pca, aes(.data$PC1, .data$PC2)) +
  geom_point(aes(fill = .data$treatment, shape = .data$compartment),
             size = 1.9, stroke = 0.25, colour = "grey20", alpha = 0.9) +
  scale_fill_manual(values = PAL_TREATMENT,
                    labels = c(control = "Control", responder = "Responder",
                               nonresponder = "Non-responder"), name = NULL) +
  scale_shape_manual(values = c(Epidermis = 21, Dermis = 24), name = NULL) +
  guides(fill = guide_legend(override.aes = list(shape = 21, colour = "grey20"),
                             order = 1),
         shape = guide_legend(override.aes = list(fill = "grey75", colour = "grey20"),
                              order = 2)) +
  labs(x = sprintf("PC1 (%.1f%%)", ve[1]), y = sprintf("PC2 (%.1f%%)", ve[2]),
       title = "Sample-level structure") +
  theme_nature() +
  theme(legend.position = "right", legend.spacing.y = unit(0.5, "pt"))

df_bar <- meta %>%
  count(compartment, treatment) %>%
  mutate(treatment = factor(treatment, levels = c("control", "responder", "nonresponder")),
         compartment = factor(compartment, levels = c("Epidermis", "Dermis")))
p_bar <- ggplot(df_bar, aes(.data$treatment, .data$n, fill = .data$compartment)) +
  geom_col(position = position_dodge(width = 0.75), width = 0.68,
           colour = "grey30", linewidth = 0.2) +
  geom_text(aes(label = .data$n), position = position_dodge(width = 0.75),
            vjust = -0.45, size = 2.3) +
  scale_fill_manual(values = PAL_COMPARTMENT, name = NULL) +
  scale_x_discrete(labels = c(control = "Control", responder = "Responder",
                              nonresponder = "Non-\nresponder")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
  labs(x = NULL, y = "Samples (n)", title = "Cohort composition") +
  theme_nature() + theme(legend.position = "right")

# 注意：patchwork 1.3.0 的 `&` 运算符失效，主题必须通过 plot_annotation(theme=) 传
f1 <- (p_pca | p_bar) + plot_layout(widths = c(1.35, 1)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(face = "bold", size = 8,
                                                        family = "Arial")))
p1 <- save_nature(f1, file.path(figdir, "Fig1_study_design.png"), 183, 78)
cat("  ->", basename(p1), "\n")

# ============================ Fig 2：分层 DE ============================
cat("\nFig 2 ...\n")
volcano_panel <- function(de, title, padj_cut = 0.05, lfc_cut = 1) {
  d2 <- de[!is.na(de$padj) & is.finite(de$logFC), ]
  d2$status <- factor(ifelse(d2$padj < padj_cut & d2$logFC >= lfc_cut, "Up",
                             ifelse(d2$padj < padj_cut & d2$logFC <= -lfc_cut, "Down", "NS")),
                      levels = c("Up", "Down", "NS"))
  d2$nl <- -log10(pmax(d2$pvalue, 1e-300))
  lab <- d2[d2$status != "NS", ]
  lab <- head(lab[order(lab$padj), ], 8)
  ggplot(d2, aes(.data$logFC, .data$nl, colour = .data$status)) +
    geom_point(size = 0.45, alpha = 0.65, stroke = 0) +
    scale_colour_manual(values = PAL_DEG,
                        labels = c(Up = sprintf("Up (%d)", sum(d2$status == "Up")),
                                   Down = sprintf("Down (%d)", sum(d2$status == "Down")),
                                   NS = "n.s."), name = NULL, drop = FALSE) +
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed",
               linewidth = 0.2, colour = "grey45") +
    geom_hline(yintercept = -log10(padj_cut), linetype = "dashed",
               linewidth = 0.2, colour = "grey45") +
    ggrepel::geom_text_repel(data = lab, aes(label = .data$gene), size = 1.9,
                             max.overlaps = 25, seed = 1, min.segment.length = 0.2,
                             segment.size = 0.15, show.legend = FALSE) +
    labs(x = expression(log[2]~"fold change"), y = expression(-log[10]~italic(P)),
         title = title) +
    theme_nature() + theme(legend.position = c(0.02, 0.98),
                           legend.justification = c(0, 1),
                           legend.background = element_blank())
}

de_e <- read.csv(file.path(tdir, "de_PRP_vs_control_epidermis.csv"), stringsAsFactors = FALSE)
de_d <- read.csv(file.path(tdir, "de_PRP_vs_control_dermis.csv"), stringsAsFactors = FALSE)
p_ve <- volcano_panel(de_e, "Epidermis")
p_vd <- volcano_panel(de_d, "Dermis")

# DEG 重叠：改为 logFC 散点（共享的贴对角线，独有的偏离）——比韦恩图信息量大
sig_e <- read.csv(file.path(tdir, "deg_PRP_vs_control_epidermis.csv"), stringsAsFactors = FALSE)$gene
sig_d <- read.csv(file.path(tdir, "deg_PRP_vs_control_dermis.csv"), stringsAsFactors = FALSE)$gene
cat(sprintf("  DEG: 表皮 %d / 真皮 %d / 共有 %d\n",
            length(sig_e), length(sig_d), length(intersect(sig_e, sig_d))))

mm <- merge(de_e[, c("gene", "logFC")], de_d[, c("gene", "logFC")],
            by = "gene", suffixes = c("_E", "_D"))
mm$class <- ifelse(mm$gene %in% sig_e & mm$gene %in% sig_d, "Shared",
              ifelse(mm$gene %in% sig_e, "Epidermis only",
              ifelse(mm$gene %in% sig_d, "Dermis only", "Not significant")))
mm$class <- factor(mm$class, levels = c("Shared", "Epidermis only", "Dermis only",
                                        "Not significant"))
n_shared <- sum(mm$class == "Shared"); n_e <- sum(mm$class == "Epidermis only")
n_d <- sum(mm$class == "Dermis only")
r_all <- stats::cor(mm$logFC_E, mm$logFC_D)
sh <- mm[mm$class == "Shared", ]
r_sh <- stats::cor(sh$logFC_E, sh$logFC_D)
same <- mean(sign(sh$logFC_E) == sign(sh$logFC_D)) * 100
# 超几何富集（随机期望重叠）
univ <- nrow(mm); exp_ov <- length(sig_e) * length(sig_d) / univ
cat(sprintf("  共享 %d（期望 %.0f，富集 %.2fx）；同向 %.1f%%；r_all=%.3f r_shared=%.3f\n",
            n_shared, exp_ov, n_shared / exp_ov, same, r_all, r_sh))

p_ov <- ggplot(mm, aes(.data$logFC_E, .data$logFC_D)) +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey60") +
  geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey60") +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              linewidth = 0.25, colour = "grey45") +
  geom_point(aes(colour = .data$class, size = .data$class, alpha = .data$class)) +
  scale_colour_manual(values = c(Shared = NATURE_PAL[["pink"]],
                                 `Epidermis only` = NATURE_PAL[["mid_blue"]],
                                 `Dermis only` = "#B39DDB",
                                 `Not significant` = "grey85"), name = NULL) +
  scale_size_manual(values = c(0.55, 0.5, 0.5, 0.22), guide = "none") +
  scale_alpha_manual(values = c(0.85, 0.8, 0.8, 0.45), guide = "none") +
  annotate("text", x = -5.6, y = 5.6, hjust = 0, vjust = 1, size = 1.9,
           family = "Arial", label = sprintf("shared %d", n_shared)) +
  annotate("text", x = 5.6, y = -5.6, hjust = 1, vjust = 0, size = 1.9,
           family = "Arial", label = sprintf("epidermis only %d", n_e)) +
  annotate("text", x = -5.6, y = -5.6, hjust = 0, vjust = 0, size = 1.9,
           family = "Arial", label = sprintf("dermis only %d", n_d)) +
  annotate("text", x = 5.6, y = 5.6, hjust = 1, vjust = 1, size = 1.9,
           family = "Arial",
           label = sprintf("r = %.2f (shared %.2f)\n%.1f%% concordant", r_all, r_sh, same)) +
  coord_cartesian(xlim = c(-6, 6), ylim = c(-6, 6)) +
  labs(x = expression(log[2]~"fold change, epidermis"),
       y = expression(log[2]~"fold change, dermis"),
       title = "Shared and compartment-specific DEGs") +
  theme_nature() +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        legend.text = element_text(size = 4.8),
        legend.key.size = unit(5, "pt"),
        plot.title = element_text(size = 7))

# 2d：跨队列一致性（发现集表皮 logFC vs 独立队列 logFC）
cc <- read.csv(file.path(tdir, "crosscohort_consistency.csv"), stringsAsFactors = FALSE)
cc$consistent <- as.logical(cc$consistent)
conc <- 100 * mean(sign(cc$logFC_main) == sign(cc$logFC_val), na.rm = TRUE)
rho_cc <- suppressWarnings(stats::cor.test(cc$logFC_main, cc$logFC_val,
                                           method = "spearman", exact = FALSE))
cat(sprintf("  跨队列：n=%d，方向一致率=%.1f%%，rho=%.3f\n",
            nrow(cc), conc, unname(rho_cc$estimate)))

p_cc <- ggplot(cc, aes(.data$logFC_main, .data$logFC_val)) +
  geom_hline(yintercept = 0, linewidth = 0.2, colour = "grey65") +
  geom_vline(xintercept = 0, linewidth = 0.2, colour = "grey65") +
  geom_point(aes(colour = .data$consistent), size = 0.34, alpha = 0.55, stroke = 0) +
  geom_smooth(method = "lm", formula = y ~ x, se = FALSE,
              linewidth = 0.35, colour = "grey20") +
  scale_colour_manual(values = c(`TRUE` = NATURE_PAL[["blue_grey_d"]],
                                 `FALSE` = NATURE_PAL[["pink"]]),
                      labels = c(`TRUE` = "Concordant", `FALSE` = "Discordant"), name = NULL) +
  annotate("text", x = Inf, y = -Inf, hjust = 1.04, vjust = -0.7, size = 2.1,
           family = "Arial",
           label = sprintf("%d genes; directional concordance %.1f%%; \u03c1 = %.2f",
                           nrow(cc), conc, unname(rho_cc$estimate))) +
  labs(x = expression(log[2]~"fold change (discovery epidermis)"),
       y = expression(log[2]~"fold change (validation cohort)"),
       title = "Cross-cohort reproducibility") +
  theme_nature() +
  guides(colour = guide_legend(override.aes = list(size = 1.6))) +
  theme(legend.position = "top", legend.direction = "horizontal",
        legend.text = element_text(size = 5), legend.margin = margin(0, 0, 0, 0))

f2 <- ((p_ve | p_vd | p_ov) + plot_layout(widths = c(1, 1, 1))) / p_cc +
  plot_layout(heights = c(1, 0.92)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(face = "bold", size = 8,
                                                        family = "Arial")))
p2 <- save_nature(f2, file.path(figdir, "Fig2_stratified_DE.png"), 183, 118)
cat("  ->", basename(p2), "\n")

cat("\nFig 1-2 完成。\n")

# ---- 导出面板对象，供 123 重新组合 ----
saveRDS(list(p_pca = p_pca, p_bar = p_bar, p_ve = p_ve, p_vd = p_vd,
             p_ov = p_ov, p_cc = p_cc),
        file.path(tdir, "panels_80.rds"))
cat("  面板对象已导出: panels_80.rds\n")
