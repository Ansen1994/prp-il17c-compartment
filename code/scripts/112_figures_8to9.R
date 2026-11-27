# =============================================================================
# 112_figures_8to9.R — 新增主图 Fig 8 / Fig 9（Nature 标准 + 项目配色）
#   Fig 8  IL-17 配体家族 × 区室：热图 + 区室内共表达散点（IL17C–CCL20 vs IL17C–IL17A）
#   Fig 9  区室结构的跨疾病对照：程序 AUC（PRP GeoMx + 三个 Visium 疾病）+ 配体检出率
#   数据来源：results/tables/prp/{il17_family_compartment,spatial_psoriasis_compartment_auc,
#            spatial_compartment_comparison,spatial_ligand_abundance}.csv
# =============================================================================
source("R/utils.R"); source("R/theme_nature.R")
suppressPackageStartupMessages({
  library(ggplot2); library(patchwork); library(dplyr); library(tidyr)
})
figdir <- "results/figures/prp_nature"; ensure_dir(figdir)
tdir <- "results/tables/prp"

TAG <- theme(plot.tag = element_text(face = "bold", size = 8, family = "Arial"))

# ============================ Fig 8a：热图 ============================
cat("\nFig 8 ...\n")
d <- read.csv(file.path(tdir, "il17_family_compartment.csv"), stringsAsFactors = FALSE)
# 两区室都未测到的基因（IL23R 未过表达过滤）不画进热图，图注中注明
d <- d[!(is.na(d$epi_logFC) & is.na(d$der_logFC)), ]

lab_family <- c(`IL-17 ligand` = "IL-17 ligands", `IL-17 receptor` = "Receptors",
                `IL-23 axis` = "IL-23 axis", `IL-17 downstream` = "IL-17 effectors",
                `IL-1 family` = "IL-1 / IL-36 family")
fam_levels <- names(lab_family)
# 基因顺序：先按家族，再按文件原顺序（面板内自上而下）
gene_levels <- d$gene
long8 <- d %>%
  select(family, gene, epi_logFC, epi_padj, der_logFC, der_padj) %>%
  pivot_longer(c(epi_logFC, epi_padj, der_logFC, der_padj),
               names_to = c("comp", "field"), names_pattern = "^(epi|der)_(.*)$") %>%
  pivot_wider(names_from = field, values_from = value) %>%
  mutate(comp = factor(ifelse(comp == "epi", "Epidermis", "Dermis"),
                       levels = c("Epidermis", "Dermis")),
         family = factor(lab_family[family], levels = unname(lab_family)),
         gene = factor(gene, levels = rev(gene_levels)))

star <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**",
                      ifelse(p < 0.05, "*", ""))))
long8$label <- paste0(formatC(long8$logFC, format = "f", digits = 1), star(long8$padj))
long8$label[is.na(long8$logFC)] <- ""

# 每条家族最后一行画分隔线（用 family 索引判断）
p8a <- ggplot(long8, aes(.data$comp, .data$gene, fill = .data$logFC)) +
  geom_tile(colour = "white", linewidth = 0.35) +
  geom_text(aes(label = .data$label), size = 1.7, family = "Arial", colour = "grey10") +
  facet_grid(family ~ ., scales = "free_y", space = "free_y",
             labeller = labeller(family = label_wrap_gen(16))) +
  scale_fill_gradient2(low = NATURE_PAL[["mid_blue"]], mid = "#FFFFFF",
                       high = NATURE_PAL[["pink"]], midpoint = 0,
                       limits = c(-6, 6), oob = scales::squish,
                       name = "log2FC\n(PRP vs control)") +
  labs(x = NULL, y = NULL, title = "IL-17 family genes by compartment", tag = "a") +
  theme_nature(base_size = 6) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(size = 5.6, angle = 0, hjust = 0.5),
        axis.text.y = element_text(size = 4.9, face = "italic"),
        strip.text.y = element_text(size = 4.9, angle = 0, face = "bold", hjust = 0),
        strip.background.y = element_rect(fill = "grey96", colour = NA),
        panel.spacing.y = unit(1.2, "pt"),
        legend.position = "right",
        legend.title = element_text(size = 5),
        legend.text = element_text(size = 4.6),
        legend.key.height = unit(14, "pt"), legend.key.width = unit(5, "pt"),
        plot.title = element_text(size = 6.4))

# ============================ Fig 8b/c：区内共表达 ============================
cache <- readRDS(file.path(tdir, "_il17c_cache.rds"))
expr <- cache$expr; meta <- cache$meta; base_sel <- cache$base_sel
sel_e <- base_sel & meta$compartment == "Epidermis" & meta$cohort == "PRP"
e <- expr[, sel_e, drop = FALSE]

# 副标题里的 adj. P 取自 106 号脚本的正式结果表，保证图文一致
cors <- read.csv(file.path(tdir, "il17c_correlations.csv"), stringsAsFactors = FALSE)
adjp <- function(g) {
  v <- cors$padj[cors$compartment == "Epidermis" & cors$gene == g]
  if (!length(v) || is.na(v)) NA_real_ else v[1]
}

scat <- function(ygene, title, tag) {
  x <- as.numeric(e["IL17C", ]); y <- as.numeric(e[ygene, ])
  ct <- suppressWarnings(stats::cor.test(x, y, method = "spearman", exact = FALSE))
  pa <- adjp(ygene)
  df <- data.frame(x = x, y = y)
  ggplot(df, aes(.data$x, .data$y)) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
                colour = NATURE_PAL[["blue_grey_d"]], fill = NATURE_PAL[["grey_pale"]],
                linewidth = 0.35) +
    geom_point(size = 0.9, shape = 21, stroke = 0.15,
               fill = NATURE_PAL[["pale_pink"]], colour = "grey25") +
    labs(x = expression(italic(IL17C)~"log2(CPM+1)"), y = bquote(italic(.(ygene))~"log2(CPM+1)"),
         title = title, tag = tag,
         subtitle = sprintf("\u03c1 = %.3f; adj. P = %s (n = %d)", ct$estimate,
                            formatC(pa, format = "e", digits = 1), length(x))) +
    theme_nature(base_size = 6) +
    theme(plot.tag = element_text(face = "bold", size = 8, family = "Arial"),
          plot.subtitle = element_text(size = 5, colour = "grey25"),
          plot.title = element_text(size = 6.2))
}
p8b <- scat("CCL20", "Epidermal IL-17C vs CCL20", "b")
p8c <- scat("IL17A", "Epidermal IL-17C vs IL-17A", "c")

# ============================ Fig 8d：配体选择性的森林图 ============================
# 区室差距以样本间 SD 为单位；CI 由区内 bootstrap 得到，P 取自 118 号脚本的置换检验
gp <- read.csv(file.path(tdir, "ligand_compartment_gaps.csv"), stringsAsFactors = FALSE)
sel_g <- c("IL17C", "IL17A", "IL17F", "IL25", "IL36A", "IL36G", "CCL20", "DEFB4A")
gp <- gp[gp$gene %in% sel_g, ]
prp_sel <- base_sel & meta$cohort == "PRP"
ep <- expr[gp$gene, prp_sel & meta$compartment == "Epidermis", drop = FALSE]
de <- expr[gp$gene, prp_sel & meta$compartment == "Dermis", drop = FALSE]
zgap <- function(g) {
  a <- as.numeric(ep[g, ]); b <- as.numeric(de[g, ])
  s <- stats::sd(c(a, b)); if (!is.finite(s) || s == 0) return(c(0, 0, 0))
  c(mean((a - mean(c(a, b))) / s) - mean((b - mean(c(a, b))) / s),
    stats::quantile(replicate(2000, {
      aa <- sample(a, length(a), TRUE); bb <- sample(b, length(b), TRUE)
      m <- mean(c(aa, bb)); s2 <- stats::sd(c(aa, bb))
      mean((aa - m) / s2) - mean((bb - m) / s2)
    }), c(0.025, 0.975)))
}
ci <- t(vapply(gp$gene, zgap, numeric(3)))
gp$gap <- gp$beta_PRP
gp$lo <- ci[, 2]; gp$hi <- ci[, 3]
gp$gene <- factor(gp$gene, levels = gp$gene[order(gp$gap)])
gp$sig <- ifelse(gp$p_perm_PRP < 0.001, "***",
                 ifelse(gp$p_perm_PRP < 0.01, "**", ifelse(gp$p_perm_PRP < 0.05, "*", "")))
p8d <- ggplot(gp, aes(.data$gap, .data$gene)) +
  geom_vline(xintercept = 0, linetype = "dotted", linewidth = 0.22, colour = "grey35") +
  geom_errorbarh(aes(xmin = .data$lo, xmax = .data$hi), height = 0.22,
                 linewidth = 0.35, colour = NATURE_PAL[["blue_grey_d"]]) +
  geom_point(aes(colour = .data$gap > 0), size = 1.5, show.legend = FALSE) +
  scale_colour_manual(values = c(`TRUE` = NATURE_PAL[["pink"]],
                                 `FALSE` = NATURE_PAL[["mid_blue"]])) +
  geom_text(aes(label = .data$sig), hjust = -0.35, size = 2.2, family = "Arial") +
  labs(x = "Compartment gap (epidermis − dermis, SD)", y = NULL, tag = "d",
       title = "Ligand selectivity") +
  theme_nature(base_size = 6) +
  theme(plot.tag = element_text(face = "bold", size = 8, family = "Arial"),
        plot.title = element_text(size = 6.4),
        axis.text.y = element_text(face = "italic", size = 5.6))

# ============================ Fig 8e：IL-36 / IL-37 的区室地理 ============================
g36 <- c("IL36A", "IL36G", "IL36B", "IL36RN", "IL37")
d36 <- d[d$gene %in% g36, c("gene", "epi_logFC", "der_logFC", "epi_padj", "der_padj")]
l36 <- tidyr::pivot_longer(d36, c("epi_logFC", "der_logFC"),
                           names_to = "comp", values_to = "logFC")
l36$comp <- factor(ifelse(l36$comp == "epi_logFC", "Epidermis", "Dermis"),
                   levels = c("Epidermis", "Dermis"))
l36$padj <- ifelse(l36$comp == "Epidermis", d36$epi_padj[match(l36$gene, d36$gene)],
                   d36$der_padj[match(l36$gene, d36$gene)])
l36$star <- ifelse(is.na(l36$padj), "", ifelse(l36$padj < 0.001, "***",
                    ifelse(l36$padj < 0.01, "**", ifelse(l36$padj < 0.05, "*", ""))))
l36$gene <- factor(l36$gene, levels = c("IL36A", "IL36G", "IL36B", "IL36RN", "IL37"))
p8e <- ggplot(l36, aes(.data$gene, .data$logFC, fill = .data$comp)) +
  geom_hline(yintercept = 0, linewidth = 0.22, colour = "grey45") +
  geom_col(position = position_dodge(width = 0.75), width = 0.68,
           colour = "grey25", linewidth = 0.15) +
  geom_text(aes(label = .data$star, y = .data$logFC + sign(.data$logFC) * 0.35),
            position = position_dodge(width = 0.75), size = 2, family = "Arial") +
  scale_fill_manual(values = c(Epidermis = NATURE_PAL[["mid_blue"]],
                               Dermis = NATURE_PAL[["blue_grey_d"]]), name = NULL) +
  labs(x = NULL, y = expression(log[2]~"fold change"), tag = "e",
       title = "IL-36 / IL-37 geography differs from IL-17C") +
  theme_nature(base_size = 6) +
  theme(plot.tag = element_text(face = "bold", size = 8, family = "Arial"),
        plot.title = element_text(size = 6.2),
        axis.text.x = element_text(face = "italic", size = 5.6),
        legend.position = "top", legend.direction = "horizontal")

fig8 <- ((p8a | (p8b / p8c + plot_layout(heights = c(1, 1)))) +
           plot_layout(widths = c(1.05, 1))) /
  (p8d | p8e) +
  plot_layout(heights = c(1.25, 1)) +
  plot_annotation()
f8 <- save_nature(fig8, file.path(figdir, "Fig8_il17c_compartment.png"),
                  width_mm = 165, height_mm = 185, dpi = 600)
ggplot2::ggsave(file.path(figdir, "Fig8_il17c_compartment.pdf"), fig8,
                width = 165, height = 185, units = "mm",
                device = grDevices::cairo_pdf, bg = "white")
cat("  Fig8:", basename(f8), "\n")

# ============================ Fig 9a：跨疾病区室 AUC ============================
cat("\nFig 9 ...\n")
auc <- read.csv(file.path(tdir, "spatial_psoriasis_compartment_auc.csv"), stringsAsFactors = FALSE)
geo <- read.csv(file.path(tdir, "spatial_compartment_comparison.csv"), stringsAsFactors = FALSE)

progs <- c("IL17_axis", "Neutrophil", "Keratinocyte", "TNF_NFKB", "TypeI_IFN",
           "B_plasma", "Angiogenesis", "T_cell", "Complement", "Fibrosis")
lab_prog <- c(IL17_axis = "IL-17 axis", Neutrophil = "Neutrophil",
              Keratinocyte = "Keratinocyte", TNF_NFKB = "TNF/NF-\u03baB",
              TypeI_IFN = "Type I IFN", B_plasma = "B/plasma",
              Angiogenesis = "Angiogenesis", T_cell = "T cell",
              Complement = "Complement", Fibrosis = "Fibrosis")

a9 <- auc %>%
  filter(type == "program", feature %in% progs) %>%
  transmute(program = feature, condition = disease, auc = auc)
# PRP 的 GeoMx 结果作为同一张图的参照系列（平台不同，图注中声明）
a9 <- bind_rows(a9, data.frame(program = geo$program, condition = "PRP (GeoMx)",
                               auc = geo$auc, stringsAsFactors = FALSE))
a9$condition <- factor(a9$condition,
                       levels = c("PRP (GeoMx)", "psoriasis", "lichen planus", "atopic dermatitis"),
                       labels = c("PRP\n(GeoMx)", "Psoriasis", "Lichen planus", "Atopic dermatitis"))
a9$program <- factor(a9$program, levels = rev(progs), labels = rev(lab_prog[progs]))

p9a <- ggplot(a9, aes(.data$auc, .data$program, colour = .data$condition)) +
  annotate("rect", xmin = 0.65, xmax = 1.02, ymin = -Inf, ymax = Inf,
           fill = NATURE_PAL[["pale_pink"]], alpha = 0.35) +
  annotate("rect", xmin = -0.02, xmax = 0.35, ymin = -Inf, ymax = Inf,
           fill = NATURE_PAL[["pale_blue"]], alpha = 0.45) +
  geom_vline(xintercept = c(0.35, 0.65), linetype = "dashed", linewidth = 0.22, colour = "grey45") +
  geom_vline(xintercept = 0.5, linetype = "dotted", linewidth = 0.22, colour = "grey25") +
  geom_point(size = 1.5, position = position_dodge(width = 0.62)) +
  scale_colour_manual(values = c("PRP\n(GeoMx)" = NATURE_PAL[["blue_grey_d"]],
                                 "Psoriasis" = NATURE_PAL[["pink"]],
                                 "Lichen planus" = "#B39DDB",
                                 "Atopic dermatitis" = NATURE_PAL[["mid_blue"]]),
                      name = NULL) +
  scale_x_continuous(limits = c(0, 1.02), breaks = c(0, 0.35, 0.5, 0.65, 1)) +
  labs(x = "Compartment AUC (epidermis-like vs immune-like)", y = NULL, tag = "a",
       title = "IL-17 program is epidermis-skewed beyond PRP") +
  theme_nature(base_size = 6) +
  theme(legend.position = "right", legend.text = element_text(size = 4.8),
        axis.text.y = element_text(size = 5.4),
        plot.title = element_text(size = 6.4))

# ============================ Fig 9b：配体检出率 ============================
ab <- read.csv(file.path(tdir, "spatial_ligand_abundance.csv"), stringsAsFactors = FALSE)
lig <- c("IL17A", "IL17C", "IL17F", "IL36G", "DEFB4A", "S100A7")
ab9 <- ab %>%
  filter(gene %in% lig) %>%
  mutate(gene = factor(gene, levels = lig),
         disease = factor(disease, levels = c("psoriasis", "lichen planus", "atopic dermatitis"),
                          labels = c("Psoriasis", "Lichen planus", "Atopic dermatitis")))

p9b <- ggplot(ab9, aes(.data$gene, .data$pct_detected, fill = .data$disease)) +
  geom_col(position = position_dodge(width = 0.78), width = 0.7,
           colour = "grey25", linewidth = 0.15) +
  scale_fill_manual(values = c("Psoriasis" = NATURE_PAL[["pink"]],
                               "Lichen planus" = "#B39DDB",
                               "Atopic dermatitis" = NATURE_PAL[["mid_blue"]]), name = NULL) +
  scale_y_continuous(trans = "log1p", breaks = c(0, 0.5, 1, 5, 20, 60)) +
  labs(x = NULL, y = "% of lesional spots with \u22651 count", tag = "b",
       title = "IL-17 ligand mRNA is below the Visium detection floor") +
  theme_nature(base_size = 6) +
  theme(axis.text.x = element_text(face = "italic", size = 5.4),
        legend.position = "right", legend.text = element_text(size = 4.8),
        plot.title = element_text(size = 6.2))

fig9 <- (p9a / p9b) +
  plot_layout(heights = c(1.35, 1)) +
  plot_annotation()
f9 <- save_nature(fig9, file.path(figdir, "Fig9_compartment_control.png"),
                  width_mm = 140, height_mm = 130, dpi = 600)
ggplot2::ggsave(file.path(figdir, "Fig9_compartment_control.pdf"), fig9,
                width = 140, height = 130, units = "mm",
                device = grDevices::cairo_pdf, bg = "white")
cat("  Fig9:", basename(f9), "\n")

cat("\n完成：Fig8 / Fig9 已输出到", figdir, "\n")

# ---- 导出面板对象，供 123 重新组合 ----
saveRDS(list(p8a = p8a, p8b = p8b, p8c = p8c, p8d = p8d, p8e = p8e,
             p9a = p9a, p9b = p9b),
        file.path(tdir, "panels_112.rds"))
cat("  面板对象已导出: panels_112.rds\n")
