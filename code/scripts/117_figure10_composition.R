# =============================================================================
# 117_figure10_composition.R — Fig 10：细胞组成校正
#   a 各细胞类型标记得分：表皮 vs 真皮（证明得分测的是它该测的东西）
#   b IL17C 与角质形成细胞得分的关系（表皮 / 真皮分面）——说明 IL17C 不随 KC 比例走
#   数据：results/tables/prp/composition_scores_bulk.csv + _il17c_cache.rds
# =============================================================================
source("R/utils.R"); source("R/theme_nature.R")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork); library(dplyr); library(tidyr) })
out <- "results/tables/prp"; figdir <- "results/figures/prp_nature"; ensure_dir(figdir)

sc <- read.csv(file.path(out, "composition_scores_bulk.csv"), stringsAsFactors = FALSE)
cache <- readRDS(file.path(out, "_il17c_cache.rds"))
expr <- cache$expr; meta <- cache$meta; base_sel <- cache$base_sel

pop <- c("KC", "KC_stress", "T_cell", "Myeloid", "DC", "B_plasma", "Fibroblast",
         "Endothelial", "Melanocyte")
lab <- c(KC = "Keratinocyte", KC_stress = "KC stress", T_cell = "T cell",
         Myeloid = "Myeloid", DC = "Dendritic", B_plasma = "B/plasma",
         Fibroblast = "Fibroblast", Endothelial = "Endothelial", Melanocyte = "Melanocyte")

# ---- a：得分对比 ----
agg <- sc %>% group_by(compartment) %>%
  summarise(across(all_of(pop), mean), .groups = "drop") %>%
  pivot_longer(all_of(pop), names_to = "population", values_to = "score")
agg$population <- factor(lab[agg$population], levels = rev(lab[pop]))

pa <- ggplot(agg, aes(.data$score, .data$population)) +
  geom_vline(xintercept = 0, linetype = "dotted", linewidth = 0.22, colour = "grey40") +
  geom_line(aes(group = .data$population), colour = "grey80", linewidth = 0.3,
            orientation = "y") +
  geom_point(aes(colour = .data$compartment), size = 1.8) +
  scale_colour_manual(values = c(Epidermis = NATURE_PAL[["mid_blue"]],
                                 Dermis = NATURE_PAL[["blue_grey_d"]]), name = NULL) +
  labs(x = "Mean marker score (z)", y = NULL, tag = "a",
       title = "Composition scores behave as expected") +
  theme_nature(base_size = 6.2) +
  theme(legend.position = "top", plot.title = element_text(size = 6.4),
        plot.tag = element_text(face = "bold", size = 8, family = "Arial"))

# ---- b：IL17C vs KC 得分 ----
d <- data.frame(sample = colnames(expr),
                IL17C = as.numeric(expr["IL17C", ]),
                compartment = meta$compartment,
                cohort = meta$cohort, stringsAsFactors = FALSE)
d <- merge(d, sc[, c("sample", "KC")], by = "sample")
d$compartment <- factor(d$compartment, levels = c("Epidermis", "Dermis"))
base_samples <- colnames(expr)[base_sel]          # merge 会重排行序，必须按样本名对齐
sub <- d[d$sample %in% base_samples & d$cohort == "PRP", ]
ann <- data.frame(compartment = factor(c("Epidermis", "Dermis"), levels = levels(d$compartment)),
                  lab = c("\u03c1 = 0.213, P = 0.46", "\u03c1 = 0.591, P = 0.056"))

pb <- ggplot(sub, aes(.data$KC, .data$IL17C)) +
  geom_smooth(method = "lm", formula = y ~ x, se = TRUE,
              colour = NATURE_PAL[["blue_grey_d"]], fill = NATURE_PAL[["grey_pale"]],
              linewidth = 0.35) +
  geom_point(size = 1.0, shape = 21, stroke = 0.15,
             fill = NATURE_PAL[["pale_pink"]], colour = "grey25") +
  facet_wrap(~compartment) +
  geom_text(data = ann, aes(x = -Inf, y = Inf, label = .data$lab), hjust = -0.05, vjust = 1.6,
            size = 1.9, family = "Arial", inherit.aes = FALSE) +
  scale_x_continuous(expand = expansion(mult = 0.08)) +
  labs(x = "Keratinocyte marker score (z)", y = expression(italic(IL17C)~"log2(CPM+1)"), tag = "b") +
  theme_nature(base_size = 6.2) +
  theme(strip.text = element_text(size = 6, face = "bold"),
        plot.tag = element_text(face = "bold", size = 8, family = "Arial"))

f <- (pa | pb) + plot_layout(widths = c(1, 1.1)) + plot_annotation()
p <- save_nature(f, file.path(figdir, "Fig10_composition_adjustment.png"),
                 width_mm = 160, height_mm = 72, dpi = 600)
ggplot2::ggsave(file.path(figdir, "Fig10_composition_adjustment.pdf"), f,
                width = 160, height = 72, units = "mm",
                device = grDevices::cairo_pdf, bg = "white")
cat("已出图:", p, "\n")

# ---- 导出面板对象，供 123 重新组合 ----
saveRDS(list(pa = pa, pb = pb), file.path(out, "panels_117.rds"))
cat("  面板对象已导出: panels_117.rds\n")
