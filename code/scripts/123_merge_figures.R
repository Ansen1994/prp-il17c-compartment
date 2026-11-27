# =============================================================================
# 123_merge_figures.R — 把 10 张图合并为 5 张（每张 ≥4 面板，方案 C）
#   Fig 1  Cohort and compartment-resolved differential expression   a–e (5)
#   Fig 2  The IL-17 ligand family is compartment-resolved          a–e (5)
#   Fig 3  Reproducibility, program and co-expression architecture   a–d (4)
#   Fig 4  Spatial transcriptomics                                  a–d (4)
#   Fig 5  Composition, treatment response and prediction            a–d (4)
#   输入：results/tables/prp/panels_{80,81,89,112,117}.rds（由各自脚本导出）
#   说明：所有面板的 tag 先统一剥离，再按拼图阅读顺序自动编号 a,b,c…
# =============================================================================
source("R/utils.R"); source("R/theme_nature.R")
suppressPackageStartupMessages({ library(ggplot2); library(patchwork) })
figdir <- "results/figures/prp_nature"; tdir <- "results/tables/prp"; ensure_dir(figdir)

strip_tag <- function(p) { p$labels$tag <- NULL; p }
load_panels <- function(f) {
  x <- readRDS(file.path(tdir, f))
  lapply(x, strip_tag)
}

P80  <- load_panels("panels_80.rds")
P81  <- load_panels("panels_81.rds")
P89  <- load_panels("panels_89.rds")
P112 <- load_panels("panels_112.rds")
P117 <- load_panels("panels_117.rds")
P124 <- load_panels("panels_124.rds")
P125 <- load_panels("panels_125.rds")
P126 <- load_panels("panels_126.rds")
P127 <- load_panels("panels_127.rds")
P128 <- load_panels("panels_128.rds")

save_both <- function(p, name, w, h) {
  png <- save_nature(p, file.path(figdir, paste0(name, ".png")), w, h, dpi = 600)
  ggplot2::ggsave(file.path(figdir, paste0(name, ".pdf")), p,
                  width = w, height = h, units = "mm",
                  device = grDevices::cairo_pdf, bg = "white")
  cat("  ->", basename(png), "\n")
}

# ============================ Fig 1（5 面板）============================
cat("\nFig 1 ...\n")
f1 <- ((P80$p_pca | P80$p_bar) + plot_layout(widths = c(1.3, 1))) /
  ((P80$p_ve | P80$p_vd | P80$p_ov) + plot_layout(widths = c(1, 1, 0.85)))
f1 <- f1 + plot_layout(heights = c(1, 1.05)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(face = "bold", size = 8,
                                                        family = "Arial")))
save_both(f1, "Fig1_cohort_and_DE", 183, 132)

# ============================ Fig 2（5 面板，核心）============================
cat("\nFig 2 (core) ...\n")
f2 <- ((P112$p8a | ((P112$p8b / P112$p8c) + plot_layout(heights = c(1, 1)))) +
         plot_layout(widths = c(1.05, 1))) /
  ((P112$p8d | P112$p8e | P126$p_c2) + plot_layout(widths = c(1, 1, 0.95)))
f2 <- f2 + plot_layout(heights = c(1.35, 1)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(face = "bold", size = 8,
                                                        family = "Arial")))
save_both(f2, "Fig2_il17_ligand_family", 180, 195)

# ============================ Fig 3（4 面板）============================
cat("\nFig 3 ...\n")
f3 <- P80$p_cc /
  P124$p3b /
  ((P81$p3b | P81$p4) + plot_layout(widths = c(0.85, 2)))
f3 <- f3 + plot_layout(heights = c(0.9, 1.0, 0.85)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(face = "bold", size = 8,
                                                        family = "Arial")))
save_both(f3, "Fig3_reproducibility_architecture", 183, 215)

# ============================ Fig 4（4 面板）============================
cat("\nFig 4 ...\n")
f4 <- (P124$p4a | P124$p4b) /
  (P112$p9a | P112$p9b)
f4 <- f4 + plot_layout(heights = c(1, 1.15)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(face = "bold", size = 8,
                                                        family = "Arial")))
save_both(f4, "Fig4_spatial", 183, 180)

# ============================ Fig 5（4 面板）============================
cat("\nFig 5 ...\n")
f5 <- (P117$pa | P117$pb) /
  P81$p6 /
  P81$p5
f5 <- f5 + plot_layout(heights = c(1, 0.95, 0.8)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(face = "bold", size = 8,
                                                        family = "Arial")))
save_both(f5, "Fig5_composition_treatment", 183, 205)

# ============================ Fig 6（4 面板，内型）============================
cat("\nFig 6 ...\n")
f6 <- (P125$p_e1 | P125$p_e2) /
  (P125$p_e3 | P125$p_e4) +
  plot_layout(heights = c(1, 1.15)) +
  plot_annotation(tag_levels = "a",
                  theme = theme(plot.tag = element_text(face = "bold", size = 8,
                                                        family = "Arial")))
save_both(f6, "Fig6_il17c_endotype", 183, 150)

# 补充图：跨数据集方向一致性、TF 靶基因集（主图收紧到 5 张）
save_both(P127$p_rep, "FigS1_endotype_replication", 140, 80)
save_both(P128$p_tf, "FigS2_endotype_tf", 120, 75)

cat("\n完成：6 张图（每张 ≥4 面板）已输出到", figdir, "\n")
