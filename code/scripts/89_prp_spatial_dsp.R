# =============================================================================
# 89_prp_spatial_dsp.R — PRP 空间转录组（GSE264192, GeoMx DSP）
#   验证两件事：
#   (1) 区室解耦：表皮（EPI）vs 免疫区（CD3/CD68）的程序差异
#   (2) 治疗效应：IL-1 拮抗剂 BEFORE vs 8 WEEKS
# =============================================================================
source("R/utils.R"); source("R/prp_data.R"); source("R/hs_programs.R")
source("R/theme_nature.R")
suppressPackageStartupMessages({library(ggplot2); library(dplyr); library(tidyr)})
set.seed(20261112)
out <- "results/tables/prp"; ensure_dir(out)
figdir <- "results/figures/prp_nature"; ensure_dir(figdir)

d <- utils::read.csv(gzfile("data/geo/GSE264192/GSE264192_raw_counts.csv.gz"),
                     check.names = FALSE, stringsAsFactors = FALSE)
genes <- d$TargetName
mat <- as.matrix(d[, setdiff(names(d), "TargetName")])
storage.mode(mat) <- "double"
rownames(mat) <- genes

# ---- 元数据 ----
parts <- strsplit(colnames(mat), "_", fixed = TRUE)
meta <- data.frame(
  sample = colnames(mat),
  patient = vapply(parts, `[`, character(1), 1),
  roi = vapply(parts, `[`, character(1), 2),
  region = vapply(parts, `[`, character(1), 3),
  timepoint = vapply(parts, function(x) paste(x[-(1:3)], collapse = "_"), character(1)),
  row.names = colnames(mat),
  stringsAsFactors = FALSE
)
meta$region_label <- factor(
  c(EPI = "Epidermis", CD3 = "T-cell rich", CD68 = "Macrophage rich",
    IMMU = "Immune")[meta$region],
  levels = c("Epidermis", "T-cell rich", "Macrophage rich", "Immune"))
meta$tp_label <- factor(ifelse(meta$timepoint == "BEFORE", "Before", "8 weeks"),
                        levels = c("Before", "8 weeks"))
cat("ROI:", ncol(mat), " region:\n"); print(table(meta$region_label))

# ---- logCPM（DSP 数据无 NA，直接用共享函数）----
expr <- counts_to_logcpm(mat, min_cpm = 1, min_samples = 2)
cat("过滤后:", nrow(expr), "基因 ×", ncol(expr), "ROI\n")

# ---- 程序打分 ----
sc <- score_programs(expr, min_size = 5)
sc_df <- as.data.frame(sc)
sc_df$sample <- rownames(sc)
sc_df <- merge(sc_df, meta, by = "sample")
write_table(sc_df, file.path(out, "spatial_program_scores.csv"))

progs <- setdiff(colnames(sc), "sample")
lab_prog <- c(IL17_axis = "IL-17 axis", Neutrophil = "Neutrophil", TNF_NFKB = "TNF/NF-\u03baB",
              TypeI_IFN = "Type I IFN", T_cell = "T cell", B_plasma = "B/plasma",
              Complement = "Complement", Fibrosis = "Fibrosis",
              Keratinocyte = "Keratinocyte", Angiogenesis = "Angiogenesis")

# ============ (1) 区室比较：EPI vs 免疫区（CD3+CD68 合并）============
cat("\n", strrep("=", 66), "\n(1) 区室比较：Epidermis vs Immune regions\n", sep = "")
sel <- sc_df$region_label %in% c("Epidermis", "T-cell rich", "Macrophage rich")
sub <- sc_df[sel, ]
sub$comp2 <- ifelse(sub$region_label == "Epidermis", "Epidermis", "Immune")
sc_mat <- as.matrix(sub[, progs])
rownames(sc_mat) <- sub$sample
cmp1 <- compare_groups(sc_mat, sub$comp2, "Epidermis", "Immune")
cmp1$contrast <- "Epidermis_vs_Immune"
write_table(cmp1, file.path(out, "spatial_compartment_comparison.csv"))
print(cmp1[, c("program", "n_case", "n_control", "mean_case", "mean_control",
               "auc", "p", "padj")], row.names = FALSE)

# ============ (2) 治疗效应：BEFORE vs 8WKS（分区域）============
cat("\n", strrep("=", 66), "\n(2) 治疗效应：Before vs 8 weeks\n", sep = "")
res2 <- list()
for (rg in c("Epidermis", "T-cell rich", "Macrophage rich")) {
  s2 <- sc_df[sc_df$region_label == rg, ]
  if (nlevels(droplevels(factor(s2$tp_label))) < 2) next
  if (min(table(s2$tp_label)) < 2) { cat("  ", rg, ": 每组不足 2，跳过\n", sep = ""); next }
  m2 <- as.matrix(s2[, progs]); rownames(m2) <- s2$sample
  r <- compare_groups(m2, as.character(s2$tp_label), "Before", "8 weeks")
  r$region <- rg
  res2[[rg]] <- r
  cat("\n  ", rg, "（Before ", sum(s2$tp_label == "Before"),
      " vs 8wk ", sum(s2$tp_label == "8 weeks"), "）：\n", sep = "")
  print(r[, c("program", "mean_case", "mean_control", "auc", "p", "padj")], row.names = FALSE)
}
if (length(res2)) {
  cmp2 <- do.call(rbind, res2)
  write_table(cmp2, file.path(out, "spatial_treatment_comparison.csv"))
}

# ============ 图：Fig 7 空间验证 ============
cat("\n出图 Fig 7 ...\n")
long <- sc_df %>%
  select(sample, region_label, tp_label, all_of(progs)) %>%
  pivot_longer(all_of(progs), names_to = "program", values_to = "score") %>%
  mutate(program = factor(program, levels = progs, labels = lab_prog[progs]))

PAL_REGION <- c("Epidermis" = NATURE_PAL[["mid_blue"]],
                "T-cell rich" = NATURE_PAL[["pink"]],
                "Macrophage rich" = NATURE_PAL[["blue_grey_d"]],
                "Immune" = NATURE_PAL[["grey_mid"]])

p7a <- ggplot(long, aes(.data$region_label, .data$score, fill = .data$region_label)) +
  geom_boxplot(width = 0.62, outlier.size = 0.3, outlier.stroke = 0.15,
               colour = "grey25", linewidth = 0.2) +
  facet_wrap(~program, nrow = 2, scales = "free_y") +
  scale_fill_manual(values = PAL_REGION, guide = "none") +
  labs(x = NULL, y = "ssGSEA score") +
  theme_nature(base_size = 6) +
  theme(axis.text.x = element_text(angle = 30, hjust = 1, size = 5.2),
        strip.text = element_text(size = 5.8),
        panel.spacing.x = unit(3, "pt"))

p7b <- ggplot(long[long$region_label != "Immune", ],
              aes(.data$tp_label, .data$score, fill = .data$region_label)) +
  geom_boxplot(position = position_dodge(width = 0.78), width = 0.68,
               outlier.size = 0.3, outlier.stroke = 0.15,
               colour = "grey25", linewidth = 0.2) +
  facet_wrap(~program, nrow = 2, scales = "free_y") +
  scale_fill_manual(values = PAL_REGION, name = NULL) +
  labs(x = NULL, y = "ssGSEA score") +
  theme_nature(base_size = 6) +
  theme(legend.position = "bottom",
        strip.text = element_text(size = 5.8),
        panel.spacing.x = unit(3, "pt"))

TAG <- theme(plot.tag = element_text(face = "bold", size = 8, family = "Arial"))
# patchwork 1.3.0 的 `/` 与 `&` 均失效，改用 wrap_plots(ncol = 1)
# 注意：plot_annotation 的 theme 参数需内联构造，传预建的 theme 对象会报错
f7 <- patchwork::wrap_plots(p7a, p7b, ncol = 1) +
  patchwork::plot_annotation(
    tag_levels = "a",
    theme = ggplot2::theme(plot.tag = ggplot2::element_text(
      face = "bold", size = 8, family = "Arial"))
  )
p7 <- save_nature(f7, file.path(figdir, "Fig7_spatial_validation.png"), 183, 130)
cat("  ->", basename(p7), "\n")
cat("\n完成\n")

# ---- 导出面板对象，供 123 重新组合 ----
saveRDS(list(p7a = p7a, p7b = p7b), file.path("results/tables/prp", "panels_89.rds"))
cat("  面板对象已导出: panels_89.rds\n")
