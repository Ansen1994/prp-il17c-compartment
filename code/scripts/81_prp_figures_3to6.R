# =============================================================================
# 81_prp_figures_3to6.R — PRP 主图 Fig 3–6（Nature 标准 + 指定配色）
#   Fig 3  炎症程序评分（区室 × 分组）
#   Fig 4  WGCNA 模块-性状相关（双区室）
#   Fig 5  基线程序评分预测应答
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

TAG <- theme(plot.tag = element_text(face = "bold", size = 8, family = "Arial"))
LAB_TREAT <- c(control = "Control", responder = "Responder", nonresponder = "Non-responder")

# ============================ Fig 3：程序评分 ============================
cat("\nFig 3 ...\n")
sc <- read.csv(file.path(tdir, "program_scores.csv"), stringsAsFactors = FALSE,
               check.names = FALSE)
progs <- c("IL17_axis", "Neutrophil", "TNF_NFKB", "TypeI_IFN", "T_cell",
           "B_plasma", "Complement", "Fibrosis", "Keratinocyte", "Angiogenesis")
lab_prog <- c(IL17_axis = "IL-17 axis", Neutrophil = "Neutrophil", TNF_NFKB = "TNF/NF-\u03baB",
              TypeI_IFN = "Type I IFN", T_cell = "T cell", B_plasma = "B/plasma",
              Complement = "Complement", Fibrosis = "Fibrosis",
              Keratinocyte = "Keratinocyte", Angiogenesis = "Angiogenesis")
sc$treatment <- factor(sc$treatment, levels = c("control", "responder", "nonresponder"))
sc$compartment <- factor(sc$compartment, levels = c("Epidermis", "Dermis"))

sc_base <- sc[is.na(sc$visit) | sc$visit == "V1", ]   # 与正文一致：只取基线
long <- sc_base %>%
  select(sample, treatment, compartment, all_of(progs)) %>%
  pivot_longer(all_of(progs), names_to = "program", values_to = "score") %>%
  mutate(program = factor(program, levels = progs, labels = lab_prog[progs]))

# 3a：区室 × 分组的箱线图（按程序分面）
# 区室用短标签 Epi / Der，避免面板过窄时 x 轴标签重叠
long$comp_short <- factor(ifelse(long$compartment == "Epidermis", "Epi", "Der"),
                          levels = c("Epi", "Der"))
p3a <- ggplot(long, aes(.data$comp_short, .data$score,
                        fill = .data$treatment)) +
  geom_boxplot(position = position_dodge(width = 0.78), width = 0.68,
               outlier.size = 0.25, outlier.stroke = 0.12,
               colour = "grey25", linewidth = 0.18) +
  facet_wrap(~program, nrow = 2, scales = "free_y") +
  scale_fill_manual(values = PAL_TREATMENT, labels = LAB_TREAT, name = NULL) +
  labs(x = NULL, y = "ssGSEA score") +
  theme_nature(base_size = 6) +
  theme(legend.position = "bottom", legend.direction = "horizontal",
        strip.text = element_text(size = 5.8, margin = margin(1, 0, 1.5, 0)),
        axis.text.x = element_text(size = 5.5, angle = 0, hjust = 0.5),
        panel.spacing.x = unit(3, "pt"),
        panel.spacing.y = unit(4, "pt"))

# 3b：区室均值热图（程序 × 分组/区室）
agg <- long %>%
  group_by(program, compartment, treatment) %>%
  summarise(m = mean(score), .groups = "drop") %>%
  mutate(cell = paste0(substr(treatment, 1, 3), " / ", substr(compartment, 1, 3)))
ord_cell <- c("con / Epi", "res / Epi", "non / Epi",
              "con / Der", "res / Der", "non / Der")
agg$cell <- factor(agg$cell, levels = ord_cell)
p3b <- ggplot(agg, aes(.data$cell, .data$program, fill = .data$m)) +
  geom_tile(colour = "white", linewidth = 0.6) +
  scale_fill_nature_div(midpoint = 0, name = "Mean\nscore") +
  scale_x_discrete(labels = c("Con", "Res", "Non",
                              "Con", "Res", "Non")) +
  labs(x = "Epidermis          Dermis", y = NULL) +
  theme_nature(base_size = 6) +
  theme(axis.text.x = element_text(size = 5.5, angle = 0, hjust = 0.5),
        axis.title.x = element_text(size = 5.8, margin = margin(t = 2)),
        axis.text.y = element_text(size = 5.8),
        legend.key.height = unit(14, "pt"),
        legend.title = element_text(size = 5.5),
        legend.text = element_text(size = 5))

f3 <- (p3a | p3b) + plot_layout(widths = c(2.1, 1)) +
  plot_annotation(tag_levels = "a", theme = TAG)
p3 <- save_nature(f3, file.path(figdir, "Fig3_program_scores.png"), 183, 100)
cat("  ->", basename(p3), "\n")

# ============================ Fig 4：WGCNA ============================
cat("\nFig 4 ...\n")
mt <- read.csv(file.path(tdir, "wgcna_module_trait.csv"), stringsAsFactors = FALSE)
mt$module_clean <- sub("^ME", "", mt$module)
mt$label <- ifelse(is.na(mt$p), "",
                   ifelse(mt$p < 0.001, "***",
                          ifelse(mt$p < 0.01, "**", ifelse(mt$p < 0.05, "*", ""))))
mt$trait <- factor(mt$trait, levels = c("PRP", "Responder"),
                   labels = c("PRP vs control", "Response"))

# 区室顺序：表皮在前；只保留有数据的模块
mt$compartment <- factor(mt$compartment, levels = c("Epidermis", "Dermis"))
mod_order <- sort(unique(mt$module_clean))
mt$module_clean <- factor(mt$module_clean, levels = mod_order)

p4 <- ggplot(mt, aes(.data$module_clean, .data$trait, fill = .data$cor)) +
  geom_tile(colour = "white", linewidth = 0.7) +
  geom_text(aes(label = .data$label), size = 2.3, vjust = 0.75) +
  facet_wrap(~compartment, nrow = 1) +
  scale_fill_nature_div(midpoint = 0, limits = c(-1, 1), name = "Correlation") +
  labs(x = "Module", y = NULL) +
  theme_nature(base_size = 6) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 5.5),
        axis.text.y = element_text(size = 6),
        plot.margin = margin(4, 6, 4, 10),
        legend.key.height = unit(16, "pt"))

path4 <- save_nature(p4, file.path(figdir, "Fig4_wgcna_module_trait.png"), 170, 66)
cat("  ->", basename(path4), "\n")

# ============================ Fig 5：基线预测应答 ============================
cat("\nFig 5 ...\n")
rp_e <- read.csv(file.path(tdir, "program_response_baseline_epidermis.csv"),
                 stringsAsFactors = FALSE)
rp_e$compartment <- "Epidermis"
f5_files <- c(file.path(tdir, "program_response_baseline_epidermis.csv"),
              file.path(tdir, "program_response_baseline_dermis.csv"))
rp <- do.call(rbind, lapply(f5_files, function(f) {
  if (!file.exists(f)) return(NULL)
  x <- read.csv(f, stringsAsFactors = FALSE)
  x$compartment <- ifelse(grepl("epidermis", f), "Epidermis", "Dermis")
  x
}))
rp$program <- factor(rp$program, levels = rev(progs), labels = rev(lab_prog[progs]))

p5 <- ggplot(rp, aes(.data$auc, .data$program)) +
  geom_vline(xintercept = 0.5, linetype = "dashed", linewidth = 0.2, colour = "grey45") +
  geom_point(aes(fill = .data$compartment, size = -log10(.data$p)),
             shape = 21, colour = "grey20", stroke = 0.25) +
  facet_wrap(~compartment, nrow = 1) +
  scale_fill_manual(values = PAL_COMPARTMENT, guide = "none") +
  scale_size_continuous(range = c(0.6, 3.0), name = expression(-log[10]~italic(P))) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, 0.25, 0.5, 0.75, 1)) +
  labs(x = "AUC (responder vs non-responder, baseline)", y = NULL) +
  theme_nature() +
  theme(legend.position = "right")

path5 <- save_nature(p5, file.path(figdir, "Fig5_baseline_prediction.png"), 150, 68)
cat("  ->", basename(path5), "\n")

# ============================ Fig 6：治疗前后配对 ============================
cat("\nFig 6 ...\n")
# 从 program_scores.csv 直接计算每位患者 V6 - V1 的差值（按区室）
dl <- sc %>%
  filter(visit %in% c("V1", "V6"), cohort == "PRP") %>%
  select(sample, patient, compartment, treatment, visit, all_of(progs)) %>%
  pivot_longer(all_of(progs), names_to = "program", values_to = "score") %>%
  select(-sample) %>%
  pivot_wider(names_from = visit, values_from = score,
              id_cols = c(patient, compartment, treatment, program)) %>%
  filter(!is.na(V1), !is.na(V6)) %>%
  mutate(delta = V6 - V1,
         program = factor(program, levels = progs, labels = lab_prog[progs]),
         responder = factor(treatment, levels = c("responder", "nonresponder")))
delta_long <- dl
cat("  配对样本数:", length(unique(dl$patient)), "\n")

# 关键：按区室分面，避免表皮与真皮的差值混合
delta_long$compartment <- factor(delta_long$compartment,
                                 levels = c("Epidermis", "Dermis"))
p6a <- ggplot(delta_long, aes(.data$program, .data$delta, fill = .data$responder)) +
  geom_hline(yintercept = 0, linewidth = 0.25, colour = "grey40") +
  geom_boxplot(position = position_dodge(width = 0.78), width = 0.68,
               outlier.size = 0.25, outlier.stroke = 0.12,
               colour = "grey25", linewidth = 0.18) +
  facet_wrap(~compartment, nrow = 1) +
  scale_fill_manual(values = c(responder = PAL_TREATMENT[["responder"]],
                               nonresponder = PAL_TREATMENT[["nonresponder"]]),
                    labels = c(responder = "Responder", nonresponder = "Non-responder"),
                    name = NULL) +
  labs(x = NULL, y = expression(Delta~"ssGSEA score ("*V[6]*" - "*V[1]*")")) +
  theme_nature(base_size = 6) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 5.2),
        axis.text.y = element_text(size = 5.5),
        strip.text = element_text(size = 6),
        panel.spacing.x = unit(6, "pt"),
        legend.position = "bottom",
        legend.margin = margin(t = 2),
        plot.margin = margin(4, 10, 2, 4))

p6 <- p6a + plot_annotation(tag_levels = "a", theme = TAG)
path6 <- save_nature(p6, file.path(figdir, "Fig6_treatment_delta.png"), 183, 82)
cat("  ->", basename(path6), "\n")

cat("\nFig 3-6 全部完成\n")

# ---- 导出面板对象，供 scripts/123_merge_figures.R 重新组合 ----
saveRDS(list(p3a = p3a, p3b = p3b, p4 = p4, p5 = p5, p6 = p6),
        file.path(tdir, "panels_81.rds"))
cat("  面板对象已导出: panels_81.rds\n")
