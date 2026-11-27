# =============================================================================
# 124_reduce_boxplots.R — 用点图/热图替代重复的箱线分面（方案 A）
#   Fig 3b：程序 × 区室的 AUC 哑铃图（替代 10 个箱线分面）
#   Fig 4a：程序 × 区室得分热图（中位数，星号=与该区室外的表皮比较）
#   Fig 4b：程序 × 区域的治疗前后 Δ 热图（星号=BH 校正后显著）
#   数据：program_PRP_vs_control_{epidermis,dermis}.csv、spatial_program_scores.csv、
#         spatial_treatment_comparison.csv
# =============================================================================
source("R/utils.R"); source("R/theme_nature.R")
suppressPackageStartupMessages({ library(ggplot2); library(dplyr); library(tidyr) })
out <- "results/tables/prp"; ensure_dir(out)

PROG <- c("IL17_axis", "TNF_NFKB", "TypeI_IFN", "Neutrophil", "T_cell",
          "B_plasma", "Complement", "Fibrosis", "Keratinocyte", "Angiogenesis")
LAB <- c(IL17_axis = "IL-17 axis", TNF_NFKB = "TNF/NF-\u03baB", TypeI_IFN = "Type I IFN",
         Neutrophil = "Neutrophil", T_cell = "T cell", B_plasma = "B/plasma",
         Complement = "Complement", Fibrosis = "Fibrosis",
         Keratinocyte = "Keratinocyte", Angiogenesis = "Angiogenesis")
star <- function(p) ifelse(is.na(p), "", ifelse(p < 0.001, "***", ifelse(p < 0.01, "**",
                      ifelse(p < 0.05, "*", ""))))

# ---------------- Fig 3b：AUC 哑铃图 ----------------
dE <- read.csv(file.path(out, "program_PRP_vs_control_epidermis.csv"), stringsAsFactors = FALSE)
dD <- read.csv(file.path(out, "program_PRP_vs_control_dermis.csv"), stringsAsFactors = FALSE)
au <- rbind(dE[, c("program", "auc", "padj")], dD[, c("program", "auc", "padj")])
au <- au[au$program %in% PROG, ]
au$program <- factor(au$program, levels = rev(PROG))
au$comp <- ifelse(au$program %in% dE$program & au$padj == dE$padj[match(au$program, dE$program)],
                  "Epidermis", "Dermis")
# 上面的推断不可靠，直接用来源标记
au$comp <- rep(c("Epidermis", "Dermis"), c(nrow(dE), nrow(dD)))
au <- au[order(match(au$program, rev(PROG))), ]
ord <- au %>% group_by(program) %>% summarise(a = auc[comp == "Epidermis"], .groups = "drop") %>%
  arrange(a)
au$program <- factor(au$program, levels = ord$program)
au$lab <- factor(LAB[as.character(au$program)],
                 levels = LAB[as.character(ord$program)])

p3b <- ggplot(au, aes(.data$auc, .data$lab)) +
  geom_vline(xintercept = 0.5, linetype = "dotted", linewidth = 0.22, colour = "grey40") +
  geom_line(aes(group = .data$program), colour = "grey80", linewidth = 0.35,
            orientation = "y") +
  geom_point(aes(colour = .data$comp, size = -log10(.data$padj))) +
  scale_colour_manual(values = c(Epidermis = NATURE_PAL[["mid_blue"]],
                                 Dermis = NATURE_PAL[["blue_grey_d"]]), name = NULL) +
  scale_size_continuous(range = c(0.7, 2.8), name = expression(-log[10]~italic(P))) +
  scale_x_continuous(breaks = c(0.3, 0.5, 0.75, 1.0)) +
  coord_cartesian(xlim = c(0.3, 1.02)) +
  labs(x = "AUC (PRP vs control, baseline)", y = NULL, tag = "b",
       title = "Compartment gap across IL-17/IL-36 axis genes") +
  theme_nature(base_size = 6) +
  theme(plot.tag = element_text(face = "bold", size = 8, family = "Arial"),
        legend.position = "right", legend.key.size = unit(6, "pt"))

# ---------------- Fig 4a：程序 × 区室得分热图 ----------------
sp <- read.csv(file.path(out, "spatial_program_scores.csv"), stringsAsFactors = FALSE)
reg_lv <- c("Epidermis", "T-cell rich", "Macrophage rich", "Immune")
long <- sp %>%
  select(all_of(PROG), region_label) %>%
  pivot_longer(all_of(PROG), names_to = "program", values_to = "score") %>%
  mutate(region_label = factor(region_label, levels = reg_lv),
         program = factor(LAB[program], levels = rev(LAB[PROG])))
med <- long %>% group_by(program, region_label) %>%
  summarise(m = median(score), n = n(), .groups = "drop")

# 每个程序内，各区域 vs 表皮（Wilcoxon），BH 校正
pv <- long %>% group_by(program) %>%
  summarise(tests = list({
    epi <- score[region_label == "Epidermis"]
    do.call(rbind, lapply(reg_lv[-1], function(rr) {
      v <- score[region_label == rr]
      if (length(v) < 2 || length(epi) < 2) return(data.frame(region_label = rr, p = NA))
      data.frame(region_label = rr,
                 p = suppressWarnings(stats::wilcox.test(v, epi, exact = FALSE))$p.value)
    }))
  }), .groups = "drop")
pv <- pv %>% unnest(tests) %>% mutate(padj = stats::p.adjust(p, "BH"))
epi_tests <- data.frame(program = unique(pv$program), region_label = "Epidermis", p = NA, padj = NA)
pv <- rbind(pv, epi_tests)
med$region_label <- as.character(med$region_label)
pv$program <- as.character(pv$program); pv$region_label <- as.character(pv$region_label)
med <- med %>% left_join(pv, by = c("program", "region_label"))
med$star <- star(med$padj)
med$star[med$region_label == "Immune"] <- ""   # n = 3，不做显著性标注
med$program <- factor(med$program, levels = rev(LAB[PROG]))
med$region_label <- factor(med$region_label, levels = reg_lv)
med$cell <- paste0(formatC(med$m, format = "f", digits = 1), med$star)

p4a <- ggplot(med, aes(.data$region_label, .data$program, fill = .data$m)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = .data$cell), size = 1.8, family = "Arial", colour = "grey10") +
  scale_fill_gradient2(low = NATURE_PAL[["mid_blue"]], mid = "#FFFFFF",
                       high = NATURE_PAL[["pink"]], midpoint = 0,
                       limits = c(-0.8, 0.8), oob = scales::squish, name = "Median\nscore") +
  labs(x = NULL, y = NULL, tag = "a") +
  theme_nature(base_size = 6) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(size = 5.4, angle = 20, hjust = 1),
        axis.text.y = element_text(size = 5.4),
        legend.position = "right", legend.key.height = unit(12, "pt"),
        legend.key.width = unit(4, "pt"), legend.title = element_text(size = 5),
        plot.tag = element_text(face = "bold", size = 8, family = "Arial"))

# ---------------- Fig 4b：治疗前后 Δ 热图 ----------------
tr <- read.csv(file.path(out, "spatial_treatment_comparison.csv"), stringsAsFactors = FALSE)
tr <- tr[tr$program %in% PROG, ]
tr$program <- factor(LAB[tr$program], levels = rev(LAB[PROG]))
tr$region <- factor(tr$region, levels = c("Epidermis", "T-cell rich", "Macrophage rich"))
tr$star <- star(tr$padj)
tr$delta <- -tr$diff          # 表内 diff = Before − After；此处改为 After − Before
tr$cell <- paste0(formatC(tr$delta, format = "f", digits = 2), tr$star)

p4b <- ggplot(tr, aes(.data$region, .data$program, fill = .data$delta)) +
  geom_tile(colour = "white", linewidth = 0.4) +
  geom_text(aes(label = .data$cell), size = 1.8, family = "Arial", colour = "grey10") +
  scale_fill_gradient2(low = NATURE_PAL[["mid_blue"]], mid = "#FFFFFF",
                       high = NATURE_PAL[["pink"]], midpoint = 0,
                       limits = c(-0.4, 0.4), oob = scales::squish,
                       name = "\u0394 score\n(after \u2212 before)") +
  labs(x = NULL, y = NULL, tag = "b") +
  theme_nature(base_size = 6) +
  theme(axis.line = element_blank(), axis.ticks = element_blank(),
        axis.text.x = element_text(size = 5.4, angle = 20, hjust = 1),
        axis.text.y = element_text(size = 5.4),
        legend.position = "right", legend.key.height = unit(12, "pt"),
        legend.key.width = unit(4, "pt"), legend.title = element_text(size = 5),
        plot.tag = element_text(face = "bold", size = 8, family = "Arial"))

saveRDS(list(p3b = p3b, p4a = p4a, p4b = p4b), file.path(out, "panels_124.rds"))
cat("已导出 panels_124.rds（p3b 哑铃图 / p4a 区室热图 / p4b 治疗 Δ 热图）\n")
