# =============================================================================
# 126_target_coverage.R — 区室加权靶点覆盖模型（方案 B）
#   问题：抗 IL-17A 与抗 IL-17RA 的差别，能否用"各配体在区室里的诱导量"量化？
#   模型（规则预先固定，写在正文里）：
#     配体信号 s_g = max(0, log2FC(PRP vs control))，按区室分别计算
#     覆盖度(drug, compartment) = Σ_{g ∈ drug 靶点} s_g / Σ_{g ∈ 全部 IL-17 配体} s_g
#     药物靶点集合：
#       anti-IL-17A  (secukinumab, ixekizumab) : IL17A
#       anti-IL-17RA (brodalumab)              : IL17A, IL17C, IL17F, IL25
#       anti-IL-23   (guselkumab)              : 经由 T 细胞 IL-17，即 IL17A + IL17F
#     敏感性分析：
#       (a) 仅配体信号（主分析）
#       (b) 受体可用性加权：IL17C 乘以 IL17RE 的 fold-change（受体下调时打折）
#       (c) 绝对诱导量（log2FC 总和）而非比例
#   输出：results/tables/prp/coverage_*.csv + panels_126.rds
# =============================================================================
source("R/utils.R"); source("R/theme_nature.R")
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
out <- "results/tables/prp"; ensure_dir(out)

f <- read.csv(file.path(out, "il17_family_compartment.csv"), stringsAsFactors = FALSE)
ligands <- c("IL17A", "IL17C", "IL17F", "IL25")
d <- f[f$gene %in% c(ligands, "IL17RE"), ]
sig <- function(x) pmax(0, x)

L <- data.frame(
  ligand = ligands,
  epi = sig(d$epi_logFC[match(ligands, d$gene)]),
  der = sig(d$der_logFC[match(ligands, d$gene)]),
  stringsAsFactors = FALSE
)
cat("=== 各配体的诱导信号（正值部分，log2FC）===\n"); print(L, row.names = FALSE, digits = 2)

drugs <- list(
  `anti-IL-17A`  = c("IL17A"),
  `anti-IL-17RA` = c("IL17A", "IL17C", "IL17F", "IL25"),
  `anti-IL-23`   = c("IL17A", "IL17F")
)

cov_one <- function(w_epi, w_der, label) {
  tot_epi <- sum(w_epi); tot_der <- sum(w_der)
  do.call(rbind, lapply(names(drugs), function(dr) {
    tgt <- drugs[[dr]]
    data.frame(model = label, drug = dr,
               epi_pct = 100 * sum(w_epi[L$ligand %in% tgt]) / tot_epi,
               der_pct = 100 * sum(w_der[L$ligand %in% tgt]) / tot_der,
               epi_abs = sum(w_epi[L$ligand %in% tgt]),
               der_abs = sum(w_der[L$ligand %in% tgt]),
               stringsAsFactors = FALSE)
  }))
}

cov_a <- cov_one(L$epi, L$der, "ligand signal (primary)")
# (b) IL17RE 下调 → 给 IL17C 打折（用 fold-change 的线性缩放：2^logFC 相对 2^0，但极小时置 0.25 下限）
re_epi <- 2^d$epi_logFC[d$gene == "IL17RE"]; re_der <- 2^d$der_logFC[d$gene == "IL17RE"]
sc_epi <- max(re_epi, 0.25); sc_der <- max(re_der, 0.25)
Lb <- L; Lb$epi[Lb$ligand == "IL17C"] <- Lb$epi[Lb$ligand == "IL17C"] * sc_epi
Lb$der[Lb$ligand == "IL17C"] <- Lb$der[Lb$ligand == "IL17C"] * sc_der
cov_b <- cov_one(Lb$epi, Lb$der, "receptor-availability weighted")
cov <- rbind(cov_a, cov_b)
write.csv(cov, file.path(out, "coverage_model.csv"), row.names = FALSE)

cat("\n=== 覆盖度（% of compartment ligand signal）===\n")
print(cov[, c("model","drug","epi_pct","der_pct","epi_abs","der_abs")], row.names = FALSE, digits = 1)
cat(sprintf("\nIL17RE fold-change：表皮 %.2f、真皮 %.2f；IL17C 折扣系数 %.2f / %.2f\n",
            re_epi, re_der, sc_epi, sc_der))

# 绝对覆盖量（更不容易被误读）
abs_tab <- data.frame(
  compartment = c("Epidermis", "Dermis"),
  ligand_signal = c(sum(L$epi), sum(L$der)),
  IL17A = c(L$epi[L$ligand=="IL17A"], L$der[L$ligand=="IL17A"]),
  IL17C = c(L$epi[L$ligand=="IL17C"], L$der[L$ligand=="IL17C"]),
  IL17F = c(L$epi[L$ligand=="IL17F"], L$der[L$ligand=="IL17F"]),
  IL25  = c(L$epi[L$ligand=="IL25"],  L$der[L$ligand=="IL25"]),
  stringsAsFactors = FALSE
)
write.csv(abs_tab, file.path(out, "coverage_ligand_abs.csv"), row.names = FALSE)

# ---------- 面板 ----------
long <- L %>% pivot_longer(c(epi, der), names_to = "comp", values_to = "signal") %>%
  mutate(comp = factor(ifelse(comp == "epi", "Epidermis", "Dermis"),
                       levels = c("Epidermis", "Dermis")),
         ligand = factor(ligand, levels = c("IL17C", "IL25", "IL17A", "IL17F")))
p_c1 <- ggplot(long, aes(.data$comp, .data$signal, fill = .data$ligand)) +
  geom_col(width = .6, colour = "grey30", linewidth = .12) +
  scale_fill_manual(values = c(IL17C = NATURE_PAL[["pink"]], IL25 = NATURE_PAL[["pale_purple"]],
                               IL17A = NATURE_PAL[["mid_blue"]], IL17F = NATURE_PAL[["blue_grey_d"]]),
                    name = NULL) +
  labs(x = NULL, y = expression("Induced ligand signal ("*log[2]*"FC)"), tag = "f",
       title = "Which ligand carries the axis") +
  theme_nature(base_size = 6) +
  theme(plot.title = element_text(size = 6.2), legend.position = "right",
        legend.text = element_text(size = 4.8), legend.key.size = unit(5, "pt"))

cw <- cov[cov$model == "ligand signal (primary)", ] %>%
  pivot_longer(c(epi_pct, der_pct), names_to = "comp", values_to = "pct") %>%
  mutate(comp = factor(ifelse(comp == "epi_pct", "Epidermis", "Dermis"),
                       levels = c("Epidermis", "Dermis")),
         drug = factor(drug, levels = c("anti-IL-17A", "anti-IL-23", "anti-IL-17RA")))
p_c2 <- ggplot(cw, aes(.data$pct, .data$drug, fill = .data$comp)) +
  geom_col(position = position_dodge(width = .7), width = .62,
           colour = "grey30", linewidth = .12) +
  geom_text(aes(label = sprintf("%.0f%%", .data$pct)),
            position = position_dodge(width = .7), hjust = -0.15, size = 1.9, family = "Arial") +
  scale_fill_manual(values = c(Epidermis = NATURE_PAL[["mid_blue"]],
                               Dermis = NATURE_PAL[["blue_grey_d"]]), name = NULL) +
  scale_x_continuous(limits = c(0, 118), breaks = c(0, 50, 100)) +
  labs(x = "Coverage of compartment ligand signal (%)", y = NULL, tag = "g",
       title = "Drug coverage of the IL-17 axis") +
  theme_nature(base_size = 6) +
  theme(plot.title = element_text(size = 6.2), legend.position = "right",
        legend.text = element_text(size = 4.8), legend.key.size = unit(5, "pt"))

saveRDS(list(p_c1 = p_c1, p_c2 = p_c2), file.path(out, "panels_126.rds"))
cat("\n已导出 panels_126.rds\n")
