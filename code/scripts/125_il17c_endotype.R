# =============================================================================
# 125_il17c_endotype.R — IL-17C-high / low 内型（方案 A）
#   问题：PRP 表皮内 IL17C 表达差异很大（0 → 6.6 log2CPM），这种异质性是否有结构？
#   做法（规则预先固定）：
#     1) 取 GSE235570 PRP 基线表皮（n = 14），按 IL17C 的中位数切成 high / low
#     2) 程序层面：ssGSEA 得分 Wilcoxon + AUC（BH，10 个程序）
#     3) 通路层面：limma 求 high vs low 的排序，fgsea + MSigDB Hallmark
#     4) 单基因：IL36A/G/B/RN、IL37、CCL20、DEFB4A、KRT16（BH）
#     5) 细胞组成得分、WGCNA turquoise 模块得分、应答比例（Fisher，探索性）
#   输出：results/tables/prp/endotype_*.csv + panels_125.rds
# =============================================================================
source("R/utils.R"); source("R/theme_nature.R")
suppressPackageStartupMessages({
  library(limma); library(dplyr); library(tidyr); library(ggplot2)
  library(fgsea); library(msigdbr)
})
set.seed(20261125)
out <- "results/tables/prp"; ensure_dir(out)

cache <- readRDS(file.path(out, "_il17c_cache.rds"))
expr <- cache$expr; meta <- cache$meta; base_sel <- cache$base_sel

sel <- base_sel & meta$compartment == "Epidermis" & meta$cohort == "PRP"
e <- expr[, sel, drop = FALSE]; m <- meta[sel, , drop = FALSE]
stopifnot(identical(colnames(e), rownames(m)))
cat("PRP 基线表皮 n =", ncol(e), "\n")

# ---------- 1. 分层 ----------
il17c <- as.numeric(e["IL17C", ])
cut <- stats::median(il17c)
grp <- factor(ifelse(il17c > cut, "IL17C-high", "IL17C-low"),
              levels = c("IL17C-low", "IL17C-high"))
cat(sprintf("中位数切分 = %.3f；low %d / high %d\n", cut, sum(grp == "IL17C-low"), sum(grp == "IL17C-high")))
grp_df <- data.frame(sample = colnames(e), IL17C = il17c, group = grp, stringsAsFactors = FALSE)
write.csv(grp_df, file.path(out, "endotype_groups.csv"), row.names = FALSE)

# ---------- 2. 程序层面 ----------
sc <- read.csv(file.path(out, "program_scores.csv"), stringsAsFactors = FALSE)
sc <- sc[sc$sample %in% colnames(e), ]
progs <- c("IL17_axis","TNF_NFKB","TypeI_IFN","Neutrophil","T_cell","B_plasma",
           "Complement","Fibrosis","Keratinocyte","Angiogenesis")
res <- do.call(rbind, lapply(progs, function(p) {
  a <- sc[[p]][sc$sample %in% grp_df$sample[grp_df$group == "IL17C-high"]]
  b <- sc[[p]][sc$sample %in% grp_df$sample[grp_df$group == "IL17C-low"]]
  w <- suppressWarnings(stats::wilcox.test(a, b))
  data.frame(program = p, n_high = length(a), n_low = length(b),
             mean_high = mean(a), mean_low = mean(b),
             auc = mean(outer(a, b, ">")) + 0.5 * mean(outer(a, b, "==")),
             p = w$p.value, stringsAsFactors = FALSE)
}))
res$padj <- stats::p.adjust(res$p, "BH")
res <- res[order(res$p), ]
cat("\n=== 程序得分：IL17C-high vs low ===\n"); print(res, row.names = FALSE, digits = 3)
write.csv(res, file.path(out, "endotype_programs.csv"), row.names = FALSE)

# ---------- 3. 通路层面（Hallmark GSEA）----------
m$grp <- grp
design <- stats::model.matrix(~grp)
fit <- limma::lmFit(e, design); fit <- limma::eBayes(fit, trend = TRUE, robust = TRUE)
tt <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "none")
rank_vec <- sign(tt$logFC) * -log10(pmax(tt$P.Value, 1e-300))
names(rank_vec) <- rownames(tt)
rank_vec <- sort(rank_vec, decreasing = TRUE)

h <- as.data.frame(msigdbr::msigdbr(species = "Homo sapiens", collection = "H"))
sym_col <- if ("gene_symbol" %in% names(h)) "gene_symbol" else "human_gene_symbol"
paths <- split(h[[sym_col]], h$gs_name)
gse <- tryCatch(
  fgsea::fgsea(pathways = paths, stats = rank_vec, minSize = 10, maxSize = 300),
  error = function(e) fgsea::fgsea(paths = paths, stats = rank_vec, minSize = 10, maxSize = 300))
gse <- as.data.frame(gse)
gse <- gse[order(gse$padj), ]
gse_out <- data.frame(pathway = as.character(gse$pathway), size = as.integer(gse$size),
                      NES = as.numeric(gse$NES), p = as.numeric(gse$pval),
                      padj = as.numeric(gse$padj), stringsAsFactors = FALSE)
write.csv(gse_out, file.path(out, "endotype_hallmark_gsea.csv"), row.names = FALSE)
cat("\n=== Hallmark GSEA（high vs low，前 8 条）===\n")
print(head(gse_out[, c("pathway","size","NES","p","padj")], 8), row.names = FALSE, digits = 3)

# ---------- 4. 单基因 ----------
genes <- intersect(c("IL36A","IL36G","IL36B","IL36RN","IL37","CCL20","DEFB4A",
                     "S100A7","S100A9","KRT16"), rownames(e))
g_rows <- do.call(rbind, lapply(genes, function(g) {
  a <- as.numeric(e[g, grp == "IL17C-high"]); b <- as.numeric(e[g, grp == "IL17C-low"])
  w <- suppressWarnings(stats::wilcox.test(a, b))
  data.frame(gene = g, mean_high = mean(a), mean_low = mean(b),
             delta = mean(a) - mean(b), p = w$p.value, stringsAsFactors = FALSE)
}))
g_rows$padj <- stats::p.adjust(g_rows$p, "BH")
g_rows <- g_rows[order(g_rows$p), ]
cat("\n=== 单基因（high vs low）===\n"); print(g_rows, row.names = FALSE, digits = 3)
write.csv(g_rows, file.path(out, "endotype_genes.csv"), row.names = FALSE)

# ---------- 5. 组成 / 模块 / 应答 ----------
cs <- read.csv(file.path(out, "composition_scores_bulk.csv"), stringsAsFactors = FALSE)
cs <- cs[cs$sample %in% colnames(e), ]
c_rows <- do.call(rbind, lapply(c("KC","KC_stress","T_cell","Myeloid","Fibroblast"),
  function(k) {
    a <- cs[[k]][cs$sample %in% grp_df$sample[grp_df$group == "IL17C-high"]]
    b <- cs[[k]][cs$sample %in% grp_df$sample[grp_df$group == "IL17C-low"]]
    data.frame(population = k, mean_high = mean(a), mean_low = mean(b),
               p = suppressWarnings(stats::wilcox.test(a, b))$p.value)
  }))
c_rows$padj <- stats::p.adjust(c_rows$p, "BH")
write.csv(c_rows, file.path(out, "endotype_composition.csv"), row.names = FALSE)
cat("\n=== 细胞组成（high vs low）===\n"); print(c_rows, row.names = FALSE, digits = 3)

# WGCNA turquoise 模块得分（按模块基因的 z 均值）
wm <- read.csv(file.path(out, "wgcna_gene_modules.csv"), stringsAsFactors = FALSE)
turq <- wm$gene[wm$compartment == "Epidermis" & wm$module == "turquoise"]
turq <- intersect(turq, rownames(e))
mod_score <- colMeans(t(apply(e[turq, , drop = FALSE], 1, function(x) {
  s <- stats::sd(x); if (!is.finite(s) || s == 0) rep(0, length(x)) else (x - mean(x)) / s
})))
mod <- data.frame(sample = colnames(e), turquoise = as.numeric(mod_score)) %>%
  left_join(grp_df, by = "sample")
mod_p <- suppressWarnings(stats::wilcox.test(turquoise ~ group, data = mod))$p.value
cat(sprintf("\nWGCNA turquoise（表皮，%d 基因）得分：high %.3f vs low %.3f，P = %.4f\n",
            length(turq), mean(mod$turquoise[mod$group == "IL17C-high"]),
            mean(mod$turquoise[mod$group == "IL17C-low"]), mod_p))
write.csv(mod, file.path(out, "endotype_module_score.csv"), row.names = FALSE)

tb <- table(grp, m$treatment)
resp <- data.frame(group = rownames(tb), n = as.integer(rowSums(tb)),
                   responder = as.integer(tb[, "responder"]),
                   nonresponder = as.integer(tb[, "nonresponder"]), stringsAsFactors = FALSE)
ft <- stats::fisher.test(tb)
cat("\n=== 应答比例（探索性）===\n"); print(resp, row.names = FALSE)
cat(sprintf("Fisher P = %.3f（OR = %.2f）\n", ft$p.value, unname(ft$estimate)))
write.csv(resp, file.path(out, "endotype_response.csv"), row.names = FALSE)

# ---------- 6. 面板 ----------
p_e1 <- ggplot(grp_df, aes(.data$group, .data$IL17C, fill = .data$group)) +
  geom_boxplot(width = .55, outlier.shape = NA, linewidth = .2, colour = "grey30") +
  geom_jitter(width = .12, size = .9, shape = 21, stroke = .15, fill = "white") +
  geom_hline(yintercept = cut, linetype = "dashed", linewidth = .25, colour = "grey45") +
  scale_fill_manual(values = c(`IL17C-low` = NATURE_PAL[["mid_blue"]],
                               `IL17C-high` = NATURE_PAL[["pink"]]), guide = "none") +
  labs(x = NULL, y = expression(italic(IL17C)~"log2(CPM+1)"), tag = "a",
       title = sprintf("Median split of epidermal IL17C (n = %d + %d)", sum(grp == "IL17C-low"), sum(grp == "IL17C-high"))) +
  theme_nature(base_size = 6) + theme(plot.title = element_text(size = 6.2))

LAB <- c(IL17_axis="IL-17 axis", TNF_NFKB="TNF/NF-\u03baB", TypeI_IFN="Type I IFN",
         Neutrophil="Neutrophil", T_cell="T cell", B_plasma="B/plasma",
         Complement="Complement", Fibrosis="Fibrosis", Keratinocyte="Keratinocyte",
         Angiogenesis="Angiogenesis")
pr <- res
pr$lab <- LAB[pr$program]
pr$lab <- factor(pr$lab, levels = pr$lab[order(pr$auc)])
pr$sig <- factor(ifelse(pr$padj < .05, "FDR < 0.05", "n.s."), levels = c("FDR < 0.05", "n.s."))
p_e2 <- ggplot(pr, aes(.data$auc, .data$lab)) +
  geom_vline(xintercept = .5, linetype = "dotted", linewidth = .22, colour = "grey40") +
  geom_point(aes(colour = .data$sig), size = 1.6) +
  scale_colour_manual(values = c(`FDR < 0.05` = NATURE_PAL[["pink"]], `n.s.` = "grey65"),
                      name = NULL) +
  scale_x_continuous(limits = c(0, 1), breaks = c(0, .5, 1)) +
  labs(x = "AUC (high vs low)", y = NULL, tag = "b", title = "Program scores") +
  theme_nature(base_size = 6) +
  theme(plot.title = element_text(size = 6.2), legend.position = "bottom",
        legend.text = element_text(size = 4.8), legend.key.size = unit(5, "pt"))

gs <- head(gse_out[!is.na(gse_out$padj) & gse_out$padj < .25, ], 10)
gs$pathway <- gsub("^HALLMARK_", "", gs$pathway)
gs$pathway <- gsub("_", " ", tolower(gs$pathway))
gs$pathway <- factor(gs$pathway, levels = gs$pathway[order(gs$NES)])
p_e3 <- ggplot(gs, aes(.data$NES, .data$pathway)) +
  geom_vline(xintercept = 0, linewidth = .22, colour = "grey45") +
  geom_col(aes(fill = .data$NES > 0), width = .68, colour = "grey30", linewidth = .12) +
  scale_fill_manual(values = c(`TRUE` = NATURE_PAL[["pink"]], `FALSE` = NATURE_PAL[["mid_blue"]]),
                    guide = "none") +
  labs(x = "NES (high vs low)", y = NULL, tag = "c", title = "Hallmark GSEA") +
  theme_nature(base_size = 6) +
  theme(plot.title = element_text(size = 6.2), axis.text.y = element_text(size = 4.8))

g2 <- g_rows
g2$gene <- factor(g2$gene, levels = g2$gene[order(g2$delta)])
p_e4 <- ggplot(g2, aes(.data$delta, .data$gene)) +
  geom_vline(xintercept = 0, linewidth = .22, colour = "grey45") +
  geom_col(aes(fill = .data$padj < .05), width = .66, colour = "grey30", linewidth = .12) +
  scale_fill_manual(values = c(`TRUE` = NATURE_PAL[["pink"]], `FALSE` = "grey75"),
                    labels = c(`TRUE` = "FDR < 0.05", `FALSE` = "n.s."), name = NULL) +
  labs(x = expression(Delta~"mean expression (high \u2212 low)"), y = NULL, tag = "d",
       title = "IL-36 / IL-37 / effectors") +
  theme_nature(base_size = 6) +
  theme(plot.title = element_text(size = 6.2), axis.text.y = element_text(face = "italic", size = 5.2),
        legend.position = "bottom", legend.text = element_text(size = 4.8),
        legend.key.size = unit(5, "pt"))

saveRDS(list(p_e1 = p_e1, p_e2 = p_e2, p_e3 = p_e3, p_e4 = p_e4),
        file.path(out, "panels_125.rds"))
cat("\n已导出 panels_125.rds\n")
