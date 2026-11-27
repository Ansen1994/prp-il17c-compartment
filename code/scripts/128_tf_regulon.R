# =============================================================================
# 128_tf_regulon.R — IL17C-high 表皮的上游调控子（TF regulon）推断
#   问题：如果 IL-17C-high 状态有上游驱动，应该是哪一类转录因子？
#   方法（预先固定）：
#     1) 与 125 完全相同的分组与排序（limma: high vs low，signed -log10 P）
#     2) MSigDB C3:TFT:GTRD + TFT:LEGACY 的 TF 靶基因集，fgsea 富集
#     3) 重点报告 NF-κB 家族（NFKB1/RELA/RELB）、STAT3、STAT1、IRF1/IRF3、
#        AP-1（JUN/FOS）与增殖类（E2F1/MYC）的结果；其余按 |NES| 列前 10
#   判读规则：FDR < 0.05 且 |NES| > 1.5 记为"该 TF 靶基因集显著偏移"，方向按 NES 符号
#   注意：TF 推断是相关性证据，不能证明因果（写入局限）
# =============================================================================
source("R/utils.R"); source("R/theme_nature.R")
suppressPackageStartupMessages({
  library(limma); library(fgsea); library(msigdbr); library(dplyr); library(ggplot2)
})
set.seed(20261125)
out <- "results/tables/prp"; ensure_dir(out)

cache <- readRDS(file.path(out, "_il17c_cache.rds"))
expr <- cache$expr; meta <- cache$meta; base_sel <- cache$base_sel
sel <- base_sel & meta$compartment == "Epidermis" & meta$cohort == "PRP"
e <- expr[, sel, drop = FALSE]; m <- meta[sel, , drop = FALSE]
il17c <- as.numeric(e["IL17C", ])
grp <- factor(ifelse(il17c > stats::median(il17c), "high", "low"), levels = c("low", "high"))
cat("分组：low", sum(grp == "low"), "/ high", sum(grp == "high"), "\n")

design <- stats::model.matrix(~grp)
fit <- limma::lmFit(e, design); fit <- limma::eBayes(fit, trend = TRUE, robust = TRUE)
tt <- limma::topTable(fit, coef = 2, number = Inf, sort.by = "none")
rank_vec <- sign(tt$logFC) * -log10(pmax(tt$P.Value, 1e-300))
names(rank_vec) <- rownames(tt)
rank_vec <- sort(rank_vec, decreasing = TRUE)

# ---- TF 靶基因集 ----
h <- as.data.frame(msigdbr::msigdbr(species = "Homo sapiens", collection = "C3"))
sub_col <- if ("gs_subcollection" %in% names(h)) "gs_subcollection" else "gs_subcat"
h <- h[grepl("TFT", h[[sub_col]]), ]
sym_col <- if ("gene_symbol" %in% names(h)) "gene_symbol" else "human_gene_symbol"
paths <- split(h[[sym_col]], h$gs_name)
cat("TFT 基因集数:", length(paths), "\n")

# ---- 按 TF 名称显式匹配（MSigDB C3 的命名不统一，不能用前缀规则硬切）----
TF_PATTERNS <- c("NFKB", "RELA", "RELB", "NFKB1", "STAT1", "STAT3",
                 "IRF1", "IRF3", "JUN", "FOS", "E2F1", "MYC")
set_names <- names(paths)
pick_sets <- function(tf) {
  n <- set_names[startsWith(set_names, paste0(tf, "_")) | set_names == tf]
  n
}
tf_rows <- list()
for (tf in TF_PATTERNS) {
  sel_sets <- pick_sets(tf)
  if (!length(sel_sets)) {
    tf_rows[[length(tf_rows) + 1]] <- data.frame(tf = tf, set = NA_character_, size = NA_integer_,
                                                 NES = NA_real_, p = NA_real_, padj = NA_real_,
                                                 stringsAsFactors = FALSE)
    next
  }
  gg <- tryCatch(
    fgsea::fgsea(pathways = paths[sel_sets], stats = rank_vec, minSize = 10, maxSize = 500),
    error = function(e) fgsea::fgsea(paths = paths[sel_sets], stats = rank_vec, minSize = 10, maxSize = 500))
  gg <- as.data.frame(gg)
  if (!nrow(gg)) next
  if ("pval" %in% names(gg)) names(gg)[names(gg) == "pval"] <- "p"
  gg <- gg[order(gg$padj), ]
  tf_rows[[length(tf_rows) + 1]] <- data.frame(tf = tf, set = as.character(gg$pathway[1]),
                                               size = as.integer(gg$size[1]), NES = as.numeric(gg$NES[1]),
                                               p = as.numeric(gg$p[1]), padj = as.numeric(gg$padj[1]),
                                               stringsAsFactors = FALSE)
}
tf_tab <- do.call(rbind, tf_rows)
tf_tab <- tf_tab[order(tf_tab$NES), ]
write.csv(tf_tab, file.path(out, "endotype_tf_regulon.csv"), row.names = FALSE)

cat("\n=== 关键 TF 靶基因集（每个 TF 取最显著的一个集合）===\n")
print(tf_tab, row.names = FALSE, digits = 3)
cat("\n判读：FDR < 0.05 且 |NES| > 1.5 记为显著偏移\n")
sig_tf <- tf_tab[!is.na(tf_tab$padj) & tf_tab$padj < 0.05 & abs(tf_tab$NES) > 1.5, ]
cat("显著者：", if (nrow(sig_tf)) paste(sig_tf$tf, sprintf("%+.2f", sig_tf$NES), collapse = ", ") else "无", "\n")

# ---- 面板 ----
show <- tf_tab[!is.na(tf_tab$NES), ]
show$sig_lab <- ifelse(!is.na(show$padj) & show$padj < 0.05 & abs(show$NES) > 1.5,
                       "FDR < 0.05 & |NES| > 1.5", "n.s.")
show$tf <- factor(show$tf, levels = show$tf[order(show$NES)])
p_tf <- ggplot(show, aes(.data$NES, .data$tf, fill = .data$sig_lab)) +
  geom_vline(xintercept = 0, linewidth = .22, colour = "grey45") +
  geom_col(width = .66, colour = "grey30", linewidth = .12) +
  scale_fill_manual(values = c(`FDR < 0.05 & |NES| > 1.5` = NATURE_PAL[["pink"]],
                               `n.s.` = "grey75"), name = NULL) +
  labs(x = "NES (IL17C-high vs low)", y = NULL, tag = "f",
       title = "Transcription-factor target sets") +
  theme_nature(base_size = 6) +
  theme(plot.title = element_text(size = 6.2), legend.position = "bottom",
        legend.text = element_text(size = 4.6), legend.key.size = unit(5, "pt"))

saveRDS(list(p_tf = p_tf), file.path(out, "panels_128.rds"))
cat("\n已导出 panels_128.rds\n")
