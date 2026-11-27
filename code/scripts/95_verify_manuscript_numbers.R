# 稿件数字一致性核对
source("R/utils.R")

chk <- function(label, manuscript_value, actual, tolerance = 0) {
  ok <- isTRUE(all.equal(as.numeric(manuscript_value), as.numeric(actual),
                         tolerance = tolerance))
  cat(sprintf("%-46s 稿=%8s  实际=%8s  %s\n", label, manuscript_value,
              round(as.numeric(actual), 4), if (ok) "OK" else "!! 不一致"))
}

p <- "results/tables/prp"
de_e <- read.csv(file.path(p, "deg_PRP_vs_control_epidermis.csv"))
de_d <- read.csv(file.path(p, "deg_PRP_vs_control_dermis.csv"))
cat("=== Fig 2 分层 DEG ===\n")
chk("表皮 DEG 总数", 2162, nrow(de_e))
chk("  表皮 上调", 1194, sum(de_e$logFC > 0))
chk("  表皮 下调", 968, sum(de_e$logFC < 0))
chk("真皮 DEG 总数", 1743, nrow(de_d))
chk("  真皮 上调", 771, sum(de_d$logFC > 0))
chk("  真皮 下调", 972, sum(de_d$logFC < 0))
chk("两区室共有", 868, length(intersect(de_e$gene, de_d$gene)))
chk("表皮独有", 1294, length(setdiff(de_e$gene, de_d$gene)))
chk("真皮独有", 875, length(setdiff(de_d$gene, de_e$gene)))

cat("\n=== Fig 3 程序 AUC（表皮，基线）===\n")
pg <- read.csv(file.path(p, "program_PRP_vs_control_epidermis.csv"))
for (pr in c("Neutrophil", "TNF_NFKB", "IL17_axis", "T_cell", "TypeI_IFN",
             "Keratinocyte", "B_plasma", "Fibrosis")) {
  v <- pg$auc[pg$program == pr]
  cat(sprintf("%-14s AUC = %.3f  padj = %.2e\n", pr, v, pg$padj[pg$program == pr]))
}

cat("\n=== Fig 4 WGCNA 显著模块 ===\n")
mt <- read.csv(file.path(p, "wgcna_module_trait.csv"))
sig <- mt[mt$p < 0.001, ]
sig <- sig[order(sig$p), ]
print(utils::head(sig[, c("module", "compartment", "trait", "cor", "p")], 8),
      row.names = FALSE)

cat("\n=== 跨队列一致性 ===\n")
cc <- read.csv(file.path(p, "crosscohort_consistency.csv"))
cat("可比较基因 n =", nrow(cc), " 方向一致率 =",
    sprintf("%.1f%%", 100 * mean(cc$consistent)), "\n")

cat("\n=== Fig 6 治疗前后（真皮）===\n")
tr <- read.csv(file.path(p, "program_visit_change_dermis.csv"))
print(utils::head(tr[, c("program", "n_pairs", "mean_delta", "p", "padj")], 5),
      row.names = FALSE)

cat("\n=== Fig 7 空间：表皮 vs 免疫区 ===\n")
sp <- read.csv(file.path(p, "spatial_compartment_comparison.csv"))
for (pr in c("Keratinocyte", "IL17_axis", "Neutrophil", "T_cell", "Complement",
             "Fibrosis", "TNF_NFKB")) {
  i <- which(sp$program == pr)
  cat(sprintf("%-14s 表皮=%6.2f 免疫=%6.2f AUC=%.3f padj=%.2e\n",
              pr, sp$mean_case[i], sp$mean_control[i], sp$auc[i], sp$padj[i]))
}

cat("\n=== Fig 7 空间：治疗效应（巨噬细胞区）===\n")
spt <- read.csv(file.path(p, "spatial_treatment_comparison.csv"))
spt <- spt[spt$region == "Macrophage rich", ]
print(utils::head(spt[, c("program", "mean_case", "mean_control", "auc", "padj")], 5),
      row.names = FALSE)
