e <- utils::read.csv("results/tables/prp/program_PRP_vs_control_epidermis.csv",
                     stringsAsFactors = FALSE)
d <- utils::read.csv("results/tables/prp/program_PRP_vs_control_dermis.csv",
                     stringsAsFactors = FALSE)
cat("=== 表皮（PRP 14 vs 对照 13）===\n")
for (i in seq_len(nrow(e))) {
  cat(sprintf("%-14s 病例=%6.2f 对照=%6.2f AUC=%.3f padj=%.2e\n",
              e$program[i], e$mean_case[i], e$mean_control[i], e$auc[i], e$padj[i]))
}
cat("\n=== 真皮（PRP 11 vs 对照 14）===\n")
for (i in seq_len(nrow(d))) {
  cat(sprintf("%-14s 病例=%6.2f 对照=%6.2f AUC=%.3f padj=%.2e\n",
              d$program[i], d$mean_case[i], d$mean_control[i], d$auc[i], d$padj[i]))
}
cat("\n=== 表皮 vs 真皮 AUC 对比 ===\n")
m <- merge(e[, c("program", "auc", "padj")], d[, c("program", "auc", "padj")],
           by = "program", suffixes = c("_epi", "_der"))
m <- m[order(-m$auc_epi), ]
for (i in seq_len(nrow(m))) {
  cat(sprintf("%-14s 表皮=%.3f 真皮=%.3f  差=%+.3f\n",
              m$program[i], m$auc_epi[i], m$auc_der[i], m$auc_epi[i] - m$auc_der[i]))
}
