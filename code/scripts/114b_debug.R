# 114b_debug.R — 查 GSE262954 里 IL17C/IL17A 为何没进面板
fn <- "data/geo/GSE262954/GSE262954_PRP_merged_gene_count_rpkm_by_gene.tsv.gz"
dat <- utils::read.delim(gzfile(fn), check.names = FALSE, stringsAsFactors = FALSE)
cat("列名前 10:", paste(head(names(dat), 10), collapse = ", "), "\n")
cnt_cols <- grep("_count$", names(dat), value = TRUE)
m <- as.matrix(dat[, cnt_cols, drop = FALSE]); storage.mode(m) <- "double"
sym <- dat$GeneName
for (g in c("IL17A", "IL17C", "IL17F", "IL25", "IL17B", "IL17D", "IL37")) {
  i <- which(sym == g)
  cat(sprintf("%-6s 命中行数=%d  行均值counts=%s\n", g, length(i),
              if (length(i)) paste(round(rowMeans(m[i, , drop = FALSE]), 2), collapse = "/") else "-"))
}
# 复算过滤
lib <- colSums(m)
cpm <- sweep(m, 2, lib, "/") * 1e6
keep <- rowSums(cpm >= 1) >= 3
cat("\n过滤后行数:", sum(keep), "/", nrow(m), "\n")
cat("IL17C 是否通过过滤:",
    if (length(which(sym == "IL17C"))) all(keep[which(sym == "IL17C")]) else NA, "\n")
cat("IL17C 的行位置:", which(sym == "IL17C"), "  keep 值:",
    paste(keep[which(sym == "IL17C")], collapse = ","), "\n")
