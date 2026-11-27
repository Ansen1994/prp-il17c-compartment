library(yaml)
f <- "data/geo/GSE209981/GSE209981_counts.csv.gz"

cat("=== 用 read.csv 读取后的结构 ===\n")
d <- utils::read.csv(gzfile(f), check.names = FALSE, stringsAsFactors = FALSE, nrows = 5)
cat("列数:", ncol(d), "\n")
cat("列名前 8:", paste(utils::head(names(d), 8), collapse = " | "), "\n")
cat("最后 2 个列名: [", paste(tail(names(d), 2), collapse = "] ["), "]\n")
cat("\n各列类型:\n")
print(table(vapply(d, class, character(1))))
cat("\n第 7 列（第一个样本）前 3 个值:\n")
print(utils::head(d[[7]], 3))
cat("第 7 列 class:", class(d[[7]]), "\n")

ann_cols <- grep("^(nGeneid|nChr|nStart|nEnd|nStrand|nLength)$", names(d), value = TRUE)
sample_cols <- setdiff(names(d), ann_cols)
cat("\n注释列:", length(ann_cols), " 样本列:", length(sample_cols), "\n")
cat("样本列名前 5:", paste(utils::head(sample_cols, 5), collapse = ", "), "\n")
cat("样本列名最后 3: [", paste(tail(sample_cols, 3), collapse = "] ["), "]\n")

m <- as.matrix(d[, sample_cols, drop = FALSE])
cat("\nas.matrix 后 class:", class(m)[1], " storage:", storage.mode(m), "\n")
cat("NA 个数:", sum(is.na(m)), " / ", length(m), "\n")
