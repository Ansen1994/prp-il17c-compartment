d <- utils::read.csv(gzfile("data/geo/GSE264192/GSE264192_raw_counts.csv.gz"),
                     check.names = FALSE, stringsAsFactors = FALSE)
cat("维度:", nrow(d), "基因 ×", ncol(d) - 1, "ROI\n")
cn <- setdiff(names(d), "TargetName")
cat("\n全部列名:\n"); print(cn)

# 解析
parts <- strsplit(cn, "_", fixed = TRUE)
df <- data.frame(
  col = cn,
  patient = vapply(parts, `[`, character(1), 1),
  roi = vapply(parts, `[`, character(1), 2),
  region = vapply(parts, `[`, character(1), 3),
  timepoint = vapply(parts, function(x) paste(x[-(1:3)], collapse = "_"), character(1)),
  stringsAsFactors = FALSE
)
cat("\n=== region 分布 ===\n"); print(table(df$region))
cat("\n=== timepoint 分布 ===\n"); print(table(df$timepoint))
cat("\n=== patient ===\n"); print(table(df$patient))
cat("\n=== region × timepoint ===\n"); print(table(df$region, df$timepoint))
cat("\n=== patient × region ===\n"); print(table(df$patient, df$region))
cat("\n=== 数值范围 ===\n")
mat <- as.matrix(d[, cn]); storage.mode(mat) <- "double"
cat(round(range(mat, na.rm = TRUE), 1), " 是整数:", all(mat == round(mat), na.rm = TRUE), "\n")
cat("NA 数:", sum(is.na(mat)), "\n")
