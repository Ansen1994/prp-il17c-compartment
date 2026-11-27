source("R/utils.R"); source("R/prp_data.R"); source("R/de.R")
suppressPackageStartupMessages(library(yaml))
cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")
cfg$data$geo_dir <- "data/geo"

v <- load_prp_validation(cfg)
cat("expr dim:", dim(v$expr), "\n")
cat("expr NA 总数:", sum(is.na(v$expr)), "\n")
na_by_col <- colSums(is.na(v$expr))
cat("有 NA 的列数:", sum(na_by_col > 0), "\n")
cat("NA 数最多的前 3 列:\n"); print(utils::head(sort(na_by_col, decreasing = TRUE), 3))
na_by_row <- rowSums(is.na(v$expr))
cat("全 NA 的行数:", sum(na_by_row == ncol(v$expr)), "\n")
cat("有 NA 的行数:", sum(na_by_row > 0), "\n")

e <- v$expr
cat("\n--- 逐步检查 ---\n")
cat("colSums 有 NA 的列数:", sum(is.na(colSums(e))), "\n")
cpm <- sweep(e, 2, colSums(e), "/") * 1e6
cat("cpm NA:", sum(is.na(cpm)), "\n")
logcpm <- log2(cpm + 1)
cat("log2 后 NA:", sum(is.na(logcpm)), "\n")
rs <- rowSums(cpm >= 1)
cat("rowSums 有 NA 的行数:", sum(is.na(rs)), "\n")
keep <- rs >= 3
cat("逻辑索引 NA 数:", sum(is.na(keep)), " TRUE 数:", sum(keep, na.rm = TRUE), "\n")
e2 <- logcpm[keep, , drop = FALSE]
cat("子集后 dim:", dim(e2), " NA:", sum(is.na(e2)), "\n")
if (sum(is.na(keep)) > 0) {
  cat("\n!! 有 NA 的逻辑索引 -> 这就是全 NA 的根源\n")
  e2b <- logcpm[!is.na(keep) & keep, , drop = FALSE]
  cat("安全子集后 dim:", dim(e2b), " NA:", sum(is.na(e2b)), "\n")
}
