source("R/utils.R")
options(timeout = 300)

cat("=== GSE235570（PRP 古塞奇尤单抗试验，未发表）===\n")
f <- "data/geo/GSE235570/GSE235570_gene_count.xls.gz"
if (file.exists(f)) {
  # 可能是 xls 格式也可能是文本；先看头几行
  con <- gzfile(f, "r")
  h <- readLines(con, n = 3, warn = FALSE)
  close(con)
  cat("前 3 行（截断 200 字符）:\n")
  for (x in h) cat("  ", substr(x, 1, 200), "\n")
  # 尝试按 tab 读
  d <- try(utils::read.delim(gzfile(f), nrows = 5, check.names = FALSE), silent = TRUE)
  if (!inherits(d, "try-error")) {
    cat("\n维度(前5行):", nrow(d), "x", ncol(d), "\n")
    cat("列名前 10:", paste(utils::head(colnames(d), 10), collapse = ", "), "\n")
    cat("行名前 5:", paste(utils::head(d[[1]], 5), collapse = ", "), "\n")
  } else cat("按 tab 读取失败:", conditionMessage(attr(d, "condition")), "\n")
}

cat("\n=== GSE209981（PRP vs 对照，已发表 IL-17）===\n")
f2 <- "data/geo/GSE209981/GSE209981_counts.csv.gz"
if (file.exists(f2)) {
  d2 <- utils::read.csv(gzfile(f2), nrows = 3, check.names = FALSE)
  cat("维度(前3行):", nrow(d2), "x", ncol(d2), "\n")
  cat("列名前 12:", paste(utils::head(colnames(d2), 12), collapse = ", "), "\n")
  cat("第一列前 5:", paste(utils::head(d2[[1]], 5), collapse = ", "), "\n")
}

cat("\n=== GSE264192（IL-1 靶向治疗，RAW.tar）===\n")
td <- "data/geo/GSE264192/raw_extract"
if (!dir.exists(td)) {
  dir.create(td, showWarnings = FALSE)
  utils::untar("data/geo/GSE264192/GSE264192_RAW.tar", exdir = td, tar = "internal")
}
rf <- list.files(td)
cat("文件数:", length(rf), " 示例:", paste(utils::head(rf, 5), collapse = ", "), "\n")
