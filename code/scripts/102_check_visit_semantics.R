p <- "data/geo/GSE235570/GSE235570_series_pheno.csv"
if (file.exists(p)) {
  d <- utils::read.csv(p, stringsAsFactors = FALSE)
  cat("列名:", paste(names(d), collapse = " | "), "\n")
  cat("样本 title 示例:\n"); print(utils::head(d[["title"]], 12))
}
cat("\n=== soft 文件里搜 week/visit ===\n")
f <- "data/geo/GSE235570/GSE235570_family.soft.gz"
if (file.exists(f)) {
  l <- readLines(gzfile(f), n = 4000, warn = FALSE, encoding = "UTF-8")
  hit <- grep("week|Week|WEEK|visit|Visit|V6|v6", l, value = TRUE)
  cat("命中行数:", length(hit), "\n")
  cat(paste(utils::head(hit, 8), collapse = "\n"), "\n")
}
cat("\n=== 样本名里的访视标记 ===\n")
f2 <- "data/geo/GSE235570/GSE235570_gene_count.xls.gz"
con <- gzfile(f2, "r"); hdr <- readLines(con, n = 1, warn = FALSE); close(con)
cols <- strsplit(hdr, "\t", fixed = TRUE)[[1]]
cols <- cols[grepl("^PRP", cols)]
v <- regmatches(cols, regexpr("[vV][0-9]+", cols))
cat("访视标记分布:\n"); print(table(v))
