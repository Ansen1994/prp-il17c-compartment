u <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE206nnn/GSE206391/matrix/GSE206391_series_matrix.txt.gz"
f <- "data/geo/GSE206391/GSE206391_series_matrix.txt.gz"
if (!file.exists(f)) {
  ok <- try(download.file(u, f, mode = "wb", quiet = TRUE), silent = TRUE)
  if (inherits(ok, "try-error")) cat("下载失败\n")
}
if (file.exists(f)) {
  cat("大小:", round(file.size(f) / 1e6, 2), "MB\n")
  l <- readLines(gzfile(f), warn = FALSE, encoding = "UTF-8")
  k <- grepl("^!Sample_", l)
  keys <- sub("\t.*$", "", l[k])
  cat("字段:\n"); print(unique(keys))
  # 打印含 characteristics 的行（截断）
  cc <- l[grepl("^!Sample_characteristics", l)]
  for (x in cc) cat(substr(x, 1, 400), "\n---\n")
}
