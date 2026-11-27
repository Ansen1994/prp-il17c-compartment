source("R/utils.R")
options(timeout = 900)

FILES <- list(
  GSE235570 = c("GSE235570_gene_count.xls.gz"),
  GSE209981 = c("GSE209981_counts.csv.gz"),
  GSE183134 = c("GSE183134_RAW.tar"),
  GSE262954 = c("GSE262954_RAW.tar"),
  GSE264192 = c("GSE264192_RAW.tar")
)

for (acc in names(FILES)) {
  dest <- file.path("data/geo", acc)
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  for (fn in FILES[[acc]]) {
    base <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/",
                   substr(acc, 1, nchar(acc) - 3), "nnn/", acc, "/suppl/", fn)
    out <- file.path(dest, fn)
    if (file.exists(out) && file.size(out) > 1000) {
      log_info(acc, "/", fn, " 已存在"); next
    }
    log_info("下载 ", acc, "/", fn)
    ok <- try(download.file(base, out, mode = "wb", quiet = TRUE), silent = TRUE)
    if (inherits(ok, "try-error") || !file.exists(out) || file.size(out) < 1000) {
      log_warn("失败：", base)
      if (file.exists(out)) unlink(out)
    } else {
      log_info("  -> ", round(file.size(out) / 1e6, 2), " MB")
    }
  }
}

cat("\n=== 下载结果 ===\n")
for (acc in names(FILES)) {
  f <- list.files(file.path("data/geo", acc), full.names = TRUE)
  cat(sprintf("%-12s %d 个文件", acc, length(f)))
  if (length(f)) cat(":", paste(basename(f), round(file.size(f) / 1e6, 1), "MB",
                                sep = " ", collapse = "; "))
  cat("\n")
}
