source("R/utils.R")
options(timeout = 600)
dir.create("data/geo", recursive = TRUE, showWarnings = FALSE)

SETS <- c("GSE235570", "GSE209981", "GSE183134", "GSE262954", "GSE264192")
for (acc in SETS) {
  dest <- file.path("data/geo", acc)
  if (dir.exists(dest) && length(list.files(dest, recursive = TRUE))) {
    log_info(acc, " 已存在")
  } else {
    log_info("下载 ", acc)
    r <- try(GEOquery::getGEOSuppFiles(acc, baseDir = "data/geo",
                                       makeDirectory = TRUE), silent = TRUE)
    if (inherits(r, "try-error")) {
      log_warn(acc, " 失败：", conditionMessage(attr(r, "condition"))); next
    }
  }
  f <- list.files(file.path("data/geo", acc), recursive = TRUE, full.names = TRUE)
  cat("\n== ", acc, " (", length(f), ") ==\n", sep = "")
  for (x in f) cat(sprintf("   %-50s %7.2f MB\n", basename(x), file.size(x) / 1e6))
}
