source("R/utils.R")
options(timeout = 180)

check <- function(id) {
  u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&id=",
              id, "&retmode=json")
  r <- jsonlite::fromJSON(u)
  x <- r$result[[id]]
  cat("\n", strrep("=", 72), "\n## ", x$accession, " (n=", x$n_samples, ", ",
      substr(x$pdat, 1, 10), ")\n", sep = "")
  cat("标题:", x$title, "\n")
  cat("类型:", x$gdstype, " 平台:", x$gpl, "\n")
  smp <- x$samples
  if (!is.null(smp)) {
    tt <- vapply(seq_len(nrow(smp)), function(i) smp$title[[i]], character(1))
    cat("样本标题示例（前 15）:\n")
    for (t in utils::head(tt, 15)) cat("   ", t, "\n")
    # 尝试识别病种关键词
    cat("PubMed:", paste(unlist(x$pubmedids), collapse = ";"), "\n")
  }
}

for (g in c("200308055", "200235570", "200186075")) check(g)
