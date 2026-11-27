r <- jsonlite::fromJSON(
  "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&id=200264192&retmode=json"
)
x <- r$result[["200264192"]]
cat("标题:", x$title, "\n")
cat("\n摘要:\n", substr(x$summary, 1, 900), "\n")
cat("\n样本（前 12）:\n")
s <- x$samples
for (i in seq_len(min(12, nrow(s)))) cat(" ", s$title[[i]], "\n")
cat("\nPubMed:", paste(unlist(x$pubmedids), collapse = ";"), "\n")
