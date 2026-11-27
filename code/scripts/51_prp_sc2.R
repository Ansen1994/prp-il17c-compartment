source("R/utils.R")
options(timeout = 180)

q <- "pityriasis rubra pilaris AND (single cell OR single-cell OR scRNA-seq OR 10x)"
u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds",
            "&term=", utils::URLencode(q, reserved = TRUE), "&retmax=60&retmode=json")
r <- jsonlite::fromJSON(u)
cat("GEO 全集命中:", r$esearchresult$count, "\n")
ids <- r$esearchresult$idlist
if (length(ids)) {
  s <- jsonlite::fromJSON(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds&id=",
                                 paste(ids, collapse = ","), "&retmode=json"))
  for (k in s$result$uids) {
    x <- s$result[[k]]
    if (is.null(x$accession)) next
    cat(sprintf("%-12s %-14s n=%-4s %-5s %s\n", x$accession,
                x$taxon %||% "", x$n_samples %||% "", substr(x$pdat %||% "", 1, 4),
                substr(x$title %||% "", 1, 68)))
  }
} else {
  cat("→ GEO 中没有任何 PRP 单细胞数据集\n")
}
