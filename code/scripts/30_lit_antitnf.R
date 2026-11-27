source("R/utils.R")
options(timeout = 120)

q <- paste0("hidradenitis suppurativa AND (adalimumab OR anti-TNF) AND ",
            "(HiSCR OR response rate OR efficacy) AND ",
            "(randomized OR trial OR meta-analysis)")
u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed",
            "&term=", utils::URLencode(q, reserved = TRUE),
            "&retmax=30&retmode=json&sort=relevance")
r <- jsonlite::fromJSON(u)
cat("命中:", r$esearchresult$count, "\n\n")
ids <- r$esearchresult$idlist
s <- jsonlite::fromJSON(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id=",
                               paste(ids, collapse = ","), "&retmode=json"))
for (u2 in s$result$uids) {
  x <- s$result[[u2]]
  cat(sprintf("%s | %-22s | %s\n   %s\n", substr(x$pubdate, 1, 4),
              substr(x$source, 1, 22), x$pmid, x$title))
}
