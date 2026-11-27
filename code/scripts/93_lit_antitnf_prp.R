source("R/utils.R")
options(timeout = 180)

q <- paste0("pityriasis rubra pilaris AND (adalimumab OR etanercept OR infliximab ",
            "OR \"anti-TNF\" OR \"TNF inhibitor\")")
u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed",
            "&term=", utils::URLencode(q, reserved = TRUE),
            "&retmax=12&retmode=json&sort=relevance")
r <- jsonlite::fromJSON(u)
cat("命中:", r$esearchresult$count, "\n\n")
ids <- r$esearchresult$idlist
sm <- jsonlite::fromJSON(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&id=",
                                paste(ids, collapse = ","), "&retmode=json"))
for (k in sm$result$uids) {
  x <- sm$result[[k]]
  a <- x$authors
  cat(sprintf("[%s] %s | %-26s | PMID %s\n    %s\n",
              substr(x$pubdate, 1, 4),
              if (!is.null(a) && nrow(a) > 0) a$name[1] else "NA",
              substr(x$source, 1, 26), k, substr(x$title, 1, 110)))
}
