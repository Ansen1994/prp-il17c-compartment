source("R/utils.R")
options(timeout = 120)

query_ids <- function(q, retmax = 40) {
  u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed",
              "&term=", utils::URLencode(q, reserved = TRUE),
              "&retmax=", retmax, "&retmode=json&sort=relevance")
  r <- try(jsonlite::fromJSON(u), silent = TRUE)
  if (inherits(r, "try-error")) return(character(0))
  list(count = r$esearchresult$count, ids = r$esearchresult$idlist)
}

QUERIES <- c(
  cross_cohort   = "hidradenitis suppurativa AND (\"cross-cohort\" OR \"multi-cohort\" OR \"across cohorts\" OR \"integrated analysis\" OR \"combined analysis\") AND (transcriptome OR \"gene expression\")",
  meta_transcript = "hidradenitis suppurativa AND (\"meta-analysis\") AND (transcriptome OR \"gene expression\" OR microarray OR \"RNA-seq\")",
  classifier     = "hidradenitis suppurativa AND (classifier OR \"diagnostic model\" OR \"predictive model\") AND (transcriptome OR \"gene expression\" OR microarray)",
  reproduce      = "hidradenitis suppurativa AND (reproducib* OR robust* OR validated) AND (transcriptome OR signature OR \"gene expression\")",
  cohort_compare = "hidradenitis suppurativa AND (\"differential expression\") AND (cohort OR dataset OR GEO)",
  pathway_prog   = "hidradenitis suppurativa AND (ssGSEA OR GSVA OR \"gene set variation\" OR deconvolution)"
)

res <- lapply(names(QUERIES), function(k) {
  r <- query_ids(QUERIES[[k]])
  cat(sprintf("%-16s 命中 %s\n", k, r$count))
  data.frame(key = k, count = r$count, stringsAsFactors = FALSE)
})
counts <- do.call(rbind, res)
cat("\n")
print(counts, row.names = FALSE)
