source("R/utils.R")
options(timeout = 180)

eget <- function(url) {
  r <- try(jsonlite::fromJSON(url), silent = TRUE)
  if (inherits(r, "try-error")) NULL else r
}

show <- function(term, label, n = 10) {
  u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed",
              "&term=", utils::URLencode(term, reserved = TRUE),
              "&retmax=", n, "&retmode=json&sort=relevance")
  es <- eget(u)
  if (is.null(es)) { cat("\n##", label, ": 检索失败\n"); return(invisible(NULL)) }
  ids <- es$esearchresult$idlist %||% character(0)
  cat("\n## ", label, "（命中 ", es$esearchresult$count, "）\n", sep = "")
  if (!length(ids)) return(invisible(NULL))
  sm <- eget(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed",
                    "&id=", paste(ids, collapse = ","), "&retmode=json"))
  if (is.null(sm)) return(invisible(NULL))
  for (k in sm$result$uids) {
    x <- sm$result[[k]]
    a <- x$authors
    cat(sprintf("  [%s] %-18s | %-24s | PMID %s\n      %s\n",
                substr(x$pubdate %||% "", 1, 4),
                substr(if (!is.null(a) && nrow(a) > 0) a$name[1] else "NA", 1, 18),
                substr(x$source %||% "", 1, 24), k,
                substr(x$title %||% "", 1, 100)))
  }
}

show("pityriasis rubra pilaris AND (epidemiology OR prevalence OR incidence OR cohort)",
     "PRP 流行病学", 10)
show("pityriasis rubra pilaris AND (classification OR phenotype OR \"type I\" OR CARD14)",
     "PRP 分型与遗传", 10)
show("pityriasis rubra pilaris AND (quality of life OR burden OR comorbidity)",
     "PRP 疾病负担", 8)
