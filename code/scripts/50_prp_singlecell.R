source("R/utils.R")
options(timeout = 180)

eget <- function(url, tries = 3) {
  for (i in seq_len(tries)) {
    r <- try(jsonlite::fromJSON(url), silent = TRUE)
    if (!inherits(r, "try-error")) return(r)
    Sys.sleep(1.2)
  }
  NULL
}

search_geo <- function(term, label) {
  q <- paste0(term, "[All Fields] AND gse[Entry Type]")
  u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds",
              "&term=", utils::URLencode(q, reserved = TRUE), "&retmax=80&retmode=json")
  es <- eget(u)
  if (is.null(es)) { cat("\n##", label, ": 检索失败\n"); return(invisible(NULL)) }
  ids <- es$esearchresult$idlist %||% character(0)
  cat("\n## ", label, " —— GEO 命中 ", es$esearchresult$count, " 个，取前 ", length(ids), "\n", sep = "")
  if (!length(ids)) return(invisible(NULL))
  sm <- eget(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds",
                    "&id=", paste(ids, collapse = ","), "&retmode=json"))
  if (is.null(sm)) return(invisible(NULL))
  r <- sm$result
  rows <- list()
  for (u2 in r$uids) {
    x <- r[[u2]]
    if (is.null(x$accession)) next
    if (!identical(x$taxon, "Homo sapiens")) next
    txt <- paste(x$title %||% "", x$summary %||% "", x$gdstype %||% "")
    sc <- grepl("single.?cell|scRNA|10x|spatial|visium|geomx|dsp", txt, ignore.case = TRUE)
    if (!sc) next
    rows[[length(rows) + 1]] <- data.frame(
      acc = x$accession, n = suppressWarnings(as.integer(x$n_samples %||% NA)),
      date = (x$pdat %||% "")[1],
      pubmed = paste(unlist(x$pubmedids), collapse = ";"),
      title = substr(gsub("\\s+", " ", x$title %||% ""), 1, 88),
      stringsAsFactors = FALSE)
  }
  if (!length(rows)) { cat("   （无单细胞/空间数据）\n"); return(invisible(NULL)) }
  d <- do.call(rbind, rows)
  d <- d[order(-d$n), ]
  for (i in seq_len(nrow(d))) {
    cat(sprintf("   %-12s n=%-4s %-5s pubmed=%-12s %s\n",
                d$acc[i], d$n[i], substr(d$date[i], 1, 4),
                ifelse(nzchar(d$pubmed[i]), d$pubmed[i], "-"), d$title[i]))
  }
  invisible(d)
}

search_geo("pityriasis rubra pilaris", "PRP 单细胞/空间")
search_geo("pityriasis rubra pilaris single cell", "PRP + single cell（广搜）")
search_geo("PRP skin single cell", "PRP skin + single cell")
