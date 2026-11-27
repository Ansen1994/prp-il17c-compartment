# =============================================================================
# 41_verify_candidates.R — 核实候选空白点的真实数据集
#   排除"共享泛炎症队列"造成的假高样本量
# =============================================================================
source("R/utils.R")
options(timeout = 180)
out <- "results/tables"; ensure_dir(out)

eget <- function(url, tries = 3) {
  for (i in seq_len(tries)) {
    r <- try(jsonlite::fromJSON(url), silent = TRUE)
    if (!inherits(r, "try-error")) return(r)
    Sys.sleep(1.5)
  }
  NULL
}

list_geo <- function(term, retmax = 50) {
  q <- paste0(term, "[All Fields] AND gse[Entry Type]")
  u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds",
              "&term=", utils::URLencode(q, reserved = TRUE),
              "&retmax=", retmax, "&retmode=json")
  es <- eget(u)
  if (is.null(es)) return(NULL)
  ids <- es$esearchresult$idlist %||% character(0)
  if (!length(ids)) return(NULL)
  sm <- eget(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds",
                    "&id=", paste(ids, collapse = ","), "&retmode=json"))
  if (is.null(sm)) return(NULL)
  r <- sm$result
  rows <- lapply(r$uids, function(u2) {
    x <- r[[u2]]
    if (is.null(x$accession)) return(NULL)
    if (!identical(x$taxon, "Homo sapiens")) return(NULL)
    data.frame(
      accession = x$accession, n = suppressWarnings(as.integer(x$n_samples %||% NA)),
      type = x$gdstype %||% "", date = (x$pdat %||% "")[1],
      pubmed = paste(unlist(x$pubmedids), collapse = ";"),
      title = substr(gsub("\\s+", " ", x$title %||% ""), 1, 78),
      stringsAsFactors = FALSE
    )
  })
  rows <- Filter(Negate(is.null), rows)
  if (!length(rows)) return(NULL)
  do.call(rbind, rows)
}

CAND <- c(
  "pityriasis rubra pilaris"   = "pityriasis rubra pilaris",
  "granuloma annulare"         = "granuloma annulare",
  "pyoderma gangrenosum"       = "pyoderma gangrenosum",
  "frontal fibrosing alopecia" = "frontal fibrosing alopecia",
  "melasma"                    = "melasma",
  "sarcoidosis skin"           = "cutaneous sarcoidosis"
)

all <- list()
for (nm in names(CAND)) {
  cat("\n", strrep("=", 74), "\n## ", nm, "\n", sep = "")
  d <- list_geo(CAND[[nm]])
  if (is.null(d)) { cat("（无数据）\n"); next }
  d$disease <- nm
  all[[nm]] <- d
  d <- d[order(-d$n), ]
  # 标注是否疑似共享泛炎症队列
  d$flag <- ifelse(grepl("inflammatory skin diseases|immune modules|pan-|multi-disease",
                         d$title, ignore.case = TRUE), "共享队列", "")
  for (i in seq_len(min(8, nrow(d)))) {
    cat(sprintf("  %-12s n=%-5s %-5s %-8s pubmed=%-10s %s\n",
                d$accession[i], d$n[i], substr(d$date[i], 1, 4), d$flag[i],
                ifelse(nzchar(d$pubmed[i]), d$pubmed[i], "-"),
                d$title[i]))
  }
  Sys.sleep(0.5)
}

merged <- do.call(rbind, all)
write_table(merged, file.path(out, "blank_spot_candidates_detail.csv"))

cat("\n\n", strrep("=", 74), "\n## 汇总：各候选病种的独立数据集（排除共享队列）\n", sep = "")
for (nm in names(all)) {
  d <- all[[nm]]
  excl <- grepl("inflammatory skin diseases|immune modules|pan-|multi-disease",
                d$title, ignore.case = TRUE)
  dd <- d[!excl, ]
  cat(sprintf("%-28s 数据集 %d 个（排除共享队列后 %d 个），最大 n=%s，已发表 %d 个\n",
              nm, nrow(d), nrow(dd),
              if (nrow(dd)) max(dd$n, na.rm = TRUE) else NA,
              sum(nzchar(dd$pubmed))))
}
