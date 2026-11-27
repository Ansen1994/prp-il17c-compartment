# =============================================================================
# 90_build_references.R — 建立可核实的参考文献库
#   原则：逐条从 PubMed 取真实元数据；近3年优先，经典方法学不受年份限制
# =============================================================================
source("R/utils.R")
options(timeout = 180)
out <- "docs"; ensure_dir(out)

eget <- function(url, tries = 3) {
  for (i in seq_len(tries)) {
    r <- try(jsonlite::fromJSON(url), silent = TRUE)
    if (!inherits(r, "try-error")) return(r)
    Sys.sleep(1.2)
  }
  NULL
}

#' 按检索式取前 n 条并返回完整元数据
search_pubmed <- function(term, n = 8, label = "") {
  u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed",
              "&term=", utils::URLencode(term, reserved = TRUE),
              "&retmax=", n, "&retmode=json&sort=relevance")
  es <- eget(u)
  if (is.null(es)) return(NULL)
  ids <- es$esearchresult$idlist %||% character(0)
  if (!length(ids)) return(NULL)
  sm <- eget(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed",
                    "&id=", paste(ids, collapse = ","), "&retmode=json"))
  if (is.null(sm)) return(NULL)
  r <- sm$result
  do.call(rbind, lapply(r$uids, function(k) {
    x <- r[[k]]
    if (is.null(x$title)) return(NULL)
    auth <- x$authors
    first <- if (!is.null(auth) && nrow(auth) > 0) auth$name[1] else NA
    data.frame(
      query = label, pmid = k,
      year = substr(x$pubdate %||% "", 1, 4),
      journal = (x$source %||% "")[1],
      first_author = first,
      title = x$title,
      doi = if (!is.null(x$elocationid)) (x$elocationid %||% "")[1] else "",
      stringsAsFactors = FALSE
    )
  }))
}

QUERIES <- list(
  "PRP 背景/流行病" = "pityriasis rubra pilaris AND (review OR epidemiology OR pathogenesis)",
  "PRP 治疗 IL-17" = "pityriasis rubra pilaris AND (secukinumab OR ixekizumab OR \"IL-17\")",
  "PRP 治疗 IL-23" = "pityriasis rubra pilaris AND (guselkumab OR risankizumab OR ustekinumab OR \"IL-23\")",
  "PRP 治疗 IL-1" = "pityriasis rubra pilaris AND (anakinra OR canakinumab OR \"IL-1\")",
  "PRP 转录组" = "pityriasis rubra pilaris AND (transcriptome OR \"RNA-seq\" OR microarray)",
  "PRP 空间/单细胞" = "pityriasis rubra pilaris AND (spatial OR \"single-cell\")",
  "DSP/GeoMx 方法" = "(\"digital spatial profiling\" OR GeoMx) AND (skin OR dermatology) AND (2023[dp] : 2026[dp])",
  "表皮真皮差异" = "(epidermis AND dermis) AND (transcriptome OR \"RNA-seq\") AND inflammation AND skin"
)

res <- list()
for (nm in names(QUERIES)) {
  log_info("检索：", nm)
  r <- search_pubmed(QUERIES[[nm]], n = 10, label = nm)
  if (!is.null(r)) res[[nm]] <- r
  Sys.sleep(0.4)
}
all <- do.call(rbind, res)
write_table(all, file.path(out, "refs_search_results.csv"))

cat("\n", strrep("=", 78), "\n检索结果（供筛选）\n", sep = "")
for (nm in names(res)) {
  cat("\n## ", nm, "\n", sep = "")
  x <- res[[nm]]
  for (i in seq_len(nrow(x))) {
    cat(sprintf("  [%s] %s | %-26s | PMID %s\n      %s\n",
                x$year[i], substr(x$first_author[i] %||% "", 1, 18),
                substr(x$journal[i], 1, 26), x$pmid[i],
                substr(x$title[i], 1, 105)))
  }
}

# ---- 方法学经典文献（按已知 PMID 精确核验）----
CLASSIC <- c(
  limma        = "25605792",
  WGCNA        = "19114008",
  GSVA         = "23323831",
  ssGSEA       = "19847166",
  BH           = "6816376",
  Seurat_v5    = "37231261",
  DESeq2       = "25516281",
  ggsignif     = "27897111"
)
cat("\n", strrep("=", 78), "\n方法学文献核验\n", sep = "")
sm <- eget(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed",
                  "&id=", paste(CLASSIC, collapse = ","), "&retmode=json"))
cls <- do.call(rbind, lapply(names(CLASSIC), function(nm) {
  x <- sm$result[[CLASSIC[[nm]]]]
  if (is.null(x$title)) return(NULL)
  a <- x$authors
  data.frame(
    key = nm, pmid = CLASSIC[[nm]],
    year = substr(x$pubdate %||% "", 1, 4),
    journal = x$source %||% "",
    first_author = if (!is.null(a) && nrow(a) > 0) a$name[1] else NA,
    title = x$title, stringsAsFactors = FALSE)
}))
write_table(cls, file.path(out, "refs_methods_verified.csv"))
for (i in seq_len(nrow(cls))) {
  cat(sprintf("  %-12s %s | %-28s | PMID %s\n      %s\n",
              cls$key[i], cls$year[i], substr(cls$journal[i], 1, 28),
              cls$pmid[i], substr(cls$title[i], 1, 95)))
}
