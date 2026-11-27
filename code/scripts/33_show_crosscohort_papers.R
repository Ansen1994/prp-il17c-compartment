source("R/utils.R")
options(timeout = 120)

fetch <- function(q, retmax = 20) {
  u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed",
              "&term=", utils::URLencode(q, reserved = TRUE),
              "&retmax=", retmax, "&retmode=json&sort=relevance")
  r <- try(jsonlite::fromJSON(u), silent = TRUE)
  if (inherits(r, "try-error")) return(invisible(NULL))
  ids <- r$esearchresult$idlist
  if (!length(ids)) { cat("  (无)\n"); return(invisible(NULL)) }
  txt <- readLines(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                          "?db=pubmed&id=", paste(ids, collapse = ","),
                          "&retmode=text&rettype=abstract"),
                   warn = FALSE, encoding = "UTF-8")
  # 只打印题录头（前 6 行/条）
  blocks <- split(txt, cumsum(grepl("^[0-9]+\\. ", txt)))
  for (b in blocks) {
    if (!length(b)) next
    cat(paste(utils::head(b, 5), collapse = "\n"), "\n---\n")
  }
}

cat("\n########## 跨队列 / 多队列 ##########\n")
fetch("hidradenitis suppurativa AND (\"cross-cohort\" OR \"multi-cohort\" OR \"across cohorts\" OR \"integrated analysis\" OR \"combined analysis\") AND (transcriptome OR \"gene expression\")")

cat("\n########## 转录组 meta 分析 ##########\n")
fetch("hidradenitis suppurativa AND (\"meta-analysis\") AND (transcriptome OR \"gene expression\" OR microarray OR \"RNA-seq\")")

cat("\n########## 分类器 / 诊断模型 ##########\n")
fetch("hidradenitis suppurativa AND (classifier OR \"diagnostic model\" OR \"predictive model\") AND (transcriptome OR \"gene expression\" OR microarray)")
