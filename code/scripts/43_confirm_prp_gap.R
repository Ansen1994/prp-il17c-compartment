source("R/utils.R")
options(timeout = 120)

cnt <- function(q) {
  u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed",
              "&term=", utils::URLencode(q, reserved = TRUE), "&retmode=json&retmax=0")
  r <- try(jsonlite::fromJSON(u), silent = TRUE)
  if (inherits(r, "try-error")) return(NA_integer_)
  as.integer(r$esearchresult$count)
}

Q <- c(
  "PRP 全部"                    = "\"pityriasis rubra pilaris\"",
  "PRP + 生信"                  = "\"pityriasis rubra pilaris\" AND (bioinformatics OR bioinformatic)",
  "PRP + WGCNA/共表达"          = "\"pityriasis rubra pilaris\" AND (WGCNA OR \"co-expression\" OR \"hub gene\")",
  "PRP + 基因签名"              = "\"pityriasis rubra pilaris\" AND (\"gene signature\" OR \"diagnostic gene\" OR classifier)",
  "PRP + 机器学习"              = "\"pityriasis rubra pilaris\" AND (\"machine learning\" OR LASSO OR \"random forest\")",
  "PRP + 转录组"                = "\"pityriasis rubra pilaris\" AND (transcriptome OR \"RNA-seq\" OR microarray)",
  "PRP + 免疫浸润"              = "\"pityriasis rubra pilaris\" AND (\"immune infiltration\" OR deconvolution OR CIBERSORT)",
  "PRP + 治疗应答"              = "\"pityriasis rubra pilaris\" AND (responder OR \"treatment response\" OR biologic)",
  "PRP + GSE235570"             = "GSE235570",
  "FFA 全部"                    = "\"frontal fibrosing alopecia\"",
  "FFA + 生信"                  = "\"frontal fibrosing alopecia\" AND (bioinformatics OR WGCNA OR \"gene signature\")",
  "瘢痕性秃发 + 生信"           = "\"cicatricial alopecia\" AND (bioinformatics OR WGCNA OR \"gene signature\")"
)

res <- data.frame(
  query = names(Q),
  count = vapply(Q, cnt, integer(1)),
  stringsAsFactors = FALSE
)
print(res, row.names = FALSE)
