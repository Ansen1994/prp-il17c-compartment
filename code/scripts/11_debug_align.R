source("R/utils.R"); source("R/hs_data.R")
suppressPackageStartupMessages(library(yaml))
cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")

cat("=== GSE213761 series matrix 前 6 个 title ===\n")
pd <- read_series_pheno("GSE213761", cfg)
print(utils::head(pd[, c("geo_accession", "title")], 6))
cat("\n=== 表达矩阵前 6 个列名 ===\n")
f <- file.path(geo_dir(cfg), "GSE213761", "GSE213761_RawCountsGEO.csv.gz")
hdr <- names(utils::read.csv(gzfile(f), nrows = 1, check.names = FALSE))
print(utils::head(hdr, 6))

cat("\n=== 规范化后能否匹配 ===\n")
norm <- function(x) gsub("[^A-Za-z0-9]", "", x)
m1 <- match(norm(hdr[-1]), norm(pd$title))
cat("匹配成功:", sum(!is.na(m1)), "/", length(hdr) - 1, "\n")

cat("\n=== GSE306437 characteristics 原值 ===\n")
pd2 <- read_series_pheno("GSE306437", cfg)
for (cc in grep("^characteristics", names(pd2), value = TRUE)) {
  cat(cc, ": ", paste(utils::head(unique(pd2[[cc]]), 3), collapse = " || "), "\n", sep = "")
}
