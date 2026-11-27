source("R/utils.R"); source("R/hs_data.R")
suppressPackageStartupMessages(library(yaml))
cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")

f <- file.path(geo_dir(cfg), "GSE213761", "GSE213761_RawCountsGEO.csv.gz")
hdr <- names(utils::read.csv(gzfile(f), nrows = 1, check.names = FALSE))[-1]
cat("矩阵列名（全部", length(hdr), "个）：\n")
print(hdr)

rawdir <- file.path(geo_dir(cfg), "GSE213761", "raw_extract")
rf <- list.files(rawdir, pattern = "^GSM")
cols_from_files <- gsub("-", ".", sub("^GSM[0-9]+_(.+)\\.txt\\.gz$", "\\1", rf))
cat("\n文件名推出的列名（前 10）：\n"); print(utils::head(cols_from_files, 10))
cat("\n矩阵列名 %in% 文件名列名:", sum(hdr %in% cols_from_files), "/", length(hdr), "\n")
cat("未匹配的矩阵列名：\n"); print(setdiff(hdr, cols_from_files))
