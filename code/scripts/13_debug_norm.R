source("R/utils.R"); source("R/hs_data.R")
suppressPackageStartupMessages(library(yaml))
cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")

dir <- file.path(geo_dir(cfg), "GSE213761")
rawdir <- file.path(dir, "raw_extract")
rawfiles <- list.files(rawdir, pattern = "^GSM")
cat("rawfiles:", length(rawfiles), " 例:", utils::head(rawfiles, 2), "\n")

norm_key <- function(x) {
  x <- sub("^X([0-9])", "\\1", x)
  gsub("[^A-Za-z0-9]", "", x)
}

cat("\nnorm_key('GTG.360.B1.47') =", norm_key("GTG.360.B1.47"), "\n")
cat("norm_key('GTG-360-B1-47') =", norm_key("GTG-360-B1-47"), "\n")
cat("norm_key('X19.508.007')   =", norm_key("X19.508.007"), "\n")
cat("norm_key('19-508-007')    =", norm_key("19-508-007"), "\n")

m <- regmatches(rawfiles[1], regexec("^GSM[0-9]+_(.+)\\.txt\\.gz$", rawfiles[1]))[[1]]
cat("\nregexec 结果长度:", length(m), " ->", paste(m, collapse = " | "), "\n")

file_key <- vapply(rawfiles, function(rf) {
  mm <- regmatches(rf, regexec("^GSM[0-9]+_(.+)\\.txt\\.gz$", rf))[[1]]
  if (length(mm) == 3) norm_key(mm[3]) else NA_character_
}, character(1))
cat("file_key 前 3:", utils::head(file_key, 3), "\n")
cat("file_key NA 数:", sum(is.na(file_key)), "\n")
