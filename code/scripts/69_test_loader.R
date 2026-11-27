source("R/utils.R"); source("R/prp_data.R")
suppressPackageStartupMessages(library(yaml))
cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")
cfg$data$geo_dir <- "data/geo"

f <- file.path(prp_geo_dir(cfg), "GSE209981", "GSE209981_counts.csv.gz")
cat("文件存在:", file.exists(f), "\n")

dat <- utils::read.csv(gzfile(f), check.names = FALSE, stringsAsFactors = FALSE)
cat("dim:", dim(dat), "\n")
cat("names(dat)[1:8]:", paste(utils::head(names(dat), 8), collapse = " | "), "\n")

ann_cols <- grep("^(nGeneid|nChr|nStart|nEnd|nStrand|nLength)$", names(dat), value = TRUE)
cat("ann_cols:", paste(ann_cols, collapse = ", "), "\n")

sample_cols <- setdiff(names(dat), ann_cols)
cat("sample_cols 数:", length(sample_cols), "\n")

mat <- as.matrix(dat[, sample_cols, drop = FALSE])
cat("mat dim:", dim(mat), " class:", class(mat)[1], "\n")
cat("mat NA:", sum(is.na(mat)), "\n")

ids <- sub("\\.[0-9]+$", "", dat$nGeneid)
cat("ids 长度:", length(ids), " 前 3:", paste(utils::head(ids, 3), collapse = ", "), "\n")
rownames(mat) <- ids
cat("设 rownames 后 NA:", sum(is.na(mat)), "\n")
cat("mat[1:3, 1:3]:\n"); print(mat[1:3, 1:3])

storage.mode(mat) <- "double"
cat("转 double 后 NA:", sum(is.na(mat)), "\n")
