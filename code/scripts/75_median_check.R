f <- "data/geo/GSE183134/GSE183134_series_matrix.txt.gz"
lines <- readLines(gzfile(f), warn = FALSE, encoding = "UTF-8")
b <- grep("^!series_matrix_table_begin", lines)
e <- grep("^!series_matrix_table_end", lines)
con <- textConnection(lines[(b + 1):(e - 1)])
d <- utils::read.delim(con, check.names = FALSE, stringsAsFactors = FALSE,
                       colClasses = c("character", rep("numeric", 35)),
                       quote = "\"", na.strings = c("null", "NA", ""))
close(con)
mat <- as.matrix(d[, -1]); storage.mode(mat) <- "double"
med <- apply(mat, 2, stats::median, na.rm = TRUE)

keep <- grepl("^!Sample_", lines)
rows <- strsplit(lines[keep], "\t", fixed = TRUE)
keys <- vapply(rows, `[`, character(1), 1)
vals <- lapply(rows, function(r) gsub('^"|"$', "", r[-1]))
n <- max(vapply(vals, length, integer(1)))
vals <- lapply(vals, function(x) c(x, rep(NA_character_, n - length(x))))
pd <- as.data.frame(t(do.call(rbind, vals)), stringsAsFactors = FALSE)
names(pd) <- make.unique(sub("^!Sample_", "", keys))

grp <- ifelse(grepl("PRP|Pityriasis", pd[["characteristics_ch1.1"]], ignore.case = TRUE),
              "PRP", "Psoriasis")
cat("PRP 样本中位数:\n"); print(round(med[grp == "PRP"], 2))
cat("\nPsO 样本中位数:\n"); print(round(med[grp == "Psoriasis"], 2))
cat("\n均值: PRP =", round(mean(med[grp == "PRP"]), 3),
    " PsO =", round(mean(med[grp == "Psoriasis"]), 3), "\n")
cat("\n列名 vs geo_accession 一致:",
    identical(colnames(mat), pd[["geo_accession"]]), "\n")
cat("前 5 列名:", paste(utils::head(colnames(mat), 5), collapse = ", "), "\n")
cat("前 5 accession:", paste(utils::head(pd[["geo_accession"]], 5), collapse = ", "), "\n")
