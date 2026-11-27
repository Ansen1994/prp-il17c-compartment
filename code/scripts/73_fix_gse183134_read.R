library(yaml)
f <- "data/geo/GSE183134/GSE183134_series_matrix.txt.gz"
lines <- readLines(gzfile(f), warn = FALSE, encoding = "UTF-8")
b <- grep("^!series_matrix_table_begin", lines)
e <- grep("^!series_matrix_table_end", lines)

# 关键：第一列强制读成字符，否则 R 会把 "Dec-1" 之类当日期转成 "1-Dec"
con <- textConnection(lines[(b + 1):(e - 1)])
d <- utils::read.delim(con, check.names = FALSE, stringsAsFactors = FALSE,
                       colClasses = c("character", rep("numeric", 35)),
                       quote = "\"", na.strings = c("null", "NA", ""))
close(con)

cat("维度:", dim(d), "\n")
cat("第一列前 20（应为原始基因名）:\n"); print(utils::head(d[[1]], 20))
cat("\n含 'Dec' 的行:", sum(grepl("Dec", d[[1]])), "\n")
cat("含 'Mar' 的行:", sum(grepl("Mar", d[[1]])), "\n")

mat <- as.matrix(d[, -1]); storage.mode(mat) <- "double"
rownames(mat) <- d[[1]]
cat("\n矩阵:", nrow(mat), "x", ncol(mat), "\n")
cat("行名前 10:", paste(utils::head(rownames(mat), 10), collapse = ", "), "\n")

# 分组
keep <- grepl("^!Sample_", lines)
rows <- strsplit(lines[keep], "\t", fixed = TRUE)
keys <- vapply(rows, `[`, character(1), 1)
vals <- lapply(rows, function(r) gsub('^"|"$', "", r[-1]))
n <- max(vapply(vals, length, integer(1)))
vals <- lapply(vals, function(x) c(x, rep(NA_character_, n - length(x))))
pd <- as.data.frame(t(do.call(rbind, vals)), stringsAsFactors = FALSE)
names(pd) <- make.unique(sub("^!Sample_", "", keys))
ds_col <- grep("disease state", names(pd), value = TRUE)[1]
grp <- trimws(sub("^disease state:\\s*", "", pd[[ds_col]]))
grp <- ifelse(grepl("PRP|Pityriasis", grp, ignore.case = TRUE), "PRP", "Psoriasis")
cat("\n分组:\n"); print(table(grp))
cat("grp 长度:", length(grp), " mat 列数:", ncol(mat), "\n")

med <- apply(mat, 2, stats::median, na.rm = TRUE)
cat("\n各组样本中位数:\n")
print(round(tapply(med, grp, stats::median), 2))
