library(yaml)
f <- "data/geo/GSE183134/GSE183134_series_matrix.txt.gz"
lines <- readLines(gzfile(f), warn = FALSE, encoding = "UTF-8")
b <- grep("^!series_matrix_table_begin", lines)
e <- grep("^!series_matrix_table_end", lines)
con <- textConnection(lines[(b + 1):(e - 1)])
d <- utils::read.delim(con, check.names = FALSE, stringsAsFactors = FALSE,
                       row.names = 1, quote = "\"")
close(con)
mat <- as.matrix(d); storage.mode(mat) <- "double"

cat("=== 行名前 20 ===\n"); print(utils::head(rownames(mat), 20))
cat("\n是否像基因名（含字母且非纯数字）:",
    mean(grepl("^[A-Za-z]", rownames(mat))), "\n")
cat("行名长度范围:", range(nchar(rownames(mat))), "\n")
cat("唯一行名数:", length(unique(rownames(mat))), " / ", nrow(mat), "\n")

# 表型分组
keep <- grepl("^!Sample_", lines)
rows <- strsplit(lines[keep], "\t", fixed = TRUE)
keys <- vapply(rows, `[`, character(1), 1)
vals <- lapply(rows, function(r) gsub('^"|"$', "", r[-1]))
n <- max(vapply(vals, length, integer(1)))
vals <- lapply(vals, function(x) c(x, rep(NA_character_, n - length(x))))
pd <- as.data.frame(t(do.call(rbind, vals)), stringsAsFactors = FALSE)
names(pd) <- make.unique(sub("^!Sample_", "", keys))
ds <- pd[[grep("disease state", names(pd), value = TRUE)[1]]]
grp <- sub("^disease state:\\s*", "", ds)
grp <- ifelse(grepl("PRP|Pityriasis", grp, ignore.case = TRUE), "PRP", "Psoriasis")

cat("\n=== 每样本中位数（按组）===\n")
med <- apply(mat, 2, stats::median, na.rm = TRUE)
print(round(tapply(med, grp, summary), 2))
cat("\n各组中位数的均值: PRP =", round(mean(med[grp == "PRP"]), 2),
    " Psoriasis =", round(mean(med[grp == "Psoriasis"]), 2), "\n")

cat("\n=== 前 5 个样本的列名 vs 表型顺序 ===\n")
print(data.frame(col = colnames(mat)[1:5], grp = grp[1:5], median = round(med[1:5], 2)))
