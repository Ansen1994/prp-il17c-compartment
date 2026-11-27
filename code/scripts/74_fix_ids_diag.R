library(yaml)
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
ids <- d[[1]]

cat("=== 检查行名构成 ===\n")
date_like <- grepl("^[0-9]{1,2}-(Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)$", ids)
cat("Excel 日期样式的行名:", sum(date_like), " / ", length(ids), "\n")
cat("受影响的原始值:", paste(ids[date_like], collapse = ", "), "\n")

# 恢复：'1-Dec' -> 'DEC1'，'10-Mar' -> 'MARCH10'
fix_date_name <- function(x) {
  m <- regmatches(x, regexec("^([0-9]{1,2})-(Jan|Feb|Mar|Apr|May|Jun|Jul|Aug|Sep|Oct|Nov|Dec)$", x))
  vapply(seq_along(x), function(i) {
    if (length(m[[i]]) == 3) {
      mon <- toupper(m[[i]][3]); day <- m[[i]][2]
      # Mar -> MARCH 是常见基因家族；Sep -> SEPT；其余保持月份缩写
      prefix <- switch(mon, "MAR" = "MARCH", "SEP" = "SEP", "DEC" = "DEC",
                       "JAN" = "JAN", "APR" = "APR", "JUN" = "JUN",
                       "JUL" = "JUL", "AUG" = "AUG", "NOV" = "NOV", mon)
      paste0(prefix, day)
    } else x[i]
  }, character(1))
}
ids2 <- fix_date_name(ids)
cat("\n修复后（受影响的 10 个）:\n")
print(data.frame(原 = ids[date_like], 修复后 = ids2[date_like]))
cat("\n修复后是否仍有日期样式:", sum(grepl("^[0-9]{1,2}-(Jan|Feb|Mar)", ids2)), "\n")

rownames(mat) <- ids2
cat("\n=== 分组（按 characteristics 值搜索）===\n")
keep <- grepl("^!Sample_", lines)
rows <- strsplit(lines[keep], "\t", fixed = TRUE)
keys <- vapply(rows, `[`, character(1), 1)
vals <- lapply(rows, function(r) gsub('^"|"$', "", r[-1]))
n <- max(vapply(vals, length, integer(1)))
vals <- lapply(vals, function(x) c(x, rep(NA_character_, n - length(x))))
pd <- as.data.frame(t(do.call(rbind, vals)), stringsAsFactors = FALSE)
names(pd) <- make.unique(sub("^!Sample_", "", keys))

# 找含 "disease state:" 的列
ds_col <- NA
for (cc in names(pd)) {
  v <- as.character(pd[[cc]])
  if (any(startsWith(trimws(v), "disease state:"))) { ds_col <- cc; break }
}
cat("disease state 列:", ds_col, "\n")
grp <- trimws(sub("^disease state:\\s*", "", pd[[ds_col]]))
grp <- ifelse(grepl("PRP|Pityriasis", grp, ignore.case = TRUE), "PRP", "Psoriasis")
cat("分组:\n"); print(table(grp))
cat("长度:", length(grp), " vs 矩阵列:", ncol(mat), "\n")

med <- apply(mat, 2, stats::median, na.rm = TRUE)
cat("\n各组样本中位数（5 数概括）:\n")
print(round(tapply(med, grp, stats::fivenum), 3))
cat("\n组间中位数均值: PRP =", round(mean(med[grp == "PRP"]), 3),
    " PsO =", round(mean(med[grp == "Psoriasis"]), 3), "\n")
