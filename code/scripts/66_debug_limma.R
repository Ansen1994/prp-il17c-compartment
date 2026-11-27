source("R/utils.R"); source("R/prp_data.R"); source("R/de.R")
suppressPackageStartupMessages(library(yaml))

cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")
cfg$data$geo_dir <- "data/geo"

v <- load_prp_validation(cfg)
cat("expr dim:", dim(v$expr), "\n")

# 取分组
sm_f <- "data/geo/GSE209981/GSE209981_series_matrix.txt.gz"
lines <- readLines(gzfile(sm_f), warn = FALSE, encoding = "UTF-8")
keep <- grepl("^!Sample_", lines)
rows <- strsplit(lines[keep], "\t", fixed = TRUE)
keys <- vapply(rows, `[`, character(1), 1)
vals <- lapply(rows, function(r) gsub('^"|"$', "", r[-1]))
n <- max(vapply(vals, length, integer(1)))
vals <- lapply(vals, function(x) c(x, rep(NA_character_, n - length(x))))
pd <- as.data.frame(t(do.call(rbind, vals)), stringsAsFactors = FALSE)
names(pd) <- make.unique(sub("^!Sample_", "", keys))
cat("pheno 行数:", nrow(pd), "\n")

pick <- function(key) {
  for (cc in grep("characteristics", names(pd), value = TRUE)) {
    vv <- as.character(pd[[cc]])
    if (any(startsWith(trimws(vv), paste0(key, ":"))))
      return(trimws(sub(paste0("^", key, ":\\s*"), "", vv)))
  }
  rep(NA_character_, nrow(pd))
}
status <- pick("subject status")
grp <- ifelse(status == "ctrl", "Control",
              ifelse(status %in% c("responder", "nonresponder"), "PRP", NA))
cat("grp 长度:", length(grp), " 表:\n"); print(table(grp))

# 关键检查：表达矩阵列数 vs 分组长度
cat("\nexpr 列数:", ncol(v$expr), " grp 长度:", length(grp), "\n")

# 检查 run_limma 的输入
e <- v$expr
cpm <- sweep(e, 2, colSums(e), "/") * 1e6
e2 <- log2(cpm[rowSums(cpm >= 1) >= 3, , drop = FALSE] + 1)
cat("过滤后 dim:", dim(e2), "\n")

meta <- data.frame(sample = colnames(e2), group = grp,
                   row.names = colnames(e2), stringsAsFactors = FALSE)
cat("meta 行数:", nrow(meta), "\n")
cat("rownames(meta) == colnames(e2):", identical(rownames(meta), colnames(e2)), "\n")

# 手动跑 limma
y <- factor(meta$group, levels = c("Control", "PRP"))
cat("\ny 各级数量:\n"); print(table(y))
design <- stats::model.matrix(~y)
cat("design 维度:", paste(dim(design), collapse = " x "), "\n")
cat("design 列名:", paste(colnames(design), collapse = ", "), "\n")
cat("design 秩:", qr(design)$rank, " 样本数:", nrow(design),
    " 残差自由度:", nrow(design) - qr(design)$rank, "\n")
