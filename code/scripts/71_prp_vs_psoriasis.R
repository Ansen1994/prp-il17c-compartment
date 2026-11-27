# =============================================================================
# 71_prp_vs_psoriasis.R — PRP vs 银屑病（GSE183134）
#   目的：验证 PRP 是否为独立分子实体，而非银屑病变体
#   数据：series matrix（GPL30572, HG-U133 Plus 2.0, 35 样本）
# =============================================================================
source("R/utils.R"); source("R/prp_data.R"); source("R/de.R"); source("R/hs_programs.R")
suppressPackageStartupMessages({library(yaml); library(dplyr)})
set.seed(20261112)
out <- "results/tables/prp"; ensure_dir(out)

cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")
cfg$data$geo_dir <- "data/geo"

dir0 <- "data/geo/GSE183134"
dir.create(dir0, recursive = TRUE, showWarnings = FALSE)
f <- file.path(dir0, "GSE183134_series_matrix.txt.gz")
if (!file.exists(f)) {
  u <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE183nnn/GSE183134/matrix/GSE183134_series_matrix.txt.gz"
  ok <- try(download.file(u, f, mode = "wb", quiet = TRUE), silent = TRUE)
  if (inherits(ok, "try-error") || !file.exists(f)) stop("下载失败: ", u, call. = FALSE)
}
log_info("series matrix 大小: ", round(file.size(f) / 1e6, 2), " MB")

lines <- readLines(gzfile(f), warn = FALSE, encoding = "UTF-8")

# ---- 表达矩阵（!series_matrix_table_begin 之后）----
b <- grep("^!series_matrix_table_begin", lines)
e <- grep("^!series_matrix_table_end", lines)
if (!length(b) || !length(e)) stop("找不到表达矩阵区块", call. = FALSE)
tab_txt <- lines[(b + 1):(e - 1)]
con <- textConnection(tab_txt)
mat_df <- utils::read.delim(con, check.names = FALSE, stringsAsFactors = FALSE,
                            row.names = 1, quote = "\"")
close(con)
mat <- as.matrix(mat_df)
storage.mode(mat) <- "double"
cat("表达矩阵:", nrow(mat), "探针 ×", ncol(mat), "样本\n")
cat("值范围:", round(range(mat, na.rm = TRUE), 2), " 中位:", round(median(mat, na.rm = TRUE), 2), "\n")

# ---- 表型（!Sample_ 行）----
keep <- grepl("^!Sample_", lines)
rows <- strsplit(lines[keep], "\t", fixed = TRUE)
keys <- vapply(rows, `[`, character(1), 1)
vals <- lapply(rows, function(r) gsub('^"|"$', "", r[-1]))
n <- max(vapply(vals, length, integer(1)))
vals <- lapply(vals, function(x) c(x, rep(NA_character_, n - length(x))))
pd <- as.data.frame(t(do.call(rbind, vals)), stringsAsFactors = FALSE)
names(pd) <- make.unique(sub("^!Sample_", "", keys))
cat("\n表型字段:", paste(grep("characteristics|title|source", names(pd), value = TRUE),
                          collapse = " | "), "\n")
for (cc in grep("characteristics|title", names(pd), value = TRUE)) {
  v <- pd[[cc]]
  if (length(unique(v)) <= 10) { cat("--", cc, "--\n"); print(table(v, useNA = "ifany")) }
  else cat("--", cc, "-- 唯一值", length(unique(v)), "示例:",
           paste(utils::head(unique(v), 6), collapse = "; "), "\n")
}

# ---- 分组：PRP vs Psoriasis ----
txt_all <- apply(pd[, grep("characteristics|title|source", names(pd)), drop = FALSE], 1,
                 paste, collapse = " ")
grp <- ifelse(grepl("pityriasis|PRP", txt_all, ignore.case = TRUE), "PRP",
              ifelse(grepl("psoriasis|PP", txt_all, ignore.case = TRUE), "Psoriasis",
                     NA_character_))
cat("\n分组:\n"); print(table(grp, useNA = "ifany"))

if (anyNA(grp)) {
  cat("\n!! 有", sum(is.na(grp)), "个样本无法分组，样本标题：\n")
  print(utils::head(pd$title[is.na(grp)], 10))
}

# ---- 探针注释（GPL30572 = HG-U133 Plus 2.0）----
gpl_f <- file.path(dir0, "GPL30572.annot.gz")
if (!file.exists(gpl_f)) {
  u2 <- "https://ftp.ncbi.nlm.nih.gov/geo/platforms/GPL30nnn/GPL30572/annot/GPL30572.annot.gz"
  try(download.file(u2, gpl_f, mode = "wb", quiet = TRUE), silent = TRUE)
}
if (file.exists(gpl_f)) {
  gpl <- utils::read.delim(gzfile(gpl_f), comment.char = "#", quote = "\"",
                           stringsAsFactors = FALSE, check.names = FALSE)
  cat("\nGPL 列名:", paste(utils::head(names(gpl), 12), collapse = " | "), "\n")
  sym_col <- grep("symbol", names(gpl), ignore.case = TRUE, value = TRUE)[1]
  if (!is.na(sym_col)) {
    id_col <- names(gpl)[1]
    map <- data.frame(probe = gpl[[id_col]], symbol = gpl[[sym_col]],
                      stringsAsFactors = FALSE)
    map <- map[!is.na(map$symbol) & nzchar(map$symbol) & map$symbol != "---", ]
    # 一对多取第一个
    map$symbol <- trimws(sub("///.*$", "", map$symbol))
    map <- map[map$probe %in% rownames(mat), ]
    if (nrow(map)) {
      m <- rowMeans(mat[map$probe, , drop = FALSE], na.rm = TRUE)
      map$mean_expr <- m[map$probe]
      map <- map[order(map$symbol, -map$mean_expr), ]
      map <- map[!duplicated(map$symbol), ]
      mat <- mat[map$probe, , drop = FALSE]
      rownames(mat) <- map$symbol
      cat("探针 -> 基因:", nrow(mat), "\n")
    }
  }
} else {
  cat("\n!! 无法获取 GPL 注释，跳过基因映射\n")
}

# ---- DE：PRP vs 银屑病 ----
ok <- !is.na(grp)
if (sum(ok) >= 10 && length(unique(grp[ok])) == 2) {
  mat2 <- mat[, ok, drop = FALSE]
  meta2 <- data.frame(group = grp[ok], row.names = colnames(mat2), stringsAsFactors = FALSE)
  stopifnot(identical(colnames(mat2), rownames(meta2)))
  de <- run_limma(mat2, meta2, "group", "PRP", "Psoriasis")
  de <- de[order(de$pvalue), ]
  write_table(de, file.path(out, "GSE183134_de_PRP_vs_Psoriasis.csv"))
  sig <- filter_deg(de, cfg$de$padj_cut, cfg$de$lfc_cut)
  write_table(sig, file.path(out, "GSE183134_deg_PRP_vs_Psoriasis.csv"))
  cat(sprintf("\n=== PRP vs 银屑病 DEG: %d（上调 %d / 下调 %d）===\n",
              nrow(sig), sum(sig$logFC > 0), sum(sig$logFC < 0)))
  if (nrow(sig)) {
    cat("Top10 上调:", paste(utils::head(sig$gene[sig$logFC > 0], 10), collapse = ", "), "\n")
    cat("Top10 下调:", paste(utils::head(sig$gene[sig$logFC < 0], 10), collapse = ", "), "\n")
  }

  # 程序层面
  sc <- score_programs(mat2)
  r <- compare_groups(sc, meta2$group, "PRP", "Psoriasis")
  write_table(r, file.path(out, "GSE183134_programs.csv"))
  cat("\n=== 程序层面（PRP vs 银屑病）===\n")
  print(r[, c("program", "mean_case", "mean_control", "auc", "p", "padj")], row.names = FALSE)
} else {
  cat("\n分组不足，无法做 DE\n")
}

cat("\n完成\n")
