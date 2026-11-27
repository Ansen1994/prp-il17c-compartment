# =============================================================================
# 61_prp_mapping.R — 建立 GSM <-> 矩阵列名 <-> 分组(应答/部位/访视) 的映射
#   GSE235570 的 series matrix 与 soft 文件里含 sample title 和 characteristics
# =============================================================================
source("R/utils.R")
options(timeout = 600)
out <- "results/tables"; ensure_dir(out)

dir0 <- "data/geo/GSE235570"
dir.create(dir0, recursive = TRUE, showWarnings = FALSE)

fetch <- function(fn) {
  f <- file.path(dir0, fn)
  if (file.exists(f) && file.size(f) > 1000) return(f)
  u <- paste0("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE235nnn/GSE235570/",
              if (grepl("^GSE.*series_matrix", fn)) "matrix/" else "soft/", fn)
  ok <- try(download.file(u, f, mode = "wb", quiet = TRUE), silent = TRUE)
  if (inherits(ok, "try-error") || !file.exists(f) || file.size(f) < 1000) {
    log_warn("下载失败: ", u); if (file.exists(f)) unlink(f); return(NULL)
  }
  log_info("已下载 ", fn, " (", round(file.size(f) / 1e6, 2), " MB)")
  f
}

# ---- series matrix：取 title 与 characteristics ----
f1 <- fetch("GSE235570_series_matrix.txt.gz")
if (!is.null(f1)) {
  lines <- readLines(gzfile(f1), warn = FALSE, encoding = "UTF-8")
  keep <- grepl("^!Sample_", lines)
  rows <- strsplit(lines[keep], "\t", fixed = TRUE)
  keys <- vapply(rows, `[`, character(1), 1)
  vals <- lapply(rows, function(r) gsub('^"|"$', "", r[-1]))
  n <- max(vapply(vals, length, integer(1)))
  vals <- lapply(vals, function(v) c(v, rep(NA_character_, n - length(v))))
  m <- as.data.frame(t(do.call(rbind, vals)), stringsAsFactors = FALSE)
  names(m) <- make.unique(sub("^!Sample_", "", keys))
  cat("series matrix 样本数:", nrow(m), "\n")
  cat("字段:", paste(grep("title|characteristics|source", names(m), value = TRUE),
                     collapse = " | "), "\n")
  for (cc in grep("characteristics|title", names(m), value = TRUE)) {
    cat("\n--", cc, "--\n")
    v <- m[[cc]]
    if (length(unique(v)) <= 12) print(table(v, useNA = "ifany"))
    else cat("  唯一值", length(unique(v)), "示例:", paste(utils::head(unique(v), 8), collapse = "; "), "\n")
  }
  write_table(data.frame(gsm = m$geo_accession, title = m$title,
                         m[, grep("characteristics", names(m)), drop = FALSE],
                         stringsAsFactors = FALSE),
              file.path(out, "GSE235570_series_pheno.csv"))
}

# ---- soft：看是否有列名对应信息 ----
f2 <- fetch("GSE235570_family.soft.gz")
if (!is.null(f2)) {
  con <- gzfile(f2, "r")
  txt <- readLines(con, n = 4000, warn = FALSE, encoding = "UTF-8")
  close(con)
  idx <- grep("^\\^SAMPLE", txt)
  cat("\nsoft 文件 SAMPLE 记录数（前 4000 行内）:", length(idx), "\n")
  # 打印第一个 SAMPLE 记录的前 25 行
  if (length(idx)) {
    cat("\n第一个 SAMPLE 记录:\n")
    cat(paste(utils::head(txt[idx[1]:(idx[1] + 25)], 25), collapse = "\n"), "\n")
  }
  # 搜索是否存在矩阵列名
  hit <- grep("PRP[0-9]+v[0-9]", txt, value = TRUE)
  cat("\nsoft 中提到 PRPxxvY 的行数:", length(hit), "\n")
  if (length(hit)) cat(paste(utils::head(hit, 8), collapse = "\n"), "\n")
}
