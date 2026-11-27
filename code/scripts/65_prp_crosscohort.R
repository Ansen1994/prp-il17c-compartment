# =============================================================================
# 65_prp_crosscohort.R — 跨队列验证（GSE209981）+ PRP vs 银屑病（GSE183134）
#   (1) GSE209981：独立 PRP vs 对照，验证分层 DEG 方向一致性
#   (2) GSE183134：PRP vs 银屑病，检验 PRP 是否为独立实体
# =============================================================================
source("R/utils.R"); source("R/prp_data.R"); source("R/de.R"); source("R/hs_programs.R")
suppressPackageStartupMessages({library(yaml); library(dplyr)})
set.seed(20261112)
out <- "results/tables/prp"; ensure_dir(out)

cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")
cfg$data$geo_dir <- "data/geo"

# 使用 R/prp_data.R 里 NA 安全的 counts_to_logcpm
to_logcpm <- counts_to_logcpm

# ============ (1) GSE209981：PRP vs 对照 ============
cat("\n", strrep("=", 68), "\n(1) GSE209981 跨队列验证\n", sep = "")
v <- load_prp_validation(cfg)
cat("原始:", nrow(v$expr), "基因 ×", ncol(v$expr), "样本\n")

# 取 series matrix 分组
sm_f <- file.path("data/geo", "GSE209981", "GSE209981_series_matrix.txt.gz")
if (!file.exists(sm_f)) {
  u <- "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE209nnn/GSE209981/matrix/GSE209981_series_matrix.txt.gz"
  dir.create(file.path("data/geo", "GSE209981"), recursive = TRUE, showWarnings = FALSE)
  try(download.file(u, sm_f, mode = "wb", quiet = TRUE), silent = TRUE)
}
pd <- NULL
if (file.exists(sm_f)) {
  lines <- readLines(gzfile(sm_f), warn = FALSE, encoding = "UTF-8")
  keep <- grepl("^!Sample_", lines)
  rows <- strsplit(lines[keep], "\t", fixed = TRUE)
  keys <- vapply(rows, `[`, character(1), 1)
  vals <- lapply(rows, function(r) gsub('^"|"$', "", r[-1]))
  n <- max(vapply(vals, length, integer(1)))
  vals <- lapply(vals, function(x) c(x, rep(NA_character_, n - length(x))))
  pd <- as.data.frame(t(do.call(rbind, vals)), stringsAsFactors = FALSE)
  names(pd) <- make.unique(sub("^!Sample_", "", keys))
  cat("series matrix 样本数:", nrow(pd), "\n")
  for (cc in grep("characteristics|title|source", names(pd), value = TRUE)) {
    vv <- pd[[cc]]
    if (length(unique(vv)) <= 10) {
      cat("--", cc, "--\n"); print(table(vv, useNA = "ifany"))
    } else cat("--", cc, "-- 唯一值", length(unique(vv)), "示例:",
               paste(utils::head(unique(vv), 5), collapse = "; "), "\n")
  }
}

# 分组：GSE209981 的 characteristics 里有 "subject status: ctrl/responder/nonresponder"
if (!is.null(pd)) {
  pick <- function(key) {
    for (cc in grep("characteristics", names(pd), value = TRUE)) {
      v <- as.character(pd[[cc]])
      if (any(startsWith(trimws(v), paste0(key, ":")))) {
        return(trimws(sub(paste0("^", key, ":\\s*"), "", v)))
      }
    }
    rep(NA_character_, nrow(pd))
  }
  status <- pick("subject status")
  tissue <- pick("tissue")
  grp <- ifelse(status == "ctrl", "Control", ifelse(
    status %in% c("responder", "nonresponder"), "PRP", NA_character_))
  cat("\nsubject status:\n"); print(table(status, useNA = "ifany"))
  cat("tissue:\n"); print(table(tissue, useNA = "ifany"))
  cat("\n推断分组:\n"); print(table(grp, useNA = "ifany"))
  if (length(grp) == ncol(v$expr)) {
    meta_v <- data.frame(sample = colnames(v$expr), group = grp,
                         compartment = tissue, status = status,
                         stringsAsFactors = FALSE)
  } else {
    cat("!! 分组数(", length(grp), ")与矩阵列数(", ncol(v$expr), ")不一致\n", sep = "")
    meta_v <- NULL
  }
} else meta_v <- NULL

if (!is.null(meta_v) && !anyNA(meta_v$group) && min(table(meta_v$group)) >= 3) {
  e <- to_logcpm(v$expr)
  rownames(e) <- sub("\\..*$", "", rownames(e))
  e <- id_to_symbol(e)
  keep <- meta_v$group %in% c("PRP", "Control")
  e <- e[, keep, drop = FALSE]; mv <- meta_v[keep, , drop = FALSE]
  # 关键：expr 列序必须与 meta 行序完全一致
  rownames(mv) <- mv$sample
  stopifnot(identical(colnames(e), rownames(mv)))
  de_v <- run_limma(e, mv, "group", "PRP", "Control")
  de_v <- de_v[order(de_v$pvalue), ]
  write_table(de_v, file.path(out, "GSE209981_de_all.csv"))
  sig_v <- filter_deg(de_v, cfg$de$padj_cut, cfg$de$lfc_cut)
  cat(sprintf("\nGSE209981 DEG: %d（上调 %d / 下调 %d）\n", nrow(sig_v),
              sum(sig_v$logFC > 0), sum(sig_v$logFC < 0)))
  cat("Top10 上调:", paste(utils::head(sig_v$gene[sig_v$logFC > 0], 10), collapse = ", "), "\n")

  # 与主队列（表皮）方向一致性
  main_f <- file.path(out, "de_PRP_vs_control_epidermis.csv")
  if (file.exists(main_f)) {
    dm <- utils::read.csv(main_f, stringsAsFactors = FALSE)
    mg <- merge(dm[, c("gene", "logFC", "padj")], de_v[, c("gene", "logFC", "padj")],
                by = "gene", suffixes = c("_main", "_val"))
    mg <- mg[!is.na(mg$padj_main) & !is.na(mg$padj_val) & mg$padj_main < 0.05, ]
    mg$consistent <- sign(mg$logFC_main) == sign(mg$logFC_val)
    cat(sprintf("\n方向一致性（主队列表皮显著基因 n=%d）: %.1f%%\n",
                nrow(mg), 100 * mean(mg$consistent)))
    write_table(mg, file.path(out, "crosscohort_consistency.csv"))
  }

  # 程序层面验证
  s_v <- score_programs(e)
  r_v <- compare_groups(s_v, mv$group, "PRP", "Control")
  write_table(r_v, file.path(out, "GSE209981_programs.csv"))
  cat("\nGSE209981 程序层面（PRP vs 对照）:\n")
  print(r_v[, c("program", "mean_case", "mean_control", "auc", "p", "padj")], row.names = FALSE)

  # 与主队列程序 AUC 对比
  main_prog <- file.path(out, "program_PRP_vs_control_epidermis.csv")
  if (file.exists(main_prog)) {
    pm <- utils::read.csv(main_prog, stringsAsFactors = FALSE)
    cmp <- merge(pm[, c("program", "auc", "padj")], r_v[, c("program", "auc", "padj")],
                 by = "program", suffixes = c("_main", "_val"))
    cmp <- cmp[order(-cmp$auc_main), ]
    cat("\n程序 AUC 跨队列对比（主队列表皮 vs GSE209981）:\n")
    print(cmp, row.names = FALSE)
    write_table(cmp, file.path(out, "crosscohort_program_auc.csv"))
  }
} else {
  cat("\nGSE209981 分组信息不足，跳过 DE\n")
}

cat("\n完成 (1)\n")
