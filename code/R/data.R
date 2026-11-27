# =============================================================================
# R/data.R — 数据读入、探针注释、技术重复合并、样本元数据
# =============================================================================

#' 从 GEO 标题里解析受试者编号（GSE65914 的标题形如
#' "Healthy volunteer [GRDS0027_HV1_1]"，末尾 _1/_2 是该受试者的技术重复）
parse_subject <- function(title) {
  sid <- sub(".*\\[([^]]+)\\]\\s*$", "\\1", title)
  sid <- sub("_[0-9]+$", "", sid)
  sid
}

#' GSE65914 分组标签解析
parse_group <- function(x) {
  out <- rep(NA_character_, length(x))
  out[grepl("Healthy", x, ignore.case = TRUE)] <- "Healthy"
  out[grepl("ETR|erythematotelangiectatic", x, ignore.case = TRUE)] <- "ETR"
  out[grepl("PPR|papulopustular", x, ignore.case = TRUE)] <- "PPR"
  out[grepl("PhR|phymatous", x, ignore.case = TRUE)] <- "PhR"
  out
}

#' 探针注释：优先用 series matrix 自带的 Gene Symbol 列，缺失时用注释包
annotate_probes <- function(es) {
  fd <- Biobase::fData(es)
  ex <- Biobase::exprs(es)
  sym <- NULL
  if ("Gene Symbol" %in% names(fd)) sym <- fd[["Gene Symbol"]]
  if (is.null(sym) || all(is.na(sym))) {
    return(map_probes_to_genes(ex))
  }
  ok <- !is.na(sym) & nzchar(sym) & sym != "---"
  ex <- ex[ok, , drop = FALSE]
  sym <- sym[ok]
  # 一对多探针（"A /// B"）：取第一个符号，避免下游富集分析认不出基因名
  sym <- trimws(sub("///.*$", "", sym))
  ok2 <- nzchar(sym)
  ex <- ex[ok2, , drop = FALSE]; sym <- sym[ok2]
  # 一个基因多个探针：保留平均表达最高的
  probe_mean <- rowMeans(ex, na.rm = TRUE)
  ord <- order(sym, -probe_mean)
  ex <- ex[ord, , drop = FALSE]; sym <- sym[ord]
  keep <- !duplicated(sym)
  ex <- ex[keep, , drop = FALSE]
  rownames(ex) <- sym[keep]
  log_info("探针 ", nrow(Biobase::exprs(es)), " -> 基因 ", nrow(ex))
  ex
}

#' 合并同一受试者的技术重复（避免伪重复；DE 时每个受试者只算一个样本）
collapse_replicates <- function(ex, meta) {
  subs <- unique(meta$subject)
  out <- vapply(subs, function(s) {
    idx <- which(meta$subject == s)
    if (length(idx) == 1) return(ex[, idx])
    rowMeans(ex[, idx, drop = FALSE], na.rm = TRUE)
  }, numeric(nrow(ex)))
  colnames(out) <- subs
  rownames(out) <- rownames(ex)
  new_meta <- meta[match(subs, meta$subject), , drop = FALSE]
  new_meta$n_replicates <- as.integer(table(meta$subject)[subs])
  rownames(new_meta) <- subs
  list(expr = out, meta = new_meta)
}

#' 发现集：GSE65914（玫瑰痤疮三型 + 健康对照）
load_discovery <- function(cfg) {
  es <- load_geo(cfg$data$discovery)
  pd <- Biobase::pData(es)
  meta <- data.frame(
    sample_id = pd$geo_accession,
    title = pd$title,
    group = parse_group(pd[["group:ch1"]]),
    subject = parse_subject(pd$title),
    stringsAsFactors = FALSE
  )
  if (anyNA(meta$group)) {
    stop("有样本的 group 无法解析：", paste(meta$sample_id[is.na(meta$group)], collapse = ", "),
         call. = FALSE)
  }
  meta$disease <- ifelse(meta$group == "Healthy", "Healthy", "Rosacea")
  ex <- annotate_probes(es)
  stopifnot(identical(colnames(ex), meta$sample_id))

  if (isTRUE(cfg$data$collapse_replicates)) {
    cl <- collapse_replicates(ex, meta)
    ex <- cl$expr; meta <- cl$meta
    log_info("技术重复已合并：", ncol(ex), " 个受试者（",
             paste(names(table(meta$group)), as.integer(table(meta$group)), sep = "=",
                   collapse = ", "), "）")
  } else {
    log_info("样本数：", ncol(ex), "（未合并技术重复）")
  }
  list(expr = ex, meta = meta)
}

#' 验证集：GSE155141（配对 lesional / non-lesional，RNA-seq counts）
#' 该数据集没有 series matrix 表达值，需从 supplementary counts 读取；此处先占位
load_validation <- function(cfg) {
  f <- file.path("data/geo", paste0(cfg$data$validation, "_counts.txt.gz"))
  if (!file.exists(f)) {
    log_warn("验证集 counts 尚未下载：", f, "（下载后重跑）")
    return(NULL)
  }
  dat <- utils::read.delim(f, row.names = 1, check.names = FALSE)
  list(expr = as.matrix(dat), meta = NULL)
}
