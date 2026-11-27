# =============================================================================
# R/prp_data.R — PRP（毛发红糠疹）数据集加载
#   GSE235570  古塞奇尤单抗试验：92 样本（27 对照 / 47 应答 / 18 不答）× 表皮/真皮
#              列名与分组已通过顺序对齐验证（100% 匹配）
#   GSE209981  PRP vs 对照（71 样本，用于跨队列验证）
#   GSE183134  PRP vs 银屑病（35 样本）
# =============================================================================

prp_geo_dir <- function(cfg) {
  p <- cfg$data$geo_dir %||% "../derm-bioinfo/data/geo"
  if (!dir.exists(p)) p <- "../derm-bioinfo/data/geo"
  # PRP 数据放在 hs-bioinfo/data/geo
  if (dir.exists("data/geo")) p <- "data/geo"
  normalizePath(p, winslash = "/", mustWork = FALSE)
}

#' 解析 GSE235570 矩阵列名（已验证与分组严格对应）
#' HC20E  -> Healthy, 表皮
#' HC20D  -> Healthy, 真皮
#' PRP22v2LE -> PRP, P22, 访视 v2, Lesional, 表皮
parse_prp_colname <- function(x) {
  # visit：只有 PRP 列含 vN，对照列为 NA（逐元素提取，避免长度不一致）
  visit <- rep(NA_character_, length(x))
  has_v <- grepl("[vV][0-9]+", x)
  visit[has_v] <- sub("^[vV]", "V",
                      regmatches(x[has_v], regexpr("[vV][0-9]+", x[has_v])))
  # 去掉 PKPxxvY 前缀后再判断 L/N
  tail_part <- sub("^PRP[0-9]+[vV][0-9]+", "", x, ignore.case = TRUE)
  data.frame(
    sample = x,
    cohort = ifelse(grepl("^HC", x), "Healthy", "PRP"),
    patient = ifelse(grepl("^HC", x),
                     sub("^HC([0-9]+).*$", "HC\\1", x),
                     sub("^PRP([0-9]+).*$", "P\\1", x, ignore.case = TRUE)),
    compartment = ifelse(grepl("E$", x), "Epidermis",
                         ifelse(grepl("D$", x), "Dermis", NA_character_)),
    visit = visit,
    lesion = ifelse(grepl("^L", tail_part), "Lesional",
                    ifelse(grepl("^N", tail_part), "NonLesional", NA_character_)),
    stringsAsFactors = FALSE
  )
}

#' 加载 GSE235570（主数据集）
#' @return list(expr=基因×样本 矩阵, meta=样本元数据)
load_prp_main <- function(cfg) {
  f <- file.path(prp_geo_dir(cfg), "GSE235570", "GSE235570_gene_count.xls.gz")
  if (!file.exists(f)) stop("找不到 ", f, call. = FALSE)

  # 带注释列读取：前 10 列是基因注释
  gene_cols <- c("gene_id", "gene_name", "gene_chr", "gene_start", "gene_end",
                 "gene_strand", "gene_length", "gene_biotype",
                 "gene_description", "tf_family")
  dat <- utils::read.delim(gzfile(f), check.names = FALSE, stringsAsFactors = FALSE)
  miss <- setdiff(gene_cols, names(dat))
  if (length(miss)) log_warn("缺少预期注释列：", paste(miss, collapse = ", "))

  # 优先用 gene_name 作行名；缺失/重复时退回 gene_id
  sym <- dat$gene_name
  if (is.null(sym) || mean(!is.na(sym) & nzchar(sym)) < 0.5) {
    sym <- dat$gene_id
    log_warn("gene_name 缺失过多，使用 gene_id")
  }
  sample_cols <- setdiff(names(dat), gene_cols)
  mat <- as.matrix(dat[, sample_cols, drop = FALSE])
  storage.mode(mat) <- "double"

  # 同名基因取表达均值最高者
  ok <- !is.na(sym) & nzchar(sym)
  mat <- mat[ok, , drop = FALSE]; sym <- sym[ok]
  m <- rowMeans(mat, na.rm = TRUE)
  ord <- order(sym, -m)
  mat <- mat[ord, , drop = FALSE]; sym <- sym[ord]
  keep <- !duplicated(sym)
  mat <- mat[keep, , drop = FALSE]
  rownames(mat) <- sym[keep]

  # 元数据：从列名解析 + 从 series matrix 取 treatment（已验证一致）
  meta <- as.data.frame(parse_prp_colname(colnames(mat)))
  rownames(meta) <- meta$sample

  pd_f <- "results/tables/GSE235570_series_pheno.csv"
  if (file.exists(pd_f)) {
    pd <- utils::read.csv(pd_f, stringsAsFactors = FALSE)
    # 列名是 characteristics_ch1 / ch1.1 / ...，按"值的内容"识别字段
    find_col <- function(key) {
      for (cc in names(pd)) {
        v <- as.character(pd[[cc]])
        if (any(startsWith(trimws(v), paste0(key, ":")))) return(cc)
      }
      NA_character_
    }
    trt_col <- find_col("treatment")
    tis_col <- find_col("tissue")
    if (!is.na(trt_col) && nrow(pd) == nrow(meta)) {
      meta$treatment <- sub("^treatment:\\s*", "", trimws(pd[[trt_col]]))
      meta$tissue <- if (!is.na(tis_col))
        sub("^tissue:\\s*", "", trimws(pd[[tis_col]])) else NA_character_
    } else {
      log_warn("series matrix 无法对齐（treatment 列=", trt_col,
               "，行数=", nrow(pd), "），treatment 置 NA")
      meta$treatment <- NA_character_
    }
  } else {
    meta$treatment <- NA_character_
  }

  # 一致性自检：列名前缀应与 treatment 严格对应
  chk <- table(cohort = meta$cohort, treatment = meta$treatment)
  log_info("GSE235570 载入：", nrow(mat), " 基因 × ", ncol(mat), " 样本")
  log_info("  cohort × treatment：")
  print(chk)
  if (all(c("control", "responder", "nonresponder") %in% meta$treatment)) {
    bad <- sum(meta$cohort == "Healthy" & meta$treatment != "control") +
      sum(meta$cohort == "PRP" & meta$treatment == "control")
    if (bad > 0) stop("分组对齐异常：", bad, " 个样本 prefix 与 treatment 矛盾", call. = FALSE)
  }

  list(expr = mat, meta = meta, acc = "GSE235570")
}

#' counts -> log2 CPM（NA 安全）
#' 原始 GEO 计数矩阵常有少量含 NA 的基因行；只要有一行 NA，
#' colSums 就会整列变 NA，进而 spread 到整个矩阵，导致 limma 报
#' "No residual degrees of freedom"。因此先丢弃含 NA 的行。
counts_to_logcpm <- function(mat, min_cpm = 1, min_samples = 3) {
  na_row <- rowSums(is.na(mat)) > 0
  if (any(na_row)) {
    log_warn("丢弃 ", sum(na_row), " 个含 NA 的基因行（例：",
             paste(utils::head(rownames(mat)[na_row], 3), collapse = ", "), "）")
    mat <- mat[!na_row, , drop = FALSE]
  }
  lib <- colSums(mat)
  if (any(lib <= 0)) {
    bad <- colnames(mat)[lib <= 0]
    log_warn("丢弃 ", length(bad), " 个文库为 0 的样本：", paste(bad, collapse = ", "))
    mat <- mat[, lib > 0, drop = FALSE]
    lib <- colSums(mat)
  }
  cpm <- sweep(mat, 2, lib, "/") * 1e6
  keep <- rowSums(cpm >= min_cpm) >= min_samples
  log2(cpm[keep, , drop = FALSE] + 1)
}

#' 加载 GSE209981（跨队列验证：PRP vs 对照）
load_prp_validation <- function(cfg) {
  f <- file.path(prp_geo_dir(cfg), "GSE209981", "GSE209981_counts.csv.gz")
  if (!file.exists(f)) stop("找不到 ", f, call. = FALSE)
  dat <- utils::read.csv(gzfile(f), check.names = FALSE, stringsAsFactors = FALSE)
  # 列名可能带尾随空格（如 "n9 "），统一清理
  names(dat) <- trimws(names(dat))
  ann_cols <- grep("^(nGeneid|nChr|nStart|nEnd|nStrand|nLength)$", names(dat), value = TRUE)
  ids <- sub("\\.[0-9]+$", "", dat$nGeneid)   # 去 Ensembl 版本号
  sample_cols <- setdiff(names(dat), ann_cols)
  mat <- as.matrix(dat[, sample_cols, drop = FALSE])
  storage.mode(mat) <- "double"

  # 关键：丢弃全 NA 的列（原始文件末尾有一个空列），
  # 否则 colSums 变 NA，下游 rowSums 逻辑索引污染整个矩阵
  all_na <- apply(mat, 2, function(x) all(is.na(x)))
  if (any(all_na)) {
    log_warn("GSE209981 丢弃 ", sum(all_na), " 个全 NA 列：",
             paste(sample_cols[all_na], collapse = ", "))
    mat <- mat[, !all_na, drop = FALSE]
    sample_cols <- sample_cols[!all_na]
  }
  rownames(mat) <- ids
  list(expr = mat, ids = ids, sample_cols = sample_cols, acc = "GSE209981")
}
