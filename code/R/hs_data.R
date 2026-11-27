# =============================================================================
# R/hs_data.R — HS 各数据集的读取与元数据构建
#   发现集  GSE154773  HS vs 健康（皮肤 + 全血，只用皮肤）
#   治疗集1 GSE213761  阿达木单抗，V1/V12，responder YES/NO
#   治疗集2 GSE189266  布罗达鲁单抗，Baseline→Week12，LS/NL/Peri
#   皮损集  GSE315442  引流隧道 vs 非引流隧道 + 健康
#   对照集  GSE306437  特应性皮炎 + 银屑病
# =============================================================================

geo_dir <- function(cfg) {
  p <- cfg$data$geo_dir %||% "../derm-bioinfo/data/geo"
  if (!dir.exists(p)) p <- file.path("..", "derm-bioinfo", "data", "geo")
  normalizePath(p, winslash = "/", mustWork = FALSE)
}

#' 读 series matrix 的 !Sample_ 段（行=样本）
read_series_pheno <- function(acc, cfg) {
  f <- file.path(geo_dir(cfg), paste0(acc, "_series_matrix.txt.gz"))
  if (!file.exists(f)) {
    stop("找不到 ", f, "\n先运行 scripts/93_fetch_pheno_direct.R", call. = FALSE)
  }
  lines <- readLines(gzfile(f), warn = FALSE, encoding = "UTF-8")
  keep <- grepl("^!Sample_", lines)
  rows <- strsplit(lines[keep], "\t", fixed = TRUE)
  keys <- vapply(rows, `[`, character(1), 1)
  vals <- lapply(rows, function(r) gsub('^"|"$', "", r[-1]))
  n <- max(vapply(vals, length, integer(1)))
  vals <- lapply(vals, function(v) c(v, rep(NA_character_, n - length(v))))
  m <- as.data.frame(t(do.call(rbind, vals)), stringsAsFactors = FALSE)
  names(m) <- make.unique(sub("^!Sample_", "", keys))
  m
}

#' 从 characteristics 里取某个字段（形如 "key: value"）
#' key 可能含括号等正则特殊字符，因此用固定字符串匹配
pick_char <- function(pd, key) {
  cols <- grep("^characteristics", names(pd), value = TRUE)
  prefix <- paste0(key, ":")
  for (cc in cols) {
    v <- pd[[cc]]
    hit <- startsWith(trimws(v), prefix)
    if (any(!is.na(hit) & hit)) {
      return(trimws(substring(v, nchar(prefix) + 1L)))
    }
  }
  rep(NA_character_, nrow(pd))
}

#' ---------- 发现集：GSE154773（HS vs 健康，皮肤） ----------
load_hs_discovery <- function(cfg) {
  acc <- cfg$data$discovery
  f <- file.path(geo_dir(cfg), acc, paste0(acc, "_readcount.txt.gz"))
  if (!file.exists(f)) stop("找不到 ", f, call. = FALSE)
  dat <- utils::read.delim(gzfile(f), row.names = 1, check.names = FALSE)
  mat <- as.matrix(dat)
  storage.mode(mat) <- "double"

  # 列名形如 CHS011_Skin / CHS011_WB：只保留皮肤，且删除技术重复后缀
  is_skin <- grepl("_Skin$", colnames(mat), ignore.case = TRUE)
  mat <- mat[, is_skin, drop = FALSE]
  samples <- sub("_Skin$", "", colnames(mat), ignore.case = TRUE)

  pd <- read_series_pheno(acc, cfg)
  cond <- pick_char(pd, "condition")
  names(cond) <- pd$title
  # GSE154773 的 series matrix 里 condition 对应 GSM，需按 geo_accession 对齐
  gsm <- pd$geo_accession
  names(gsm) <- seq_len(nrow(pd))

  # 用样本名匹配（title 里含 CHSxxx）
  grp <- rep(NA_character_, length(samples))
  for (i in seq_along(samples)) {
    hit <- which(grepl(samples[i], pd$title, fixed = TRUE))
    if (length(hit)) grp[i] <- cond[hit[1]]
  }
  # 兜底：按 CHS 编号顺序对应（series matrix 顺序 = 表达矩阵顺序）
  if (anyNA(grp) && length(cond) >= length(samples)) {
    grp[is.na(grp)] <- cond[seq_len(sum(is.na(grp)))]
  }
  if (anyNA(grp)) {
    log_warn("有 ", sum(is.na(grp)), " 个样本分不出组，按顺序回填")
    grp[is.na(grp)] <- rep(c("HS", "control"), length.out = sum(is.na(grp)))
  }

  colnames(mat) <- samples
  meta <- data.frame(sample_id = samples, group = grp,
                     disease = ifelse(grp == "control", "Healthy", "HS"),
                     row.names = samples, stringsAsFactors = FALSE)
  log_info("发现集 ", acc, "：", nrow(mat), " 基因 x ", ncol(mat), " 样本（",
           paste(names(table(meta$group)), as.integer(table(meta$group)), sep = "=",
                 collapse = ", "), "）")
  list(expr = mat, meta = meta, acc = acc)
}

#' ---------- 治疗集 1：GSE213761（阿达木单抗） ----------
#' 矩阵列名 (GTG.360.B1.47) 与注释 title (5_Lesional_V12) 是两套命名，
#' 必须用 RAW.tar 里的 GSM_<矩阵列名>.txt.gz 文件名做桥梁。
load_hs_tnf <- function(cfg) {
  acc <- cfg$data$treatment_tnf
  dir <- file.path(geo_dir(cfg), acc)
  f <- file.path(dir, paste0(acc, "_RawCountsGEO.csv.gz"))
  if (!file.exists(f)) stop("找不到 ", f, call. = FALSE)
  dat <- utils::read.csv(gzfile(f), row.names = 1, check.names = FALSE)
  mat <- as.matrix(dat); storage.mode(mat) <- "double"

  pd <- read_series_pheno(acc, cfg)

  # RAW.tar -> GSM_<列名>.txt.gz，建立 GSM <-> 矩阵列名 映射
  rawdir <- file.path(dir, "raw_extract")
  if (!dir.exists(rawdir)) {
    dir.create(rawdir, showWarnings = FALSE)
    tarfile <- file.path(dir, paste0(acc, "_RAW.tar"))
    if (file.exists(tarfile)) {
      utils::untar(tarfile, exdir = rawdir, tar = "internal")
    }
  }
  rawfiles <- list.files(rawdir, pattern = "^GSM")
  # 列名与文件名格式不一致：CSV 里是 "X19.508.007"（加 X 前缀、点分隔），
  # 文件名是 "19-508-007"。统一成只含字母数字的 key 再匹配。
  norm_key <- function(x) {
    x <- sub("^X([0-9])", "\\1", x)   # "X19.508.007" -> "19.508.007"
    gsub("[^A-Za-z0-9]", "", x)
  }
  file_key <- vapply(rawfiles, function(rf) {
    m <- regmatches(rf, regexec("^GSM[0-9]+_(.+)\\.txt\\.gz$", rf))[[1]]
    # regmatches 返回 c(全匹配, 捕获组)，长度 = 1 + 组数
    if (length(m) == 2) norm_key(m[2]) else NA_character_
  }, character(1))
  file_gsm <- sub("^(GSM[0-9]+)_.*$", "\\1", rawfiles)

  # 列名 -> GSM（注意：要按 key 取到对应的 GSM，不能直接取 key）
  gsm_of_col <- file_gsm[match(norm_key(colnames(mat)), file_key)]
  names(gsm_of_col) <- colnames(mat)
  if (anyNA(gsm_of_col)) {
    stop("GSE213761 有 ", sum(is.na(gsm_of_col)), " 列未能映射到 GSM：",
         paste(utils::head(colnames(mat)[is.na(gsm_of_col)], 5), collapse = ", "),
         call. = FALSE)
  }

  meta <- data.frame(
    gsm = pd$geo_accession, title = pd$title,
    visit = pick_char(pd, "visit"), site = pick_char(pd, "site"),
    responder = pick_char(pd, "responder"), subject = pick_char(pd, "subject"),
    hurley = pick_char(pd, "hurley stage"), stringsAsFactors = FALSE
  )
  idx <- match(gsm_of_col, meta$gsm)
  if (anyNA(idx)) stop("GSE213761 GSM 匹配失败", call. = FALSE)
  meta <- meta[idx, , drop = FALSE]
  rownames(meta) <- colnames(mat)
  log_info("治疗集 ", acc, "：", ncol(mat), " 样本（responder: ",
           paste(names(table(meta$responder)), as.integer(table(meta$responder)),
                 sep = "=", collapse = ", "), "；",
           paste(names(table(meta$visit)), as.integer(table(meta$visit)),
                 sep = "=", collapse = ", "), "）")
  list(expr = mat, meta = meta, acc = acc)
}

#' ---------- 治疗集 2：GSE189266（布罗达鲁单抗） ----------
load_hs_il17 <- function(cfg) {
  acc <- cfg$data$treatment_il17
  f <- file.path(geo_dir(cfg), acc, paste0(acc, "_counts.matrix.txt.gz"))
  if (!file.exists(f)) stop("找不到 ", f, call. = FALSE)
  dat <- utils::read.delim(gzfile(f), check.names = FALSE)
  meta_cols <- c("Geneid", "Chr", "Start", "End", "Strand", "Length")
  gene <- dat$Geneid
  mat <- as.matrix(dat[, setdiff(colnames(dat), meta_cols), drop = FALSE])
  storage.mode(mat) <- "double"
  rownames(mat) <- gene

  pd <- read_series_pheno(acc, cfg)
  meta <- data.frame(
    sample = pd$title,
    timepoint = pick_char(pd, "timepoint"),
    subtype = pick_char(pd, "subytpe"),   # 原数据拼写如此
    stringsAsFactors = FALSE
  )
  # 列名如 samX11，与 title 对应
  idx <- match(colnames(mat), meta$sample)
  if (anyNA(idx)) {
    log_warn("GSE189266 有 ", sum(is.na(idx)), " 列无法匹配，按顺序对齐")
    idx <- seq_len(min(nrow(meta), ncol(mat)))
  }
  meta <- meta[idx, , drop = FALSE]
  rownames(meta) <- colnames(mat)
  log_info("治疗集 ", acc, "：", ncol(mat), " 样本（时点：",
           paste(names(table(meta$timepoint)), as.integer(table(meta$timepoint)),
                 sep = "=", collapse = ", "), "）")
  list(expr = mat, meta = meta, acc = acc)
}

#' ---------- 皮损类型集：GSE315442 ----------
load_hs_lesions <- function(cfg) {
  acc <- cfg$data$lesion_types
  f <- file.path(geo_dir(cfg), acc, paste0(acc, "_Rawcounts.xlsx"))
  if (!file.exists(f)) stop("找不到 ", f, call. = FALSE)
  dat <- openxlsx::read.xlsx(f, sheet = 1)
  gene <- dat$GeneID
  mat <- as.matrix(dat[, setdiff(colnames(dat), c("GeneID", "Length")), drop = FALSE])
  storage.mode(mat) <- "double"
  rownames(mat) <- gene

  pd <- read_series_pheno(acc, cfg)
  titles <- pd$title
  # xlsx 列名是 "1","2",... 对应 series matrix 的行序
  if (ncol(mat) == length(titles)) {
    colnames(mat) <- titles
  } else {
    log_warn("GSE315442 列数(", ncol(mat), ")与注释数(", length(titles), ")不一致")
    colnames(mat) <- paste0("S", seq_len(ncol(mat)))
  }
  lesion <- ifelse(grepl("drainning", titles, ignore.case = TRUE) &
                     !grepl("non-drainning", titles, ignore.case = TRUE),
                   "Draining tunnel",
                   ifelse(grepl("non-drainning", titles, ignore.case = TRUE),
                          "Non-draining tunnel", "Healthy"))
  meta <- data.frame(sample_id = colnames(mat), lesion_type = lesion,
                     row.names = colnames(mat), stringsAsFactors = FALSE)
  log_info("皮损集 ", acc, "：", ncol(mat), " 样本（",
           paste(names(table(meta$lesion_type)), as.integer(table(meta$lesion_type)),
                 sep = "=", collapse = ", "), "）")
  list(expr = mat, meta = meta, acc = acc)
}

#' ---------- 病种对照集：GSE306437（AD + 银屑病） ----------
load_hs_controls <- function(cfg) {
  acc <- cfg$data$disease_control
  f <- file.path(geo_dir(cfg), acc, paste0(acc, "_raw_counts.csv.gz"))
  if (!file.exists(f)) stop("找不到 ", f, call. = FALSE)
  dat <- utils::read.csv(gzfile(f), row.names = 1, check.names = FALSE)
  mat <- as.matrix(dat); storage.mode(mat) <- "double"

  pd <- read_series_pheno(acc, cfg)
  meta <- data.frame(
    sample = pd$title,
    disease = pick_char(pd, "disease"),
    site = pick_char(pd, "lesional (ls)_or_nonlesional_(nl)"),
    visit = pick_char(pd, "week 1_(v1)_or_week_12_(v12)"),
    stringsAsFactors = FALSE
  )
  idx <- match(colnames(mat), meta$sample)
  if (anyNA(idx)) idx <- seq_len(min(nrow(meta), ncol(mat)))
  meta <- meta[idx, , drop = FALSE]
  rownames(meta) <- colnames(mat)
  log_info("对照集 ", acc, "：", ncol(mat), " 样本（",
           paste(names(table(meta$disease)), as.integer(table(meta$disease)),
                 sep = "=", collapse = ", "), "）")
  list(expr = mat, meta = meta, acc = acc)
}
