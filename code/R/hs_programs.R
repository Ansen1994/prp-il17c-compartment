# =============================================================================
# R/hs_programs.R — HS 炎症程序 signature 打分与小样本统计
#   小样本（n=7 vs 8）下基因层面 DE 无功效，改用预定义程序打分：
#   每个程序由文献已知的 HS 相关基因构成，ssGSEA 打分后做组间比较
# =============================================================================

#' HS 相关炎症程序（来自文献 + 通路数据库）
HS_PROGRAMS <- list(
  IL17_axis = c("IL17A", "IL17F", "IL17C", "IL17RA", "IL17RC", "IL23A", "IL23R",
                "RORC", "CCL20", "DEFB4A", "DEFB4B", "S100A7", "S100A8", "S100A9",
                "PI3", "CXCL1", "CXCL8"),
  TNF_NFKB = c("TNF", "TNFRSF1A", "TNFRSF1B", "NFKB1", "NFKB2", "RELA", "NFKBIA",
               "TNFAIP3", "CXCL2", "CXCL3", "CCL20", "ICAM1", "VCAM1"),
  TypeI_IFN = c("IFNA1", "IFNB1", "STAT1", "STAT2", "IRF1", "IRF7", "IRF9",
                "ISG15", "MX1", "OAS1", "IFIT1", "IFIT3", "IFI6", "IFI44L",
                "RSAD2", "GBP1", "GBP2"),
  B_plasma = c("CD19", "MS4A1", "CD79A", "CD79B", "IGHM", "IGHD", "IGKC", "IGLC1",
               "JCHAIN", "MZB1", "DERL3", "XBP1", "PRDM1", "CXCL13", "CCL19",
               "TNFRSF17", "SDC1"),
  Neutrophil = c("S100A8", "S100A9", "LCN2", "CXCL8", "CXCR2", "MPO", "ELANE",
                 "LTF", "DEFA3", "DEFA4", "CD177", "MMP9"),
  T_cell = c("CD3D", "CD3E", "CD2", "CD8A", "CD4", "IL7R", "TRAC", "GZMA",
             "GZMB", "PRF1", "NKG7", "CCL5"),
  Fibrosis = c("COL1A1", "COL1A2", "COL3A1", "COL5A1", "FN1", "POSTN", "FAP",
               "ACTA2", "TGFB1", "CTGF", "THBS1", "SERPINE1", "MMP1", "MMP3"),
  Complement = c("C1QA", "C1QB", "C1QC", "C2", "C3", "CFB", "CFD", "SERPING1"),
  Keratinocyte = c("KRT1", "KRT10", "KRT14", "KRT5", "KRT6A", "KRT16", "KRT17",
                   "FLG", "LOR", "IVL", "SPRR1A", "SPRR3", "TGM1", "DSC1"),
  Angiogenesis = c("VEGFA", "VEGFB", "KDR", "FLT1", "ANGPT2", "PECAM1", "CDH5",
                   "ESM1", "PLVAP", "VWF", "EGFL7")
)

#' Entrez ID 行名 -> gene symbol（GSE213761 / GSE315442 用 Entrez）
#' 行名 -> gene symbol，自动识别 Entrez / Ensembl / 已是 symbol
id_to_symbol <- function(mat) {
  ids <- rownames(mat)
  is_entrez <- all(grepl("^[0-9]+$", ids))
  is_ensembl <- all(grepl("^ENS", ids))
  if (!is_entrez && !is_ensembl) {
    log_info("行名已是 symbol（", nrow(mat), " 行），跳过转换")
    return(mat)
  }
  if (!requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    stop("需要 org.Hs.eg.db", call. = FALSE)
  }
  # Ensembl 编号常带版本后缀（ENSG00000290825.1），映射前必须去掉
  lookup <- if (is_ensembl) sub("\\.[0-9]+$", "", ids) else ids
  symdb <- getExportedValue("org.Hs.eg.db", "org.Hs.eg.db")
  keytype <- if (is_entrez) "ENTREZID" else "ENSEMBL"
  map <- suppressMessages(
    AnnotationDbi::select(symdb, keys = unique(lookup), columns = "SYMBOL",
                          keytype = keytype)
  )
  map <- map[!is.na(map$SYMBOL), ]
  if (!nrow(map)) stop("全部 ID 无法映射到 symbol（keytype=", keytype, "）", call. = FALSE)
  # 用去版本号后的 ID 与原行名对应
  map$.row <- ids[match(map[[keytype]], lookup)]
  map <- map[!is.na(map$.row), ]
  m <- rowMeans(mat[map$.row, , drop = FALSE], na.rm = TRUE)
  map$mean_expr <- m[map$.row]
  map <- map[order(map$SYMBOL, -map$mean_expr), ]
  map <- map[!duplicated(map$SYMBOL), ]
  out <- mat[map$.row, , drop = FALSE]
  rownames(out) <- map$SYMBOL
  log_info(keytype, " ", nrow(mat), " -> symbol ", nrow(out))
  out
}

# 兼容旧名
entrez_to_symbol <- id_to_symbol

#' ssGSEA 打分（GSVA）；缺基因太多的程序会被跳过
score_programs <- function(expr, programs = HS_PROGRAMS, min_size = 5) {
  sets <- lapply(programs, intersect, rownames(expr))
  sizes <- vapply(sets, length, integer(1))
  if (any(sizes < min_size)) {
    log_warn("基因数不足被跳过：",
             paste(names(sizes)[sizes < min_size], sizes[sizes < min_size],
                   sep = "=", collapse = ", "))
  }
  sets <- sets[sizes >= min_size]
  sc <- GSVA::gsva(GSVA::gsvaParam(expr, sets, kcdf = "Gaussian"), verbose = FALSE)
  t(sc)
}

#' 两组比较（Wilcoxon + AUC 效应量 + BH）
compare_groups <- function(scores, group, case, control) {
  g <- as.character(group)
  out <- do.call(rbind, lapply(colnames(scores), function(nm) {
    v <- scores[, nm]
    a <- v[g == case]; b <- v[g == control]
    w <- suppressWarnings(stats::wilcox.test(a, b))
    # AUC：case 高于 control 的概率
    auc <- mean(outer(a, b, ">")) + 0.5 * mean(outer(a, b, "=="))
    data.frame(program = nm, n_case = length(a), n_control = length(b),
               mean_case = mean(a), mean_control = mean(b),
               diff = mean(a) - mean(b), auc = auc, p = w$p.value,
               stringsAsFactors = FALSE)
  }))
  out$padj <- stats::p.adjust(out$p, "BH")
  out[order(out$p), ]
}

#' 配对比较：scores_before / scores_after 均为「配对样本 × 程序」（rows = 配对）
compare_paired <- function(scores_before, scores_after) {
  stopifnot(identical(dim(scores_before), dim(scores_after)))
  stopifnot(identical(colnames(scores_before), colnames(scores_after)))
  progs <- colnames(scores_before)
  out <- do.call(rbind, lapply(progs, function(nm) {
    d <- scores_after[, nm] - scores_before[, nm]
    t <- suppressWarnings(stats::t.test(d))
    data.frame(program = nm, n_pairs = length(d), mean_delta = mean(d),
               p = t$p.value, stringsAsFactors = FALSE)
  }))
  out$padj <- stats::p.adjust(out$p, "BH")
  out[order(out$p), ]
}
