# =============================================================================
# R/utils.R — 通用工具：GEO 读取、探针注释、日志、路径
# =============================================================================

`%||%` <- function(x, y) if (is.null(x)) y else x

project_root <- function() {
  if (file.exists("_targets.R") || dir.exists("config")) return(normalizePath(getwd(), winslash = "/"))
  normalizePath(getwd(), winslash = "/")
}

project_path <- function(...) file.path(project_root(), ...)

ensure_dir <- function(path) {
  if (!dir.exists(path)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
  invisible(path)
}

log_info <- function(...) message(sprintf("[%s] %s", format(Sys.time(), "%H:%M"), paste0(...)))
log_warn <- function(...) message(sprintf("[%s] WARN: %s", format(Sys.time(), "%H:%M"), paste0(...)))

#' getGEO 返回值可能是 list（每平台一个），统一拆成单个 ExpressionSet 并回写缓存
as_expression_set <- function(x) {
  if (methods::is(x, "ExpressionSet")) return(x)
  if (is.list(x) && length(x) >= 1) return(as_expression_set(x[[1]]))
  stop("不是 ExpressionSet")
}

load_geo <- function(acc, destdir = "data/geo") {
  ensure_dir(destdir)
  f <- file.path(destdir, paste0(acc, ".rds"))
  if (file.exists(f)) {
    obj <- try(readRDS(f), silent = TRUE)
    if (!inherits(obj, "try-error")) {
      es <- try(as_expression_set(obj), silent = TRUE)
      if (!inherits(es, "try-error")) return(es)
    }
    unlink(f)
  }
  log_info("下载 ", acc, " ...")
  es <- as_expression_set(
    GEOquery::getGEO(acc, GSEMatrix = TRUE, AnnotGPL = FALSE, destdir = destdir)
  )
  saveRDS(es, f)
  es
}

#' 探针 -> gene symbol；多探针取表达量最高者（limma/常规做法）
#' @param ex 表达矩阵（探针 x 样本）
map_probes_to_genes <- function(ex, platform = "hgu133plus2.db") {
  if (!requireNamespace(platform, quietly = TRUE)) {
    stop("需要注释包 ", platform, "：BiocManager::install('", platform, "')", call. = FALSE)
  }
  db <- get(platform, envir = asNamespace(platform))
  probe_ids <- rownames(ex)
  ann <- suppressMessages(
    AnnotationDbi::select(db, keys = probe_ids, columns = "SYMBOL", keytype = "PROBEID")
  )
  ann <- ann[!is.na(ann$SYMBOL), , drop = FALSE]
  ann <- ann[ann$PROBEID %in% rownames(ex), , drop = FALSE]
  if (!nrow(ann)) stop("没有探针能映射到基因名", call. = FALSE)

  # 每个基因选平均表达最高的探针
  probe_mean <- rowMeans(ex[ann$PROBEID, , drop = FALSE], na.rm = TRUE)
  ann$mean_expr <- probe_mean[ann$PROBEID]
  ann <- ann[order(ann$SYMBOL, -ann$mean_expr), , drop = FALSE]
  ann <- ann[!duplicated(ann$SYMBOL), , drop = FALSE]
  out <- ex[ann$PROBEID, , drop = FALSE]
  rownames(out) <- ann$SYMBOL
  log_info("探针 ", nrow(ex), " -> 基因 ", nrow(out))
  out
}

#' 若无注释包，可用 GPL 的 featureData（AnnotGPL=TRUE 时才有 Symbol 列）
map_probes_featuredata <- function(es) {
  fd <- Biobase::fData(es)
  sym_col <- grep("symbol|Gene symbol|Gene Symbol", names(fd), ignore.case = TRUE, value = TRUE)
  if (!length(sym_col)) stop("featureData 里没有 symbol 列", call. = FALSE)
  ex <- Biobase::exprs(es)
  sym <- fd[[sym_col[[1]]]]
  ok <- !is.na(sym) & nzchar(sym) & sym != "---"
  ex <- ex[ok, , drop = FALSE]
  sym <- sym[ok]
  probe_mean <- rowMeans(ex, na.rm = TRUE)
  ord <- order(sym, -probe_mean)
  ex <- ex[ord, , drop = FALSE]; sym <- sym[ord]
  keep <- !duplicated(sym)
  ex <- ex[keep, , drop = FALSE]
  rownames(ex) <- sym[keep]
  ex
}

save_plot <- function(p, path, width = 7, height = 5, dpi = 300) {
  ensure_dir(dirname(path))
  ggplot2::ggsave(path, p, width = width, height = height, dpi = dpi, bg = "white")
  gsub("\\\\", "/", normalizePath(path, winslash = "/", mustWork = TRUE))
}

write_table <- function(df, path) {
  ensure_dir(dirname(path))
  utils::write.csv(df, path, row.names = FALSE, fileEncoding = "UTF-8")
  gsub("\\\\", "/", normalizePath(path, winslash = "/", mustWork = TRUE))
}
