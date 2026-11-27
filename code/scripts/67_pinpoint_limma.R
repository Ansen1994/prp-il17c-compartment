source("R/utils.R"); source("R/prp_data.R"); source("R/de.R")
suppressPackageStartupMessages(library(yaml))

cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")
cfg$data$geo_dir <- "data/geo"

v <- load_prp_validation(cfg)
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

e <- v$expr
cpm <- sweep(e, 2, colSums(e), "/") * 1e6
e2 <- log2(cpm[rowSums(cpm >= 1) >= 3, , drop = FALSE] + 1)

meta <- data.frame(group = grp, row.names = colnames(e2), stringsAsFactors = FALSE)
y <- factor(meta$group, levels = c("Control", "PRP"))
design <- stats::model.matrix(~y)

cat("expr 维度:", paste(dim(e2), collapse = " x "), "\n")
cat("design 维度:", paste(dim(design), collapse = " x "), "\n")
cat("expr 是否数值矩阵:", is.numeric(e2), " class:", class(e2)[1], "\n")
cat("expr 中有 NA:", sum(is.na(e2)), " Inf:", sum(is.infinite(e2)), "\n")

cat("\n--- lmFit ---\n")
fit <- try(limma::lmFit(e2, design), silent = TRUE)
if (inherits(fit, "try-error")) {
  cat("lmFit 失败:", conditionMessage(attr(fit, "condition")), "\n")
} else {
  cat("lmFit OK. df.residual =", fit$df.residual,
      " df.prior =", fit$df.prior, "\n")
  cat("rank =", fit$rank, " n =", ncol(e2), "\n")

  cat("\n--- eBayes(默认) ---\n")
  f1 <- try(limma::eBayes(fit), silent = TRUE)
  cat(if (inherits(f1, "try-error")) paste("失败:", conditionMessage(attr(f1, "condition")))
      else paste("OK, df.prior =", round(f1$df.prior[1], 2)), "\n")

  cat("\n--- eBayes(trend=TRUE) ---\n")
  f2 <- try(limma::eBayes(fit, trend = TRUE), silent = TRUE)
  cat(if (inherits(f2, "try-error")) paste("失败:", conditionMessage(attr(f2, "condition")))
      else paste("OK, df.prior =", round(f2$df.prior[1], 2)), "\n")

  cat("\n--- eBayes(trend=TRUE, robust=TRUE) ---\n")
  f3 <- try(limma::eBayes(fit, trend = TRUE, robust = TRUE), silent = TRUE)
  cat(if (inherits(f3, "try-error")) paste("失败:", conditionMessage(attr(f3, "condition")))
      else paste("OK, df.prior =", round(f3$df.prior[1], 2)), "\n")
}
