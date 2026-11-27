# 验证 hs_data.R 能正确读入全部 5 个数据集
source("R/utils.R")
source("R/hs_data.R")
suppressPackageStartupMessages(library(yaml))

cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")
cat("geo_dir:", geo_dir(cfg), "\n\n")

ok <- function(nm, x) {
  cat(sprintf("\n=== %s ===\n", nm))
  cat("维度:", nrow(x$expr), "基因 x", ncol(x$expr), "样本\n")
  cat("值范围:", round(range(x$expr, na.rm = TRUE), 1), "\n")
  cat("列名前 4:", paste(utils::head(colnames(x$expr), 4), collapse = ", "), "\n")
  if (ncol(x$meta)) {
    for (cc in setdiff(names(x$meta), c("gsm", "title", "sample", "sample_id", "subject"))) {
      v <- x$meta[[cc]]
      if (length(unique(v)) <= 8) {
        cat("  ", cc, ": ", paste(names(table(v)), as.integer(table(v)), sep = "=",
                                  collapse = ", "), "\n", sep = "")
      }
    }
  }
  # 交叉表（有意义的组合）
  if (all(c("responder", "visit") %in% names(x$meta))) {
    cat("  responder x visit:\n"); print(table(x$meta$responder, x$meta$visit))
    cat("  responder x site:\n"); print(table(x$meta$responder, x$meta$site))
  }
  if (all(c("timepoint", "subtype") %in% names(x$meta))) {
    cat("  timepoint x subtype:\n"); print(table(x$meta$timepoint, x$meta$subtype))
  }
}

for (nm in c("discovery", "treatment_tnf", "treatment_il17", "lesion_types", "disease_control")) {
  fn <- switch(nm,
    discovery = load_hs_discovery,
    treatment_tnf = load_hs_tnf,
    treatment_il17 = load_hs_il17,
    lesion_types = load_hs_lesions,
    disease_control = load_hs_controls)
  x <- try(fn(cfg), silent = TRUE)
  if (inherits(x, "try-error")) {
    cat("\n=== ", nm, " 失败：", conditionMessage(attr(x, "condition")), "\n", sep = "")
  } else ok(nm, x)
}
