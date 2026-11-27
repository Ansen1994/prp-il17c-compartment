# =============================================================================
# 101_prp_sft_fitindices.R — 复核 WGCNA 软阈值拟合指数（供方法学披露使用）
#   目的：拿到表皮/真皮各 power 的 scale-free R²，写入 CSV 以便正文引用
# =============================================================================
source("R/utils.R"); source("R/prp_data.R")
suppressPackageStartupMessages({library(WGCNA); library(yaml)})
set.seed(20261112)
options(stringsAsFactors = FALSE)
out <- "results/tables/prp"; ensure_dir(out)

cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")
cfg$data$geo_dir <- "data/geo"

d <- load_prp_main(cfg)
expr <- counts_to_logcpm(d$expr)
meta <- d$meta

sft_for <- function(expr, meta, comp) {
  idx <- meta$compartment == comp
  e <- expr[, idx, drop = FALSE]
  v <- apply(e, 1, stats::var, na.rm = TRUE)
  genes <- names(sort(v, decreasing = TRUE))[seq_len(min(3000, sum(is.finite(v))))]
  dat <- t(e[genes, , drop = FALSE])
  gsg <- WGCNA::goodSamplesGenes(dat, verbose = 0)
  dat <- dat[gsg$goodSamples, gsg$goodGenes]
  powers <- c(1:10, seq(12, 20, 2))
  sft <- WGCNA::pickSoftThreshold(dat, powerVector = powers,
                                  networkType = "signed", verbose = 0)
  fi <- sft$fitIndices
  r2 <- -sign(fi$slope) * fi$SFT.R.sq
  data.frame(compartment = comp, power = fi$Power,
             SFT.R.sq = round(fi$SFT.R.sq, 4),
             signed_r2 = round(r2, 4),
             slope = round(fi$slope, 4),
             mean_k = round(fi$mean.k., 2),
             powerEstimate_NA = is.na(sft$powerEstimate))
}

res <- rbind(sft_for(expr, meta, "Epidermis"), sft_for(expr, meta, "Dermis"))
utils::write.csv(res, file.path(out, "wgcna_sft_fitindices.csv"), row.names = FALSE)

cat("\n=== 汇总 ===\n")
for (cp in unique(res$compartment)) {
  s <- res[res$compartment == cp, ]
  best <- s[which.max(s$signed_r2), ]
  cat(sprintf("%-10s  最大 signed R2 = %.3f @ power = %d ; SFT.R.sq = %.3f ; powerEstimate 为 NA = %s\n",
              cp, best$signed_r2, best$power, best$SFT.R.sq, best$powerEstimate_NA))
  cat("  各 power signed R2: ",
      paste(sprintf("p%d=%.2f", s$power, s$signed_r2), collapse = ", "), "\n")
}
cat("\n已写出:", file.path(out, "wgcna_sft_fitindices.csv"), "\n")
