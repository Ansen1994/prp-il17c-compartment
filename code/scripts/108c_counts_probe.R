# =============================================================================
# 108c_counts_probe.R — 确认 layers/counts 与 raw/X 的方向、数值尺度、读取耗时
# =============================================================================
suppressPackageStartupMessages(library(rhdf5))
f <- "data/geo/GSE206391/GSE206391_Preprocessed_data.h5"
att <- function(p) { a <- try(h5readAttributes(f, p), silent = TRUE)
  if (inherits(a, "try-error")) "none" else paste(names(a), unlist(a), sep = "=", collapse = "; ") }
cat("layers/counts attrs:", att("layers/counts"), "\n")
cat("raw/X attrs:", att("raw/X"), "\n")
cat("layers/matrix attrs:", att("layers/matrix"), "\n")

gn <- as.character(h5read(f, "var/gene_name"))
rows <- match(c("KRT1", "IL17C", "PTPRC", "IL36G"), gn)
cat("\n行号:", paste(rows, collapse = ", "), "\n")

t0 <- Sys.time()
m <- h5read(f, "layers/counts", index = list(rows, 1:2000))
cat("读 4 基因 × 2000 spot 耗时:", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 2), "秒\n")
cat("矩阵维度:", paste(dim(m), collapse = " x "), "\n")
print(m[, 1:6])
cat("\n尺度: max=", max(m), " 是否整数:", all(m == round(m)), "\n")
sf <- h5read(f, "obs/size_factors")
cat("size_factors 前 6:", round(sf[1:6], 4), "\n")
h5closeAll()
