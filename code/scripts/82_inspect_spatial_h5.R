# =============================================================================
# 82_inspect_spatial_h5.R — 检查 GSE206391 的 h5 结构，判断格式与分析路径
# =============================================================================
source("R/utils.R")
suppressPackageStartupMessages(library(rhdf5))

f <- "data/geo/GSE206391/GSE206391_Preprocessed_data.h5"
if (!file.exists(f)) stop("文件不存在: ", f)
cat("文件大小:", round(file.size(f) / 1024^3, 2), "GB\n")

cat("\n=== 顶层结构 ===\n")
h5ls(f, recursive = 1)

cat("\n=== 二级结构（前 40 项）===\n")
h <- h5ls(f, recursive = 2)
print(utils::head(h, 40), row.names = FALSE)

cat("\n=== 判断格式 ===\n")
top <- unique(h$group[h$group != "/"])[1]
cat("顶层分组示例:", top, "\n")
is_anndata <- any(h$name == "X") && any(h$name == "obs")
cat("疑似 AnnData (h5ad):", is_anndata, "\n")
cat("\n全部顶层对象名:\n")
print(unique(h$name[h$group == "/"]))
