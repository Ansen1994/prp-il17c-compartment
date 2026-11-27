# =============================================================================
# 108_prep_spatial_psoriasis.R — 方向 2 准备：GSE206391 样本-疾病映射核对
#   目的：确认 obs$sample（66 类）能对上 series matrix 的 disease / tissue_type
#   只做读取与核对，不做打分（打分见 109）
# =============================================================================
suppressPackageStartupMessages(library(rhdf5))
f <- "data/geo/GSE206391/GSE206391_Preprocessed_data.h5"

samp_codes <- h5read(f, "obs/sample")
samp_cats  <- as.character(h5read(f, "obs/__categories/sample"))
pat_codes  <- h5read(f, "obs/patient")
pat_cats   <- as.character(h5read(f, "obs/__categories/patient"))
bt_codes   <- h5read(f, "obs/biopsy_type")
bt_cats    <- as.character(h5read(f, "obs/__categories/biopsy_type"))
sf         <- h5read(f, "obs/size_factors")
gene_name  <- as.character(h5read(f, "var/gene_name"))

cat("spot 数:", length(samp_codes), "\n")
cat("样本类别数:", length(samp_cats), "\n")
cat("biopsy_type 类别:", paste(bt_cats, collapse = " | "), "\n")
cat("size_factors: ", sprintf("min=%.2f median=%.2f max=%.2f", min(sf), median(sf), max(sf)), "\n")

cat("\n=== 66 个样本类别（前 12）===\n"); print(head(samp_cats, 12))
cat("\n=== 每个样本的 spot 数（前 12）===\n")
tb <- table(samp_cats[samp_codes + 1]); print(head(sort(tb, decreasing = TRUE), 12))

ph <- utils::read.csv("results/tables/prp/spatial_sample_pheno.csv", stringsAsFactors = FALSE)
cat("\n=== series matrix pheno：", nrow(ph), "行；疾病分布 ===\n"); print(table(ph$disease))
cat("\n=== pheno 前 3 行 ===\n"); print(head(ph, 3))

# 尝试用 GSM / title 里的方括号 ID / patient 号 匹配
br <- regmatches(ph$title, regexpr("\\[[^]]+\\]", ph$title))
br <- gsub("[][]", "", br)
cat("\n=== 括号内 ID（前 5）===\n"); print(head(br, 5))
cat("obs 样本类别与括号 ID 完全重合数:", sum(samp_cats %in% br), "/", length(samp_cats), "\n")
cat("obs 样本类别与 GSM 完全重合数:", sum(samp_cats %in% ph$gsm), "/", length(samp_cats), "\n")

# 基因名可用性
need <- c("IL17A", "IL17C", "IL17F", "IL36A", "IL36G", "CCL20", "DEFB4A",
          "KRT1", "KRT10", "KRT14", "PTPRC", "CD3D", "CD68", "LYZ")
cat("\n=== 面板基因是否在 var 中 ===\n")
print(data.frame(gene = need, present = need %in% gene_name))
cat("var 基因名示例:", paste(head(gene_name, 8), collapse = ", "), "\n")
h5closeAll()
