# =============================================================================
# 108b_match_check.R — 剩余 16 个样本类别的命名格式与疾病标签核对
# =============================================================================
suppressPackageStartupMessages(library(rhdf5))
f <- "data/geo/GSE206391/GSE206391_Preprocessed_data.h5"
samp_codes <- h5read(f, "obs/sample")
samp_cats  <- as.character(h5read(f, "obs/__categories/sample"))
h5closeAll()

ph <- utils::read.csv("results/tables/prp/spatial_sample_pheno.csv", stringsAsFactors = FALSE)
br <- gsub("[][]", "", regmatches(ph$title, regexpr("\\[[^]]+\\]", ph$title)))

unmatched <- setdiff(samp_cats, br)
cat("未匹配的 obs 样本类别（", length(unmatched), "）:\n"); print(unmatched)
cat("\n最常见的命名前缀:\n")
print(table(sub("[-_].*$", "", unmatched)))

cat("\n=== pheno 中未被 obs 用到的行（", sum(!br %in% samp_cats), "）===\n")
print(ph[!br %in% samp_cats, c("gsm", "title", "disease")], row.names = FALSE)

cat("\n=== 含歧义疾病标签的行 ===\n")
print(ph[grepl(",", ph$disease), c("gsm", "title", "disease", "tissue_type")], row.names = FALSE)

cat("\n=== 括号 ID 与 obs 类的字符级对照（未匹配前 5）===\n")
print(head(br[!br %in% samp_cats], 8))
