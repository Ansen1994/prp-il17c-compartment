# 111_count_slices.R — 统计 h5 中实际存在的切片数（按疾病）
suppressPackageStartupMessages(library(rhdf5))
f <- "data/geo/GSE206391/GSE206391_Preprocessed_data.h5"
sc <- h5read(f, "obs/sample")
cat_s <- as.character(h5read(f, "obs/__categories/sample"))
spot_tail <- sub(".*_", "", cat_s[sc + 1])
ph <- utils::read.csv("results/tables/prp/spatial_sample_pheno.csv", stringsAsFactors = FALSE)
ph$tail <- sub(".*_", "", gsub("[][]", "", regmatches(ph$title, regexpr("\\[[^]]+\\]", ph$title))))
m <- match(spot_tail, ph$tail)
per_sample <- unique(data.frame(sample = cat_s[sc + 1], dz = ph$disease[m],
                                tissue = ph$tissue_type[m], stringsAsFactors = FALSE))
cat("h5 中切片数:", nrow(per_sample), "\n")
print(table(per_sample$dz, useNA = "ifany"))
cat("\n按疾病 × 皮损状态（切片数）:\n")
print(table(per_sample$dz, per_sample$tissue, useNA = "ifany"))
h5closeAll()
