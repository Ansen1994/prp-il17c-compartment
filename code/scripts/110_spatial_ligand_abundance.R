# =============================================================================
# 110_spatial_ligand_abundance.R — Visium 中各疾病 IL-17 配体的绝对丰度与检出率
#   目的：区室 AUC 只说明"偏向哪一区室"，不说明"表达多高"。
#         本脚本补上：每种疾病 lesional spot 内 IL17A/C/F、IL36A/G、DEFB4A 的
#         平均归一化表达 + 检出率（count>0 的 spot 比例）
# =============================================================================
source("R/utils.R")
suppressPackageStartupMessages({ library(rhdf5) })
out <- "results/tables/prp"; ensure_dir(out)
f <- "data/geo/GSE206391/GSE206391_Preprocessed_data.h5"

samp_codes <- h5read(f, "obs/sample")
samp_cats  <- as.character(h5read(f, "obs/__categories/sample"))
sf         <- h5read(f, "obs/size_factors")
gene_name  <- as.character(h5read(f, "var/gene_name"))
spot_tail  <- sub(".*_", "", samp_cats[samp_codes + 1])

ph <- utils::read.csv(file.path(out, "spatial_sample_pheno.csv"), stringsAsFactors = FALSE)
ph$bracket <- gsub("[][]", "", regmatches(ph$title, regexpr("\\[[^]]+\\]", ph$title)))
ph$tail <- sub(".*_", "", ph$bracket)
m <- match(spot_tail, ph$tail)
disease <- ph$disease[m]; tissue <- ph$tissue_type[m]

genes <- c("IL17A", "IL17C", "IL17F", "IL17B", "IL17D", "IL36A", "IL36G", "IL36RN",
           "DEFB4A", "CCL20", "S100A7", "TNF", "KRT16")
genes <- intersect(genes, gene_name)
cnt <- h5read(f, "layers/counts", index = list(match(genes, gene_name), NULL))
rownames(cnt) <- genes
h5closeAll()

keep_dz <- c("psoriasis", "atopic dermatitis", "lichen planus")
sel <- !is.na(disease) & disease %in% keep_dz & tissue == "lesional" & sf > 0
norm <- log1p(sweep(cnt[, sel, drop = FALSE], 2, pmax(sf[sel], 1e-6), "/"))
raw <- cnt[, sel, drop = FALSE]

rows <- list()
for (dz in keep_dz) {
  k <- disease[sel] == dz
  for (g in genes) {
    rows[[length(rows) + 1]] <- data.frame(
      disease = dz, gene = g, n_spots = sum(k),
      mean_log_norm = mean(norm[g, k]), median_log_norm = stats::median(norm[g, k]),
      pct_detected = 100 * mean(raw[g, k] > 0),
      stringsAsFactors = FALSE)
  }
}
tab <- do.call(rbind, rows)
utils::write.csv(tab, file.path(out, "spatial_ligand_abundance.csv"), row.names = FALSE)
wide <- reshape(tab[, c("disease", "gene", "mean_log_norm")], idvar = "gene",
               timevar = "disease", direction = "wide")
names(wide) <- sub("^mean_log_norm\\.", "", names(wide))
cat("=== lesional spot 内平均归一化表达（log1p(counts/size_factor)）===\n")
print(wide, row.names = FALSE, digits = 3)
cat("\n=== 检出率（% spot 含 ≥1 count）===\n")
w2 <- reshape(tab[, c("disease", "gene", "pct_detected")], idvar = "gene",
              timevar = "disease", direction = "wide")
names(w2) <- sub("^pct_detected\\.", "", names(w2))
print(w2, row.names = FALSE, digits = 1)
cat("\n已写出:", file.path(out, "spatial_ligand_abundance.csv"), "\n")
