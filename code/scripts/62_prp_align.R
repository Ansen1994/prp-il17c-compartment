# =============================================================================
# 62_prp_align.R — 验证矩阵列名与 series matrix GSM 的对应关系
#   矩阵列名（PRP22v2LE / HC20E）与 title（n6_responder_epidermis）是两套命名，
#   需确认能否通过顺序或数值线索对齐；否则分组信息无法安全对应。
# =============================================================================
source("R/utils.R")
out <- "results/tables"; ensure_dir(out)

# ---- 1. 矩阵列名 ----
f <- "data/geo/GSE235570/GSE235570_gene_count.xls.gz"
con <- gzfile(f, "r"); hdr <- readLines(con, n = 1, warn = FALSE); close(con)
cols <- strsplit(hdr, "\t", fixed = TRUE)[[1]]
meta_cols <- c("gene_id", "gene_name", "gene_chr", "gene_start", "gene_end",
               "gene_strand", "gene_length", "gene_biotype", "gene_description", "tf_family")
samples <- setdiff(cols, meta_cols)
cat("矩阵样本列数:", length(samples), "\n")
cat("前 40 个列名:\n"); print(utils::head(samples, 40))

# 按命名模式分类
pat <- ifelse(grepl("^HC", samples), "HC",
              ifelse(grepl("^PRP", samples), "PRP", "OTHER"))
cat("\n命名前缀分布:\n"); print(table(pat))
cat("\nHC 类全部:\n"); print(samples[pat == "HC"])
cat("\nPRP 类全部（前 40）:\n"); print(utils::head(samples[pat == "PRP"], 40))

# ---- 2. series matrix 分组 ----
pd <- utils::read.csv(file.path(out, "GSE235570_series_pheno.csv"),
                      stringsAsFactors = FALSE)
cat("\nseries matrix 样本数:", nrow(pd), "\n")
trt <- pd[[grep("^characteristics_ch1\\.1$|treatment", names(pd))[1]]]
tis <- pd[[grep("^characteristics_ch1$|tissue", names(pd))[1]]]
grp <- sub("^treatment:\\s*", "", trt)
comp <- sub("^tissue:\\s*", "", tis)
cat("\ntreatment 分布:\n"); print(table(grp))
cat("tissue 分布:\n"); print(table(comp))

# ---- 3. 顺序假设检验 ----
cat("\n", strrep("=", 66), "\n如果按顺序一一对应，检查分组是否有规律\n", sep = "")
n <- min(length(samples), nrow(pd))
tab <- data.frame(idx = seq_len(n), col = samples[seq_len(n)],
                  title = pd$title[seq_len(n)], trt = grp[seq_len(n)],
                  tis = comp[seq_len(n)], stringsAsFactors = FALSE)
cat("\n前 20 行：\n"); print(utils::head(tab, 20), row.names = FALSE)

cat("\n按顺序对应时，列名前缀 vs treatment 的交叉表：\n")
print(table(prefix = pat[seq_len(n)], treatment = grp[seq_len(n)]))

cat("\n按顺序对应时，列名 E/D 后缀 vs tissue 的交叉表：\n")
suf <- ifelse(grepl("E$", samples[seq_len(n)]), "E",
              ifelse(grepl("D$", samples[seq_len(n)]), "D", "?"))
print(table(suffix = suf, tissue = comp[seq_len(n)]))

write_table(tab, file.path(out, "GSE235570_alignment_test.csv"))
cat("\n已写出对齐测试表\n")
