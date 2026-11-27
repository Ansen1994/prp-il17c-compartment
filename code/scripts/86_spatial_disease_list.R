f <- "data/geo/GSE206391/GSE206391_series_matrix.txt.gz"
l <- readLines(gzfile(f), warn = FALSE, encoding = "UTF-8")

parse_row <- function(key) {
  row <- l[startsWith(l, paste0("!Sample_", key))]
  if (!length(row)) return(NULL)
  v <- strsplit(row[1], "\t")[[1]][-1]
  gsub('^"|"$', "", v)
}

gsm <- parse_row("geo_accession")
title <- parse_row("title")
# characteristics 有多行，逐行取
cc_lines <- l[grepl("^!Sample_characteristics_ch1\t", l)]
cat("characteristics 行数:", length(cc_lines), "\n")

get_field <- function(prefix) {
  for (ln in cc_lines) {
    v <- gsub('^"|"$', "", strsplit(ln, "\t")[[1]][-1])
    if (any(startsWith(v, prefix))) return(sub(paste0("^", prefix, "\\s*"), "", v))
  }
  rep(NA_character_, length(gsm))
}

disease <- get_field("disease:")
tissue_type <- get_field("tissue type:")
patient <- get_field("patient:")

cat("\n=== disease 分布 ===\n")
print(sort(table(disease), decreasing = TRUE))
cat("\n=== tissue type ===\n"); print(table(tissue_type))
cat("\n=== 含 PRP / pityriasis ===\n")
hit <- grepl("PRP|pityriasis", disease, ignore.case = TRUE)
cat("匹配样本数:", sum(hit), "\n")
if (sum(hit)) cat("匹配的切片标题:\n"); print(title[hit])

df <- data.frame(gsm = gsm, title = title, disease = disease,
                 tissue_type = tissue_type, patient = patient,
                 stringsAsFactors = FALSE)
utils::write.csv(df, "results/tables/prp/spatial_sample_pheno.csv", row.names = FALSE)
cat("\n已写出 spatial_sample_pheno.csv\n")
cat("总样本（切片）数:", nrow(df), "\n")
