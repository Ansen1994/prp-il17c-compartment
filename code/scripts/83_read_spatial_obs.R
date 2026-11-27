# =============================================================================
# 83_read_spatial_obs.R — 读取 GSE206391 的 obs（用 rhdf5，无需 hdf5r）
# =============================================================================
source("R/utils.R")
suppressPackageStartupMessages({library(rhdf5); library(dplyr)})
out <- "results/tables/prp"; ensure_dir(out)

f <- "data/geo/GSE206391/GSE206391_Preprocessed_data.h5"

#' 读 AnnData 分类字段：值存整数索引，类别在 obs/__categories/<field>
read_cat <- function(f, field) {
  idx <- h5read(f, paste0("obs/", field))
  cat_path <- paste0("obs/__categories/", field)
  cats <- try(h5read(f, cat_path), silent = TRUE)
  if (inherits(cats, "try-error")) return(as.character(idx))
  # AnnData 用 0-based 索引
  cats[as.integer(idx) + 1L]
}

cat("=== 读取 obs 字段 ===\n")
fields <- c("biopsy_type", "patient", "sample", "library_id", "project")
vals <- lapply(fields, function(x) {
  v <- try(read_cat(f, x), silent = TRUE)
  if (inherits(v, "try-error")) { log_warn("无法读取 ", x); return(NULL) }
  v
})
names(vals) <- fields
in_tissue <- try(h5read(f, "obs/in_tissue"), silent = TRUE)

n_spot <- length(vals$biopsy_type)
cat("总 spot 数:", n_spot, "\n")

df <- data.frame(
  library_id = as.character(vals$library_id),
  biopsy_type = as.character(vals$biopsy_type),
  patient = as.character(vals$patient),
  sample = as.character(vals$sample),
  project = as.character(vals$project),
  in_tissue = if (!inherits(in_tissue, "try-error")) as.integer(in_tissue) else NA_integer_,
  stringsAsFactors = FALSE
)

cat("\n=== biopsy_type 分布 ===\n")
print(sort(table(df$biopsy_type, useNA = "ifany"), decreasing = TRUE))

cat("\n=== project 分布 ===\n")
print(sort(table(df$project, useNA = "ifany"), decreasing = TRUE))

cat("\n=== 切片（library_id）数 ===\n")
cat(length(unique(df$library_id)), "\n")

cat("\n=== biopsy_type × library 交叉（前 15）===\n")
ct <- as.data.frame(table(df$biopsy_type, df$library_id), stringsAsFactors = FALSE)
names(ct) <- c("biopsy_type", "library_id", "n")
ct <- ct[ct$n > 0, ]
print(utils::head(ct[order(-ct$n), ], 15), row.names = FALSE)

write_table(df, file.path(out, "spatial_obs.csv"))
log_info("已写出 ", file.path(out, "spatial_obs.csv"))

cat("\n=== 是否含 PRP ===\n")
ub <- unique(df$biopsy_type)
hit <- grep("PRP|pityriasis", ub, ignore.case = TRUE, value = TRUE)
cat("匹配:", if (length(hit)) paste(hit, collapse = ", ") else "无", "\n")
cat("全部唯一值:\n"); print(ub)

cat("\n=== 每个切片对应的疾病标签 ===\n")
per_lib <- df %>% group_by(library_id, biopsy_type) %>%
  summarise(n = n(), .groups = "drop") %>% arrange(library_id)
print(per_lib, n = 60)
