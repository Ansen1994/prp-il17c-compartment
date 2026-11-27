# =============================================================================
# 60_prp_parse_samples.R — 解析 GSE235570 的样本命名，构建分组表
#   命名规律（从 GEO 样本标题观察）：
#     HC20E       健康对照 E=表皮
#     HC20D       健康对照 D=真皮
#     PRP22v2LE   PRP，P22，v2=访视2，L=病变，E=表皮
#     PRP23v6LD   PRP，P23，v6=访视6，L=病变，D=真皮
#     n84_responder_epidermis      应答者 表皮
#     n64_nonresponder_dermis      不答者 真皮
# =============================================================================
source("R/utils.R")
suppressPackageStartupMessages({library(dplyr)})
out <- "results/tables"; ensure_dir(out)

f <- "data/geo/GSE235570/GSE235570_gene_count.xls.gz"
stopifnot(file.exists(f))

# 只读表头
con <- gzfile(f, "r"); hdr <- readLines(con, n = 1, warn = FALSE); close(con)
samples <- strsplit(hdr, "\t", fixed = TRUE)[[1]]
samples <- samples[samples != "gene_id"]
cat("列数:", length(samples), "\n\n")

#' 解析单个样本名
parse_one <- function(s) {
  s0 <- trimws(s)
  # 形式 A：nXX_responder/nonresponder_epidermis/dermis
  if (grepl("^n[0-9]+_(non)?responder_", s0, ignore.case = TRUE)) {
    id <- sub("^n([0-9]+)_.*$", "\\1", s0)
    resp <- ifelse(grepl("nonresponder", s0, ignore.case = TRUE), "NonResponder", "Responder")
    comp <- ifelse(grepl("epidermis", s0, ignore.case = TRUE), "Epidermis", "Dermis")
    return(list(patient = paste0("P", id), group = "PRP", response = resp,
                compartment = comp, visit = NA_character_, lesion = "Lesional",
                pattern = "A_nXX_responder"))
  }
  # 形式 B：HCxxE / HCxxD
  if (grepl("^HC[0-9]+[ED]", s0, ignore.case = TRUE)) {
    id <- sub("^HC([0-9]+)[ED].*$", "\\1", s0, ignore.case = TRUE)
    comp <- ifelse(grepl("[Ee]", sub("^HC[0-9]+", "", s0)), "Epidermis", "Dermis")
    return(list(patient = paste0("HC", id), group = "Healthy", response = NA_character_,
                compartment = comp, visit = NA_character_, lesion = NA_character_,
                pattern = "B_HCxxE/D"))
  }
  # 形式 C：PRPxxvYLE / PRPxxvYLD 等
  if (grepl("^PRP", s0, ignore.case = TRUE)) {
    id <- sub("^PRP([0-9]+).*$", "\\1", s0, ignore.case = TRUE)
    v <- regmatches(s0, regexpr("v[0-9]+", s0, ignore.case = TRUE))
    v <- if (length(v)) sub("^[vV]", "V", v) else NA_character_
    comp <- if (grepl("E$", s0)) "Epidermis" else if (grepl("D$", s0)) "Dermis" else NA_character_
    les <- ifelse(grepl("L", s0), "Lesional",
                  ifelse(grepl("N", s0), "NonLesional", NA_character_))
    return(list(patient = paste0("P", id), group = "PRP", response = NA_character_,
                compartment = comp, visit = v, lesion = les, pattern = "C_PRPxxvYLE"))
  }
  list(patient = NA_character_, group = NA_character_, response = NA_character_,
       compartment = NA_character_, visit = NA_character_, lesion = NA_character_,
       pattern = "UNPARSED")
}

parsed <- lapply(samples, parse_one)
meta <- data.frame(
  sample = samples,
  patient = vapply(parsed, `[[`, character(1), "patient"),
  group = vapply(parsed, `[[`, character(1), "group"),
  response = vapply(parsed, `[[`, character(1), "response"),
  compartment = vapply(parsed, `[[`, character(1), "compartment"),
  visit = vapply(parsed, `[[`, character(1), "visit"),
  lesion = vapply(parsed, `[[`, character(1), "lesion"),
  pattern = vapply(parsed, `[[`, character(1), "pattern"),
  stringsAsFactors = FALSE
)

cat("=== 命名模式分布 ===\n"); print(table(meta$pattern, useNA = "ifany"))
cat("\n=== 无法解析的样本（", sum(meta$pattern == "UNPARSED"), " 个）===\n", sep = "")
if (any(meta$pattern == "UNPARSED")) print(meta$sample[meta$pattern == "UNPARSED"])

cat("\n=== 分组分布 ===\n")
cat("group:\n"); print(table(meta$group, useNA = "ifany"))
cat("\ncompartment:\n"); print(table(meta$compartment, useNA = "ifany"))
cat("\nresponse:\n"); print(table(meta$response, useNA = "ifany"))
cat("\nvisit:\n"); print(table(meta$visit, useNA = "ifany"))
cat("\nlesion:\n"); print(table(meta$lesion, useNA = "ifany"))

cat("\n=== 关键交叉表 ===\n")
cat("1) group x compartment:\n"); print(table(meta$group, meta$compartment, useNA = "ifany"))
cat("\n2) response x compartment:\n"); print(table(meta$response, meta$compartment, useNA = "ifany"))
cat("\n3) visit x compartment（PRP）:\n")
sub <- meta[meta$group == "PRP", ]
print(table(sub$visit, sub$compartment, useNA = "ifany"))
cat("\n4) lesion x visit（PRP）:\n")
print(table(sub$lesion, sub$visit, useNA = "ifany"))

cat("\n=== 患者级计数 ===\n")
cat("健康对照数:", length(unique(meta$patient[meta$group == "Healthy"])), "\n")
cat("PRP 患者数:", length(unique(meta$patient[meta$group == "PRP"])), "\n")
cat("\n每位 PRP 患者的样本数:\n")
print(table(table(meta$patient[meta$group == "PRP"])))

write_table(meta, file.path(out, "GSE235570_sample_metadata.csv"))
cat("\n已写出:", file.path(out, "GSE235570_sample_metadata.csv"), "\n")
