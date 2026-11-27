# =============================================================================
# 63_prp_load_check.R — 验证 PRP 数据加载与分组是否正确
# =============================================================================
source("R/utils.R"); source("R/prp_data.R")
suppressPackageStartupMessages({library(yaml); library(dplyr)})

cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")
cfg$data$geo_dir <- "data/geo"

d <- load_prp_main(cfg)
cat("\n=== 维度 ===\n"); cat(nrow(d$expr), "基因 ×", ncol(d$expr), "样本\n")
cat("值范围:", round(range(d$expr, na.rm = TRUE), 1), " 是否整数:",
    all(d$expr == round(d$expr), na.rm = TRUE), "\n")

cat("\n=== 元数据前 8 行 ===\n")
print(utils::head(d$meta[, c("sample", "cohort", "patient", "compartment",
                             "visit", "lesion", "treatment")], 8), row.names = FALSE)

cat("\n=== 关键交叉表 ===\n")
cat("1) cohort × compartment:\n"); print(table(d$meta$cohort, d$meta$compartment))
cat("\n2) treatment × compartment:\n"); print(table(d$meta$treatment, d$meta$compartment))
cat("\n3) treatment × visit（PRP）:\n")
sub <- d$meta[d$meta$cohort == "PRP", ]
print(table(sub$treatment, sub$visit, useNA = "ifany"))

cat("\n4) 基线（v1）样本数：\n")
v1 <- d$meta[d$meta$visit == "V1" | is.na(d$meta$visit), ]
print(table(treatment = v1$treatment, compartment = v1$compartment, useNA = "ifany"))

cat("\n=== 患者数与每患者样本数 ===\n")
cat("健康对照:", length(unique(d$meta$patient[d$meta$cohort == "Healthy"])), "\n")
cat("PRP:", length(unique(d$meta$patient[d$meta$cohort == "PRP"])), "\n")

cat("\n=== 各组可否做统计（每组样本数）===\n")
tab <- table(d$meta$treatment, d$meta$compartment)
print(tab)
cat("\n每格 ≥5 才做 DE；≥10 才做应答预测\n")
