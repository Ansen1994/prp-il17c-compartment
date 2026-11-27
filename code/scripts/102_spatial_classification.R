# =============================================================================
# 102_spatial_classification.R — 空间区室偏向的规则化归类
#   目的：把"哪个程序在哪个区室"从手工判断改为脚本生成，避免归类错误
#   规则（预先固定，不随结果调整）：
#     AUC >= 0.65  -> Epidermis-skewed
#     0.35 < AUC < 0.65 -> No preference
#     AUC <= 0.35  -> Immune-skewed
#   注：AUC 定义为 P(表皮样本得分 > 免疫区样本得分)，故 >0.5 表示表皮更高
# =============================================================================
source("R/utils.R")
out <- "results/tables/prp"; ensure_dir(out)

f <- file.path(out, "spatial_compartment_comparison.csv")
if (!file.exists(f)) stop("找不到 ", f, call. = FALSE)
d <- utils::read.csv(f, stringsAsFactors = FALSE)

classify <- function(auc) {
  ifelse(auc >= 0.65, "Epidermis-skewed",
         ifelse(auc <= 0.35, "Immune-skewed", "No preference"))
}

d$class <- classify(d$auc)
d$direction <- ifelse(d$auc > 0.5, "higher in epidermis",
                      ifelse(d$auc < 0.5, "higher in immune regions", "equal"))
d <- d[order(-d$auc), c("program", "auc", "mean_case", "mean_control",
                        "p", "padj", "class", "direction")]

utils::write.csv(d, file.path(out, "spatial_compartment_class.csv"), row.names = FALSE)

cat("\n=== 空间区室归类（规则：>=0.65 表皮 / <=0.35 免疫 / 其间无偏好）===\n")
print(d[, c("program", "auc", "padj", "class")], row.names = FALSE)

cat("\n=== 分组汇总 ===\n")
for (g in c("Epidermis-skewed", "No preference", "Immune-skewed")) {
  s <- d[d$class == g, ]
  cat(sprintf("%-18s (n=%d): %s\n", g, nrow(s),
              if (nrow(s)) paste(sprintf("%s %.3f", s$program, s$auc), collapse = "; ") else "-"))
}

cat("\n已写出:", file.path(out, "spatial_compartment_class.csv"), "\n")
