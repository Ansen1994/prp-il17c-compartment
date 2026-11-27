d <- utils::read.csv("results/tables/prp/spatial_obs.csv", stringsAsFactors = FALSE)
cat("总 spot:", nrow(d), " 切片:", length(unique(d[["library_id"]])), "\n\n")
cat("=== biopsy_type ===\n"); print(sort(table(d[["biopsy_type"]]), decreasing = TRUE))
cat("\n=== project ===\n"); print(sort(table(d[["project"]]), decreasing = TRUE))
cat("\n=== 全部 biopsy_type 唯一值 ===\n"); print(unique(d[["biopsy_type"]]))
cat("\n=== in_tissue ===\n"); print(table(d[["in_tissue"]], useNA = "ifany"))
cat("\n=== 含 PRP/pityriasis 的切片 ===\n")
hit <- grepl("PRP|pityriasis", d[["biopsy_type"]], ignore.case = TRUE)
if (any(hit)) {
  print(unique(d[["library_id"]][hit]))
  cat("PRP spot 数:", sum(hit), "\n")
} else {
  cat("无\n")
}
