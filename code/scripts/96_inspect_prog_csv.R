x <- utils::read.csv("results/tables/prp/program_PRP_vs_control_epidermis.csv",
                     stringsAsFactors = FALSE)
cat("列名:", paste(names(x), collapse = " | "), "\n\n")
print(x, row.names = FALSE)

cat("\n=== 对照：dermis ===\n")
y <- utils::read.csv("results/tables/prp/program_PRP_vs_control_dermis.csv",
                     stringsAsFactors = FALSE)
print(y, row.names = FALSE)
