# =============================================================================
# 107_inspect_h5b.R — GSE206391 h5ad 内部结构细查（为方向 2 银屑病对照准备）
#   注：rhdf5 的 h5ls 对子路径 + recursive 组合会报错，改为整树一次列出再筛
# =============================================================================
suppressPackageStartupMessages(library(rhdf5))
f <- "data/geo/GSE206391/GSE206391_Preprocessed_data.h5"
h <- h5ls(f, recursive = 3)
show <- function(grp, title) {
  cat("\n===", title, "===\n")
  s <- h[h$group %in% grp, c("group", "name", "otype", "dclass", "dim")]
  if (!nrow(s)) cat("(空)\n") else print(s, row.names = FALSE)
}
show(c("/X"), "/X")
show(c("/raw"), "/raw")
show(c("/raw/X"), "/raw/X")
show(c("/layers", "/layers/counts", "/layers/matrix"), "layers")
show(c("/obs"), "obs")
show(c("/obs/__categories"), "obs categories")
show(c("/var", "/var/__categories"), "var")
cat("\n=== 顶层 ===\n"); print(h[h$group == "/", c("name", "otype", "dclass", "dim")], row.names = FALSE)
h5closeAll()
