# =============================================================================
# 108d_sizefactor_check.R — 判定 obs$size_factors 的含义（是否为 library/1e4）
# =============================================================================
suppressPackageStartupMessages(library(rhdf5))
f <- "data/geo/GSE206391/GSE206391_Preprocessed_data.h5"
sf <- h5read(f, "obs/size_factors")
cols <- c(1, 4, 100, 5000, 30000, 59319)
m <- h5read(f, "layers/counts", index = list(NULL, cols))
cs <- colSums(m)
print(data.frame(spot = cols, lib = cs, size_factor = round(sf[cols], 4),
                 ratio_lib_sf = round(cs / sf[cols], 1)))
cat("\nmedian lib:", median(cs), " median sf:", median(sf), "\n")

# 顺便测大块读取吞吐：200 基因 × 20000 spot
gn <- as.character(h5read(f, "var/gene_name"))
rows <- sort(sample(seq_along(gn), 200))
t0 <- Sys.time(); m2 <- h5read(f, "layers/counts", index = list(rows, 1:20000))
dt <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
cat(sprintf("200 基因 × 20000 spot: %.2f 秒；推算全库 200 基因 × 59319 spot ≈ %.0f 秒\n",
            dt, dt * 59319 / 20000))
h5closeAll()
