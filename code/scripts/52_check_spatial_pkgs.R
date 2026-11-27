pk <- c("Seurat", "SeuratObject", "hdf5r", "spacexr", "SPOTlight",
        "Giotto", "SpatialExperiment", "rhdf5", "sf", "RcppML",
        "Banksy", "nnSVG")
for (p in pk) {
  ok <- requireNamespace(p, quietly = TRUE)
  cat(sprintf("%-20s %s\n", p, if (ok) paste("OK", as.character(packageVersion(p))) else "MISSING"))
}
