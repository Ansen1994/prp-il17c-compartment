# =============================================================================
# 76_prp_wgcna.R — PRP 的 WGCNA（表皮、真皮各一套）
#   目的：找与疾病状态/治疗应答相关的共表达模块与 hub 基因
#   注意：WGCNA 必须 library() 而不能只用 ::（内部 cor 会落到 stats::cor）
# =============================================================================
source("R/utils.R"); source("R/prp_data.R"); source("R/hs_programs.R"); source("R/wgcna.R")
suppressPackageStartupMessages({library(WGCNA); library(yaml); library(dplyr)})
set.seed(20261112)
options(stringsAsFactors = FALSE)
out <- "results/tables/prp"; ensure_dir(out)
figdir <- "results/figures/prp"; ensure_dir(figdir)

cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")
cfg$data$geo_dir <- "data/geo"

d <- load_prp_main(cfg)
expr <- counts_to_logcpm(d$expr)
meta <- d$meta
cat("过滤后:", nrow(expr), "基因 ×", ncol(expr), "样本\n")

#' 单次 WGCNA：给定样本子集
run_wgcna_subset <- function(expr, meta, label, n_genes = 3000, min_module = 30) {
  cat("\n", strrep("=", 66), "\n## ", label, "（n = ", ncol(expr), "）\n", sep = "")

  # 性状：疾病状态（PRP=1/control=0）、应答（responder=1/nonresponder=0）
  traits <- data.frame(
    PRP = as.integer(meta$cohort == "PRP"),
    Responder = ifelse(is.na(meta$treatment), NA_integer_,
                       as.integer(meta$treatment == "responder")),
    row.names = rownames(meta)
  )
  # 去掉无变异的性状列
  traits <- traits[, vapply(traits, function(x) length(unique(na.omit(x))) > 1, logical(1)),
                   drop = FALSE]
  if (!ncol(traits)) { cat("  没有可用的性状变量，跳过\n"); return(NULL) }
  cat("  性状:", paste(names(traits), collapse = ", "), "\n")

  # 选高变基因
  v <- apply(expr, 1, stats::var, na.rm = TRUE)
  n_use <- min(n_genes, sum(is.finite(v)))
  genes <- names(sort(v, decreasing = TRUE))[seq_len(n_use)]
  dat <- t(expr[genes, , drop = FALSE])
  cat("  输入矩阵:", nrow(dat), "样本 ×", ncol(dat), "基因\n")

  gsg <- WGCNA::goodSamplesGenes(dat, verbose = 0)
  if (!gsg$allOK) {
    dat <- dat[gsg$goodSamples, gsg$goodGenes]
    cat("  剔除坏样本", sum(!gsg$goodSamples), "坏基因", sum(!gsg$goodGenes), "\n")
  }
  if (nrow(dat) < 8) { cat("  样本数不足 8，跳过\n"); return(NULL) }

  powers <- c(1:10, seq(12, 20, 2))
  sft <- WGCNA::pickSoftThreshold(dat, powerVector = powers, networkType = "signed",
                                  verbose = 0)
  power <- sft$powerEstimate
  if (is.na(power)) {
    r2 <- -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2]
    power <- sft$fitIndices$Power[which.max(r2)]
    cat("  软阈值自动估计失败，取 R² 最大的 power =", power, "\n")
  }
  cat("  采用 power =", power, "\n")

  net <- WGCNA::blockwiseModules(
    dat, power = power, networkType = "signed", TOMType = "signed",
    minModuleSize = min_module, mergeCutHeight = 0.25,
    numericLabels = TRUE, pamRespectsDendro = FALSE,
    maxBlockSize = 4000, verbose = 0
  )
  colors <- WGCNA::labels2colors(net$colors)
  names(colors) <- colnames(dat)
  cat("  模块数:", length(unique(colors)), "\n")
  print(table(colors))

  MEs <- compute_module_eigengenes(dat, colors)
  tr <- traits[rownames(dat), , drop = FALSE]
  mt <- stats::cor(MEs, tr, use = "pairwise.complete.obs")
  mt_p <- WGCNA::corPvalueStudent(mt, nrow(dat))

  mod_cor <- do.call(rbind, lapply(colnames(mt), function(tname) {
    data.frame(module = rownames(mt), trait = tname, cor = mt[, tname],
               p = mt_p[, tname], compartment = label, stringsAsFactors = FALSE)
  }))

  kme <- stats::cor(dat, MEs, use = "pairwise.complete.obs")
  colnames(kme) <- sub("^ME", "kME", colnames(kme))
  hubs <- data.frame(gene = colnames(dat), module = unname(colors[colnames(dat)]),
                     stringsAsFactors = FALSE)
  hubs$kME <- vapply(seq_len(nrow(hubs)), function(i) {
    col <- paste0("kME", hubs$module[i])
    if (col %in% colnames(kme)) kme[i, col] else NA_real_
  }, numeric(1))
  hubs$module_size <- as.integer(table(colors)[hubs$module])
  hubs <- hubs[order(hubs$module, -hubs$kME), ]
  hubs$compartment <- label

  list(power = power, powers = sft$fitIndices, module_trait = mod_cor,
       modules = hubs, colors = colors, MEs = MEs, n = nrow(dat),
       n_genes = ncol(dat))
}

# ---- 表皮 ----
sel_e <- meta$compartment == "Epidermis"
wg_e <- run_wgcna_subset(expr[, sel_e, drop = FALSE], meta[sel_e, , drop = FALSE],
                         "Epidermis")

# ---- 真皮 ----
sel_d <- meta$compartment == "Dermis"
wg_d <- run_wgcna_subset(expr[, sel_d, drop = FALSE], meta[sel_d, , drop = FALSE],
                         "Dermis")

# ---- 汇总输出 ----
res <- list(Epidermis = wg_e, Dermis = wg_d)
res <- Filter(Negate(is.null), res)

if (length(res)) {
  mt_all <- do.call(rbind, lapply(res, `[[`, "module_trait"))
  write_table(mt_all, file.path(out, "wgcna_module_trait.csv"))
  cat("\n", strrep("=", 66), "\n## 模块-性状相关（显著者）\n", sep = "")
  sig <- mt_all[!is.na(mt_all$p) & mt_all$p < 0.05, ]
  sig <- sig[order(sig$p), ]
  if (nrow(sig)) {
    print(utils::head(sig, 20), row.names = FALSE)
  } else cat("（无 p < 0.05 的模块）\n")

  mods_all <- do.call(rbind, lapply(res, `[[`, "modules"))
  write_table(mods_all, file.path(out, "wgcna_gene_modules.csv"))

  # 每个区室每个模块的 top hub 基因
  hubs_top <- do.call(rbind, lapply(names(res), function(nm) {
    h <- res[[nm]]$modules
    h <- h[h$module != "grey", ]
    if (!nrow(h)) return(NULL)
    do.call(rbind, lapply(split(h, h$module), function(x) {
      x <- x[order(-x$kME), ]
      utils::head(x, 10)
    }))
  }))
  if (!is.null(hubs_top)) {
    write_table(hubs_top, file.path(out, "wgcna_hub_genes.csv"))
    cat("\n## 各区室 top hub 基因（每模块前 5）\n")
    print(utils::head(hubs_top[, c("compartment", "module", "gene", "kME",
                                   "module_size")], 30), row.names = FALSE)
  }

  # 软阈值图
  for (nm in names(res)) {
    wg <- res[[nm]]
    d2 <- wg$powers
    r2 <- -sign(d2[, 3]) * d2[, 2]
    df <- data.frame(power = d2$Power, r2 = r2)
    p <- ggplot2::ggplot(df, ggplot2::aes(.data$power, .data$r2)) +
      ggplot2::geom_line() + ggplot2::geom_point(size = 1.6) +
      ggplot2::geom_hline(yintercept = 0.8, linetype = "dashed", colour = "grey40") +
      ggplot2::geom_vline(xintercept = wg$power, linetype = "dotted", colour = "#B2182B") +
      ggplot2::labs(x = "Soft-thresholding power",
                    y = expression(paste("Scale-free topology fit ", R^2)),
                    title = paste("Soft-threshold selection —", nm),
                    subtitle = paste("power =", wg$power)) +
      ggplot2::theme_bw(base_size = 10)
    save_plot(p, file.path(figdir, paste0("wgcna_soft_threshold_", tolower(nm), ".png")),
              5.5, 4.5)
  }
}

cat("\n完成\n")
