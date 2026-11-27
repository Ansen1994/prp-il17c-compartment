# =============================================================================
# R/wgcna.R — 加权基因共表达网络分析
# 注意：本数据合并技术重复后只有 29 个受试者，WGCNA 模块划分偏保守；
#       论文中需说明样本量对模块稳定性的影响（Discussion 里写明）。
# =============================================================================

#' 模块特征基因：每个模块的第一主成分（按 scRNA/WGCNA 惯例，方向对齐平均表达）
compute_module_eigengenes <- function(dat, colors) {
  mods <- sort(unique(colors))
  me <- vapply(mods, function(m) {
    idx <- which(colors == m)
    if (length(idx) == 1L) {
      v <- dat[, idx]
    } else {
      x <- scale(dat[, idx, drop = FALSE])
      v <- svd(x, nu = 1, nv = 0)$u[, 1]
      if (stats::cor(v, rowMeans(x)) < 0) v <- -v
    }
    as.numeric(v)
  }, numeric(nrow(dat)))
  colnames(me) <- paste0("ME", mods)
  rownames(me) <- rownames(dat)
  me
}

#' traits 矩阵：疾病与亚型
build_traits <- function(meta) {  data.frame(
    Rosacea = as.integer(meta$disease == "Rosacea"),
    ETR = as.integer(meta$group == "ETR"),
    PPR = as.integer(meta$group == "PPR"),
    PhR = as.integer(meta$group == "PhR"),
    Healthy = as.integer(meta$group == "Healthy"),
    row.names = rownames(meta)
  )
}

#' 主流程：软阈值 -> 模块 -> 模块-性状相关 -> hub 基因
run_wgcna <- function(expr, meta, cfg) {
  w <- cfg$wgcna
  v <- apply(expr, 1, stats::var, na.rm = TRUE)
  n_use <- min(w$n_genes, length(v), sum(is.finite(v)))
  genes <- names(sort(v, decreasing = TRUE))[seq_len(n_use)]
  dat <- t(expr[genes, , drop = FALSE])

  gsg <- WGCNA::goodSamplesGenes(dat, verbose = 0)
  if (!gsg$allOK) {
    log_warn("WGCNA 剔除坏样本 ", sum(!gsg$goodSamples), " 个、坏基因 ",
             sum(!gsg$goodGenes), " 个")
    dat <- dat[gsg$goodSamples, gsg$goodGenes]
  }

  powers <- c(1:10, seq(12, 20, 2))
  sft <- WGCNA::pickSoftThreshold(dat, powerVector = powers, networkType = "signed",
                                  verbose = 0)
  power <- w$power
  if (is.null(power) || isTRUE(w$power_auto)) {
    power <- sft$powerEstimate
    if (is.na(power)) {
      # 小样本（n<30）时 R^2 常达不到 0.8：取最接近 0.8 的 power
      r2 <- -sign(sft$fitIndices[, 3]) * sft$fitIndices[, 2]
      power <- sft$fitIndices$Power[which.max(r2)]
      log_warn("软阈值无法自动达标，改用 R^2 最大的 power = ", power)
    }
  }
  log_info("WGCNA：", nrow(dat), " 样本 x ", ncol(dat), " 基因，power = ", power)

  net <- WGCNA::blockwiseModules(
    dat, power = power, networkType = "signed", TOMType = "signed",
    minModuleSize = as.integer(w$min_module_size),
    mergeCutHeight = as.numeric(w$merge_cut),
    numericLabels = TRUE, pamRespectsDendro = FALSE,
    maxBlockSize = 3000, verbose = 0
  )
  colors <- WGCNA::labels2colors(net$colors)
  names(colors) <- colnames(dat)

  # 自己算 module eigengene / kME：WGCNA::moduleEigengenes / signedKME 在本机
  # R 4.4 下会内部走到 stats::cor 并报 unused arguments（weights.x/cosine）
  MEs <- compute_module_eigengenes(dat, colors)
  traits <- build_traits(meta)

  mt <- stats::cor(MEs, traits, use = "pairwise.complete.obs")
  mt_p <- WGCNA::corPvalueStudent(mt, nrow(dat))

  mod_cor <- do.call(rbind, lapply(colnames(mt), function(trait) {
    data.frame(module = rownames(mt), trait = trait,
               cor = mt[, trait], p = mt_p[, trait], row.names = NULL)
  }))

  # 模块成员度（kME）：基因与模块特征基因的相关
  kme <- stats::cor(dat, MEs, use = "pairwise.complete.obs")
  colnames(kme) <- sub("^ME", "kME", colnames(kme))
  module_of <- colors
  hubs <- data.frame(
    gene = colnames(dat),
    module = unname(module_of[colnames(dat)]),
    stringsAsFactors = FALSE
  )
  hubs$kME <- vapply(seq_len(nrow(hubs)), function(i) {
    kme[i, paste0("kME", hubs$module[i])]
  }, numeric(1))
  hubs$module_size <- as.integer(table(module_of)[hubs$module])
  hubs <- hubs[order(hubs$module, -hubs$kME), , drop = FALSE]

  list(
    power = power, powers = sft$fitIndices, n_samples = nrow(dat), n_genes = ncol(dat),
    me_trait_cor = mt, me_trait_p = mt_p, module_trait = mod_cor,
    modules = hubs, module_colors = module_of, MEs = MEs, dat_expr = dat
  )
}

#' 与玫瑰痤疮显著相关（且非 grey）的模块
rosacea_modules <- function(wg, padj = 0.05) {
  mt <- wg$module_trait
  mt <- mt[mt$trait == "Rosacea" & mt$module != "MEgrey", , drop = FALSE]
  mt$padj <- stats::p.adjust(mt$p, method = "BH")
  mt[mt$padj < padj, , drop = FALSE]
}

#' 模块-性状相关性热图
plot_module_trait <- function(wg) {
  d <- wg$module_trait
  d$module <- sub("^ME", "", d$module)
  d$label <- ifelse(d$p < 0.001, "***", ifelse(d$p < 0.01, "**", ifelse(d$p < 0.05, "*", "")))
  ggplot2::ggplot(d, ggplot2::aes(.data$module, .data$trait, fill = .data$cor)) +
    ggplot2::geom_tile(colour = "white", linewidth = 0.6) +
    ggplot2::geom_text(ggplot2::aes(label = .data$label), size = 3.2) +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "#F7F7F7", high = "#B2182B",
                                  midpoint = 0, limits = c(-1, 1), name = "cor") +
    ggplot2::labs(x = "Module", y = NULL, title = "Module-trait correlations",
                  subtitle = sprintf("%d samples; * p<0.05, ** p<0.01, *** p<0.001",
                                     wg$n_samples)) +
    ggplot2::theme_bw(base_size = 10) +
    ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1))
}

#' 软阈值诊断图
plot_soft_threshold <- function(wg) {
  d <- wg$powers
  r2 <- -sign(d[, 3]) * d[, 2]
  df <- data.frame(power = d$Power, r2 = r2, mean_k = d$mean.k.)
  ggplot2::ggplot(df, ggplot2::aes(.data$power, .data$r2)) +
    ggplot2::geom_line() + ggplot2::geom_point(size = 1.6) +
    ggplot2::geom_hline(yintercept = 0.8, linetype = "dashed", colour = "grey40") +
    ggplot2::geom_vline(xintercept = wg$power, linetype = "dotted", colour = "#B2182B") +
    ggplot2::labs(x = "Soft-thresholding power", y = expression(paste("Scale-free topology fit ", R^2)),
                  title = "Soft-threshold selection", subtitle = paste("power =", wg$power)) +
    ggplot2::theme_bw(base_size = 10)
}
