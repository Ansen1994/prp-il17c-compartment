# =============================================================================
# 129_three_gene_score.R — 三基因上皮 IL-17 评分（IL17C + IL36G + CCL20）
#   规则预先固定：
#     评分 = 三个基因在样本间 z 分数的算术平均（等权，不做拟合，避免过拟合）
#   验证内容：
#     A. 发现集（GSE235570 表皮基线）：PRP vs 对照 的判别力（AUC）
#     B. 独立队列（GSE262954 全层皮肤）：PRP 皮损 vs 正常皮肤 的判别力（AUC）
#     C. 内部一致性：评分与 IL-17 轴 ssGSEA 得分、IL36G/CCL20 的相关
#   判读规则（先定）：
#     A、B 两个 AUC 均 ≥ 0.80 且方向一致 → 作为结果写入正文
#     否则 → 不写入，只在交接记录里留档
#   注：GSE262954 的 GEO 元数据无应答/严重度字段，故"评分-应答"无法检验（ISSUE-006）
# =============================================================================
source("R/utils.R"); source("R/prp_data.R"); source("R/hs_programs.R"); source("R/theme_nature.R")
suppressPackageStartupMessages({ library(dplyr); library(ggplot2); library(GSVA) })
set.seed(20261125)
out <- "results/tables/prp"; ensure_dir(out)
G3 <- c("IL17C", "IL36G", "CCL20")

score_of <- function(expr, genes = G3) {
  g <- intersect(genes, rownames(expr))
  if (length(g) < 3) stop("缺基因: ", paste(setdiff(genes, rownames(expr)), collapse = ","))
  z <- t(apply(expr[g, , drop = FALSE], 1, function(x) {
    s <- stats::sd(x); if (!is.finite(s) || s == 0) rep(0, length(x)) else (x - mean(x)) / s
  }))
  colMeans(z)
}
auc_of <- function(a, b) mean(outer(a, b, ">")) + 0.5 * mean(outer(a, b, "=="))

res <- list()

# ---------- A. 发现集 ----------
cache <- readRDS(file.path(out, "_il17c_cache.rds"))
expr <- cache$expr; meta <- cache$meta; base_sel <- cache$base_sel
sel <- base_sel & meta$compartment == "Epidermis"
eA <- expr[, sel, drop = FALSE]; mA <- meta[sel, , drop = FALSE]
sA <- score_of(eA)
prp <- mA$cohort == "PRP"
aucA <- auc_of(sA[prp], sA[!prp]); pA <- stats::wilcox.test(sA[prp], sA[!prp])$p.value
cat(sprintf("\nA. 发现集表皮：PRP %d vs 对照 %d，AUC = %.3f，P = %.3g\n",
            sum(prp), sum(!prp), aucA, pA))
res[[1]] <- data.frame(set = "discovery epidermis (GSE235570)", n_case = sum(prp),
                       n_control = sum(!prp), auc = aucA, p = pA)
scoreA <- data.frame(sample = colnames(eA), score = as.numeric(sA),
                     group = ifelse(prp, "PRP", "Control"), stringsAsFactors = FALSE)

# ---------- B. 独立队列 ----------
f <- "data/geo/GSE262954/GSE262954_PRP_merged_gene_count_rpkm_by_gene.tsv.gz"
dat <- utils::read.delim(gzfile(f), check.names = FALSE, stringsAsFactors = FALSE)
cnt_cols <- grep("_count$", names(dat), value = TRUE)
mat <- as.matrix(dat[, cnt_cols, drop = FALSE]); storage.mode(mat) <- "double"
colnames(mat) <- sub("_count$", "", colnames(mat))
sym <- dat$GeneName; ok <- !is.na(sym) & nzchar(sym)
mat <- mat[ok, , drop = FALSE]; sym <- sym[ok]
o <- order(sym, -rowMeans(mat)); mat <- mat[o, , drop = FALSE]; sym <- sym[o]
keep <- !duplicated(sym); mat <- mat[keep, , drop = FALSE]; rownames(mat) <- sym[keep]
exprB <- log2(sweep(mat, 2, colSums(mat), "/") * 1e6 + 1)   # 放宽过滤，保住低丰度配体
ph <- read.csv(file.path(out, "GSE262954_pheno.csv"), stringsAsFactors = FALSE)
ph <- ph[match(colnames(exprB), ph$sample), ]
sB <- score_of(exprB)
is_prp <- ph$group == "PRP"
aucB <- auc_of(sB[is_prp], sB[!is_prp]); pB <- stats::wilcox.test(sB[is_prp], sB[!is_prp])$p.value
cat(sprintf("B. 独立队列（GSE262954）：PRP %d vs 正常皮肤 %d，AUC = %.3f，P = %.3g\n",
            sum(is_prp), sum(!is_prp), aucB, pB))
res[[2]] <- data.frame(set = "independent whole skin (GSE262954)", n_case = sum(is_prp),
                       n_control = sum(!is_prp), auc = aucB, p = pB)
scoreB <- data.frame(sample = colnames(exprB), score = as.numeric(sB),
                     group = ifelse(is_prp, "PRP", "Control"), stringsAsFactors = FALSE)

# ---------- C. 内部一致性 ----------
pr <- list(IL17_axis = HS_PROGRAMS$IL17_axis, IL36_axis = c("IL36A","IL36B","IL36G","IL36RN"))
pr <- lapply(pr, intersect, rownames(exprB))
scB <- t(GSVA::gsva(GSVA::gsvaParam(exprB, pr, kcdf = "Gaussian"), verbose = FALSE))
rho17 <- suppressWarnings(stats::cor.test(sB, scB[, "IL17_axis"], method = "spearman", exact = FALSE))
rho36 <- suppressWarnings(stats::cor.test(sB, scB[, "IL36_axis"], method = "spearman", exact = FALSE))
cat(sprintf("C. 内部一致性（独立队列）：评分 vs IL-17 轴 rho = %.2f (P = %.3g)；vs IL-36 轴 rho = %.2f (P = %.3g)\n",
            rho17$estimate, rho17$p.value, rho36$estimate, rho36$p.value))

tab <- do.call(rbind, res)
tab$consistency_il17_rho <- c(NA, unname(rho17$estimate))
write.csv(tab, file.path(out, "three_gene_score_performance.csv"), row.names = FALSE)
write.csv(rbind(scoreA, scoreB), file.path(out, "three_gene_score_values.csv"), row.names = FALSE)

# ---------- 判读 ----------
pass <- aucA >= 0.8 && aucB >= 0.8 && sign(aucA - 0.5) == sign(aucB - 0.5)
cat(sprintf("\n判读：AUC %.2f / %.2f，预注册门槛 ≥0.80 → %s\n",
            aucA, aucB, ifelse(pass, "达标，写入正文", "未达标，不写入")))

# ---------- 面板（仅当达标时才用）----------
mk <- function(df, tag, ttl) {
  df$group <- factor(df$group, levels = c("Control", "PRP"))
  ggplot(df, aes(.data$group, .data$score, fill = .data$group)) +
    geom_boxplot(width = .55, outlier.shape = NA, linewidth = .2, colour = "grey30") +
    geom_jitter(width = .12, size = .9, shape = 21, stroke = .15, fill = "white") +
    scale_fill_manual(values = c(Control = NATURE_PAL[["mid_blue"]], PRP = NATURE_PAL[["pink"]]),
                      guide = "none") +
    labs(x = NULL, y = "Three-gene score (z)", tag = tag, title = ttl) +
    theme_nature(base_size = 6) + theme(plot.title = element_text(size = 6))
}
p_a <- mk(scoreA, "a", sprintf("Discovery epidermis (AUC %.2f)", aucA))
p_b <- mk(scoreB, "b", sprintf("Independent whole skin (AUC %.2f)", aucB))
saveRDS(list(p_a = p_a, p_b = p_b, pass = pass), file.path(out, "panels_129.rds"))
cat("已导出 panels_129.rds（pass =", pass, "）\n")
