# =============================================================================
# 118_ligand_selectivity_test.R — 配体选择性的正式统计检验
#   问题：正文的核心主张是"IL17C 有区室差异，而 IL17A/IL17F 没有"，
#         但此前只报了逐基因 limma 结果，读者/审稿人需要自己"用眼睛比"。
#   做法（规则预先固定）：
#     1) 取 PRP 基线样本（表皮 14 + 真皮 11），把每个基因的表达在样本间 z 标准化
#     2) 每个基因拟合 z ~ compartment，系数 beta = 表皮−真皮 的差距（以 SD 为单位）
#     3) 配体选择性 = 两个基因 beta 之差（IL17C − IL17A、IL17C − IL17F …）
#     4) 置换检验：在 PRP 基线样本内打乱区室标签（5000 次），重算全部 beta，
#        得到 (a) 单基因 beta 的零分布 (b) 基因间 beta 差的零分布
#     5) BH 校正在两类检验各自内部进行
#   附：对照组（13 表皮 + 14 真皮）用同一流程，作为"没有病时该差距多大"的参照
# =============================================================================
source("R/utils.R")
out <- "results/tables/prp"; ensure_dir(out)
set.seed(20261125)

cache <- readRDS(file.path(out, "_il17c_cache.rds"))
expr <- cache$expr; meta <- cache$meta; base_sel <- cache$base_sel

panel <- c("IL17A", "IL17B", "IL17C", "IL17D", "IL17F", "IL25",
           "IL17RA", "IL17RC", "IL17RE", "IL23A", "IL12B",
           "DEFB4A", "CCL20", "S100A7", "KRT16",
           "IL36A", "IL36B", "IL36G", "IL36RN", "IL37")
panel <- intersect(panel, rownames(expr))

run_gaps <- function(sel, label, n_perm = 5000) {
  e <- expr[panel, sel, drop = FALSE]
  comp <- factor(meta$compartment[sel], levels = c("Dermis", "Epidermis"))
  cat(sprintf("\n%s：表皮 %d / 真皮 %d\n", label,
              sum(comp == "Epidermis"), sum(comp == "Dermis")))
  z <- t(apply(e, 1, function(x) { s <- stats::sd(x)
    if (!is.finite(s) || s == 0) rep(0, length(x)) else (x - mean(x)) / s }))
  beta_obs <- apply(z, 1, function(v) mean(v[comp == "Epidermis"]) - mean(v[comp == "Dermis"]))

  # 置换：一次打乱对全部基因生效，保留基因间相关结构
  n <- length(comp); perm_beta <- matrix(NA_real_, nrow = n_perm, ncol = length(panel),
                                         dimnames = list(NULL, panel))
  for (i in seq_len(n_perm)) {
    idx <- sample(n)
    cc <- comp[idx]
    perm_beta[i, ] <- apply(z, 1, function(v) mean(v[cc == "Epidermis"]) - mean(v[cc == "Dermis"]))
  }
  p_gene <- sapply(panel, function(g) {
    (1 + sum(abs(perm_beta[, g]) >= abs(beta_obs[g]))) / (n_perm + 1)
  })

  list(beta = beta_obs, p = p_gene, perm = perm_beta, comp = comp, z = z, n = n)
}

prp <- base_sel & meta$cohort == "PRP"
ctl <- base_sel & meta$cohort == "Healthy"
R <- run_gaps(prp, "PRP 基线")
C <- run_gaps(ctl, "健康对照基线")

# ---- 单基因：区室差距 ----
tab <- data.frame(gene = panel, beta_PRP = R$beta, p_perm_PRP = R$p[panel],
                  beta_CTRL = C$beta, p_perm_CTRL = C$p[panel], stringsAsFactors = FALSE)
tab$padj_PRP <- stats::p.adjust(tab$p_perm_PRP, "BH")
tab <- tab[order(-tab$beta_PRP), ]
cat("\n=== 各基因的区室差距（beta = 表皮−真皮，单位 SD；置换 5000 次）===\n")
print(tab, row.names = FALSE, digits = 3)
utils::write.csv(tab, file.path(out, "ligand_compartment_gaps.csv"), row.names = FALSE)

# ---- 配体选择性：beta 之差 ----
pairs <- list(c("IL17C", "IL17A"), c("IL17C", "IL17F"), c("IL17C", "IL25"),
              c("IL36A", "IL36G"), c("CCL20", "DEFB4A"))
rows <- do.call(rbind, lapply(pairs, function(pr) {
  g1 <- pr[1]; g2 <- pr[2]
  if (!all(c(g1, g2) %in% panel)) return(NULL)
  d_obs <- R$beta[g1] - R$beta[g2]
  d_null <- R$perm[, g1] - R$perm[, g2]
  p <- (1 + sum(abs(d_null) >= abs(d_obs))) / (nrow(R$perm) + 1)
  # bootstrap CI（对样本重抽样，而非零分布分位数）
  isE <- R$comp == "Epidermis"; iE <- which(isE); iD <- which(!isE)
  bs <- vapply(seq_len(2000), function(b) {
    sE <- sample(iE, length(iE), TRUE); sD <- sample(iD, length(iD), TRUE)
    f <- function(g) mean(R$z[g, sE]) - mean(R$z[g, sD])
    f(g1) - f(g2)
  }, numeric(1))
  data.frame(contrast = paste0(g1, " vs ", g2),
             beta_1 = R$beta[g1], beta_2 = R$beta[g2], diff = d_obs,
             ci_lo = stats::quantile(bs, 0.025, names = FALSE),
             ci_hi = stats::quantile(bs, 0.975, names = FALSE),
             null_lo = stats::quantile(d_null, 0.025, names = FALSE),
             null_hi = stats::quantile(d_null, 0.975, names = FALSE),
             p_perm = p, stringsAsFactors = FALSE)
}))
rows$padj_perm <- stats::p.adjust(rows$p_perm, "BH")
cat("\n=== 配体选择性：两基因区室差距之差（置换检验）===\n")
print(rows[, c("contrast", "diff", "ci_lo", "ci_hi", "p_perm", "padj_perm")], row.names = FALSE, digits = 3)
utils::write.csv(rows, file.path(out, "ligand_selectivity_test.csv"), row.names = FALSE)

# ---- 判定（规则预先固定：|diff| > 1 SD 且 padj < 0.05 记为"选择性成立"）----
rows$selective <- abs(rows$diff) > 1 & rows$padj_perm < 0.05
cat("\n=== 判定 ===\n")
print(rows[, c("contrast", "diff", "p_perm", "padj_perm", "selective")], row.names = FALSE, digits = 3)

cat("\n已写出 ligand_compartment_gaps.csv / ligand_selectivity_test.csv\n")
