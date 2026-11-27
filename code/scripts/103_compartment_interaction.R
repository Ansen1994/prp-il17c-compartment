# =============================================================================
# 103_compartment_interaction.R — 区室偏向的正式统计检验（回应审稿意见 R1/R5/R7）
#
#   问题：原文中心主张"程序分布有区室偏向"，但只有两个 AUC 的描述性比较，
#         没有 (a) disease x compartment 交互检验 (b) ΔAUC 的不确定性 (c) 全家族校正
#
#   本脚本做四件事：
#     1. 线性混合模型 score ~ disease*compartment + (1|patient)，LRT 检验交互项
#     2. DiD（difference-in-differences）患者层面 bootstrap 95% CI
#     3. 患者层面置换检验（打乱 disease 标签）给交互的经验 P
#     4. 全家族 BH（10 程序 x 2 区室 = 20 个检验）作为更严校正的敏感性分析
#     5. 配对治疗效应的精确符号翻转检验（n=7/n=6，回应 R7）
# =============================================================================
source("R/utils.R"); source("R/prp_data.R"); source("R/hs_programs.R")
suppressPackageStartupMessages({library(yaml); library(lme4)})
set.seed(20261112)
options(stringsAsFactors = FALSE)
out <- "results/tables/prp"; ensure_dir(out)

cfg <- yaml::read_yaml("config/config.yml", eval.expr = FALSE)
cfg$project$root <- normalizePath(".", winslash = "/")
cfg$data$geo_dir <- "data/geo"

d    <- load_prp_main(cfg)
expr <- counts_to_logcpm(d$expr)
meta <- d$meta
sc   <- score_programs(expr)          # 样本 x 程序
cat("程序评分矩阵:", nrow(sc), "样本 x", ncol(sc), "程序\n")

# ---- 基线集合：对照全部 + PRP 的 V1 皮损 ----
is_ctrl <- meta$cohort == "Healthy"
is_base <- meta$cohort == "PRP" & !is.na(meta$visit) & meta$visit == "V1" &
           !is.na(meta$lesion) & meta$lesion == "Lesional"
keep <- is_ctrl | is_base
cat("基线样本:", sum(keep), "（对照", sum(keep & is_ctrl),
    "；PRP", sum(keep & is_base), "）\n")

df <- data.frame(
  sample      = meta$sample[keep],
  patient     = meta$patient[keep],
  compartment = meta$compartment[keep],
  disease     = as.integer(meta$cohort[keep] == "PRP"),
  stringsAsFactors = FALSE
)
df <- cbind(df, as.data.frame(sc[keep, , drop = FALSE]))
rownames(df) <- df$sample

cat("\n按区室 x 组别:\n")
print(table(compartment = df$compartment, disease = df$disease))

programs <- setdiff(colnames(sc), character(0))

# ---- 1+2+3. 每个程序：LRT 交互、DiD bootstrap、置换检验 ----
set_boot <- 2000
set_perm <- 5000

did_calc <- function(dat) {
  # 各组各区的患者层面均值的差之差
  agg <- aggregate(score ~ disease + compartment + patient, data = dat, FUN = mean)
  m <- tapply(agg$score, list(agg$disease, agg$compartment), function(x) mean(x, na.rm = TRUE))
  # 行: disease 0/1；列: Dermis/Epidermis
  (m["1", "Epidermis"] - m["1", "Dermis"]) - (m["0", "Epidermis"] - m["0", "Dermis"])
}

res <- do.call(rbind, lapply(programs, function(pg) {
  dat <- df[, c("patient", "compartment", "disease")]
  dat$score <- df[[pg]]
  dat <- dat[!is.na(dat$score), ]
  dat$compartment <- factor(dat$compartment, levels = c("Dermis", "Epidermis"))

  # (1) 混合模型 + LRT
  f_full <- score ~ disease * compartment + (1 | patient)
  f_red  <- score ~ disease + compartment + (1 | patient)
  m_full <- lmer(f_full, data = dat, REML = FALSE)
  m_red  <- lmer(f_red,  data = dat, REML = FALSE)
  lrt <- anova(m_red, m_full)
  p_lrt <- lrt$`Pr(>Chisq)`[2]
  coefs <- summary(m_full)$coefficients
  int_row <- grep(":", rownames(coefs), value = TRUE)
  beta_int <- if (length(int_row)) coefs[int_row[1], "Estimate"] else NA_real_

  # (2) DiD + 患者层面 bootstrap
  obs <- did_calc(dat)
  pats <- unique(dat$patient)
  boot <- vapply(seq_len(set_boot), function(i) {
    ps <- sample(pats, length(pats), replace = TRUE)
    b <- do.call(rbind, lapply(seq_along(ps), function(j) {
      s <- dat[dat$patient == ps[j], ]; s$patient <- paste0("b", j); s
    }))
    tryCatch(did_calc(b), error = function(e) NA_real_)
  }, numeric(1))
  boot <- boot[is.finite(boot)]
  ci <- quantile(boot, c(0.025, 0.975), na.rm = TRUE)

  # (3) 置换检验：患者层面打乱 disease 标签
  ptbl <- unique(dat[, c("patient", "disease")])
  perm <- vapply(seq_len(set_perm), function(i) {
    ptbl$disease_p <- sample(ptbl$disease)
    dd <- merge(dat[, setdiff(names(dat), "disease")], ptbl[, c("patient", "disease_p")],
                by = "patient")
    names(dd)[names(dd) == "disease_p"] <- "disease"
    tryCatch(did_calc(dd), error = function(e) NA_real_)
  }, numeric(1))
  perm <- perm[is.finite(perm)]
  p_perm <- (sum(abs(perm) >= abs(obs)) + 1) / (length(perm) + 1)

  data.frame(program = pg, beta_interaction = beta_int, p_LRT = p_lrt,
             DiD = obs, DiD_lo = ci[[1]], DiD_hi = ci[[2]], p_perm = p_perm,
             n_boot = length(boot), n_perm = length(perm))
}))

res$padj_LRT  <- p.adjust(res$p_LRT,  "BH")
res$padj_perm <- p.adjust(res$p_perm, "BH")
res <- res[order(-abs(res$DiD)), ]
cat("\n=== 区室 x 疾病 交互检验（DiD > 0 表示 PRP 中表皮相对更高）===\n")
print(format(res, digits = 3), row.names = FALSE)
utils::write.csv(res, file.path(out, "compartment_interaction.csv"), row.names = FALSE)

# ---- 4. 全家族 BH：20 个 program x compartment 检验 ----
pf <- file.path(out, sprintf("program_PRP_vs_control_%s.csv", c("epidermis", "dermis")))
if (all(file.exists(pf))) {
  pc <- do.call(rbind, lapply(pf, utils::read.csv, stringsAsFactors = FALSE))
  pc$padj_within <- pc$padj                      # 现有做法：各文件内校正
  pc$padj_family <- p.adjust(pc$p, "BH")         # 更严：20 个检验一起校正
  cat("\n=== 全家族多点校正（", nrow(pc), " 个检验一起校正）===\n", sep = "")
  pc <- pc[order(-pc$auc), c("program", "compartment", "auc", "p",
                             "padj_within", "padj_family")]
  print(format(pc, digits = 3), row.names = FALSE)
  cat("\n全家族校正后仍 padj < 0.05 的程序数:",
      sum(pc$padj_family < 0.05), "/", nrow(pc), "\n")
  utils::write.csv(pc, file.path(out, "program_family_wise_padj.csv"), row.names = FALSE)
} else {
  log_warn("找不到 program_PRP_vs_control_{epidermis,dermis}.csv，跳过全家族校正")
}

# ---- 5. 配对治疗效应：精确符号翻转检验 ----
comp_pairs <- function(comp) {
  sel <- meta$cohort == "PRP" & !is.na(meta$visit) &
         meta$compartment == comp & !is.na(meta$lesion) & meta$lesion == "Lesional"
  v1 <- meta$patient[sel & meta$visit == "V1"]
  v6 <- meta$patient[sel & meta$visit == "V6"]
  common <- intersect(v1, v6)
  idx1 <- sel & meta$visit == "V1"; idx6 <- sel & meta$visit == "V6"
  s1 <- sc[idx1, , drop = FALSE]; s6 <- sc[idx6, , drop = FALSE]
  p1 <- meta$patient[idx1]; p6 <- meta$patient[idx6]
  out <- sapply(programs, function(pg) {
    a <- s1[match(common, p1), pg]; b <- s6[match(common, p6), pg]
    delta <- b - a
    n <- length(delta); obs <- mean(delta)
    # 精确符号翻转：2^n 种组合
    if (n <= 16) {
      signs <- as.matrix(expand.grid(rep(list(c(-1, 1)), n)))
      null <- (signs %*% delta) / n
      p <- mean(abs(null) >= abs(obs) - 1e-12)
      exact <- TRUE
    } else { p <- NA; exact <- FALSE }
    c(n = n, mean_delta = obs, p_signflip = p, exact = exact)
  })
  data.frame(compartment = comp, program = colnames(out),
             n_pairs = out["n", ], mean_delta = out["mean_delta", ],
             p_signflip = out["p_signflip", ], exact = out["exact", ], row.names = NULL)
}

pp <- rbind(comp_pairs("Epidermis"), comp_pairs("Dermis"))
pp$padj_signflip <- ave(pp$p_signflip, pp$compartment,
                        FUN = function(x) p.adjust(x, "BH"))
cat("\n=== 配对治疗效应：精确符号翻转检验 ===\n")
print(format(pp, digits = 3), row.names = FALSE)
utils::write.csv(pp, file.path(out, "paired_signflip_test.csv"), row.names = FALSE)

cat("\n已写出: compartment_interaction.csv, paired_signflip_test.csv\n")
