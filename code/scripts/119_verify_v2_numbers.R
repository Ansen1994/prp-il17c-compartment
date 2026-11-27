# =============================================================================
# 119_verify_v2_numbers.R — v2 正文数字 vs 结果表，逐条核对
#   用途：编辑通读后确认"稿子里的每个数字都能在结果表中查到"
#   规则：|稿 - 表| 的相对误差 < 1%（对 P 值放宽到 5%），否则报 MISMATCH 并以非 0 退出
# =============================================================================
out <- "results/tables/prp"
fail <- 0; pass <- 0
chk <- function(label, manuscript, table_value, rel = NULL) {
  # 容差：默认按稿子报告到的小数位（四舍五入误差），P 值类走相对容差
  dec <- function(x) { s <- format(abs(x), scientific = FALSE, trim = TRUE)
                       if (!grepl("\\.", s)) return(0L); nchar(sub("^[^.]*\\.", "", s)) }
  tol <- if (!is.null(rel)) rel * max(abs(table_value), 1e-12)
         else if (abs(manuscript) < 0.01) 0.10 * max(abs(table_value), 1e-12)
         else 0.51 * 10^(-dec(manuscript))
  ok <- is.finite(manuscript) && is.finite(table_value) && abs(manuscript - table_value) <= tol
  if (ok) { pass <<- pass + 1; cat(sprintf("OK        %-44s 稿=%-10s 表=%-10s\n", label, manuscript, table_value)) }
  else { fail <<- fail + 1; cat(sprintf("MISMATCH  %-44s 稿=%-10s 表=%-10s\n", label, manuscript, table_value)) }
}

# ---------- 1. IL-17 家族 × 区室（fig 8）----------
f <- read.csv(file.path(out, "il17_family_compartment.csv"), stringsAsFactors = FALSE)
g <- function(gene, col) f[[col]][f$gene == gene]
chk("IL17C 表皮 logFC = +4.22", 4.22, g("IL17C", "epi_logFC"))
chk("IL17C 表皮 padj = 4.9e-7", 4.9e-7, g("IL17C", "epi_padj"), 0.05)
chk("IL17C 真皮 logFC = +0.26", 0.26, g("IL17C", "der_logFC"))
chk("IL17C 真皮 padj = 0.13", 0.13, g("IL17C", "der_padj"), 0.05)
chk("IL17A 表皮 logFC = +0.17", 0.17, g("IL17A", "epi_logFC"))
chk("IL17A 表皮 padj = 0.22", 0.22, g("IL17A", "epi_padj"), 0.05)
chk("IL17A 真皮 padj = 0.068", 0.068, g("IL17A", "der_padj"), 0.05)
chk("IL17F 表皮 padj = 0.30", 0.30, g("IL17F", "epi_padj"), 0.05)
chk("IL17F 真皮 padj = 0.074", 0.074, g("IL17F", "der_padj"), 0.05)
chk("IL17RE 表皮 = -1.55", -1.55, g("IL17RE", "epi_logFC"))
chk("IL17RE 真皮 = -0.92", -0.92, g("IL17RE", "der_logFC"))
chk("IL17RC 表皮 = -0.78", -0.78, g("IL17RC", "epi_logFC"))
chk("IL17RC 真皮 = -1.09", -1.09, g("IL17RC", "der_logFC"))
chk("IL17RA 表皮 = +0.08", 0.08, g("IL17RA", "epi_logFC"))
chk("IL23A 表皮 = +2.97", 2.97, g("IL23A", "epi_logFC"))
chk("IL23A 表皮 padj = 3.2e-6", 3.2e-6, g("IL23A", "epi_padj"), 0.05)
chk("IL23A 真皮 padj = 0.14", 0.14, g("IL23A", "der_padj"), 0.05)
chk("IL36A 表皮 = +5.21", 5.21, g("IL36A", "epi_logFC"))
chk("IL36A 真皮 = +0.55", 0.55, g("IL36A", "der_logFC"))
chk("IL36G 真皮 = +6.10", 6.10, g("IL36G", "der_logFC"))
chk("IL36G 表皮 = +4.35", 4.35, g("IL36G", "epi_logFC"))
chk("IL36B 真皮 = +1.56", 1.56, g("IL36B", "der_logFC"))
chk("IL36B 表皮 = -0.02", -0.02, g("IL36B", "epi_logFC"))
chk("IL36RN 真皮 = +4.32", 4.32, g("IL36RN", "der_logFC"))
chk("IL37 表皮 = -5.24", -5.24, g("IL37", "epi_logFC"))
chk("IL37 表皮 padj = 3.0e-8", 3.0e-8, g("IL37", "epi_padj"), 0.05)

# ---------- 2. 区内相关 ----------
cc <- read.csv(file.path(out, "il17c_correlations.csv"), stringsAsFactors = FALSE)
cr <- function(comp, gene, col) cc[[col]][cc$compartment == comp & cc$gene == gene]
chk("表皮 IL17C~CCL20 rho = 0.982", 0.982, cr("Epidermis", "CCL20", "rho"))
chk("表皮 IL17C~CCL20 padj = 7.4e-9", 7.4e-9, cr("Epidermis", "CCL20", "padj"), 0.05)
chk("表皮 IL17C~IL36RN rho = 0.846", 0.846, cr("Epidermis", "IL36RN", "rho"))
chk("表皮 IL17C~IL36A rho = 0.798", 0.798, cr("Epidermis", "IL36A", "rho"))
chk("表皮 IL17C~IL36B rho = 0.727", 0.727, cr("Epidermis", "IL36B", "rho"))
chk("表皮 IL17C~IL17A rho = -0.16", -0.16, cr("Epidermis", "IL17A", "rho"))
chk("表皮 IL17C~IL17F rho = -0.305", -0.305, cr("Epidermis", "IL17F", "rho"))
chk("真皮 IL17C~IL36B rho = 0.849", 0.849, cr("Dermis", "IL36B", "rho"))
chk("真皮 IL17C~CCL20 rho = 0.191", 0.191, cr("Dermis", "CCL20", "rho"))

# ---------- 3. 配体选择性 ----------
ls <- read.csv(file.path(out, "ligand_selectivity_test.csv"), stringsAsFactors = FALSE)
lv <- function(cn, col) ls[[col]][ls$contrast == cn]
chk("IL17C vs IL17A 差 = 1.83 SD", 1.83, lv("IL17C vs IL17A", "diff"))
chk("IL17C vs IL17A CI 下界 = 0.98", 0.98, lv("IL17C vs IL17A", "ci_lo"), 0.02)
chk("IL17C vs IL17A CI 上界 = 2.78", 2.78, lv("IL17C vs IL17A", "ci_hi"), 0.02)
chk("IL17C vs IL17A 置换 P = 6e-4", 6e-4, lv("IL17C vs IL17A", "p_perm"), 0.10)
chk("IL17C vs IL17A padj = 0.003", 0.003, lv("IL17C vs IL17A", "padj_perm"), 0.05)
chk("IL17C vs IL17F 差 = 1.74 SD", 1.74, lv("IL17C vs IL17F", "diff"))
chk("IL17C vs IL17F padj = 0.0035", 0.0035, lv("IL17C vs IL17F", "padj_perm"), 0.05)

gp <- read.csv(file.path(out, "ligand_compartment_gaps.csv"), stringsAsFactors = FALSE)
gv <- function(gene, col) gp[[col]][gp$gene == gene]
chk("区室差距 IL17C = 1.55 SD", 1.55, gv("IL17C", "beta_PRP"))
chk("区室差距 IL17C P = 2e-4", 2e-4, gv("IL17C", "p_perm_PRP"), 0.10)
chk("区室差距 IL17A = -0.28 SD", -0.28, gv("IL17A", "beta_PRP"))
chk("区室差距 IL17A P = 0.51", 0.51, gv("IL17A", "p_perm_PRP"), 0.05)
chk("区室差距 IL17F = -0.19 SD", -0.19, gv("IL17F", "beta_PRP"))
chk("对照 IL17C 差距 = -0.10 SD", -0.10, gv("IL17C", "beta_CTRL"))
chk("对照 IL17C P = 0.87", 0.87, gv("IL17C", "p_perm_CTRL"), 0.05)

# ---------- 4. 组成校正 ----------
cs <- read.csv(file.path(out, "composition_scores_bulk.csv"), stringsAsFactors = FALSE)
mKC <- tapply(cs$KC, cs$compartment, mean); mT <- tapply(cs$T_cell, cs$compartment, mean)
mF <- tapply(cs$Fibroblast, cs$compartment, mean)
chk("KC 得分 表皮 = +0.43", 0.43, mKC[["Epidermis"]], 0.03)
chk("KC 得分 真皮 = -0.47", -0.47, mKC[["Dermis"]], 0.03)
chk("T 得分 表皮 = -0.57", -0.57, mT[["Epidermis"]], 0.03)
chk("T 得分 真皮 = +0.62", 0.62, mT[["Dermis"]], 0.03)
chk("成纤维得分 表皮 = -0.86", -0.86, mF[["Epidermis"]], 0.03)
chk("成纤维得分 真皮 = +0.93", 0.93, mF[["Dermis"]], 0.03)

# ---------- 5. 空间对照 ----------
au <- read.csv(file.path(out, "spatial_psoriasis_compartment_auc.csv"), stringsAsFactors = FALSE)
av <- function(dz, ft, col) au[[col]][au$disease == dz & au$feature == ft]
chk("Visium IL17_axis 银屑病 = 0.751", 0.751, av("psoriasis", "IL17_axis", "auc"))
chk("Visium IL17_axis 扁平苔藓 = 0.736", 0.736, av("lichen planus", "IL17_axis", "auc"))
chk("Visium IL17_axis AD = 0.580", 0.580, av("atopic dermatitis", "IL17_axis", "auc"))
chk("Visium Keratinocyte 银屑病 = 0.986", 0.986, av("psoriasis", "Keratinocyte", "auc"))
chk("Visium Neutrophil 银屑病 = 0.694", 0.694, av("psoriasis", "Neutrophil", "auc"))

ab <- read.csv(file.path(out, "spatial_ligand_abundance.csv"), stringsAsFactors = FALSE)
abv <- function(dz, gene, col) ab[[col]][ab$disease == dz & ab$gene == gene]
chk("IL36G 银屑病 均值 = 0.336", 0.336, abv("psoriasis", "IL36G", "mean_log_norm"), 0.02)
chk("DEFB4A 银屑病 均值 = 0.353", 0.353, abv("psoriasis", "DEFB4A", "mean_log_norm"), 0.02)
chk("S100A7 银屑病 均值 = 3.99", 3.99, abv("psoriasis", "S100A7", "mean_log_norm"), 0.02)
chk("IL17A 银屑病 检出率 = 0.9%", 0.9, abv("psoriasis", "IL17A", "pct_detected"))
chk("IL17F 银屑病 检出率 = 0.5%", 0.5, abv("psoriasis", "IL17F", "pct_detected"))
chk("IL17C 银屑病 检出率 = 0.4%", 0.4, abv("psoriasis", "IL17C", "pct_detected"))

# ---------- 6. 探索性：IL17C 与应答 ----------
if (file.exists(file.path(out, "il17c_by_response.csv"))) {
  ir <- read.csv(file.path(out, "il17c_by_response.csv"), stringsAsFactors = FALSE)
  e <- ir[ir$compartment == "Epidermis", ]
  chk("应答者 IL17C 均值 = 4.96", 4.96, e$mean_resp, 0.02)
  chk("无应答者 IL17C 均值 = 2.52", 2.52, e$mean_nonresp, 0.02)
  chk("应答比较 padj = 0.108", 0.108, e$padj, 0.05)
}

cat(sprintf("\n合计：OK %d 条，MISMATCH %d 条\n", pass, fail))
if (fail > 0) quit(status = 1)
