# =============================================================================
# 114_gse262954_secukinumab.R — 独立队列 GSE262954（抗 IL-17A 试验）验证
#   目的：
#     (1) 在**独立 PRP 队列**里复现配体选择性：IL17C 升、IL17A/F 不升
#     (2) 抗 IL-17A（司库奇尤单抗）2 周后：IL-17 效应程序是否下降，
#         而 IL17C 本身是否被"打不动"——这是本文假设最直接的检验
#   数据：GSE262954，12 例 PRP，全层皮肤活检，week0 / week2，含正常皮肤对照
#   注意：该队列**没有表皮/真皮分层**，也没有逐例 PASI 应答标签（series matrix
#         只到 week2，主终点在 week28）→ 只能做"配体复现 + 早期用药动力学"
# =============================================================================
source("R/utils.R"); source("R/prp_data.R"); source("R/de.R"); source("R/hs_programs.R")
suppressPackageStartupMessages({ library(limma); library(ggplot2) })
out <- "results/tables/prp"; fig <- "results/figures/prp"; ensure_dir(out); ensure_dir(fig)
set.seed(20261125)

gdir <- "data/geo/GSE262954"

# ---------------- 1. 样本表（从 series matrix 解析）----------------
sm <- readLines(gzfile(file.path(gdir, "GSE262954_series_matrix.txt.gz")),
                warn = FALSE, encoding = "UTF-8")
get_row <- function(key) {
  ln <- sm[startsWith(sm, paste0("!Sample_", key))]
  if (!length(ln)) return(NULL)
  v <- strsplit(ln[1], "\t")[[1]][-1]
  gsub('^"|"$', "", v)
}
sample_id <- get_row("geo_accession")
title <- get_row("title")
stopifnot(length(sample_id) == length(title))
chr <- sm[startsWith(sm, "!Sample_characteristics_ch1")]
ch <- lapply(chr, function(l) gsub('^"|"$', "", strsplit(l, "\t")[[1]][-1]))
ch <- do.call(rbind, ch)
rownames(ch) <- sub("^([^:]+):.*$", "\\1", ch[, 1])
pickc <- function(k) {
  if (!k %in% rownames(ch)) return(rep(NA_character_, ncol(ch)))
  sub("^[^:]+:\\s*", "", ch[k, ])
}
pheno <- data.frame(
  gsm = sample_id,
  title = title,
  sample = sub("^([A-Za-z0-9]+_[0-9]+).*$", "\\1", title),
  tissue = pickc("treatment"),
  time = pickc("time"),
  stringsAsFactors = FALSE
)
pheno$group <- ifelse(grepl("^ctrl$", pheno$tissue, ignore.case = TRUE), "Control", "PRP")
cat("样本数:", nrow(pheno), "\n")
print(table(group = pheno$group, time = pheno$time))
print(table(unique(pheno[, c("sample", "group")])$group))
write.csv(pheno, file.path(out, "GSE262954_pheno.csv"), row.names = FALSE)

# ---------------- 2. 计数矩阵 ----------------
fn <- file.path(gdir, "GSE262954_PRP_merged_gene_count_rpkm_by_gene.tsv.gz")
dat <- utils::read.delim(gzfile(fn), check.names = FALSE, stringsAsFactors = FALSE)
cnt_cols <- grep("_count$", names(dat), value = TRUE)
cat("count 列数:", length(cnt_cols), "\n")
mat <- as.matrix(dat[, cnt_cols, drop = FALSE])
storage.mode(mat) <- "double"
colnames(mat) <- sub("_count$", "", colnames(mat))
sym <- dat$GeneName
ok <- !is.na(sym) & nzchar(sym)
mat <- mat[ok, , drop = FALSE]; sym <- sym[ok]
m <- rowMeans(mat)
ord <- order(sym, -m)
mat <- mat[ord, , drop = FALSE]; sym <- sym[ord]
keep <- !duplicated(sym)
mat <- mat[keep, , drop = FALSE]; rownames(mat) <- sym[keep]
cat("基因 × 样本:", nrow(mat), "x", ncol(mat), "\n")

# 列名（PRP_01…）与 pheno$sample 对齐
stopifnot(all(colnames(mat) %in% pheno$sample))
pheno_m <- pheno[match(colnames(mat), pheno$sample), ]
rownames(pheno_m) <- pheno_m$sample
stopifnot(identical(colnames(mat), rownames(pheno_m)))
expr <- counts_to_logcpm(mat)

# ---------------- 3. 面板与基线 DE（PRP vs 正常皮肤）----------------
panel <- c("IL17A", "IL17B", "IL17C", "IL17D", "IL17F", "IL25",
           "IL17RA", "IL17RB", "IL17RC", "IL17RD", "IL17RE",
           "IL23A", "IL12B", "IL23R",
           "DEFB4A", "DEFB4B", "CCL20", "S100A7", "S100A8", "S100A9",
           "LCN2", "KRT16", "KRT17",
           "IL1B", "IL1RN", "IL36A", "IL36B", "IL36G", "IL36RN", "IL37")
panel <- intersect(panel, rownames(expr))

w0 <- pheno_m$time == "week0"
e0 <- expr[, w0, drop = FALSE]; m0 <- pheno_m[w0, , drop = FALSE]
stopifnot(identical(colnames(e0), rownames(m0)))
m0$grp <- factor(m0$group, levels = c("Control", "PRP"))
cat(sprintf("\n基线：PRP %d vs 正常皮肤 %d\n", sum(m0$grp == "PRP"), sum(m0$grp == "Control")))
de0 <- run_limma(e0, m0, "grp", "PRP", "Control")

base <- data.frame(gene = panel,
                   logFC = de0$logFC[match(panel, de0$gene)],
                   padj = de0$padj[match(panel, de0$gene)],
                   AveExpr = de0$AveExpr[match(panel, de0$gene)],
                   stringsAsFactors = FALSE)
base$sig <- !is.na(base$padj) & base$padj < 0.05 & abs(base$logFC) > 1
cat("\n=== GSE262954 基线：IL-17/IL-36 面板（全层皮肤，无区室）===\n")
print(base[order(-base$logFC), c("gene", "logFC", "padj", "sig")], row.names = FALSE, digits = 3)
write.csv(base, file.path(out, "GSE262954_baseline_panel.csv"), row.names = FALSE)

# ---------------- 4. 用药前后（week0 -> week2，PRP 病变，配对）----------------
prp <- pheno_m$group == "PRP"
w0p <- prp & pheno_m$time == "week0"
w2p <- prp & pheno_m$time == "week2"
s0 <- pheno_m$sample[w0p]; s2 <- pheno_m$sample[w2p]
pairs <- intersect(s0, s2)
cat("\n配对 PRP 患者（week0 & week2 均有）:", length(pairs), "\n")

# 配对基因层面：逐患者 delta，再做单样本 t（n 小，只用来看方向）
g1 <- expr[panel, s0[match(pairs, s0)], drop = FALSE]
g2 <- expr[panel, s2[match(pairs, s2)], drop = FALSE]
delta <- g2 - g1
rows <- do.call(rbind, lapply(panel, function(g) {
  d <- as.numeric(delta[g, ])
  t <- suppressWarnings(stats::t.test(d))
  data.frame(gene = g, n_pairs = length(d), mean_w0 = mean(as.numeric(g1[g, ])),
             mean_w2 = mean(as.numeric(g2[g, ])), mean_delta = mean(d),
             p = t$p.value, stringsAsFactors = FALSE)
}))
rows$padj <- stats::p.adjust(rows$p, "BH")
rows <- rows[order(rows$p), ]
cat("\n=== 抗 IL-17A 2 周后的变化（PRP 病变，配对）===\n")
print(rows, row.names = FALSE, digits = 3)
write.csv(rows, file.path(out, "GSE262954_paired_change_panel.csv"), row.names = FALSE)

# 程序层面：ssGSEA 打分（GSVA），配对比较
sc <- score_programs(expr)                 # 样本 × 程序
sc_df <- as.data.frame(sc)
sc_df$sample <- rownames(sc_df)
sc_df$time <- pheno_m$time[match(sc_df$sample, pheno_m$sample)]
sc_df$group <- pheno_m$group[match(sc_df$sample, pheno_m$sample)]
write.csv(sc_df, file.path(out, "GSE262954_program_scores.csv"), row.names = FALSE)

progs <- setdiff(colnames(sc), character(0))
prows <- do.call(rbind, lapply(progs, function(p) {
  a <- sc[s0[match(pairs, s0)], p]; b <- sc[s2[match(pairs, s2)], p]
  t <- suppressWarnings(stats::t.test(b - a))
  data.frame(program = p, n_pairs = length(a), mean_w0 = mean(a), mean_w2 = mean(b),
             mean_delta = mean(b - a), p = t$p.value, stringsAsFactors = FALSE)
}))
prows$padj <- stats::p.adjust(prows$p, "BH")
prows <- prows[order(prows$p), ]
cat("\n=== 抗 IL-17A 2 周后：程序层面（配对 t）===\n")
print(prows[, c("program", "n_pairs", "mean_delta", "p", "padj")], row.names = FALSE, digits = 3)
write.csv(prows, file.path(out, "GSE262954_paired_change_programs.csv"), row.names = FALSE)

cat("\n输出：GSE262954_pheno / baseline_panel / paired_change_panel / paired_change_programs / program_scores\n")
