# =============================================================================
# 100_supplementary.R — 生成补充材料（与稿件编号一致）
#   Table S1  十个炎症程序的基因列表
#   Table S2  WGCNA 全部模块与模块-性状相关
#   Table S3  跨队列一致性明细（GSE209981 vs 发现集）
#   Table S4  空间数据（GSE264192）ROI 元数据与程序评分
#   Note S1   GSE183134 数据质量问题说明
# =============================================================================
source("R/utils.R"); source("R/hs_programs.R")
suppressPackageStartupMessages(library(openxlsx))
set.seed(20261112)
outdir <- "submission/supplementary"; ensure_dir(outdir)
tdir <- "results/tables/prp"

wb <- openxlsx::createWorkbook()
add <- function(name, df, widths = NULL) {
  if (is.null(df) || !nrow(df)) return(invisible(NULL))
  nm <- substr(name, 1, 31)
  openxlsx::addWorksheet(wb, nm)
  openxlsx::writeData(wb, nm, df, keepNA = TRUE)
  openxlsx::freezePane(wb, nm, firstRow = TRUE)
  if (!is.null(widths)) openxlsx::setColWidths(wb, nm, cols = seq_along(widths), widths = widths)
}

# ---------- S1：程序基因列表 ----------
s1 <- do.call(rbind, lapply(names(HS_PROGRAMS), function(p) {
  data.frame(Program = p, Gene = HS_PROGRAMS[[p]], stringsAsFactors = FALSE)
}))
s1 <- s1[order(s1$Program, s1$Gene), ]
s1_sum <- aggregate(Gene ~ Program, data = s1, FUN = length)
names(s1_sum)[2] <- "n_genes"
add("S1_program_genes", s1, c(18, 16))
add("S1b_program_sizes", s1_sum, c(18, 10))
cat("S1: ", nrow(s1), " 行（", nrow(s1_sum), " 个程序）\n")

# ---------- S2：WGCNA ----------
f2 <- file.path(tdir, "wgcna_gene_modules.csv")
if (file.exists(f2)) {
  mod <- read.csv(f2, stringsAsFactors = FALSE)
  add("S2a_gene_modules", mod, c(20, 12, 10, 12, 14))
  cat("S2a: ", nrow(mod), " 个基因\n")
}
f2b <- file.path(tdir, "wgcna_module_trait.csv")
if (file.exists(f2b)) {
  mt <- read.csv(f2b, stringsAsFactors = FALSE)
  add("S2b_module_trait", mt, c(16, 14, 14, 12, 12))
  cat("S2b: ", nrow(mt), " 条模块-性状记录\n")
}
f2c <- file.path(tdir, "wgcna_hub_genes.csv")
if (file.exists(f2c)) {
  hub <- read.csv(f2c, stringsAsFactors = FALSE)
  add("S2c_hub_genes", hub, c(14, 12, 16, 10, 12))
  cat("S2c: ", nrow(hub), " 个 hub 基因\n")
}

# ---------- S3：跨队列一致性 ----------
f3 <- file.path(tdir, "crosscohort_consistency.csv")
if (file.exists(f3)) {
  cc <- read.csv(f3, stringsAsFactors = FALSE)
  cc <- cc[order(cc$padj_val), ]
  add("S3_crosscohort", cc, c(16, 12, 14, 12, 14, 14))
  cat("S3: ", nrow(cc), " 个可比基因，方向一致率 ",
      sprintf("%.1f%%", 100 * mean(cc$consistent)), "\n", sep = "")
}
f3b <- file.path(tdir, "crosscohort_program_auc.csv")
if (file.exists(f3b)) {
  cp <- read.csv(f3b, stringsAsFactors = FALSE)
  add("S3b_program_auc_2cohort", cp, c(18, 12, 12, 12, 12))
  cat("S3b: ", nrow(cp), " 个程序可比（见 Note S1 说明）\n", sep = "")
}

# ---------- Note S1：两条数据说明 ----------
note <- data.frame(
  Note = c(rep("S1-a: Limited program coverage in GSE209981", 3),
           rep("S1-b: GSE183134 not analysable", 5)),
  Detail = c(
    "GSE209981 is a targeted expression panel (11,161 genes in the deposited matrix), not a whole-transcriptome array.",
    "Consequently only 2 of the 10 prespecified inflammatory programs (IL17_axis, TypeI_IFN) reached the minimum set size of 5 genes and could be scored.",
    "Cross-cohort validation therefore rests primarily on gene-level directional concordance (93.5% over 1,192 genes), which is unaffected by this limitation.",
    "GSE183134 (PRP versus psoriasis) could not be analysed.",
    "Problem 1: gene identifiers in the deposited series matrix were corrupted by spreadsheet date auto-conversion (e.g. DEC1 -> '1-Dec', SEP1 -> '1-Sep', MARCH10 -> '10-Mar'; 23 rows affected). The platform annotation GPL30572 stores the same corrupted identifiers, so no clean probe-to-symbol mapping is available.",
    "Problem 2: a large cross-group scale shift was present (median expression 1.14-1.26 in PRP versus 4.31-4.43 in psoriasis, with minimal within-group variance), indicating separate normalisation of the two groups. Naive differential expression produced 29,288 spurious 'down-regulated' genes.",
    "Attempted remedies: (i) character-forced reading via colClasses; (ii) retrieval of the GPL30572 annotation and SOFT records; (iii) gene-name recovery by reversing the date pattern. None yielded a reliably normalised matrix.",
    "Resolution: this comparison was excluded. A PRP-versus-psoriasis contrast could be recovered in future work by re-running RMA from the deposited raw CEL files (35 arrays) with oligo and pd.hugene.2.1.st."
  ),
  stringsAsFactors = FALSE
)
add("S5_notes", note, c(46, 120))

# ---------- S4：空间 ----------
f4 <- file.path(tdir, "spatial_program_scores.csv")
if (file.exists(f4)) {
  add("S4a_spatial_scores", read.csv(f4, stringsAsFactors = FALSE))
}
f4b <- file.path(tdir, "spatial_compartment_comparison.csv")
if (file.exists(f4b)) {
  add("S4b_spatial_comparison", read.csv(f4b, stringsAsFactors = FALSE))
}
f4c <- file.path(tdir, "spatial_treatment_comparison.csv")
if (file.exists(f4c)) {
  add("S4c_spatial_treatment", read.csv(f4c, stringsAsFactors = FALSE))
}

# ---------- 说明页 ----------
info <- data.frame(
  Item = c("Study type", "Discovery cohort", "Validation cohort",
           "Spatial cohort", "Software", "Random seed",
           "DE thresholds", "Program scoring", "Multiple testing",
           "Unused dataset", "Code"),
  Detail = c("Secondary integrative re-analysis of publicly available data",
             "GSE235570 (92 samples; 27 control, 47 responder, 18 non-responder; epidermis/dermis separated)",
             "GSE209981 (71 samples; 28 control, 27 responder, 16 non-responder)",
             "GSE264192 (50 GeoMx ROIs; 13 epidermis, 17 CD3-rich, 17 CD68-rich, 3 immune)",
             "R 4.4.2; limma 3.62; WGCNA 1.74; GSVA 2.0.7; Seurat 5.3",
             "20261112",
             "limma moderated t; BH-adjusted P < 0.05 and |log2FC| > 1",
             "ssGSEA (GSVA), Gaussian kernel, minimum set size 5",
             "Benjamini-Hochberg within each analysis",
             "GSE183134 not analysed (corrupted gene identifiers and cross-group scale shift; see Note S1)",
             "https://github.com/[to be completed]")
)
openxlsx::addWorksheet(wb, "S0_README")
openxlsx::writeData(wb, "S0_README", info)
openxlsx::setColWidths(wb, "S0_README", cols = 1:2, widths = c(22, 105))

f <- file.path(outdir, "Supplementary_Tables.xlsx")
openxlsx::saveWorkbook(wb, f, overwrite = TRUE)
cat("\n写出:", f, " 大小:", round(file.size(f) / 1e6, 2), "MB\n")
