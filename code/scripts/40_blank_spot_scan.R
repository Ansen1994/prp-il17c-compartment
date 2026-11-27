# =============================================================================
# 40_blank_spot_scan.R — 找"有数据但没人做生信"的皮肤科空白点
#   对每个病种同时取：
#     (a) GEO 人类表达谱数据集数、最大样本量、是否有单细胞
#     (b) PubMed 生信论文数（bioinformatics/WGCNA/hub gene/signature/GEO）
#   空白点评分 = 有数据(max_bulk>=20 或 有单细胞) 且 生信论文数很少
# =============================================================================
source("R/utils.R")
options(timeout = 180)
out <- "results/tables"; ensure_dir(out)

eget <- function(url, tries = 3) {
  for (i in seq_len(tries)) {
    r <- try(jsonlite::fromJSON(url), silent = TRUE)
    if (!inherits(r, "try-error")) return(r)
    Sys.sleep(1.5)
  }
  NULL
}

# ---- 候选病种（偏冷门，排除已确认饱和的银屑病/AD/玫瑰痤疮/HS）----
DIS <- c(
  "morphea"                       = "morphea",
  "localized scleroderma"         = "localized scleroderma",
  "lichen sclerosus"              = "lichen sclerosus",
  "pityriasis rubra pilaris"      = "pityriasis rubra pilaris",
  "granuloma annulare"            = "granuloma annulare",
  "pyoderma gangrenosum"          = "pyoderma gangrenosum",
  "Sweet syndrome"                = "Sweet syndrome",
  "melasma"                       = "melasma",
  "frontal fibrosing alopecia"    = "frontal fibrosing alopecia",
  "lichen planopilaris"           = "lichen planopilaris",
  "androgenetic alopecia"         = "androgenetic alopecia",
  "Stevens-Johnson syndrome"      = "Stevens-Johnson syndrome",
  "bullous pemphigoid"            = "bullous pemphigoid",
  "pemphigus vulgaris"            = "pemphigus vulgaris",
  "mycosis fungoides"             = "mycosis fungoides",
  "epidermolysis bullosa"         = "epidermolysis bullosa",
  "ichthyosis"                    = "ichthyosis",
  "seborrheic dermatitis"         = "seborrheic dermatitis",
  "chronic spontaneous urticaria" = "chronic spontaneous urticaria",
  "Behcet disease"                = "Behcet disease",
  "sarcoidosis skin"              = "cutaneous sarcoidosis",
  "discoid eczema"                = "nummular eczema",
  "dissecting cellulitis"         = "dissecting cellulitis",
  "actinic keratosis"             = "actinic keratosis",
  "seborrheic keratosis"          = "seborrheic keratosis",
  "dermatofibrosarcoma"           = "dermatofibrosarcoma protuberans",
  "Kaposi sarcoma"                = "Kaposi sarcoma",
  "erythema multiforme"           = "erythema multiforme",
  "chronic pruritus"              = "chronic pruritus",
  "postherpetic neuralgia skin"   = "postherpetic neuralgia"
)

geo_info <- function(term) {
  q <- paste0(term, "[All Fields] AND gse[Entry Type]")
  u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=gds",
              "&term=", utils::URLencode(q, reserved = TRUE), "&retmax=50&retmode=json")
  es <- eget(u)
  if (is.null(es)) return(c(n_gse = NA, max_n = NA, n_sc = NA, n_series = NA))
  ids <- es$esearchresult$idlist %||% character(0)
  if (!length(ids)) return(c(n_gse = 0, max_n = 0, n_sc = 0, n_series = 0))
  sm <- eget(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=gds",
                    "&id=", paste(ids, collapse = ","), "&retmode=json"))
  if (is.null(sm)) return(c(n_gse = length(ids), max_n = NA, n_sc = NA, n_series = NA))
  r <- sm$result
  n_all <- 0; n_human <- 0; max_n <- 0; n_sc <- 0
  for (u2 in r$uids) {
    x <- r[[u2]]
    if (is.null(x$accession)) next
    n_all <- n_all + 1
    if (!identical(x$taxon, "Homo sapiens")) next
    txt <- paste(x$title %||% "", x$summary %||% "")
    if (!grepl("expression|transcript", paste(x$gdstype %||% "", txt), ignore.case = TRUE)) next
    n_human <- n_human + 1
    ns <- suppressWarnings(as.integer(x$n_samples %||% NA))
    if (!is.na(ns) && ns > max_n) max_n <- ns
    if (grepl("single.?cell|scRNA|spatial", txt, ignore.case = TRUE)) n_sc <- n_sc + 1
  }
  c(n_gse = n_all, max_n = max_n, n_sc = n_sc, n_series = n_human)
}

pm_count <- function(q) {
  u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed",
              "&term=", utils::URLencode(q, reserved = TRUE), "&retmode=json&retmax=0")
  r <- eget(u)
  if (is.null(r)) return(NA_integer_)
  as.integer(r$esearchresult$count)
}

rows <- list()
for (nm in names(DIS)) {
  term <- DIS[[nm]]
  g <- geo_info(term)
  # 生信论文数：必须同时命中病种 + 生信术语 + 数据来源
  n_bio <- pm_count(paste0("(", term, ") AND (bioinformatics OR bioinformatic",
                           " OR WGCNA OR \"hub gene\" OR \"gene signature\"",
                           " OR \"differentially expressed\")"))
  n_geo <- pm_count(paste0("(", term, ") AND (bioinformatics OR WGCNA OR \"hub gene\"",
                           " OR \"gene signature\") AND (GEO OR microarray OR \"RNA-seq\"",
                           " OR transcriptome)"))
  rows[[nm]] <- data.frame(
    disease = nm, geo_total = g[["n_gse"]], human_expression = g[["n_series"]],
    max_samples = g[["max_n"]], n_singlecell = g[["n_sc"]],
    pm_bioinfo = n_bio, pm_bioinfo_with_data = n_geo, stringsAsFactors = FALSE
  )
  cat(sprintf("%-30s GEO=%-3s 人类表达=%-3s 最大n=%-4s 单细胞=%-2s 生信=%-4s 生信+数据=%s\n",
              nm, g[["n_gse"]], g[["n_series"]], g[["max_n"]], g[["n_sc"]],
              n_bio, n_geo))
  Sys.sleep(0.5)
}

res <- do.call(rbind, rows)
# 空白点评分：有数据（max_samples>=20 或 有单细胞）且 生信+数据论文少
res$has_data <- with(res, (!is.na(max_samples) & max_samples >= 20) | (!is.na(n_singlecell) & n_singlecell > 0))
res$blank_score <- with(res, ifelse(has_data, 1 / (1 + pm_bioinfo_with_data), 0))
res <- res[order(-res$blank_score), ]
write_table(res, file.path(out, "blank_spot_scan.csv"))

cat("\n", strrep("=", 78), "\n按空白点评分排序（有数据 + 生信论文少）\n", sep = "")
print(res[, c("disease", "human_expression", "max_samples", "n_singlecell",
              "pm_bioinfo_with_data", "blank_score")], row.names = FALSE)
