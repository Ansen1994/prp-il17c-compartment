source("R/utils.R")
options(timeout = 120)

get_by_q <- function(q, label) {
  u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed",
              "&term=", utils::URLencode(q, reserved = TRUE), "&retmode=json&retmax=5")
  r <- jsonlite::fromJSON(u)
  ids <- r$esearchresult$idlist
  cat("\n########", label, " -> ", length(ids), " 条 ########\n")
  if (!length(ids)) return(invisible(NULL))
  txt <- readLines(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                          "?db=pubmed&id=", paste(ids, collapse = ","),
                          "&retmode=text&rettype=abstract"),
                   warn = FALSE, encoding = "UTF-8")
  cat(paste(utils::head(txt, 45), collapse = "\n"), "\n")
}

get_by_q("hidradenitis suppurativa AND \"2 molecular subtypes\"", "JID 2025 分子分型")
get_by_q("hidradenitis suppurativa AND \"pathogenic triad\"", "Biomolecules 2022 meta 分析")
get_by_q("hidradenitis suppurativa AND obesity AND \"treatment response\" AND transcriptomic", "JEADV 2026 肥胖+治疗应答")
