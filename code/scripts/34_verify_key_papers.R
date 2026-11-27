source("R/utils.R")
options(timeout = 120)

get_by_title <- function(title_frag) {
  q <- paste0("\"", title_frag, "\"[Title]")
  u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed",
              "&term=", utils::URLencode(q, reserved = TRUE), "&retmode=json&retmax=5")
  r <- jsonlite::fromJSON(u)
  ids <- r$esearchresult$idlist
  if (!length(ids)) { cat("未找到:", title_frag, "\n"); return(invisible(NULL)) }
  txt <- readLines(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                          "?db=pubmed&id=", paste(ids, collapse = ","),
                          "&retmode=text&rettype=abstract"),
                   warn = FALSE, encoding = "UTF-8")
  cat(paste(txt, collapse = "\n"), "\n\n", strrep("=", 70), "\n\n")
}

get_by_title("Classification of Skin Transcriptome Reveals 2 Molecular Subtypes in Hidradenitis Suppurativa")
get_by_title("Transcriptome Meta-Analysis Confirms the Hidradenitis Suppurativa Pathogenic Triad")
get_by_title("Obesity-associated transcriptomic remodelling in hidradenitis suppurativa and treatment response")
