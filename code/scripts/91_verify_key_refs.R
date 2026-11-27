source("R/utils.R")
options(timeout = 180)
get_abs <- function(id) {
  txt <- try(readLines(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=",
                              id, "&retmode=text&rettype=abstract"),
                       warn = FALSE, encoding = "UTF-8"), silent = TRUE)
  if (inherits(txt, "try-error")) return(invisible(NULL))
  cat(paste(utils::head(txt, 40), collapse = "\n"), "\n", strrep("=", 70), "\n")
}
cat("######## 38598229 (Velasco 2024 JAMA Dermatol) ########\n"); get_abs("38598229")
cat("\n######## 38959302 (GSE264192 原文) ########\n"); get_abs("38959302")
