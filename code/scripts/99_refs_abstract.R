for (id in c("38159213", "38174859")) {
  txt <- readLines(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=",
                          id, "&retmode=text&rettype=abstract"),
                   warn = FALSE, encoding = "UTF-8")
  cat("\n", strrep("=", 72), "\n## PMID ", id, "\n", sep = "")
  cat(paste(utils::head(txt, 42), collapse = "\n"), "\n")
}
