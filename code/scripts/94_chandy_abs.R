old <- readLines("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=38549359&retmode=text&rettype=abstract",
                 warn = FALSE, encoding = "UTF-8")
cat(paste(old, collapse = "\n"), "\n")
