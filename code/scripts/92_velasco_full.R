txt <- readLines("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=38598229&retmode=text&rettype=abstract",
                 warn = FALSE, encoding = "UTF-8")
cat(paste(txt, collapse = "\n"), "\n")
