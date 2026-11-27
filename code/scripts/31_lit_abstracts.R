source("R/utils.R")
options(timeout = 120)

q <- "hidradenitis suppurativa AND adalimumab AND (HiSCR OR PIONEER) AND randomized"
u <- paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed",
            "&term=", utils::URLencode(q, reserved = TRUE),
            "&retmax=15&retmode=json&sort=relevance")
r <- jsonlite::fromJSON(u)
ids <- r$esearchresult$idlist
cat("命中:", r$esearchresult$count, " 取前", length(ids), "条\n")
cat("IDs:", paste(ids, collapse = ","), "\n\n")

txt <- readLines(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
                        "?db=pubmed&id=", paste(ids, collapse = ","),
                        "&retmode=text&rettype=abstract"),
                 warn = FALSE, encoding = "UTF-8")
writeLines(txt, "results/tables/lit_antitnf_abstracts.txt")
cat(paste(utils::head(txt, 120), collapse = "\n"), "\n")
