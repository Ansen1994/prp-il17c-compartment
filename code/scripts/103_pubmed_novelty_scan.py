import json, sys, time, urllib.parse, urllib.request

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

def get(url):
    for _ in range(3):
        try:
            with urllib.request.urlopen(url, timeout=45) as r:
                return json.loads(r.read().decode("utf-8", "replace"))
        except Exception as e:
            err = e
            time.sleep(2)
    raise err

def esearch(term, retmax=40):
    url = BASE + "esearch.fcgi?db=pubmed&retmode=json&retmax=%d&term=%s" % (retmax, urllib.parse.quote(term))
    return get(url)["esearchresult"]

def esummary(ids):
    if not ids:
        return {}
    url = BASE + "esummary.fcgi?db=pubmed&retmode=json&id=" + ",".join(ids)
    return get(url)["result"]

QUERIES = {
 "A_bioinformatics": 'pityriasis rubra pilaris AND (bioinformatic* OR "gene expression profiling" OR transcriptom* OR WGCNA OR "differentially expressed" OR "enrichment analysis")',
 "B_public_data": 'pityriasis rubra pilaris AND ("Gene Expression Omnibus" OR GEO OR "public database" OR "public datasets" OR "publicly available data")',
 "C_vs_psoriasis": 'pityriasis rubra pilaris AND psoriasis AND (transcriptom* OR "gene expression" OR RNA-seq)',
 "D_immune": 'pityriasis rubra pilaris AND ("immune infiltration" OR CIBERSORT OR ssGSEA OR deconvolution OR "immune microenvironment")',
 "E_compart": 'pityriasis rubra pilaris AND (epidermis OR dermis) AND (transcriptom* OR "spatial" OR "single-cell" OR "single cell")',
 "F_machine": 'pityriasis rubra pilaris AND ("machine learning" OR "random forest" OR LASSO OR nomogram OR "diagnostic model")',
}

out = {}
for k, q in QUERIES.items():
    try:
        r = esearch(q)
        out[k] = {"query": q, "count": int(r.get("count", 0)), "ids": r.get("idlist", [])}
        print("%-16s count=%-5s ids=%s" % (k, r.get("count"), ",".join(r.get("idlist", [])[:12])), flush=True)
    except Exception as e:
        out[k] = {"query": q, "error": str(e)}
        print("%-16s ERROR %s" % (k, e), flush=True)
    time.sleep(0.5)

allids = []
for v in out.values():
    allids += v.get("ids", [])
allids = list(dict.fromkeys(allids))
print("\nunique ids:", len(allids), flush=True)

summ = {}
for i in range(0, len(allids), 50):
    chunk = allids[i:i+50]
    try:
        summ.update(esummary(chunk))
        time.sleep(0.5)
    except Exception as e:
        print("esummary error", e, flush=True)

recs = {}
for k, v in out.items():
    for pid in v.get("ids", []):
        s = summ.get(pid, {})
        if not s:
            continue
        recs[pid] = {
            "pmid": pid,
            "title": s.get("title", ""),
            "journal": s.get("fulljournalname") or s.get("source", ""),
            "year": (s.get("pubdate", "") or "")[:4],
            "authors": ", ".join(a.get("name", "") for a in (s.get("authors") or [])[:3]),
            "matched": [],
        }
    for pid in v.get("ids", []):
        if pid in recs:
            recs[pid]["matched"].append(k)

with open("results/tables/prp/pubmed_novelty_scan.json", "w", encoding="utf-8") as f:
    json.dump({"queries": out, "records": recs}, f, ensure_ascii=False, indent=2)

print("\n=== records with >=2 query matches (most likely competitors) ===")
multi = [r for r in recs.values() if len(r["matched"]) >= 2]
multi.sort(key=lambda r: (-len(r["matched"]), r["year"]))
for r in multi:
    print("[%s] %s | %s | %s | %d queries: %s" % (r["pmid"], r["year"], r["journal"][:45], r["title"][:110], len(r["matched"]), ",".join(r["matched"])))
print("\ntotal multi-match:", len(multi), " / total records:", len(recs))
