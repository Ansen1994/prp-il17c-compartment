import json, time, urllib.parse, urllib.request, textwrap

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

def get(url, tries=3):
    err = None
    for _ in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return json.loads(r.read().decode("utf-8", "replace"))
        except Exception as e:
            err = e; time.sleep(2)
    raise err

def esearch(term, retmax=60):
    u = BASE + "esearch.fcgi?db=pubmed&retmode=json&retmax=%d&term=%s" % (retmax, urllib.parse.quote(term))
    return get(u)["esearchresult"]

def esummary(ids):
    if not ids: return {}
    u = BASE + "esummary.fcgi?db=pubmed&retmode=json&id=" + ",".join(ids)
    return get(u)["result"]

def efetch_abstracts(ids):
    if not ids: return ""
    u = BASE + "efetch.fcgi?db=pubmed&retmode=text&rettype=abstract&id=" + ",".join(ids)
    with urllib.request.urlopen(u, timeout=90) as r:
        return r.read().decode("utf-8", "replace")

QUERIES = {
 "A_bioinformatics": 'pityriasis rubra pilaris AND (bioinformatic* OR "gene expression profiling" OR transcriptom* OR WGCNA OR "differentially expressed" OR "enrichment analysis")',
 "B_public_data": 'pityriasis rubra pilaris AND ("Gene Expression Omnibus" OR GEO OR "public database" OR "public datasets" OR "publicly available data")',
 "C_vs_psoriasis": 'pityriasis rubra pilaris AND psoriasis AND (transcriptom* OR "gene expression" OR RNA-seq)',
 "D_immune": 'pityriasis rubra pilaris AND ("immune infiltration" OR CIBERSORT OR ssGSEA OR deconvolution OR "immune microenvironment" OR "hub gene")',
 "E_compart": 'pityriasis rubra pilaris AND (epidermis OR dermis) AND (transcriptom* OR spatial OR "single-cell" OR "single cell")',
 "F_machine": 'pityriasis rubra pilaris AND ("machine learning" OR "random forest" OR LASSO OR nomogram OR "diagnostic model" OR "biomarker")',
 "G_recent": 'pityriasis rubra pilaris AND (2025[dp] OR 2026[dp]) AND (transcriptom* OR "gene expression" OR RNA-seq OR spatial OR bioinformatic*)',
 "H_spatial": 'pityriasis rubra pilaris AND (spatial transcriptom* OR "digital spatial profiling" OR GeoMx OR Visium)',
}

out = {}
for k, q in QUERIES.items():
    try:
        r = esearch(q)
        out[k] = {"query": q, "count": int(r.get("count", 0)), "ids": r.get("idlist", [])}
        print("%-16s count=%-4s %s" % (k, r.get("count"), ",".join(r.get("idlist", [])[:15])), flush=True)
    except Exception as e:
        out[k] = {"query": q, "error": str(e)}
        print("%-16s ERROR %s" % (k, e), flush=True)
    time.sleep(0.4)

matched = {}
for k, v in out.items():
    for pid in v.get("ids", []):
        matched.setdefault(pid, []).append(k)

allids = list(matched)
summ = {}
for i in range(0, len(allids), 40):
    summ.update(esummary(allids[i:i+40])); time.sleep(0.4)

recs = []
for pid in allids:
    s = summ.get(pid, {})
    if not s: continue
    recs.append({
        "pmid": pid,
        "year": (s.get("pubdate", "") or "")[:4],
        "journal": s.get("fulljournalname") or s.get("source", ""),
        "title": s.get("title", ""),
        "first": (s.get("authors") or [{}])[0].get("name", ""),
        "matched": matched.get(pid, []),
        "doi": next((x.get("value") for x in (s.get("articleids") or []) if x.get("idtype") == "doi"), ""),
    })
recs.sort(key=lambda r: (-len(r["matched"]), r["year"]))

with open("results/tables/prp/pubmed_novelty_scan.json", "w", encoding="utf-8") as f:
    json.dump({"queries": {k: {kk: vv for kk, vv in v.items()} for k, v in out.items()},
               "records": recs}, f, ensure_ascii=False, indent=2)

print("\n=== 按命中查询数排序（命中越多越像竞品）===")
for r in recs:
    print("[%s] %s | %s | %s | %s | %s" % (r["pmid"], r["year"], r["journal"][:38], r["first"], len(r["matched"]), r["title"][:120]))

top = [r["pmid"] for r in recs if len(r["matched"]) >= 2]
if top:
    print("\n\n############ 命中最多的 TOP 记录摘要 ############")
    txt = efetch_abstracts(top[:8])
    print(txt)
