import json, time, urllib.parse, urllib.request, sys

EUT = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"

def get(url, tries=3):
    for i in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=40) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:
            if i == tries - 1:
                raise
            time.sleep(2)

def esearch(term, retmax=100):
    q = urllib.parse.urlencode({"db": "pubmed", "retmode": "json",
                                "retmax": retmax, "term": term})
    j = json.loads(get(f"{EUT}/esearch.fcgi?{q}"))
    return j["esearchresult"].get("idlist", []), int(j["esearchresult"].get("count", 0))

QUERIES = [
    ('PRP + transcriptomics', 'pityriasis rubra pilaris AND (transcriptom* OR "RNA-seq" OR "RNA sequencing" OR microarray OR "gene expression profil*")'),
    ('PRP + bioinformatics', 'pityriasis rubra pilaris AND (bioinformatic* OR "computational biology" OR "in silico")'),
    ('PRP + WGCNA/co-expression', 'pityriasis rubra pilaris AND (WGCNA OR "weighted gene co-expression" OR "co-expression network")'),
    ('PRP + immune infiltration', 'pityriasis rubra pilaris AND ("immune infiltration" OR CIBERSORT OR deconvolution OR "immune microenvironment")'),
    ('PRP + spatial', 'pityriasis rubra pilaris AND (spatial OR GeoMx OR "digital spatial profiling" OR Visium)'),
    ('PRP + single-cell', 'pityriasis rubra pilaris AND ("single-cell" OR "single cell" OR scRNA*)'),
    ('PRP + differentially expressed', 'pityriasis rubra pilaris AND ("differentially expressed" OR "differential expression" OR GEO OR "gene set enrichment" OR GSVA)'),
    ('PRP vs psoriasis transcriptome', 'pityriasis rubra pilaris AND psoriasis AND (transcriptom* OR "gene expression" OR "differential expression")'),
    ('PRP + machine learning', 'pityriasis rubra pilaris AND ("machine learning" OR "random forest" OR LASSO OR "nomogram" OR biomarker)'),
]

allids = {}
print("=" * 78)
for name, term in QUERIES:
    ids, cnt = esearch(term)
    print(f"{name:34s} total={cnt:4d}  retrieved={len(ids)}")
    for i in ids:
        allids.setdefault(i, []).append(name)
    time.sleep(0.4)

ids = list(allids)
print(f"\nunique PMIDs across all queries: {len(ids)}")

# esummary in batches of 100
rows = []
for k in range(0, len(ids), 100):
    batch = ids[k:k+100]
    q = urllib.parse.urlencode({"db": "pubmed", "retmode": "json", "id": ",".join(batch)})
    j = json.loads(get(f"{EUT}/esummary.fcgi?{q}"))
    res = j.get("result", {})
    for pmid in batch:
        d = res.get(pmid)
        if not isinstance(d, dict):
            continue
        rows.append({
            "pmid": pmid,
            "year": (d.get("pubdate") or "")[:4],
            "journal": d.get("source", ""),
            "title": (d.get("title") or "").rstrip("."),
            "hits": allids.get(pmid, []),
            "sortpubdate": d.get("sortpubdate", ""),
        })
    time.sleep(0.4)

rows.sort(key=lambda r: r["sortpubdate"], reverse=True)
out = {r["pmid"]: r for r in rows}
with open("docs/_pubmed_prp_scan.json", "w", encoding="utf-8") as f:
    json.dump(out, f, ensure_ascii=False, indent=1)

print("\n" + "=" * 78)
print("按时间倒序（全部命中文献）")
print("=" * 78)
for r in rows:
    flag = "  <== 多查询命中" if len(r["hits"]) >= 3 else ""
    print(f"{r['year']}  {r['journal'][:32]:32s} PMID {r['pmid']:9s}  {r['title'][:95]}{flag}")
