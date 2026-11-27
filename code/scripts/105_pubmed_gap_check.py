import json, time, urllib.parse, urllib.request

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"

def get(url, tries=3):
    err = None
    for _ in range(tries):
        try:
            with urllib.request.urlopen(url, timeout=60) as r:
                return r.read().decode("utf-8", "replace") if "efetch" in url else json.loads(r.read().decode("utf-8", "replace"))
        except Exception as e:
            err = e; time.sleep(2)
    raise err

def esearch(term, retmax=50):
    u = BASE + "esearch.fcgi?db=pubmed&retmode=json&retmax=%d&term=%s" % (retmax, urllib.parse.quote(term))
    return get(u)["esearchresult"]

def esummary(ids):
    if not ids: return {}
    u = BASE + "esummary.fcgi?db=pubmed&retmode=json&id=" + ",".join(ids)
    return get(u)["result"]

def abstract(ids):
    if not ids: return ""
    return get(BASE + "efetch.fcgi?db=pubmed&retmode=text&rettype=abstract&id=" + ",".join(ids))

Q = {
 "I_dataset_reuse": 'pityriasis rubra pilaris AND (GSE[All Fields] OR "gene expression dataset" OR "expression profile" OR "array" OR "sequencing data")',
 "J_endotype": 'pityriasis rubra pilaris AND (endotype* OR "molecular signature" OR "molecular profile")',
 "K_ilc": 'pityriasis rubra pilaris AND (IL-17C OR IL-36 OR "IL-1 family")',
 "L_singlecell": '"pityriasis rubra pilaris" AND (scRNA-seq OR "single-cell RNA" OR "single cell RNA")',
 "M_compartment": 'pityriasis rubra pilaris AND ("epidermal-dermal" OR "dermo-epidermal" OR compartment* OR "compartmental")',
 "N_keywords_bioinfo": 'pityriasis rubra pilaris AND ("hub gene" OR "key gene" OR "core gene" OR "diagnostic biomarker" OR ROC)',
}

res = {}
for k, q in Q.items():
    try:
        r = esearch(q)
        res[k] = {"query": q, "count": int(r.get("count", 0)), "ids": r.get("idlist", [])}
        print("%-20s count=%-4s %s" % (k, r.get("count"), ",".join(r.get("idlist", [])[:15])), flush=True)
    except Exception as e:
        print("%-20s ERROR %s" % (k, e), flush=True)
    time.sleep(0.4)

known = {"43056227", "38598229", "36167251", "35701384", "35274387", "34491907", "31883530",
         "32593012", "26212909", "22037625", "14675183", "40812227", "42148331"}
new = []
for v in res.values():
    for pid in v.get("ids", []):
        if pid not in known:
            new.append(pid)
new = list(dict.fromkeys(new))
print("\n新出现的 PMID（不在已知文献表里）:", new, flush=True)

summ = esummary(new) if new else {}
print("\n=== 新增候选 ===", flush=True)
for pid in new:
    s = summ.get(pid, {})
    if not s: continue
    print("[%s] %s | %s | %s" % (pid, (s.get("pubdate","") or "")[:4],
          (s.get("fulljournalname") or s.get("source",""))[:40], s.get("title","")), flush=True)

# 已知的 2025/2026 候选补充摘要
print("\n\n=== 40812227 / 42148331 摘要 ===", flush=True)
print(abstract(["40812227", "42148331"]), flush=True)
