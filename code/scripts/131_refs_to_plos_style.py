#!/usr/bin/env python
# =============================================================================
# 131_refs_to_plos_style.py — 把参考文献改成 PLOS/Vancouver 格式
#   PLOS 要求：前 6 位作者 + et al.；期刊用 NLM 缩写；年;卷(期): 页码；DOI 可选。
#   做法：解析现有条目中的 PMID → NCBI E-utilities esummary 取作者/刊名/年卷期页
#        → 重写条目；无 PMID 的（如 BH 1995）原样保留
#   用法：python scripts/131_refs_to_plos_style.py
# =============================================================================
from __future__ import annotations

import json
import re
import time
import urllib.parse
import urllib.request
from pathlib import Path

MD = Path(__file__).resolve().parents[1] / "docs/07_manuscript_v2.md"


def esummary(pmids: list[str]) -> dict:
    out = {}
    for i in range(0, len(pmids), 10):
        chunk = pmids[i:i + 10]
        url = ("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed"
               f"&retmode=json&id={','.join(chunk)}")
        for attempt in range(4):
            try:
                with urllib.request.urlopen(url, timeout=60) as r:
                    data = json.load(r)["result"]
                for k in data.get("uids", []):
                    out[k] = data[k]
                break
            except Exception as e:            # noqa: BLE001
                print("  retry", attempt, type(e).__name__)
                time.sleep(3)
        time.sleep(0.4)
    return out


def authors_plos(authors: list[dict]) -> str:
    names = [a.get("name", "").strip() for a in authors if a.get("name")]
    if not names:
        return ""
    if len(names) > 6:
        return ", ".join(names[:6]) + ", et al"
    return ", ".join(names)


def main() -> None:
    text = MD.read_text(encoding="utf-8")
    head, rest = text.split("## References", 1)
    if "## 待办" in rest:
        body, tail = rest.split("## 待办", 1)
        tail = "## 待办" + tail
    else:
        body, tail = rest, ""

    entries = {}
    for line in body.splitlines():
        m = re.match(r"^(\d+)\.\s+(.*)$", line.strip())
        if m:
            entries[int(m.group(1))] = m.group(2).strip()
    print("条目:", len(entries))

    pmids = {}
    for n, txt in entries.items():
        m = re.search(r"PMID:\s*(\d+)", txt)
        if m:
            pmids[n] = m.group(1)
    print("有 PMID 的条目:", len(pmids))

    meta = esummary(sorted(set(pmids.values())))

    new_entries = {}
    for n, txt in entries.items():
        pmid = pmids.get(n)
        if not pmid or pmid not in meta:
            new_entries[n] = re.sub(r"\s+", " ", txt)
            continue
        m = meta[pmid]
        au = authors_plos(m.get("authors", []))
        title = re.sub(r"\s+", " ", m.get("title", "")).strip().rstrip(".")
        jour = m.get("source", "")
        year = (m.get("pubdate") or "").split(" ")[0]
        vol = m.get("volume", "")
        iss = m.get("issue", "")
        pages = m.get("pages", "")
        doi = ""
        for aid in m.get("articleids", []):
            if aid.get("idtype") == "doi":
                doi = aid.get("value", "")
        loc = f"{year}"
        if vol:
            loc += f";{vol}"
            if iss:
                loc += f"({iss})"
            if pages:
                loc += f":{pages}"
        elif pages:
            loc += f":{pages}"
        entry = f"{au}. {title}. {jour}. {loc}."
        if doi:
            entry += f" doi:{doi}"
        new_entries[n] = re.sub(r"\s+", " ", entry)

    refs = "\n".join(f"{n}. {new_entries[n]}" for n in sorted(new_entries))
    MD.write_text(head + "## References\n\n" + refs + "\n\n---\n\n" + tail, encoding="utf-8")
    print("已重写参考文献：前 6 作者 + et al.、NLM 刊名缩写、年;卷(期):页")
    for n in sorted(new_entries)[:3]:
        print(f"  {n}. {new_entries[n][:150]}")


if __name__ == "__main__":
    main()
