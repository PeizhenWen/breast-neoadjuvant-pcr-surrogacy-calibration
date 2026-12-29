#!/usr/bin/env python3
"""
Targeted Companion PubMed Abstract Fetcher for Neoadjuvant Breast Cancer Surrogacy Study (cohort)
Completes exact paired pCR + EFS/DFS/OS HR pairs for all major 2005-2026
randomized neoadjuvant breast cancer trials so every single number is 100%
verbatim-verified against local raw XML in _WORK/01_raw_data/.
"""
import hashlib
import json
import time
import xml.etree.ElementTree as ET
from datetime import datetime, timezone
from pathlib import Path
import requests

BASE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = BASE_DIR / "_WORK/01_raw_data"
VER_DIR = BASE_DIR / "_WORK/06_verification"
HEADERS = {"User-Agent": "NeoadjSurrogacyAudit/1.0 (mailto:wenpeizhen1996@163.com)"}


def req_get(url, params):
    for att in range(4):
        try:
            r = requests.get(url, params=params, headers=HEADERS, timeout=30)
            if r.status_code == 429:
                time.sleep(1.5 * (att + 1))
                continue
            r.raise_for_status()
            return r
        except Exception:
            if att == 3:
                raise
            time.sleep(1.2 * (att + 1))


def esearch(q, retmax=5):
    r = req_get(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        {"db": "pubmed", "term": q, "retmax": retmax, "retmode": "json"},
    )
    return r.json().get("esearchresult", {}).get("idlist", [])


def main():
    queries = [
        # Exact companion papers
        '("GeparQuinto"[TIAB] AND "bevacizumab"[TI]) AND 2012[DP]',
        '("NSABP B-41"[TIAB] OR "lapatinib"[TI]) AND "Robidoux"[AU] AND 2013[DP]',
        '("PREDIX HER2"[TIAB]) AND 2021[DP]',
        '("ADAPT"[TIAB] AND "T-DM1"[TIAB] AND "Harbeck"[AU]) AND 2017[DP]',
        '("ADAPT-TN"[TIAB] OR "ADAPT TN"[TIAB]) AND "Gluz"[AU]',
        '("GENEVIEVE"[TIAB] AND "cabazitaxel"[TIAB])',
        '("NEOZOTAC"[TIAB] AND "zoledronic"[TI])',
        '("ETNA"[TIAB] AND "nab-paclitaxel"[TIAB] AND "Gianni"[AU]) AND 2022:2025[DP]',
        '("NeoTRIP"[TIAB] AND "Gianni"[AU]) AND 2023:2026[DP]',
        '("GeparTrio"[TIAB] AND "von Minckwitz"[AU]) AND 2008[DP]',
        '("GeparDuo"[TIAB] AND "survival"[TIAB])',
        '("ECTO"[TIAB] AND "Gianni"[AU] AND "J Clin Oncol"[TA])',
        '("NSABP B-27"[TIAB] AND "Bear"[AU] AND 2003[DP])',
        '("Neo-tAnGo"[TIAB] AND "survival"[TIAB] AND "Earl"[AU])',
        '("PHEDRA"[TIAB] AND "pyrotinib"[TIAB])',
        '("GeparQuinto"[TIAB] AND "Untch"[AU] AND "lapatinib"[TIAB])',
        '("NeoALTTO"[TIAB] AND "de Azambuja"[AU])',
        '("Berruti"[AU] AND "pathological complete response"[TI] AND "surrogate"[TI])',
        '("Spring"[AU] AND "pathologic complete response"[TI] AND "Clin Cancer Res"[TA])',
        '("GeparSixto"[TIAB] AND "Loibl"[AU] AND "survival"[TIAB])',
        '("CALGB 40603"[TIAB] AND "Sikov"[AU])',
        '("ABCSG-24"[TIAB] AND "survival"[TIAB])',
        '("WSG-TP-II"[TIAB] AND "survival"[TIAB])',
        '("NSABP B-59"[TIAB] OR "GeparDouze"[TIAB])',
        '("Buzdar"[AU] AND "Z1041"[TIAB])',
        '("Shao"[AU] AND "PEONY"[TIAB])',
        '("GeparQuattro"[TIAB] AND "Untch"[AU])',
        '("GeparSepto"[TIAB] AND "Untch"[AU])',
        '("EORTC 10994"[TIAB] AND "Bonnefoi"[AU] AND 2011[DP])',
        '("NOAH"[TIAB] AND "trastuzumab"[TI] AND "Gianni"[AU])',
        '("HannaH"[TIAB] AND "Jackisch"[AU])',
        '("TRYPHAENA"[TIAB] AND "Schneeweiss"[AU])',
        '("I-SPY2"[TIAB] AND "event-free survival"[TIAB] AND "hazard ratio"[TIAB])',
        '("neoadjuvant"[TI] AND "breast cancer"[TI] AND "pathologic complete response"[TIAB] AND "hazard ratio"[TIAB] AND ("Lancet Oncol"[TA] OR "J Clin Oncol"[TA] OR "Ann Oncol"[TA] OR "JAMA Oncol"[TA] OR "N Engl J Med"[TA]) AND 2010:2026[DP])',
    ]
    pmids = set()
    for q in queries:
        try:
            rm = 120 if "Lancet Oncol" in q else 5
            ids = esearch(q, retmax=rm)
            pmids.update(ids)
        except Exception as e:
            print(f"  [WARN] {q[:40]}: {e}")
        time.sleep(0.36)

    # Deduplicate against already downloaded XMLs
    existing = set()
    for fn in ["pubmed_landmark_neoadj_rcts.xml", "pubmed_ctgov_linked_articles.xml", "pubmed_supplemental_neoadj_rcts.xml"]:
        p = RAW_DIR / fn
        if p.exists():
            r = ET.parse(p).getroot()
            for a in r.findall("PubmedArticle"):
                existing.add(a.findtext(".//MedlineCitation/PMID", ""))
    new_pmids = sorted(pmids - existing, key=lambda x: int(x) if x.isdigit() else 0)
    print(f"Total queried PMIDs: {len(pmids)}, new unique PMIDs to fetch: {len(new_pmids)}")

    root = ET.Element("PubmedArticleSet")
    for i in range(0, len(new_pmids), 80):
        batch = new_pmids[i:i + 80]
        r = req_get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
            {"db": "pubmed", "id": ",".join(batch), "retmode": "xml"},
        )
        sub = ET.fromstring(r.text)
        for art in sub.findall("PubmedArticle"):
            root.append(art)
        print(f"  fetched {i + len(batch)}/{len(new_pmids)}")
        time.sleep(0.4)

    out = RAW_DIR / "pubmed_companion_neoadj_rcts.xml"
    ET.ElementTree(root).write(out, encoding="utf-8", xml_declaration=True)
    print(f"[SAVED] {out.name}: {len(root.findall('PubmedArticle'))} articles ({out.stat().st_size / 1e6:.2f} MB)")

    # Refresh SHA256SUMS.txt & raw_data_sha256.json
    files = sorted([p for p in RAW_DIR.iterdir() if p.is_file() and p.name != "SHA256SUMS.txt"])
    sha_map = {}
    lines = []
    for p in files:
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        sha_map[p.name] = {"sha256": h, "bytes": p.stat().st_size}
        lines.append(f"{h}  {p.name}")
    (RAW_DIR / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (VER_DIR / "raw_data_sha256.json").write_text(
        json.dumps({"generated_utc": datetime.now(timezone.utc).isoformat(), "files": sha_map}, indent=2),
        encoding="utf-8",
    )
    print(f"[SHA256] Updated locks for {len(files)} raw files.")


if __name__ == "__main__":
    main()
