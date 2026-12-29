#!/usr/bin/env python3
"""
Supplemental PubMed XML Fetcher for Companion pCR & Long-Term Survival Readouts
so that 100% of paired trial contrasts in Neoadjuvant Breast Cancer Surrogacy Study (cohort) are verbatim-backed
by local downloaded PubMed XML / CT.gov v2 JSON in _WORK/01_raw_data/.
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


def esearch(q, retmax=4):
    r = req_get(
        "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi",
        {"db": "pubmed", "term": q, "retmax": retmax, "retmode": "json"},
    )
    return r.json().get("esearchresult", {}).get("idlist", [])


def main():
    queries = [
        # Companion pCR or survival papers for trials already partially captured
        "von Minckwitz[FAU] AND GeparQuinto[All Fields] AND bevacizumab[TI] AND N Engl J Med[TA] AND 2012[DP]",
        "Huober[FAU] AND GeparQuinto[All Fields] AND everolimus[TI] AND 2013[DP]",
        "von Minckwitz[FAU] AND GeparTrio[All Fields] AND J Clin Oncol[TA] AND 2008[DP]",
        "Bear[FAU] AND Bevacizumab[TI] AND Neoadjuvant[TI] AND N Engl J Med[TA] AND 2012[DP]",
        "Robidoux[FAU] AND Lapatinib[TI] AND trastuzumab[TI] AND Lancet Oncol[TA] AND 2013[DP]",
        "Earl[FAU] AND ARTemis[All Fields] AND Lancet Oncol[TA] AND 2015[DP]",
        "Charehbili[FAU] AND NEOZOTAC[All Fields] AND 2016[DP]",
        "Gianni[FAU] AND ETNA[All Fields] AND 2023[DP]",
        "Stebbing[FAU] AND CT-P6[All Fields] AND Lancet Oncol[TA] AND 2017[DP]",
        "Pivot[FAU] AND TROIKA[All Fields] AND JAMA Oncol[TA] AND 2022[DP]",
        "Fasching[FAU] AND GeparOLA[All Fields] AND Ann Oncol[TA] AND 2021[DP]",
        "Martin[FAU] AND GENEVIEVE[All Fields] AND Eur J Cancer[TA] AND 2017:2019[DP]",
        "Hatschek[FAU] AND PREDIX HER2[All Fields] AND JAMA Oncol[TA] AND 2021[DP]",
        "Harbeck[FAU] AND WSG-ADAPT-TP[All Fields] AND J Clin Oncol[TA] AND 2017[DP]",
        "Nitz[FAU] AND WSG-ADAPT[All Fields] AND Ann Oncol[TA] AND 2017[DP]",
        "Gluz[FAU] AND WSG-ADAPT-TN[All Fields] AND J Clin Oncol[TA] AND 2018[DP]",
        "Gluz[FAU] AND WSG-ADAPT-TN[All Fields] AND Ann Oncol[TA] AND 2022[DP]",
        "Untch[FAU] AND PREPARE[All Fields] AND Ann Oncol[TA] AND 2011[DP]",
        "von Minckwitz[FAU] AND GeparDuo[All Fields] AND J Clin Oncol[TA] AND 2005[DP]",
        "Kaufmann[FAU] AND GeparDuo[All Fields] AND Ann Oncol[TA] AND 2010[DP]",
        "Gianni[FAU] AND ECTO[All Fields] AND J Clin Oncol[TA] AND 2009[DP]",
        "Gianni[FAU] AND NeoTRIP[All Fields] AND 2024:2026[DP]",
        "Gianni[FAU] AND NeoTRIP[All Fields] AND EFS[TIAB]",
        "Geyer[FAU] AND NSABP B-59[All Fields] OR GeparDouze[All Fields]",
        "Earl[FAU] AND Neo-tAnGo[All Fields] AND survival[TIAB] AND 2014:2024[DP]",
        "Buzdar[FAU] AND Z1041[All Fields] AND Lancet Oncol[TA] AND 2013[DP]",
        "Buzdar[FAU] AND Trastuzumab[TI] AND Neoadjuvant[TI] AND J Clin Oncol[TA] AND 2005[DP]",
        "Buzdar[FAU] AND Trastuzumab[TI] AND Clin Cancer Res[TA] AND 2007[DP]",
        "Chen[FAU] AND CamRelief[All Fields] AND JAMA[TA] AND 2024:2025[DP]",
        "Zhang[FAU] AND NeoCART[All Fields] AND 2020:2024[DP]",
        "Wu[FAU] AND PHEDRA[All Fields] AND Nat Med[TA] AND 2022[DP]",
        "Wu[FAU] AND PHEDRA[All Fields] AND 2024:2026[DP]",
        "Loi[FAU] AND CheckMate 7FL[All Fields] AND Nat Med[TA] AND 2025[DP]",
        "Eiermann[FAU] AND BCIRG[All Fields] AND neoadjuvant[TIAB]",
        "Pierga[FAU] AND REMAGUS 02[All Fields] AND 2010[DP]",
        "Sikov[FAU] AND CALGB 40603[All Fields] AND 2015:2023[DP]",
        "Untch[FAU] AND TECHNO[All Fields] AND J Clin Oncol[TA] AND 2011[DP]",
        "Smith[FAU] AND Aberdeen[All Fields] AND docetaxel[TI] AND J Clin Oncol[TA] AND 2002[DP]",
        "Heys[FAU] AND docetaxel[TI] AND neoadjuvant[TI] AND 2002[DP]",
        "Bear[FAU] AND NSABP B-27[All Fields] AND J Clin Oncol[TA] AND 2003[DP]",
        "Rastogi[FAU] AND NSABP B-27[All Fields] AND J Clin Oncol[TA] AND 2008[DP]",
        "Alba[FAU] AND GEICAM/2006-03[All Fields] AND Breast Cancer Res Treat[TA] AND 2012[DP]",
        "Martin[FAU] AND GEICAM[All Fields] AND carboplatin[TI] AND neoadjuvant[TI]",
        "von Minckwitz[FAU] AND GeparThird[All Fields] OR GeparTrio[All Fields] AND Lancet Oncol[TA] AND 2011[DP]",
        "Loibl[FAU] AND GeparSepto[All Fields] AND 2016:2024[DP]",
        "Jackisch[FAU] AND HannaH[All Fields] AND Lancet Oncol[TA] AND 2012[DP]",
        "Ismael[FAU] AND HannaH[All Fields] AND Lancet Oncol[TA] AND 2012[DP]",
        "Gupta[FAU] AND Carboplatin[TI] AND Triple-Negative[TI] AND neoadjuvant[TIAB] AND 2022:2026[DP]",
        "Vriens[FAU] AND INTENS[All Fields] AND Breast Cancer Res Treat[TA] AND 2013[DP]",
        "Cottu[FAU] AND NEOPAL[All Fields] AND Ann Oncol[TA] AND 2018[DP]",
        "Harbeck[FAU] AND WSG-TP-II[All Fields] AND J Clin Oncol[TA] AND 2023:2025[DP]",
        "gluz[FAU] AND WSG-TP-II[All Fields] AND 2023:2026[DP]",
        "Berruti[FAU] AND trial-level[TIAB] AND pathological complete response[TIAB] AND J Clin Oncol[TA] AND 2014[DP]",
        "Prowell[FAU] AND Pathological Complete Response[TI] AND N Engl J Med[TA] AND 2012[DP]",
        "Prowell[FAU] AND Accelerated Approval[TI] AND Neoadjuvant[TI] AND 2012:2016[DP]",
        "Amiri-Kordestani[FAU] AND Pertuzumab[TI] AND Clin Cancer Res[TA] AND 2014[DP]",
        "Shah[FAU] AND Pembrolizumab[TI] AND Early-Stage Triple-Negative[TI] AND Clin Cancer Res[TA] AND 2022[DP]",
        "Zardavas[FAU] AND neoadjuvant[TI] AND breast cancer[TI] AND 2015:2025[DP]",
        "Loibl[FAU] AND NeoALTTO[All Fields] AND 2012:2023[DP]",
        "Baselga[FAU] AND NeoALTTO[All Fields] AND Lancet[TA] AND 2012[DP]",
        "Untch[FAU] AND Lapatinib[TI] AND GeparQuinto[All Fields]",
        "von Minckwitz[FAU] AND GeparQuinto[All Fields] AND 2012[DP] AND bevacizumab[TIAB]",
        "Fumagalli[FAU] AND EORTC 10994[All Fields]",
        "Bonnefoi[FAU] AND EORTC 10994[All Fields] AND 2014[DP]",
        "Shao[FAU] AND FUSCC[All Fields] AND neoadjuvant[TI] AND randomized[TIAB] AND breast cancer[TI]",
        "Li[FAU] AND neoadjuvant[TI] AND breast cancer[TI] AND pathological complete response[TIAB] AND event-free survival[TIAB] AND hazard ratio[TIAB] AND 2020:2026[DP]",
        "Wang[FAU] AND neoadjuvant[TI] AND breast cancer[TI] AND pathological complete response[TIAB] AND event-free survival[TIAB] AND hazard ratio[TIAB] AND 2020:2026[DP]",
    ]
    pmids = set()
    for q in queries:
        try:
            ids = esearch(q, retmax=5)
            pmids.update(ids)
        except Exception as e:
            print(f"  [WARN] {q[:50]}: {e}")
        time.sleep(0.36)
    print(f"Found {len(pmids)} unique supplemental PMIDs")
    sorted_pmids = sorted(pmids, key=lambda x: int(x) if x.isdigit() else 0)
    root = ET.Element("PubmedArticleSet")
    for i in range(0, len(sorted_pmids), 80):
        batch = sorted_pmids[i:i + 80]
        r = req_get(
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi",
            {"db": "pubmed", "id": ",".join(batch), "retmode": "xml"},
        )
        sub = ET.fromstring(r.text)
        for art in sub.findall("PubmedArticle"):
            root.append(art)
        print(f"  fetched {i + len(batch)}/{len(sorted_pmids)}")
        time.sleep(0.4)
    out = RAW_DIR / "pubmed_supplemental_neoadj_rcts.xml"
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
