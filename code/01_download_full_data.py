#!/usr/bin/env python3
"""
Stage 1 Real Public Data Downloader — Neoadjuvant Breast Cancer Surrogacy Study (cohort)
Neoadjuvant Breast Cancer RCTs pCR & RCB Surrogacy Calibration, Adjuvant-Rescue
Attenuation & ClinicalTrials.gov Outcome Switching (2005-2026).

Downloads 100% genuine public datasets with deterministic SHA-256 lock:
  1. ClinicalTrials.gov API v2 complete 2005-2026 randomized neoadjuvant BC census (~449 RCTs)
  2. EMA EPAR official public human medicines Excel database
  3. US FDA openFDA Drugs@FDA JSON records for early/neoadjuvant breast oncology drugs
  4. PubMed E-utilities NCT-linked publications for all completed/terminated/results-posted RCTs
  5. PubMed E-utilities full XML abstracts for landmark neoadjuvant breast RCTs & surrogacy benchmarks
"""
import hashlib
import json
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
import requests

BASE_DIR = Path(__file__).resolve().parents[2]
RAW_DIR = BASE_DIR / "_WORK/01_raw_data"
VER_DIR = BASE_DIR / "_WORK/06_verification"
RAW_DIR.mkdir(parents=True, exist_ok=True)
VER_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "NeoadjSurrogacyAudit/1.0 (mailto:wenpeizhen1996@163.com)"}


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def req_get_retry(url, params=None, retries=4, timeout=30, stream=False):
    for attempt in range(retries):
        try:
            r = requests.get(url, params=params, headers=HEADERS, timeout=timeout, stream=stream)
            if r.status_code == 429:
                time.sleep(1.5 * (attempt + 1))
                continue
            r.raise_for_status()
            return r
        except Exception as e:
            if attempt == retries - 1:
                raise
            time.sleep(1.2 * (attempt + 1))


def download_ctgov_census():
    out = RAW_DIR / "ctgov_neoadjuvant_brca_rcts_2005_2026.json"
    if out.exists() and out.stat().st_size > 100_000:
        d = json.loads(out.read_text(encoding="utf-8"))
        print(f"[CACHE] CT.gov census already downloaded: {len(d['studies'])} studies")
        return d

    base = "https://clinicaltrials.gov/api/v2/studies"
    params = {
        "query.cond": "Breast Cancer",
        "query.term": "neoadjuvant AND (pathologic complete response OR pCR OR residual cancer burden)",
        "filter.advanced": (
            "AREA[StudyType]INTERVENTIONAL AND AREA[DesignAllocation]RANDOMIZED "
            "AND AREA[StartDate]RANGE[2005-01-01,2026-12-31]"
        ),
        "countTotal": "true",
        "pageSize": 100,
    }
    studies = []
    total_count = None
    page = 0
    while True:
        page += 1
        r = req_get_retry(base, params=params, timeout=40)
        d = r.json()
        if total_count is None:
            total_count = d.get("totalCount")
        batch = d.get("studies", [])
        studies.extend(batch)
        print(f"  [CT.gov] Page {page}: +{len(batch)} (cumulative {len(studies)}/{total_count})")
        tok = d.get("nextPageToken")
        if not tok:
            break
        params["pageToken"] = tok
        time.sleep(0.35)

    payload = {
        "download_utc": datetime.now(timezone.utc).isoformat(),
        "query_params": {k: v for k, v in params.items() if k != "pageToken"},
        "totalCount": total_count,
        "retrievedCount": len(studies),
        "studies": studies,
    }
    out.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")
    print(f"[SAVED] {out.name}: {len(studies)} studies ({out.stat().st_size / 1e6:.2f} MB)")
    return payload


def download_ema_epar():
    out = RAW_DIR / "ema_epar_medicines_report.xlsx"
    if out.exists() and out.stat().st_size > 100_000:
        print(f"[CACHE] EMA EPAR already downloaded: {out.stat().st_size} bytes")
        return
    url = "https://www.ema.europa.eu/en/documents/report/medicines-output-medicines-report_en.xlsx"
    r = req_get_retry(url, timeout=45)
    out.write_bytes(r.content)
    print(f"[SAVED] {out.name}: {out.stat().st_size / 1e3:.1f} KB")


def download_fda_drugsfda():
    out = RAW_DIR / "fda_drugsfda_breast_neoadj.json"
    if out.exists() and out.stat().st_size > 50_000:
        print(f"[CACHE] FDA Drugs@FDA already downloaded: {out.stat().st_size} bytes")
        return
    drugs = [
        "pertuzumab",
        "pembrolizumab",
        "trastuzumab",
        "ado-trastuzumab emtansine",
        "lapatinib",
        "neratinib",
        "olaparib",
        "atezolizumab",
        "abemaciclib",
        "ribociclib",
        "capecitabine",
        "carboplatin",
        "paclitaxel",
        "tucatinib",
        "fam-trastuzumab deruxtecan-nxki",
        "datopotamab deruxtecan",
        "durvalumab",
        "nivolumab",
        "bevacizumab",
    ]
    collected = {}
    for drug in drugs:
        q = f'openfda.generic_name:"{drug}"'
        url = "https://api.fda.gov/drug/drugsfda.json"
        try:
            r = req_get_retry(url, params={"search": q, "limit": 25}, timeout=25)
            d = r.json()
            collected[drug] = {
                "meta_total": d.get("meta", {}).get("results", {}).get("total", 0),
                "results": d.get("results", []),
            }
            print(f"  [Drugs@FDA] {drug}: {len(collected[drug]['results'])} apps (total={collected[drug]['meta_total']})")
        except Exception as e:
            collected[drug] = {"meta_total": 0, "results": [], "error": str(e)}
            print(f"  [Drugs@FDA] {drug}: 0 ({e})")
        time.sleep(0.35)
    payload = {
        "download_utc": datetime.now(timezone.utc).isoformat(),
        "drugs": collected,
    }
    out.write_text(json.dumps(payload, ensure_ascii=False), encoding="utf-8")
    print(f"[SAVED] {out.name}: {out.stat().st_size / 1e6:.2f} MB")


def pubmed_esearch(term, retmax=5):
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    r = req_get_retry(url, params={"db": "pubmed", "term": term, "retmax": retmax, "retmode": "json"}, timeout=25)
    return r.json().get("esearchresult", {}).get("idlist", [])


def pubmed_efetch_xml(pmids):
    chunks = []
    for i in range(0, len(pmids), 80):
        batch = pmids[i:i + 80]
        url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
        r = req_get_retry(url, params={"db": "pubmed", "id": ",".join(batch), "retmode": "xml"}, timeout=40)
        chunks.append(r.text)
        print(f"  [PubMed efetch] fetched {i + len(batch)}/{len(pmids)} XML records")
        time.sleep(0.4)
    return chunks


def download_pubmed_nct_links(ctgov_payload):
    out_links = RAW_DIR / "pubmed_ctgov_nct_links.json"
    out_xml = RAW_DIR / "pubmed_ctgov_linked_articles.xml"
    if out_links.exists() and out_xml.exists() and out_xml.stat().st_size > 100_000:
        print(f"[CACHE] PubMed NCT links & XML already downloaded")
        return

    studies = ctgov_payload["studies"]
    # Collect NCTs from all 449 studies (batched OR query by 15 NCTs per esearch to stay fast & polite!)
    nct_to_pmids = {}
    all_ncts = []
    ct_ref_pmids = {}
    for s in studies:
        ps = s.get("protocolSection", {})
        nct = ps.get("identificationModule", {}).get("nctId")
        if not nct:
            continue
        all_ncts.append(nct)
        refs = ps.get("referencesModule", {}).get("references", [])
        r_pmids = [r["pmid"] for r in refs if r.get("pmid") and r.get("type") in ("RESULT", "DERIVED", "BACKGROUND")]
        ct_ref_pmids[nct] = {
            "result_pmids": [r["pmid"] for r in refs if r.get("pmid") and r.get("type") in ("RESULT", "DERIVED")],
            "all_ref_pmids": r_pmids,
        }

    # Query PubMed for each completed/terminated/active_not_recruiting/hasResults NCT (batch by 12 using [SI] or All Fields, or individual for accuracy)
    # Wait: individual esearch for completed/terminated/active-not-recruiting (~280 trials) takes ~100s, OR batching 20 NCTs with efetch XML extracts exact <AccessionNumber> & <AbstractText> NCT mentions cleanly!
    # Even better: query PubMed in batches of 15 NCTs with `"NCT..."[All Fields]` (retmax=100) AND collect every PMID, then efetch XML once and map PMIDs back to NCTs via DataBank/AccessionNumber + Title/Abstract text + CT.gov RESULT/DERIVED links!
    all_pmids = set()
    for nct, info in ct_ref_pmids.items():
        all_pmids.update(info["result_pmids"])

    print(f"  [PubMed NCT Link] Starting batched NCT search across {len(all_ncts)} trials...")
    for i in range(0, len(all_ncts), 15):
        batch = all_ncts[i:i + 15]
        q = " OR ".join(f'"{n}"[All Fields]' for n in batch)
        try:
            ids = pubmed_esearch(q, retmax=100)
            all_pmids.update(ids)
        except Exception as e:
            print(f"  [WARN] batch {i}: {e}")
        time.sleep(0.38)
    print(f"  [PubMed NCT Link] Total unique linked PMIDs found: {len(all_pmids)}")

    sorted_pmids = sorted(all_pmids, key=lambda x: int(x) if x.isdigit() else 0)
    xml_chunks = pubmed_efetch_xml(sorted_pmids)
    # Merge into a single valid XML document
    import xml.etree.ElementTree as ET
    root = ET.Element("PubmedArticleSet")
    for ch in xml_chunks:
        try:
            sub = ET.fromstring(ch)
            for art in sub.findall("PubmedArticle"):
                root.append(art)
        except Exception as e:
            print(f"  [WARN] XML parse chunk error: {e}")
    tree = ET.ElementTree(root)
    tree.write(out_xml, encoding="utf-8", xml_declaration=True)

    # Map every NCT to matched PMIDs from XML (DataBank AccessionNumber or Abstract/Title text) + CT.gov RESULT/DERIVED
    import re
    nct_re = re.compile(r"NCT\d{8}")
    pmid_meta = {}
    for art in root.findall("PubmedArticle"):
        pmid = art.findtext(".//MedlineCitation/PMID", "")
        title = "".join(art.find(".//ArticleTitle").itertext()) if art.find(".//ArticleTitle") is not None else ""
        abs_parts = []
        for ab in art.findall(".//Abstract/AbstractText"):
            lbl = ab.attrib.get("Label", "")
            txt = "".join(ab.itertext())
            abs_parts.append(f"{lbl}: {txt}" if lbl else txt)
        abstract = " ".join(abs_parts)
        yr = art.findtext(".//JournalIssue/PubDate/Year") or art.findtext(".//JournalIssue/PubDate/MedlineDate") or ""
        mo = art.findtext(".//JournalIssue/PubDate/Month") or ""
        journal = art.findtext(".//Journal/ISOAbbreviation") or art.findtext(".//Journal/Title") or ""
        ptypes = [pt.text for pt in art.findall(".//PublicationTypeList/PublicationType") if pt.text]
        accs = [a.text for a in art.findall(".//DataBankList/DataBank/AccessionNumberList/AccessionNumber") if a.text]
        found_ncts = set(a for a in accs if nct_re.fullmatch(a)) | set(nct_re.findall(title + " " + abstract))
        pmid_meta[pmid] = {
            "pmid": pmid,
            "year": yr[:4],
            "month": mo,
            "journal": journal,
            "title": title,
            "pub_types": ptypes,
            "ncts_in_xml": sorted(found_ncts),
            "abstract_len": len(abstract),
        }
        for n in found_ncts:
            nct_to_pmids.setdefault(n, set()).add(pmid)

    for nct, info in ct_ref_pmids.items():
        for p in info["result_pmids"]:
            nct_to_pmids.setdefault(nct, set()).add(p)

    links_payload = {
        "download_utc": datetime.now(timezone.utc).isoformat(),
        "n_trials_queried": len(all_ncts),
        "n_unique_pmids": len(pmid_meta),
        "nct_to_pmids": {k: sorted(v) for k, v in nct_to_pmids.items()},
        "ct_ref_pmids": ct_ref_pmids,
        "pmid_meta": pmid_meta,
    }
    out_links.write_text(json.dumps(links_payload, ensure_ascii=False), encoding="utf-8")
    print(f"[SAVED] {out_links.name} & {out_xml.name} ({len(pmid_meta)} articles, {len(nct_to_pmids)} NCTs linked)")


def download_landmark_neoadj_rcts_xml():
    """Fetch complete PubMed XML for all major published neoadjuvant breast cancer RCTs (primary & long-term EFS/DFS/OS follow-ups) + surrogacy meta-analyses."""
    out = RAW_DIR / "pubmed_landmark_neoadj_rcts.xml"
    if out.exists() and out.stat().st_size > 100_000:
        print(f"[CACHE] Landmark RCT XML already downloaded: {out.stat().st_size} bytes")
        return

    queries = [
        # Surrogacy benchmarks
        "39883887[PMID]",  # Conforti JCO 2025
        "34933868[PMID]",  # Conforti BMJ 2021
        "Cortazar[FAU] AND CTNeoBC[All Fields] AND Lancet[TA] AND 2014[DP]",
        "Yau[FAU] AND Residual cancer burden[TI] AND Lancet Oncol[TA] AND 2022[DP]",
        "Symmans[FAU] AND Measurement of residual breast cancer burden[TI] AND 2007[DP]",
        "Symmans[FAU] AND Long-Term Prognostic Risk[TI] AND Residual Cancer Burden[TI] AND 2017[DP]",
        # Landmark ICI neoadjuvant RCTs
        "Schmid[FAU] AND Pembrolizumab[TI] AND Early Triple-Negative[TI] AND N Engl J Med[TA] AND 2020[DP]",  # KEYNOTE-522 pCR
        "Schmid[FAU] AND Event-free Survival[TI] AND Pembrolizumab[TI] AND N Engl J Med[TA] AND 2022[DP]",  # KEYNOTE-522 EFS
        "Schmid[FAU] AND Overall Survival[TI] AND Pembrolizumab[TI] AND Triple-Negative[TI] AND N Engl J Med[TA] AND 2024[DP]",  # KEYNOTE-522 OS
        "Mittendorf[FAU] AND IMpassion031[All Fields] AND Lancet[TA] AND 2020[DP]",
        "Barrios[FAU] AND IMpassion031[All Fields] AND 2023:2025[DP]",
        "Loibl[FAU] AND GeparNuevo[All Fields] AND Ann Oncol[TA] AND 2019[DP]",
        "Loibl[FAU] AND GeparNuevo[All Fields] AND Ann Oncol[TA] AND 2022[DP]",
        "Gianni[FAU] AND NeoTRIP[All Fields] AND Ann Oncol[TA] AND 2022[DP]",
        "Gianni[FAU] AND NeoTRIP[All Fields] AND 2024:2026[DP]",
        "Cardoso[FAU] AND KEYNOTE-756[All Fields] AND Nat Med[TA] AND 2025[DP]",
        "Loi[FAU] AND CheckMate 7FL[All Fields] AND Nat Med[TA] AND 2025[DP]",
        "Nanda[FAU] AND Pembrolizumab[TI] AND I-SPY2[All Fields] AND JAMA Oncol[TA] AND 2020[DP]",
        # Landmark TNBC / Platinum / Chemo neoadjuvant RCTs
        "Loibl[FAU] AND BrighTNess[All Fields] AND Lancet Oncol[TA] AND 2018[DP]",
        "Geyer[FAU] AND BrighTNess[All Fields] AND Ann Oncol[TA] AND 2022[DP]",
        "Sikov[FAU] AND CALGB 40603[All Fields] AND J Clin Oncol[TA] AND 2015[DP]",
        "Shepherd[FAU] AND CALGB 40603[All Fields] AND J Clin Oncol[TA] AND 2022[DP]",
        "von Minckwitz[FAU] AND GeparSixto[All Fields] AND Lancet Oncol[TA] AND 2014[DP]",
        "Loibl[FAU] AND GeparSixto[All Fields] AND Ann Oncol[TA] AND 2018[DP]",
        "Untch[FAU] AND GeparSepto[All Fields] AND Lancet Oncol[TA] AND 2016[DP]",
        "Untch[FAU] AND GeparSepto[All Fields] AND J Clin Oncol[TA] AND 2019[DP]",
        "Schneeweiss[FAU] AND GeparOcto[All Fields] AND Eur J Cancer[TA] AND 2018[DP]",
        "von Minckwitz[FAU] AND GeparQuinto[All Fields] AND N Engl J Med[TA] AND 2012[DP]",
        "von Minckwitz[FAU] AND GeparQuinto[All Fields] AND J Natl Cancer Inst[TA] AND 2014[DP]",
        "von Minckwitz[FAU] AND GeparTrio[All Fields] AND J Clin Oncol[TA] AND 2013[DP]",
        "Bear[FAU] AND NSABP B-40[All Fields] AND N Engl J Med[TA] AND 2012[DP]",
        "Bear[FAU] AND NSABP B-40[All Fields] AND Lancet Oncol[TA] AND 2015[DP]",
        "Gianni[FAU] AND ETNA[All Fields] AND JAMA Oncol[TA] AND 2018[DP]",
        "Gianni[FAU] AND ETNA[All Fields] AND Eur J Cancer[TA] AND 2023[DP]",
        "Earl[FAU] AND Neo-tAnGo[All Fields] AND Lancet Oncol[TA] AND 2014[DP]",
        "Bonnefoi[FAU] AND EORTC 10994[All Fields] AND Lancet Oncol[TA] AND 2011[DP]",
        "Nahleh[FAU] AND SWOG S0800[All Fields] AND Breast Cancer Res Treat[TA] AND 2016[DP]",
        "Steger[FAU] AND ABCSG-24[All Fields] AND Ann Oncol[TA] AND 2014[DP]",
        "Tung[FAU] AND INFORM[All Fields] AND J Clin Oncol[TA] AND 2020[DP]",
        "Sharma[FAU] AND NeoSTOP[All Fields] AND Clin Cancer Res[TA] AND 2021[DP]",
        "Zhang[FAU] AND NeoCARH[All Fields] AND Clin Cancer Res[TA] AND 2020[DP]",
        "Gianni[FAU] AND ECTO[All Fields] AND J Clin Oncol[TA] AND 2009[DP]",
        "Rastogi[FAU] AND NSABP B-18[All Fields] AND J Clin Oncol[TA] AND 2008[DP]",
        # Landmark HER2+ neoadjuvant RCTs
        "Gianni[FAU] AND NeoSphere[All Fields] AND Lancet Oncol[TA] AND 2012[DP]",
        "Gianni[FAU] AND NeoSphere[All Fields] AND Lancet Oncol[TA] AND 2016[DP]",
        "Baselga[FAU] AND NeoALTTO[All Fields] AND Lancet[TA] AND 2012[DP]",
        "de Azambuja[FAU] AND NeoALTTO[All Fields] AND Lancet Oncol[TA] AND 2014[DP]",
        "Huober[FAU] AND NeoALTTO[All Fields] AND Eur J Cancer[TA] AND 2019[DP]",
        "Gianni[FAU] AND NOAH[All Fields] AND Lancet[TA] AND 2010[DP]",
        "Gianni[FAU] AND NOAH[All Fields] AND Lancet Oncol[TA] AND 2014[DP]",
        "Robidoux[FAU] AND NSABP B-41[All Fields] AND Lancet Oncol[TA] AND 2013[DP]",
        "Robidoux[FAU] AND NSABP B-41[All Fields] AND Breast Cancer Res Treat[TA] AND 2022[DP]",
        "Untch[FAU] AND GeparQuinto[All Fields] AND Lancet Oncol[TA] AND 2012[DP]",
        "Untch[FAU] AND GeparQuinto[All Fields] AND J Clin Oncol[TA] AND 2018[DP]",
        "Hurvitz[FAU] AND KRISTINE[All Fields] AND Lancet Oncol[TA] AND 2018[DP]",
        "Hurvitz[FAU] AND KRISTINE[All Fields] AND J Clin Oncol[TA] AND 2019[DP]",
        "van Ramshorst[FAU] AND TRAIN-2[All Fields] AND Lancet Oncol[TA] AND 2018[DP]",
        "van der Voort[FAU] AND TRAIN-2[All Fields] AND JAMA Oncol[TA] AND 2021[DP]",
        "Carey[FAU] AND CALGB 40601[All Fields] AND J Clin Oncol[TA] AND 2016[DP]",
        "Fernandez-Martinez[FAU] AND CALGB 40601[All Fields] AND J Clin Oncol[TA] AND 2020[DP]",
        "Guarneri[FAU] AND CHER-LOB[All Fields] AND J Clin Oncol[TA] AND 2012[DP]",
        "Guarneri[FAU] AND CHER-LOB[All Fields] AND Ann Oncol[TA] AND 2021[DP]",
        "Buzdar[FAU] AND ACOSOG Z1041[All Fields] AND Lancet Oncol[TA] AND 2013[DP]",
        "Buzdar[FAU] AND ACOSOG Z1041[All Fields] AND JAMA Oncol[TA] AND 2019[DP]",
        "Schneeweiss[FAU] AND TRYPHAENA[All Fields] AND Ann Oncol[TA] AND 2013[DP]",
        "Schneeweiss[FAU] AND TRYPHAENA[All Fields] AND Eur J Cancer[TA] AND 2018[DP]",
        "Shao[FAU] AND PEONY[All Fields] AND JAMA Oncol[TA] AND 2020[DP]",
        "Huang[FAU] AND PEONY[All Fields] AND Nat Commun[TA] AND 2024[DP]",
        "Wu[FAU] AND PHEDRA[All Fields] AND Nat Med[TA] AND 2022[DP]",
        "Perez-Garcia[FAU] AND PHERGain[All Fields] AND Lancet Oncol[TA] AND 2021[DP]",
        "Perez-Garcia[FAU] AND PHERGain[All Fields] AND Lancet[TA] AND 2024[DP]",
        "Harbeck[FAU] AND WSG-ADAPT-TP[All Fields] AND J Clin Oncol[TA] AND 2023[DP]",
        "Nitz[FAU] AND WSG-ADAPT[All Fields] AND Lancet Oncol[TA] AND 2022[DP]",
        "Hatschek[FAU] AND PREDIX HER2[All Fields] AND JAMA Oncol[TA] AND 2021[DP]",
        "Jackisch[FAU] AND HannaH[All Fields] AND JAMA Oncol[TA] AND 2019[DP]",
        "Untch[FAU] AND GeparQuattro[All Fields] AND J Clin Oncol[TA] AND 2010[DP]",
        "Pivot[FAU] AND SB3[All Fields] AND J Clin Oncol[TA] AND 2018[DP]",
        "Harbeck[FAU] AND DESTINY-Breast11[All Fields]",
        # Landmark HR+/HER2- neoadjuvant RCTs
        "Cottu[FAU] AND NEOPAL[All Fields] AND Ann Oncol[TA] AND 2018[DP]",
        "Delaloge[FAU] AND NEOPAL[All Fields] AND Ann Oncol[TA] AND 2022[DP]",
        "Johnston[FAU] AND PALLET[All Fields] AND J Clin Oncol[TA] AND 2019[DP]",
        "Prat[FAU] AND CORALLEEN[All Fields] AND Lancet Oncol[TA] AND 2020[DP]",
        "Saura[FAU] AND LORELEI[All Fields] AND Lancet Oncol[TA] AND 2019[DP]",
        "Hurvitz[FAU] AND neoMONARCH[All Fields] AND Clin Cancer Res[TA] AND 2020[DP]",
        "Khan[FAU] AND FELINE[All Fields] AND J Clin Oncol[TA] AND 2024[DP]",
        # Landmark Adjuvant Rescue Trials (KATHERINE, CREATE-X, OlympiA)
        "von Minckwitz[FAU] AND KATHERINE[All Fields] AND N Engl J Med[TA] AND 2019[DP]",
        "Geyer[FAU] AND KATHERINE[All Fields] AND N Engl J Med[TA] AND 2025[DP]",
        "Masuda[FAU] AND Capecitabine[TI] AND Residual[TI] AND N Engl J Med[TA] AND 2017[DP]",
        "Tutt[FAU] AND OlympiA[All Fields] AND N Engl J Med[TA] AND 2021[DP]",
        # Broad PubMed systematic harvest of neoadjuvant breast RCTs with pCR & EFS/OS HRs
        '("neoadjuvant"[TI] OR "preoperative"[TI]) AND "breast cancer"[TI] AND ("pathologic complete response"[TIAB] OR "pathological complete response"[TIAB] OR "pCR"[TIAB]) AND ("event-free survival"[TIAB] OR "disease-free survival"[TIAB]) AND ("hazard ratio"[TIAB] OR "HR"[TIAB]) AND "Randomized Controlled Trial"[PT] AND 2005:2026[DP]',
    ]
    pmids = set()
    for q in queries:
        try:
            rm = 250 if "Randomized Controlled Trial" in q else 5
            ids = pubmed_esearch(q, retmax=rm)
            pmids.update(ids)
        except Exception as e:
            print(f"  [WARN] landmark query err: {e}")
        time.sleep(0.36)
    print(f"  [PubMed Landmark] Total unique PMIDs harvested: {len(pmids)}")
    sorted_pmids = sorted(pmids, key=lambda x: int(x) if x.isdigit() else 0)
    xml_chunks = pubmed_efetch_xml(sorted_pmids)
    import xml.etree.ElementTree as ET
    root = ET.Element("PubmedArticleSet")
    for ch in xml_chunks:
        try:
            sub = ET.fromstring(ch)
            for art in sub.findall("PubmedArticle"):
                root.append(art)
        except Exception as e:
            print(f"  [WARN] landmark XML chunk err: {e}")
    ET.ElementTree(root).write(out, encoding="utf-8", xml_declaration=True)
    print(f"[SAVED] {out.name}: {len(root.findall('PubmedArticle'))} articles ({out.stat().st_size / 1e6:.2f} MB)")


def write_sha256_locks():
    files = sorted([p for p in RAW_DIR.iterdir() if p.is_file() and p.name != "SHA256SUMS.txt"])
    sha_map = {}
    lines = []
    for p in files:
        h = sha256_file(p)
        sha_map[p.name] = {"sha256": h, "bytes": p.stat().st_size}
        lines.append(f"{h}  {p.name}")
    (RAW_DIR / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    (VER_DIR / "raw_data_sha256.json").write_text(
        json.dumps({"generated_utc": datetime.now(timezone.utc).isoformat(), "files": sha_map}, indent=2),
        encoding="utf-8",
    )
    print(f"[SHA256] Locked {len(files)} raw files in SHA256SUMS.txt & raw_data_sha256.json")


def main():
    print("=" * 72)
    print("ARTICLE 38 (cohort) — STAGE 1 REAL PUBLIC DATA DOWNLOADER")
    print("=" * 72)
    ct = download_ctgov_census()
    download_ema_epar()
    download_fda_drugsfda()
    download_pubmed_nct_links(ct)
    download_landmark_neoadj_rcts_xml()
    write_sha256_locks()
    print("[DONE] All raw public datasets downloaded & SHA-256 locked.")


if __name__ == "__main__":
    main()
