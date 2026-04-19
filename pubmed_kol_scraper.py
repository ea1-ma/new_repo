#!/usr/bin/env python3
"""
PubMed KOL Scraper – Immunotherapy Response & Toxicity in Cancer
Collects corresponding authors at clinical institutions for CRM outreach.
Filters out purely academic / basic-science affiliations.
"""

import argparse
import csv
import logging
import re
import sys
import time
from dataclasses import dataclass, field
from typing import Optional
from xml.etree import ElementTree as ET

import requests

# ─── Logging ──────────────────────────────────────────────────────────────────

logging.basicConfig(
    level=logging.INFO,
    format="%(asctime)s [%(levelname)s] %(message)s",
    handlers=[logging.StreamHandler(sys.stdout)],
)
log = logging.getLogger(__name__)

# ─── PubMed API endpoints ─────────────────────────────────────────────────────

ESEARCH_URL = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
EFETCH_URL  = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"

# ─── Search queries ───────────────────────────────────────────────────────────
# Two complementary queries: checkpoint inhibitors and cellular immunotherapy.
# Both are restricted to clinical publication types / real-world study designs
# to favour oncologists and clinical researchers over bench scientists.

QUERIES = [
    # 1 – Checkpoint inhibitors (PD-1/L1, CTLA-4, named agents)
    (
        '("immune checkpoint inhibitor"[tiab] OR "PD-1"[tiab] OR "PD-L1"[tiab]'
        ' OR "anti-PD-1"[tiab] OR "nivolumab"[tiab] OR "pembrolizumab"[tiab]'
        ' OR "atezolizumab"[tiab] OR "durvalumab"[tiab] OR "ipilimumab"[tiab]'
        ' OR "avelumab"[tiab] OR "cemiplimab"[tiab])'
        ' AND ("cancer"[tiab] OR "tumor"[tiab] OR "tumour"[tiab]'
        ' OR "neoplasm"[tiab] OR "melanoma"[tiab] OR "NSCLC"[tiab]'
        ' OR "lung cancer"[tiab] OR "renal cell carcinoma"[tiab])'
        ' AND ("immune-related adverse"[tiab] OR "irAE"[tiab]'
        ' OR "toxicity"[tiab] OR "treatment response"[tiab]'
        ' OR "overall survival"[tiab] OR "progression-free survival"[tiab]'
        ' OR "objective response"[tiab] OR "biomarker"[tiab])'
        ' AND ("clinical trial"[pt] OR "randomized controlled trial"[pt]'
        ' OR "observational study"[pt] OR "multicenter study"[pt]'
        ' OR "cohort"[tiab] OR "real-world"[tiab] OR "retrospective"[tiab]'
        ' OR "prospective"[tiab] OR "phase II"[tiab] OR "phase III"[tiab])'
    ),
    # 2 – Cellular immunotherapy (CAR-T, TIL, adoptive cell therapy)
    (
        '("CAR-T"[tiab] OR "CAR T-cell"[tiab] OR "chimeric antigen receptor"[tiab]'
        ' OR "adoptive cell therapy"[tiab] OR "tumor-infiltrating lymphocyte"[tiab]'
        ' OR "TIL therapy"[tiab] OR "bispecific"[tiab] OR "T-cell engager"[tiab])'
        ' AND ("cancer"[tiab] OR "tumor"[tiab] OR "neoplasm"[tiab]'
        ' OR "lymphoma"[tiab] OR "leukemia"[tiab] OR "myeloma"[tiab])'
        ' AND ("toxicity"[tiab] OR "cytokine release syndrome"[tiab]'
        ' OR "CRS"[tiab] OR "ICANS"[tiab] OR "response"[tiab]'
        ' OR "remission"[tiab] OR "overall survival"[tiab])'
        ' AND ("clinical trial"[pt] OR "randomized controlled trial"[pt]'
        ' OR "cohort"[tiab] OR "real-world"[tiab] OR "phase I"[tiab]'
        ' OR "phase II"[tiab] OR "phase III"[tiab])'
    ),
]

DATE_RANGE = "2020:2025[dp]"

# ─── Clinical / academic signal lists ────────────────────────────────────────

# Affiliation substrings that strongly indicate a clinical institution.
CLINICAL_SIGNALS = [
    "hospital", "medical center", "medical centre", "cancer center", "cancer centre",
    "cancer institute", "oncolog", "infirmary", "health system", "healthcare",
    "health care", "clinic", "memorial", "mayo clinic", "md anderson",
    "sloan kettering", "dana-farber", "johns hopkins", "university hospital",
    "academic medical", "national cancer", "veterans affairs", "va medical",
    "comprehensive cancer", "royal marsden", "gustave roussy", "christie nhs",
    "centre hospitalier", "hopital", "hôpital", "istituto", "instituto",
    "cancer research", "tumour centre", "tumor centre", "cancer unit",
    "cancer ward", "hematology", "haematology", "department of medicine",
    "division of oncology", "division of hematology", "dept. of oncology",
]

# Affiliation substrings that suggest purely basic / non-clinical research.
ACADEMIC_ONLY_SIGNALS = [
    "department of biochemistry", "dept. of biochemistry",
    "department of chemistry", "dept. of chemistry",
    "department of physics", "dept. of physics",
    "department of biology", "dept. of biology",
    "molecular biology laboratory", "cell biology laboratory",
    "basic research laboratory", "basic science",
    "department of mathematics", "computational biology",
]

# ─── Data model ───────────────────────────────────────────────────────────────

EMAIL_RE = re.compile(r"[a-zA-Z0-9._%+\-]+@[a-zA-Z0-9.\-]+\.[a-zA-Z]{2,}")
COUNTRY_RE = re.compile(
    r",\s*([A-Z][a-z]+(?: [A-Z][a-z]+)*)\s*\.?\s*$"
)


@dataclass
class KOL:
    """One unique corresponding author / KOL record."""
    last_name: str = ""
    first_name: str = ""
    email: str = ""
    affiliation: str = ""
    institution: str = ""
    country: str = ""
    city: str = ""
    clinical_score: int = 0
    paper_count: int = 0
    pmids: list = field(default_factory=list)
    journals: list = field(default_factory=list)
    sample_title: str = ""

    @property
    def full_name(self) -> str:
        return f"{self.first_name} {self.last_name}".strip()

    @property
    def dedup_key(self) -> str:
        """Prefer email; fall back to normalised name + first 40 chars of affiliation."""
        if self.email:
            return self.email.lower()
        return f"{self.last_name.lower()}|{self.first_name[:1].lower()}|{self.affiliation[:40].lower()}"

    def to_csv_row(self) -> dict:
        return {
            "full_name":      self.full_name,
            "last_name":      self.last_name,
            "first_name":     self.first_name,
            "email":          self.email,
            "affiliation":    self.affiliation,
            "institution":    self.institution,
            "city":           self.city,
            "country":        self.country,
            "clinical_score": self.clinical_score,
            "paper_count":    self.paper_count,
            "pmids":          "; ".join(self.pmids),
            "journals":       "; ".join(dict.fromkeys(self.journals)),  # dedup-preserving order
            "sample_title":   self.sample_title,
        }


CSV_FIELDS = [
    "full_name", "last_name", "first_name", "email",
    "affiliation", "institution", "city", "country",
    "clinical_score", "paper_count", "pmids", "journals", "sample_title",
]

# ─── API helpers ─────────────────────────────────────────────────────────────

def _get(url: str, params: dict, retries: int = 4) -> requests.Response:
    """GET with simple exponential-backoff retry."""
    delay = 2
    for attempt in range(retries):
        try:
            resp = requests.get(url, params=params, timeout=30)
            resp.raise_for_status()
            return resp
        except requests.RequestException as exc:
            if attempt == retries - 1:
                raise
            log.warning("Request failed (%s), retrying in %ds…", exc, delay)
            time.sleep(delay)
            delay *= 2
    raise RuntimeError("unreachable")


def search_pubmed(query: str, api_key: Optional[str], max_results: int) -> list[str]:
    """Return up to *max_results* PMIDs matching *query*."""
    params: dict = {
        "db":       "pubmed",
        "term":     f"({query}) AND {DATE_RANGE}",
        "retmax":   max_results,
        "retmode":  "json",
        "usehistory": "n",
    }
    if api_key:
        params["api_key"] = api_key

    data = _get(ESEARCH_URL, params).json()
    ids = data.get("esearchresult", {}).get("idlist", [])
    log.info("Query returned %d PMIDs", len(ids))
    return ids


def fetch_articles(pmids: list[str], api_key: Optional[str], batch_size: int = 200) -> ET.Element:
    """Fetch PubMed XML for a list of PMIDs, yields root elements batch-by-batch."""
    for i in range(0, len(pmids), batch_size):
        batch = pmids[i: i + batch_size]
        log.info("Fetching articles %d–%d …", i + 1, i + len(batch))
        params: dict = {
            "db":      "pubmed",
            "id":      ",".join(batch),
            "rettype": "xml",
            "retmode": "xml",
        }
        if api_key:
            params["api_key"] = api_key

        xml_text = _get(EFETCH_URL, params).text
        root = ET.fromstring(xml_text)
        yield root
        time.sleep(0.35)   # stay within 3 req/s (without API key)

# ─── Parsing helpers ──────────────────────────────────────────────────────────

def _text(el: Optional[ET.Element]) -> str:
    return (el.text or "").strip() if el is not None else ""


def _extract_emails(text: str) -> list[str]:
    return EMAIL_RE.findall(text)


def _score_affiliation(affil: str) -> int:
    """Return clinical score for an affiliation string."""
    lower = affil.lower()
    score = sum(1 for sig in CLINICAL_SIGNALS if sig in lower)
    score -= sum(2 for sig in ACADEMIC_ONLY_SIGNALS if sig in lower)
    return score


def _parse_institution(affil: str) -> str:
    """Best-effort: return the first comma-delimited segment as institution name."""
    if not affil:
        return ""
    # Strip trailing email
    clean = EMAIL_RE.sub("", affil).strip().rstrip(".")
    parts = [p.strip() for p in clean.split(",") if p.strip()]
    return parts[0] if parts else ""


def _parse_country(affil: str) -> str:
    """Return last non-email token as country (heuristic)."""
    clean = EMAIL_RE.sub("", affil).strip().rstrip(".")
    parts = [p.strip() for p in clean.split(",") if p.strip()]
    return parts[-1] if parts else ""


def _parse_city(affil: str) -> str:
    """Return second-to-last segment as city (very approximate)."""
    clean = EMAIL_RE.sub("", affil).strip().rstrip(".")
    parts = [p.strip() for p in clean.split(",") if p.strip()]
    return parts[-2] if len(parts) >= 2 else ""


def _best_affiliation(author_el: ET.Element) -> str:
    """Return the affiliation string most likely belonging to this author."""
    affil_els = author_el.findall(".//Affiliation")
    if affil_els:
        return " | ".join(_text(a) for a in affil_els if _text(a))
    return ""


def _author_from_element(author_el: ET.Element) -> tuple[str, str]:
    """Return (last_name, first_name)."""
    last  = _text(author_el.find("LastName"))
    first = _text(author_el.find("ForeName")) or _text(author_el.find("Initials"))
    return last, first


# ─── Article parsing ──────────────────────────────────────────────────────────

def parse_article(article_el: ET.Element) -> list[KOL]:
    """
    Extract candidate KOL records from one <PubmedArticle> element.
    Strategy:
      1. Any author whose affiliation contains an email → corresponding author candidate.
      2. If no emails anywhere, fall back to the last author (convention).
    Returns an empty list if the article appears purely academic/basic-science.
    """
    medline = article_el.find(".//MedlineCitation")
    if medline is None:
        return []

    pmid  = _text(medline.find("PMID"))
    title = _text(article_el.find(".//ArticleTitle"))
    journal = _text(article_el.find(".//Journal/Title")) or _text(
        article_el.find(".//Journal/ISOAbbreviation")
    )
    year = (
        _text(article_el.find(".//PubDate/Year"))
        or _text(article_el.find(".//PubDate/MedlineDate"))[:4]
    )

    authors = article_el.findall(".//AuthorList/Author[@ValidYN='Y']")
    if not authors:
        return []

    # Collect (author_el, affil_string, emails_in_affil)
    enriched = []
    for auth in authors:
        affil = _best_affiliation(auth)
        emails = _extract_emails(affil)
        enriched.append((auth, affil, emails))

    # Prefer authors with emails; fall back to last author
    candidates = [(auth, affil, emails) for auth, affil, emails in enriched if emails]
    if not candidates:
        # Use last author as fallback (no email available)
        last_auth, last_affil, _ = enriched[-1]
        candidates = [(last_auth, last_affil, [])]

    results = []
    for auth_el, affil, emails in candidates:
        last, first = _author_from_element(auth_el)
        if not last:
            continue

        score = _score_affiliation(affil)
        # Skip clearly non-clinical records
        if score < 0:
            continue

        kol = KOL(
            last_name=last,
            first_name=first,
            email=emails[0] if emails else "",
            affiliation=affil,
            institution=_parse_institution(affil),
            country=_parse_country(affil),
            city=_parse_city(affil),
            clinical_score=score,
            paper_count=1,
            pmids=[pmid],
            journals=[journal],
            sample_title=title,
        )
        results.append(kol)

    return results


# ─── Deduplication ───────────────────────────────────────────────────────────

def deduplicate(kols: list[KOL]) -> list[KOL]:
    """Merge records with the same dedup key (email or name+affil)."""
    seen: dict[str, KOL] = {}
    for kol in kols:
        key = kol.dedup_key
        if key in seen:
            existing = seen[key]
            existing.paper_count += 1
            existing.pmids.extend(kol.pmids)
            existing.journals.extend(kol.journals)
            # Upgrade email if missing
            if not existing.email and kol.email:
                existing.email = kol.email
            # Keep highest clinical score affiliation
            if kol.clinical_score > existing.clinical_score:
                existing.affiliation  = kol.affiliation
                existing.institution  = kol.institution
                existing.country      = kol.country
                existing.city         = kol.city
                existing.clinical_score = kol.clinical_score
        else:
            seen[key] = kol
    return list(seen.values())


# ─── Output ───────────────────────────────────────────────────────────────────

def write_csv(kols: list[KOL], path: str) -> None:
    with open(path, "w", newline="", encoding="utf-8") as fh:
        writer = csv.DictWriter(fh, fieldnames=CSV_FIELDS)
        writer.writeheader()
        for kol in kols:
            writer.writerow(kol.to_csv_row())
    log.info("Wrote %d KOL records to %s", len(kols), path)


# ─── Main ─────────────────────────────────────────────────────────────────────

def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(
        description="Scrape PubMed for immunotherapy KOLs and export to CSV."
    )
    p.add_argument(
        "-o", "--output",
        default="kol_list.csv",
        help="Output CSV file path (default: kol_list.csv)",
    )
    p.add_argument(
        "--max-results",
        type=int,
        default=500,
        help="Max PMIDs to retrieve per search query (default: 500)",
    )
    p.add_argument(
        "--min-score",
        type=int,
        default=1,
        help="Minimum clinical score to include a KOL (default: 1)",
    )
    p.add_argument(
        "--api-key",
        default=None,
        help="NCBI API key (optional – raises rate limit from 3 to 10 req/s)",
    )
    p.add_argument(
        "--email-only",
        action="store_true",
        help="Only output KOLs for whom an email was found",
    )
    p.add_argument(
        "--batch-size",
        type=int,
        default=200,
        help="Number of PMIDs to fetch per API call (default: 200)",
    )
    return p.parse_args()


def main() -> None:
    args = parse_args()

    all_pmids: set[str] = set()
    for idx, query in enumerate(QUERIES, 1):
        log.info("Running search query %d / %d …", idx, len(QUERIES))
        pmids = search_pubmed(query, args.api_key, args.max_results)
        all_pmids.update(pmids)
        time.sleep(0.35)

    log.info("Total unique PMIDs across all queries: %d", len(all_pmids))

    all_kols: list[KOL] = []
    pmid_list = sorted(all_pmids)

    for root in fetch_articles(pmid_list, args.api_key, args.batch_size):
        for article_el in root.findall("PubmedArticle"):
            kols = parse_article(article_el)
            all_kols.extend(kols)

    log.info("Extracted %d raw KOL entries, deduplicating…", len(all_kols))
    unique_kols = deduplicate(all_kols)

    # Apply filters
    if args.email_only:
        unique_kols = [k for k in unique_kols if k.email]
    unique_kols = [k for k in unique_kols if k.clinical_score >= args.min_score]

    # Sort: most papers first, then by clinical score
    unique_kols.sort(key=lambda k: (-k.paper_count, -k.clinical_score))

    log.info(
        "After filtering: %d KOLs  (%d with email)",
        len(unique_kols),
        sum(1 for k in unique_kols if k.email),
    )

    write_csv(unique_kols, args.output)
    log.info("Done. Open %s in Excel / import into your CRM.", args.output)


if __name__ == "__main__":
    main()
