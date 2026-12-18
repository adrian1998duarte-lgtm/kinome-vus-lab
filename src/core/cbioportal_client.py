"""Live & SQLite-cached cBioPortal Somatic Tumor Recurrence Client (Public Open Cancer Data).

Queries real patient tumor mutations across MSK-IMPACT Clinical Sequencing Cohort (10,000+ tumors)
via the official cBioPortal REST API (https://www.cbioportal.org/api).
"""

from __future__ import annotations

from collections import Counter
import threading
from pathlib import Path
from typing import Any

import requests

from src.core.cache_db import cache_get, cache_set

HEADERS = {"User-Agent": "KinomeVUSWeb-cBioPortal/1.1", "Accept": "application/json"}
STUDY_PROFILE = "msk_impact_2017_mutations"
SAMPLE_LIST = "msk_impact_2017_all"
CACHE_TTL_SEC = 7 * 24 * 3600  # 7 days
_GENE_LOCKS: dict[str, threading.Lock] = {}
_LOCKS_GUARD = threading.Lock()


def _gene_lock(gene: str) -> threading.Lock:
    with _LOCKS_GUARD:
        lk = _GENE_LOCKS.get(gene)
        if lk is None:
            lk = threading.Lock()
            _GENE_LOCKS[gene] = lk
        return lk


def _fetch_gene_somatic_counts(gene: str, db_path: Path) -> dict[str, Any]:
    g = gene.strip().upper()
    cached = cache_get(db_path, "cbioportal_msk_gene", g, max_age_seconds=CACHE_TTL_SEC)
    if cached is not None:
        return cached

    with _gene_lock(g):
        cached = cache_get(db_path, "cbioportal_msk_gene", g, max_age_seconds=CACHE_TTL_SEC)
        if cached is not None:
            return cached
        return _fetch_gene_somatic_counts_uncached(g, db_path)


def _fetch_gene_somatic_counts_uncached(g: str, db_path: Path) -> dict[str, Any]:

    out: dict[str, Any] = {
        "gene": g,
        "study": "MSK-IMPACT Clinical Cohort (10,945 tumors)",
        "entrez_id": None,
        "gene_total_mutations": 0,
        "variant_counts": {},
        "position_counts": {},
        "license": "Public Open Access (cBioPortal / MSK-IMPACT)",
    }

    try:
        r_gene = requests.get(f"https://www.cbioportal.org/api/genes/{g}", headers=HEADERS, timeout=12)
        if r_gene.status_code == 404:
            cache_set(db_path, "cbioportal_msk_gene", g, out)
            return out
        if r_gene.status_code != 200:
            # Transient 429/5xx error: return empty without poisoning cache
            return out
        eid = r_gene.json().get("entrezGeneId")
        if not eid:
            cache_set(db_path, "cbioportal_msk_gene", g, out)
            return out
        out["entrez_id"] = int(eid)

        r_mut = requests.post(
            f"https://www.cbioportal.org/api/molecular-profiles/{STUDY_PROFILE}/mutations/fetch",
            json={"entrezGeneIds": [int(eid)], "sampleListId": SAMPLE_LIST},
            params={"projection": "SUMMARY"},
            headers={**HEADERS, "Content-Type": "application/json"},
            timeout=20,
        )
        if r_mut.status_code != 200:
            # Transient error on mutations fetch: never poison cache with 0 mutations
            return out
        rows = r_mut.json()
        out["gene_total_mutations"] = len(rows)
        var_c = Counter()
        pos_c = Counter()
        for row in rows:
            pc = str(row.get("proteinChange") or "").strip().upper()
            if pc:
                var_c[pc] += 1
            ps = row.get("proteinPosStart")
            if isinstance(ps, int) and ps > 0:
                pos_c[str(ps)] += 1
        out["variant_counts"] = dict(var_c)
        out["position_counts"] = dict(pos_c)
    except Exception:
        # Don't poison cache on transient network timeout
        return out

    cache_set(db_path, "cbioportal_msk_gene", g, out)
    return out


def lookup_somatic_tumor_recurrence(gene: str, variant_label: str, pos: int, db_path: Path) -> dict[str, Any]:
    """Return exact somatic tumor recurrence for a variant and codon position in MSK-IMPACT."""
    gdata = _fetch_gene_somatic_counts(gene, db_path)
    exact = int(gdata["variant_counts"].get(variant_label.upper(), 0))
    codon_total = int(gdata["position_counts"].get(str(pos), 0))
    return {
        "study": gdata["study"],
        "exact_variant_tumors": exact,
        "same_codon_tumors": codon_total,
        "gene_total_tumors_muts": gdata["gene_total_mutations"],
        "is_somatic_hotspot": exact >= 3 or codon_total >= 5,
        "license": gdata["license"],
    }
