"""Commercial-safe scientific data clients.

Strictly restricted to permissive / commercial-safe public sources:
- UniProtKB REST API (CC BY 4.0)
- AlphaFold DB v6 structural pLDDT confidence (CC BY 4.0)
- ClinVar via MyVariant.info / NCBI (Public Domain)
"""

from __future__ import annotations

import json
import os
import re
import threading
import time
import urllib.parse
from pathlib import Path
from typing import Any

import requests

HEADERS = {"User-Agent": "KinomeVUSLab/2.2 (Open Science Oncology Pipeline)"}

AA3_TO_AA1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}

MISSENSE_RE = re.compile(r":p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.tmp.{os.getpid()}.{threading.get_ident()}")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def _get_json_cached(url: str, cache_path: Path, timeout: int = 30) -> Any:
    if cache_path.exists():
        try:
            return json.loads(cache_path.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError):
            pass
    for attempt in range(3):
        try:
            resp = requests.get(url, headers=HEADERS, timeout=timeout)
            if resp.status_code in (400, 404):
                return None
            resp.raise_for_status()
            data = resp.json()
            _atomic_write_text(cache_path, json.dumps(data))
            return data
        except requests.RequestException:
            if attempt == 2:
                raise
            time.sleep(1.0 * (attempt + 1))
    return None


def fetch_uniprot_protein(uniprot: str, cache_dir: Path) -> dict[str, Any]:
    """Fetch canonical sequence, curated phosphosites, and domains from UniProtKB (CC BY 4.0)."""
    url = f"https://rest.uniprot.org/uniprotkb/{uniprot}.json"
    data = _get_json_cached(url, cache_dir / f"uniprot_{uniprot}.json")
    if not isinstance(data, dict) or not (data.get("sequence") or {}).get("value"):
        raise ValueError(f"UniProtKB accession '{uniprot}' not found or has no canonical sequence.")
    seq = data["sequence"]["value"]

    curated_phosphosites: dict[int, dict[str, Any]] = {}
    domains: list[dict[str, Any]] = []

    for feat in data.get("features") or []:
        ftype = feat.get("type", "")
        desc = feat.get("description", "")
        loc = feat.get("location") or {}
        start = (loc.get("start") or {}).get("value")
        end = (loc.get("end") or {}).get("value")
        if start is None:
            continue

        if ftype == "Modified residue" and "Phospho" in desc:
            curated_phosphosites[int(start)] = {
                "pos": int(start),
                "aa": seq[int(start) - 1] if 1 <= int(start) <= len(seq) else "?",
                "description": desc,
                "source": "UniProtKB_Curated",
                "license": "CC BY 4.0",
            }
        elif ftype in ("Domain", "Region", "Active site", "Binding site", "Motif") and end is not None:
            domains.append({
                "type": ftype,
                "description": desc,
                "start": int(start),
                "end": int(end),
            })

    pdesc = data.get("proteinDescription") or {}
    rec_name = ((pdesc.get("recommendedName") or {}).get("fullName") or {}).get("value")
    if not rec_name:
        sub_names = pdesc.get("submissionNames") or pdesc.get("alternativeNames") or []
        if sub_names and isinstance(sub_names[0], dict):
            rec_name = (sub_names[0].get("fullName") or {}).get("value")
    protein_name = rec_name or uniprot

    return {
        "uniprot": uniprot,
        "protein_name": protein_name,
        "sequence": seq,
        "length": len(seq),
        "curated_phosphosites": curated_phosphosites,
        "domains": domains,
        "license": "CC BY 4.0",
    }


def fetch_alphafold_plddt(uniprot: str, cache_dir: Path) -> dict[int, float]:
    """Fetch AlphaFold DB per-residue structural pLDDT scores (CC BY 4.0)."""
    pred_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot}"
    pred_list = _get_json_cached(pred_url, cache_dir / f"af_pred_{uniprot}.json")
    if not pred_list:
        return {}
    entry = pred_list[0]
    plddt_url = entry.get("plddtDocUrl")
    if not plddt_url:
        return {}
    plddt_data = _get_json_cached(plddt_url, cache_dir / f"af_plddt_{uniprot}.json")
    if not plddt_data:
        return {}
    residues = plddt_data.get("residueNumber", [])
    scores = plddt_data.get("confidenceScore", [])
    return {int(r): float(s) for r, s in zip(residues, scores)}


def _normalize_clinsig(raw_values: list[str]) -> str:
    """Classify ClinVar clinical significance into clean canonical buckets."""
    joined = " | ".join(v.lower() for v in raw_values if v)
    has_path = ("pathogenic" in joined) and ("conflicting" not in joined)
    has_benign = ("benign" in joined) and ("conflicting" not in joined)
    if "conflicting" in joined or (has_path and has_benign):
        return "Conflicting"
    if has_path:
        return "Pathogenic"
    if has_benign:
        return "Benign"
    if "uncertain significance" in joined:
        return "VUS"
    return "Other"


def fetch_clinvar_missense(
    gene: str,
    canonical_seq: str,
    cache_dir: Path,
    max_records: int = 8000,
) -> list[dict[str, Any]]:
    """Fetch ClinVar missense variants via MyVariant.info and strictly verify canonical UniProt coordinates."""
    cache_path = cache_dir / f"clinvar_missense_{gene}.json"
    if cache_path.exists():
        try:
            return json.loads(cache_path.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError):
            pass

    fields = (
        "clinvar.variant_id,clinvar.hgvs.protein,"
        "clinvar.rcv.clinical_significance,clinvar.rcv.accession,"
        "clinvar.rcv.conditions.name"
    )
    seq_len = len(canonical_seq)
    dedup: dict[tuple[int, str, str], dict[str, Any]] = {}

    # Filter directly to records with protein HGVS + use fast cursor scrolling (fetch_all=true)
    base_url = (
        f"https://myvariant.info/v1/query"
        f"?q=clinvar.gene.symbol:{urllib.parse.quote_plus(gene)}%20AND%20_exists_:clinvar.hgvs.protein"
        f"&fields={fields}&size=1000&fetch_all=true"
    )
    fetched = 0
    scroll_id = None

    while fetched < max_records:
        url = (
            f"https://myvariant.info/v1/query?scroll_id={urllib.parse.quote_plus(str(scroll_id))}"
            if scroll_id
            else base_url
        )
        resp = requests.get(url, headers=HEADERS, timeout=30)
        resp.raise_for_status()
        payload = resp.json()
        hits = payload.get("hits", [])
        if not hits:
            break
        fetched += len(hits)
        scroll_id = payload.get("_scroll_id")

        for hit in hits:
            cv = hit.get("clinvar", {})
            if not isinstance(cv, dict):
                continue

            prot_hgvs = (cv.get("hgvs") or {}).get("protein")
            if isinstance(prot_hgvs, str):
                prot_list = [prot_hgvs]
            elif isinstance(prot_hgvs, list):
                prot_list = prot_hgvs
            else:
                continue

            # Strictly match a canonical missense annotation against the UniProt canonical sequence
            matched = None
            matched_hgvs = None
            for item in prot_list:
                if not isinstance(item, str):
                    continue
                m = MISSENSE_RE.search(item)
                if not m:
                    continue
                ref3, pos_str, alt3 = m.groups()
                if ref3 not in AA3_TO_AA1 or alt3 not in AA3_TO_AA1:
                    continue
                ref1, alt1 = AA3_TO_AA1[ref3], AA3_TO_AA1[alt3]
                if ref1 == alt1:
                    continue
                pos = int(pos_str)
                if 1 <= pos <= seq_len and canonical_seq[pos - 1] == ref1:
                    matched = (pos, ref1, alt1)
                    matched_hgvs = item
                    break

            if not matched:
                continue

            rcv = cv.get("rcv", [])
            if isinstance(rcv, dict):
                rcv = [rcv]
            sigs: list[str] = []
            conds: list[str] = []
            for r in rcv:
                if not isinstance(r, dict):
                    continue
                cs = r.get("clinical_significance")
                if isinstance(cs, str):
                    sigs.append(cs)
                elif isinstance(cs, list):
                    sigs.extend(str(x) for x in cs)
                c = r.get("conditions")
                if isinstance(c, dict) and c.get("name"):
                    conds.append(str(c["name"]))
                elif isinstance(c, list):
                    for ci in c:
                        if isinstance(ci, dict) and ci.get("name"):
                            conds.append(str(ci["name"]))

            bucket = _normalize_clinsig(sigs)
            if bucket == "Other":
                continue

            pos, ref1, alt1 = matched
            key = (pos, ref1, alt1)
            unique_conds = sorted({c for c in conds if c.lower() not in ("not provided", "not specified")})[:3]

            # If duplicate genomic allele maps to same protein substitution, merge significance safely
            if key in dedup:
                existing = dedup[key]
                existing["raw_sigs"].extend(sigs)
                existing["clinsig"] = _normalize_clinsig(existing["raw_sigs"])
                if not existing["conditions"] and unique_conds:
                    existing["conditions"] = unique_conds
            else:
                dedup[key] = {
                    "gene": gene,
                    "pos": pos,
                    "ref": ref1,
                    "alt": alt1,
                    "variant_label": f"{ref1}{pos}{alt1}",
                    "hgvs_p": matched_hgvs,
                    "clinvar_id": cv.get("variant_id"),
                    "clinsig": bucket,
                    "raw_sigs": list(sigs),
                    "conditions": unique_conds,
                    "license": "Public Domain (NCBI ClinVar)",
                }

        if not scroll_id:
            break
        time.sleep(0.05)

    results = []
    for rec in sorted(dedup.values(), key=lambda x: (x["pos"], x["alt"])):
        rec.pop("raw_sigs", None)
        results.append(rec)

    _atomic_write_text(cache_path, json.dumps(results))
    return results
