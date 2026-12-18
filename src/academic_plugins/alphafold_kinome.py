"""Academic Non-Commercial Plugin for AlphaFold Kinome & AlphaMissense (CC BY-NC 4.0).

IMPORTANT LICENSE BOUNDARY:
- AlphaFold Kinome predictions (EMBL-EBI / Google DeepMind, Dec 10, 2026) are distributed
  under Creative Commons Attribution-NonCommercial 4.0 International (CC BY-NC 4.0).
- AlphaMissense annotations hosted on AlphaFold DB are likewise CC BY-NC 4.0.
- This module MUST NOT be enabled in commercial SaaS deployments.
"""

from __future__ import annotations

import csv
import io
import json
import os
import threading
import time
from pathlib import Path
from typing import Any

import requests

HEADERS = {"User-Agent": "KinomeVUSLab-AcademicPlugin/2.2 (Non-Commercial Research)"}
LICENSE_TAG = "CC BY-NC 4.0 (Academic / Non-Commercial Only)"


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.tmp.{os.getpid()}.{threading.get_ident()}")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def fetch_alphafold_kinome(uniprot: str, cache_dir: Path) -> dict[int, dict[str, Any]]:
    """Fetch AlphaFold Kinome Ser/Thr phosphosite predictions from EMBL-EBI API."""
    cache_path = cache_dir / f"af_kinome_{uniprot}.json"
    raw = None
    if cache_path.exists():
        try:
            raw = json.loads(cache_path.read_text(encoding="utf-8"))
        except (json.JSONDecodeError, OSError):
            raw = None
    if raw is None:
        url = f"https://alphafold.ebi.ac.uk/api/kinase-annotations/{uniprot}"
        for attempt in range(3):
            try:
                resp = requests.get(url, headers=HEADERS, timeout=30)
                if resp.status_code in (400, 404):
                    raw = {"license": {"text": LICENSE_TAG}, "results": []}
                    break
                resp.raise_for_status()
                raw = resp.json()
                break
            except requests.RequestException:
                if attempt == 2:
                    raise
                time.sleep(1.0 * (attempt + 1))
        _atomic_write_text(cache_path, json.dumps(raw))

    sites: dict[int, dict[str, Any]] = {}
    for entry in raw.get("results", []):
        pos = int(entry["unp_residue_number"])
        kinases = sorted(
            entry.get("kinases", []),
            key=lambda k: float(k.get("score", 0.0)),
            reverse=True,
        )
        top_kinases = [
            {
                "name": k.get("kinase_name") or k.get("kinase_accession"),
                "accession": k.get("kinase_accession"),
                "group": k.get("kinase_group"),
                "family": k.get("kinase_family"),
                "score": round(float(k.get("score", 0.0)), 4),
            }
            for k in kinases[:5]
        ]
        sites[pos] = {
            "pos": pos,
            "aa": entry.get("unp_residue_name", "?"),
            "site_confidence": float(entry.get("site_prediction_confidence", 0.0)),
            "confidence_class": str(entry.get("confidence_classification", "unknown")).lower(),
            "top_kinases": top_kinases,
            "top_kinase_name": top_kinases[0]["name"] if top_kinases else None,
            "top_kinase_group": top_kinases[0]["group"] if top_kinases else None,
            "top_kinase_score": top_kinases[0]["score"] if top_kinases else 0.0,
            "license": LICENSE_TAG,
        }
    return sites


def fetch_alphamissense_scores(uniprot: str, cache_dir: Path) -> dict[str, tuple[float, str]]:
    """Download AlphaMissense per-substitution scores from AlphaFold DB (CC BY-NC 4.0)."""
    cache_path = cache_dir / f"af_am_{uniprot}.csv"
    text = None
    if cache_path.exists():
        try:
            text = cache_path.read_text(encoding="utf-8")
        except OSError:
            text = None
    if text is None:
        url = f"https://alphafold.ebi.ac.uk/files/AF-{uniprot}-F1-aa-substitutions.csv"
        for attempt in range(3):
            try:
                resp = requests.get(url, headers=HEADERS, timeout=45)
                if resp.status_code in (400, 404):
                    # Cache verified 404 (e.g. giant >2,700 aa proteins absent from AFDB) cleanly as empty marker
                    _atomic_write_text(cache_path, "")
                    return {}
                resp.raise_for_status()
                text = resp.text
                _atomic_write_text(cache_path, text)
                break
            except requests.RequestException:
                if attempt == 2:
                    return {}
                time.sleep(1.0 * (attempt + 1))

    if not text:
        return {}

    scores: dict[str, tuple[float, str]] = {}
    reader = csv.DictReader(io.StringIO(text))
    for row in reader:
        var = row.get("protein_variant")
        if not var:
            continue
        try:
            scores[var] = (float(row["am_pathogenicity"]), row.get("am_class", ""))
        except (ValueError, KeyError):
            continue
    return scores
