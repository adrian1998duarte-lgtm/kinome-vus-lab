"""Live & cached MaveDB Wet-Lab Functional Assay Client (CC0 / Open Published DMS Data).

Provides real experimental wet-lab loss-of-function / stability measurements from MaveDB
for calibrated flagship oncology genes (PTEN, TP53, MSH2, CHEK2) to support ACMG/AMP
PS3 (experimental damaging) and BS3 (experimental neutral) research evidence tags.
"""

from __future__ import annotations

import csv
import io
import os
import re
import threading
from pathlib import Path
from typing import Any

import requests

from src.core.cache_db import cache_get, cache_set

HEADERS = {"User-Agent": "KinomeVUSWeb-MaveDB/1.1"}
HGVS_P3 = re.compile(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")
HGVS_P1 = re.compile(r"^(?:p\.)?([A-Z])(\d+)([A-Z])$")

AA3_TO_AA1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}

# Empirically calibrated wet-lab score sets (calibrated directly on ClinVar Pathogenic vs Benign medians)
CALIBRATED_MAVEDB_ASSAYS: dict[str, list[dict[str, Any]]] = {
    "PTEN": [
        {
            "urn": "urn:mavedb:00000054-a-1",
            "assay_name": "PTEN Lipid Phosphatase Activity (Mighell)",
            "lower_is_damaging": True,
            "cutoff": -1.119,
            "path_median": -2.174,
            "ben_median": -0.064,
        },
        {
            "urn": "urn:mavedb:00000102-0-1",
            "assay_name": "PTEN VAMP-seq Human Cell Stability (Matreyek)",
            "lower_is_damaging": True,
            "cutoff": 0.677,
            "path_median": 0.464,
            "ben_median": 0.890,
        },
    ],
    "TP53": [
        {
            "urn": "urn:mavedb:00001234-c-1",
            "assay_name": "TP53 BAX Promoter Transactivation",
            "lower_is_damaging": True,
            "cutoff": 56.025,
            "path_median": 11.650,
            "ben_median": 100.400,
        },
    ],
    "MSH2": [
        {
            "urn": "urn:mavedb:00000050-a-1",
            "assay_name": "MSH2 Human HAP1 LOF (Jia et al.)",
            "lower_is_damaging": False,
            "cutoff": -0.702,
            "path_median": 2.266,
            "ben_median": -3.669,
        },
    ],
    "CHEK2": [
        {
            "urn": "urn:mavedb:00001205-a-1",
            "assay_name": "CHEK2 Functional Complementation in MMS",
            "lower_is_damaging": True,
            "cutoff": 0.775,
            "path_median": 0.501,
            "ben_median": 1.049,
        },
    ],
}

_MEM_ASSAYS: dict[str, dict[str, float]] = {}
_ASSAY_LOCK = threading.Lock()


def _load_assay_map(urn: str, raw_dir: Path, db_path: Path) -> dict[str, float]:
    if urn in _MEM_ASSAYS:
        return _MEM_ASSAYS[urn]

    with _ASSAY_LOCK:
        if urn in _MEM_ASSAYS:
            return _MEM_ASSAYS[urn]

        cached = cache_get(db_path, "mavedb_scores", urn)
        if isinstance(cached, dict):
            _MEM_ASSAYS[urn] = cached
            return cached

        safe = urn.replace(":", "_")
        csv_file = raw_dir / f"mavedb_{safe}.csv"
        if csv_file.exists():
            text = csv_file.read_text(encoding="utf-8", errors="replace")
        else:
            resp = requests.get(f"https://api.mavedb.org/api/v1/score-sets/{urn}/scores", headers=HEADERS, timeout=35)
            resp.raise_for_status()
            text = resp.text
            csv_file.parent.mkdir(parents=True, exist_ok=True)
            tmp = csv_file.with_name(f"{csv_file.name}.tmp.{os.getpid()}.{threading.get_ident()}")
            tmp.write_text(text, encoding="utf-8")
            os.replace(tmp, csv_file)

        buckets: dict[str, list[float]] = {}
        reader = csv.DictReader(io.StringIO(text))
        for row in reader:
            raw_sc = row.get("score")
            if raw_sc in (None, "", "NA", "NaN", "nan", "None"):
                continue
            try:
                sc = float(raw_sc)
            except ValueError:
                continue
            hgvs = (row.get("hgvs_pro") or "").strip()
            if not hgvs or ";" in hgvs or "=" in hgvs or "Ter" in hgvs or "*" in hgvs:
                continue
            m3 = HGVS_P3.match(hgvs)
            m1 = HGVS_P1.match(hgvs)
            vkey = None
            if m3:
                r3, p, a3 = m3.groups()
                if r3 in AA3_TO_AA1 and a3 in AA3_TO_AA1 and r3 != a3:
                    vkey = f"{AA3_TO_AA1[r3]}{p}{AA3_TO_AA1[a3]}"
            elif m1:
                r1, p, a1 = m1.groups()
                if r1 != a1:
                    vkey = f"{r1}{p}{a1}"
            if vkey:
                buckets.setdefault(vkey, []).append(sc)

        score_map = {}
        for k, vals in buckets.items():
            vals_sorted = sorted(vals)
            score_map[k] = round(vals_sorted[len(vals_sorted) // 2], 4)

        cache_set(db_path, "mavedb_scores", urn, score_map)
        _MEM_ASSAYS[urn] = score_map
        return score_map


def lookup_mavedb_wetlab(gene: str, variant_label: str, raw_dir: Path, db_path: Path) -> dict[str, Any]:
    """Return calibrated MaveDB wet-lab experimental scores for a gene/variant if available."""
    g = gene.strip().upper()
    assays = CALIBRATED_MAVEDB_ASSAYS.get(g)
    if not assays:
        return {
            "has_wetlab_data": False,
            "any_damaging": False,
            "measurements": [],
            "license": "CC0 / Open Published DMS (MaveDB)",
        }

    measurements = []
    any_damaging = False
    for meta in assays:
        try:
            smap = _load_assay_map(meta["urn"], raw_dir, db_path)
        except Exception:
            continue
        if variant_label not in smap:
            continue
        val = float(smap[variant_label])
        dmg = (val <= meta["cutoff"]) if meta["lower_is_damaging"] else (val >= meta["cutoff"])
        if dmg:
            any_damaging = True
        measurements.append({
            "urn": meta["urn"],
            "url": f"https://www.mavedb.org/score-sets/{meta['urn']}",
            "assay_name": meta["assay_name"],
            "score": val,
            "damaging": dmg,
            "classification": "Wet-Lab Loss-of-Function (PS3)" if dmg else "Wet-Lab Neutral/Normal (BS3)",
            "cutoff": meta["cutoff"],
            "path_median": meta["path_median"],
            "ben_median": meta["ben_median"],
        })

    return {
        "has_wetlab_data": len(measurements) > 0,
        "any_damaging": any_damaging,
        "measurements": measurements,
        "license": "CC0 / Open Published DMS (MaveDB)",
    }
