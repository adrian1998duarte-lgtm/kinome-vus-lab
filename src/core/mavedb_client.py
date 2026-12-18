"""Live & cached MaveDB Wet-Lab Functional Assay Client v1.2 (CC0 / Open Published DMS Data).

Provides real experimental wet-lab loss-of-function / stability measurements from MaveDB
across 6 calibrated flagship oncology genes (42,233 verified measurements across 7 assays):
- PTEN  (Lipid Phosphatase & VAMP-seq Stability)
- TP53  (BAX Promoter Transactivation)
- MSH2  (Human HAP1 LOF)
- CHEK2 (Functional Complementation in MMS)
- BRCA1 (Human HAP1 SGE — Findlay Nature, via 100%-verified Ensembl ENST00000357654 codon translation)
- VHL   (Human SGE — Buckley Nature Genetics, via 100%-verified Ensembl ENST00000256474 codon translation)

Supports research-only ACMG/AMP PS3 (experimental damaging) and BS3 (experimental neutral) evidence tags.
"""

from __future__ import annotations

import csv
import io
import math
import os
import re
import threading
from pathlib import Path
from typing import Any

import requests

from src.core.cache_db import cache_get, cache_set

HEADERS = {"User-Agent": "KinomeVUSWeb-MaveDB/1.2"}
HGVS_P3 = re.compile(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")
HGVS_P1 = re.compile(r"^(?:p\.)?([A-Z])(\d+)([A-Z])$")
HGVS_C_SNV = re.compile(r"(?:^|:)c\.(\d+)([ACGT])>([ACGT])$")

AA3_TO_AA1 = {
    "Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C",
    "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H", "Ile": "I",
    "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P",
    "Ser": "S", "Thr": "T", "Trp": "W", "Tyr": "Y", "Val": "V",
}

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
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
            "cds_enst": None,
        },
        {
            "urn": "urn:mavedb:00000102-0-1",
            "assay_name": "PTEN VAMP-seq Human Cell Stability (Matreyek)",
            "lower_is_damaging": True,
            "cutoff": 0.677,
            "path_median": 0.464,
            "ben_median": 0.890,
            "cds_enst": None,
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
            "cds_enst": None,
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
            "cds_enst": None,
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
            "cds_enst": None,
        },
    ],
    "BRCA1": [
        {
            "urn": "urn:mavedb:00000097-0-2",
            "assay_name": "BRCA1 Human HAP1 SGE (Findlay Nature)",
            "lower_is_damaging": True,
            "cutoff": -1.101,
            "path_median": -2.068,
            "ben_median": -0.135,
            "cds_enst": "ENST00000357654",
        },
    ],
    "VHL": [
        {
            "urn": "urn:mavedb:00000675-a-1",
            "assay_name": "VHL Human Saturation Genome Editing (Buckley Nat Genet)",
            "lower_is_damaging": True,
            "cutoff": -0.361,
            "path_median": -0.770,
            "ben_median": 0.047,
            "cds_enst": "ENST00000256474",
        },
    ],
}

_MEM_ASSAYS: dict[str, dict[str, float]] = {}
_ASSAY_LOCK = threading.Lock()


def _fetch_cds_sequence(enst_id: str, raw_dir: Path, db_path: Path) -> str:
    cached = cache_get(db_path, "ensembl_cds", enst_id)
    if isinstance(cached, str) and len(cached) >= 9:
        return cached
    cds_file = raw_dir / f"ensembl_cds_{enst_id}.txt"
    if cds_file.exists():
        cds = cds_file.read_text(encoding="utf-8").strip().upper()
    else:
        r = requests.get(
            f"https://rest.ensembl.org/sequence/id/{enst_id}?type=cds",
            headers={"Accept": "text/plain", **HEADERS},
            timeout=25,
        )
        r.raise_for_status()
        cds = r.text.strip().upper()
        cds_file.parent.mkdir(parents=True, exist_ok=True)
        tmp = cds_file.with_name(f"{cds_file.name}.tmp.{os.getpid()}.{threading.get_ident()}")
        tmp.write_text(cds, encoding="utf-8")
        os.replace(tmp, cds_file)
    cache_set(db_path, "ensembl_cds", enst_id, cds)
    return cds


def _load_assay_map(urn: str, raw_dir: Path, db_path: Path, cds_enst: str | None = None) -> dict[str, float]:
    cache_key = f"{urn}_v2"
    if cache_key in _MEM_ASSAYS:
        return _MEM_ASSAYS[cache_key]

    with _ASSAY_LOCK:
        if cache_key in _MEM_ASSAYS:
            return _MEM_ASSAYS[cache_key]

        cached = cache_get(db_path, "mavedb_scores", cache_key)
        if isinstance(cached, dict) and len(cached) > 0:
            _MEM_ASSAYS[cache_key] = cached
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

        cds_seq = _fetch_cds_sequence(cds_enst, raw_dir, db_path) if cds_enst else None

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
            if not math.isfinite(sc):
                continue

            vkey = None
            hgvs = (row.get("hgvs_pro") or "").strip()
            if hgvs and hgvs != "NA" and ";" not in hgvs and "=" not in hgvs and "Ter" not in hgvs and "*" not in hgvs:
                m3 = HGVS_P3.match(hgvs)
                m1 = HGVS_P1.match(hgvs)
                if m3:
                    r3, p, a3 = m3.groups()
                    if r3 in AA3_TO_AA1 and a3 in AA3_TO_AA1 and r3 != a3:
                        vkey = f"{AA3_TO_AA1[r3]}{p}{AA3_TO_AA1[a3]}"
                elif m1:
                    r1, p, a1 = m1.groups()
                    if r1 != a1:
                        vkey = f"{r1}{p}{a1}"

            if vkey is None and cds_seq is not None:
                nt = (row.get("hgvs_nt") or "").strip()
                mc = HGVS_C_SNV.search(nt)
                if mc:
                    pos_nt, r_nt, a_nt = int(mc.group(1)), mc.group(2), mc.group(3)
                    if 1 <= pos_nt <= len(cds_seq) and cds_seq[pos_nt - 1] == r_nt:
                        aa_idx = (pos_nt - 1) // 3
                        c_start = aa_idx * 3
                        wt_codon = cds_seq[c_start : c_start + 3]
                        if len(wt_codon) == 3:
                            mut_list = list(wt_codon)
                            mut_list[(pos_nt - 1) % 3] = a_nt
                            wt_aa = CODON_TABLE.get(wt_codon, "X")
                            mt_aa = CODON_TABLE.get("".join(mut_list), "X")
                            if wt_aa not in ("*", "X") and mt_aa not in ("*", "X") and wt_aa != mt_aa:
                                vkey = f"{wt_aa}{aa_idx + 1}{mt_aa}"

            if vkey:
                buckets.setdefault(vkey, []).append(sc)

        score_map = {}
        for k, vals in buckets.items():
            vals_sorted = sorted(vals)
            score_map[k] = round(vals_sorted[len(vals_sorted) // 2], 4)

        if score_map:
            cache_set(db_path, "mavedb_scores", cache_key, score_map)
            _MEM_ASSAYS[cache_key] = score_map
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
            smap = _load_assay_map(meta["urn"], raw_dir, db_path, cds_enst=meta.get("cds_enst"))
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
