"""Experiment I-2: Multi-PTM 3D Crosstalk (Phosphorylation pS/pT/pY x Lysine Acetylation Ac-K) in Human Tumors.

Scans all 5 NCI CPTAC human tumor acetylproteome cohorts (BRCA, LUAD, LUSC, UCEC, GBM; 492 real tumors)
across our 150 validated genes (122,277 canonical-verified ClinVar missense variants):
1. Extracts & canonical-sequence-verifies every human tumor MS/MS Lysine Acetylation (Ac-K) site (`seq[pos-1]=='K'`).
2. Computes exact 3D Euclidean distances (< 8.0 A) on AlphaFold DB v6 structures between tumor Ac-K sites
   and structured pS/pT/pY phosphosites (electrostatic charge-switch PTM crosstalk pockets).
3. Tests ClinVar Pathogenic vs Benign enrichment at tumor Ac-K sites and 3D Phospho-Acetyl Crosstalk pockets
   (100% Commercial-Safe CC BY 4.0 / CC0 + Academic) and surfaces AlphaMissense-blindspot Multi-PTM VUS.
"""

from __future__ import annotations

import gzip
import json
import math
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import requests
from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.academic_plugins.alphafold_kinome import fetch_alphafold_kinome
from src.core.analyzer import build_unified_phosphosites
from src.core.clients_commercial import fetch_alphafold_plddt, fetch_uniprot_protein
from src.core.gene_panel_replication_50 import REPLICATION_PANEL_50
from src.core.panel_100 import load_panel_100
from src.core.spatial_and_clinical import fetch_alphafold_pdb, parse_pdb_residue_coords

HEADERS = {"User-Agent": "KinomeVUSLab-AcetylPTM/2.1", "Accept": "application/json"}

CPTAC_ACETYL_PROFILES = [
    ("BRCA", "brca_cptac_2020", "brca_cptac_2020_acetylproteome", 122),
    ("LUAD", "luad_cptac_2020", "luad_cptac_2020_acetylprotein_quantification", 110),
    ("LUSC", "lusc_cptac_2021", "lusc_cptac_2021_acetylproteome", 80),
    ("UCEC", "ucec_cptac_2020", "ucec_cptac_2020_acetylproteome", 81),
    ("GBM",  "gbm_cptac_2021",  "gbm_cptac_2021_acetylprotein_quantification", 99),
]


def _extract_k_sites(row: dict[str, Any]) -> tuple[str, list[int]]:
    props = row.get("genericEntityMetaProperties") or {}
    gene = str(props.get("GENE_SYMBOL") or "").strip().upper()
    if not gene:
        sid = str(row.get("stableId") or "")
        if "_" in sid:
            gene = sid.split("_")[0].upper()
    found: set[int] = set()
    for field in (props.get("ACETYLSITES"), props.get("ACETYLSITE"), props.get("NAME"), row.get("stableId")):
        if not field:
            continue
        for m in re.finditer(r"(?:^|[^A-Za-z])K(\d{1,5})k?(?:[^0-9]|$)", str(field)):
            pos = int(m.group(1))
            if 1 <= pos <= 10000:
                found.add(pos)
    return gene, sorted(found)


def _load_acetyl_cohort(cancer: str, study_id: str, profile_id: str, raw_dir: Path, target_genes: set[str]) -> tuple[str, dict[tuple[str, int], list[str]], int]:
    cache = raw_dir / f"cptac_acetyl150_{profile_id}.json"
    if cache.exists():
        d = json.loads(cache.read_text(encoding="utf-8"))
        return cancer, {(k.split(":")[0], int(k.split(":")[1])): v for k, v in d["sites"].items()}, int(d["total_entities"])
    r = requests.get(f"https://www.cbioportal.org/api/generic-assay-meta/{profile_id}", headers=HEADERS, timeout=60)
    r.raise_for_status()
    rows = r.json()
    smap: dict[str, list[str]] = {}
    for row in rows:
        gene, positions = _extract_k_sites(row)
        if gene not in target_genes or not positions:
            continue
        sid = str(row.get("stableId") or "")
        for p in positions:
            smap.setdefault(f"{gene}:{p}", []).append(sid)
    cache.write_text(json.dumps({"total_entities": len(rows), "sites": smap}), encoding="utf-8")
    return cancer, {(k.split(":")[0], int(k.split(":")[1])): v for k, v in smap.items()}, len(rows)


def _dist_3d(coords: dict[int, dict[str, Any]], p1: int, p2: int) -> float | None:
    c1, c2 = coords.get(p1), coords.get(p2)
    if not c1 or not c2:
        return None
    a = c1.get("cb") or c1.get("ca")
    b = c2.get("phos_atom") or c2.get("cb") or c2.get("ca")
    if not a or not b:
        return None
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def _fisher_row(subset: list[dict[str, Any]], pred_fn, label: str) -> dict[str, Any]:
    path = [v for v in subset if v["clinsig"] == "Pathogenic"]
    ben = [v for v in subset if v["clinsig"] == "Benign"]
    a = sum(1 for v in path if pred_fn(v))
    b = len(path) - a
    c = sum(1 for v in ben if pred_fn(v))
    d = len(ben) - c
    orv, pv = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    se = math.sqrt(1 / aa + 1 / bb + 1 / cc + 1 / dd)
    lor = math.log((aa * dd) / (bb * cc))
    return {
        "label": label,
        "path_hit": a, "n_path": len(path), "path_pct": round(100.0 * a / max(1, len(path)), 2),
        "ben_hit": c, "n_ben": len(ben), "ben_pct": round(100.0 * c / max(1, len(ben)), 2),
        "or": round(float(orv), 3) if math.isfinite(orv) else "inf",
        "ci_95": [round(math.exp(lor - 1.96 * se), 3), round(math.exp(lor + 1.96 * se), 3)],
        "p_value": float(f"{pv:.4e}"),
        "sig": bool(pv < 0.05),
    }


def main() -> None:
    raw_dir = ROOT / "data" / "raw"
    proc_dir = ROOT / "data" / "processed"

    panel_150 = load_panel_100(raw_dir) + REPLICATION_PANEL_50
    gene_to_acc = {g["gene"].upper(): g["uniprot"] for g in panel_150}
    target_genes = set(gene_to_acc.keys())

    print(f"Scanning 5 NCI CPTAC human tumor acetylproteomes (492 tumors) across {len(target_genes)} genes...")
    raw_acetyl: dict[tuple[str, int], set[str]] = {}
    cohort_summary = []

    with ThreadPoolExecutor(max_workers=5) as pool:
        futs = [pool.submit(_load_acetyl_cohort, c, s, p, raw_dir, target_genes) for c, s, p, _n in CPTAC_ACETYL_PROFILES]
        for (cancer, sid, pid, n_tum), f in zip(CPTAC_ACETYL_PROFILES, futs):
            _c, smap, n_ent = f.result()
            cohort_summary.append({"cancer": cancer, "study_id": sid, "cohort_tumors": n_tum, "total_acetyl_assays": n_ent, "matched_k_sites_150g": len(smap)})
            print(f"  CPTAC Acetyl {cancer:4s} (n={n_tum:3d}): {n_ent:6,d} Ac-K assays | {len(smap):3d} sites in our 150 genes")
            for k in smap.keys():
                raw_acetyl.setdefault(k, set()).add(cancer)

    # Canonical UniProt sequence verification (`seq[pos-1] == 'K'`) & 3D Phospho-Acetyl Crosstalk Mapping!
    verified_acetyl: dict[str, dict[int, list[str]]] = {}
    crosstalk_pairs: list[dict[str, Any]] = []
    crosstalk_res_by_gene: dict[str, set[int]] = {}
    crosstalk_com_res_by_gene: dict[str, set[int]] = {}
    acetyl_3d_pocket_by_gene: dict[str, set[int]] = {}

    for gene, acc in gene_to_acc.items():
        up = fetch_uniprot_protein(acc, raw_dir)
        seq = up["sequence"]
        k_sites = {}
        for (g, pos), cancers in raw_acetyl.items():
            if g == gene and 1 <= pos <= len(seq) and seq[pos - 1] == "K":
                k_sites[pos] = sorted(cancers)
        if not k_sites:
            continue
        verified_acetyl[gene] = k_sites

        plddt = fetch_alphafold_plddt(acc, raw_dir)
        pdb_t = fetch_alphafold_pdb(acc, raw_dir)
        coords = parse_pdb_residue_coords(pdb_t) if pdb_t else {}
        kinome = fetch_alphafold_kinome(acc, raw_dir)
        u_com = build_unified_phosphosites(up, None, "commercial")
        u_aca = build_unified_phosphosites(up, kinome, "academic")
        hc_com = [p for p, s in u_com.items() if s["is_high_confidence"]]
        hc_aca = [p for p, s in u_aca.items() if s["is_high_confidence"]]

        # Find all 3D Phospho-Acetyl Crosstalk Pairs (< 8.0 A in 3D space inside folded domains!)
        for kpos, cancers in sorted(k_sites.items()):
            k_pl = plddt.get(kpos)
            # Track residues within 8 A of any structured tumor Ac-K
            if coords and kpos in coords:
                for rpos in coords.keys():
                    d_rk = _dist_3d(coords, rpos, kpos)
                    if d_rk is not None and d_rk <= 8.0:
                        acetyl_3d_pocket_by_gene.setdefault(gene, set()).add(rpos)

            for spos in hc_aca:
                d3 = _dist_3d(coords, kpos, spos)
                if d3 is None or d3 > 8.0:
                    continue
                s_pl = plddt.get(spos)
                if not ((k_pl is not None and k_pl >= 70.0) or (s_pl is not None and s_pl >= 70.0)):
                    continue
                in_com = spos in hc_com
                crosstalk_pairs.append({
                    "gene": gene,
                    "uniprot": acc,
                    "acetyl_site": f"K{kpos}",
                    "acetyl_pos": kpos,
                    "phospho_site": f"{u_aca[spos]['aa']}{spos}",
                    "phospho_pos": spos,
                    "distance_3d": round(d3, 2),
                    "linear_dist": abs(kpos - spos),
                    "is_long_range_3d": abs(kpos - spos) > 7,
                    "acetyl_plddt": round(k_pl, 1) if k_pl is not None else None,
                    "phospho_plddt": round(s_pl, 1) if s_pl is not None else None,
                    "commercial_safe": in_com,
                    "top_kinase": u_aca[spos].get("top_kinase_name") or ("UniProt pY" if u_aca[spos]["aa"] == "Y" else "UniProt"),
                    "cptac_acetyl_cohorts": cancers,
                })
                # Mark residues within 6 A of BOTH the Ac-K and Phospho site (or directly at either PTM!)
                crosstalk_res_by_gene.setdefault(gene, set()).update([kpos, spos])
                if in_com:
                    crosstalk_com_res_by_gene.setdefault(gene, set()).update([kpos, spos])
                for rpos in coords.keys():
                    drk = _dist_3d(coords, rpos, kpos)
                    drs = _dist_3d(coords, rpos, spos)
                    if drk is not None and drs is not None and drk <= 8.0 and drs <= 8.0:
                        crosstalk_res_by_gene[gene].add(rpos)
                        if in_com:
                            crosstalk_com_res_by_gene[gene].add(rpos)

    total_ver_k = sum(len(v) for v in verified_acetyl.values())
    print(f"\nCanonical-verified CPTAC human tumor Ac-K sites across 150 genes: {total_ver_k:,} (in {len(verified_acetyl)} genes)")
    print(f"3D Structured Phospho-Acetyl Crosstalk Pairs (< 8.0 A): {len(crosstalk_pairs)} ({sum(1 for p in crosstalk_pairs if p['is_long_range_3d'])} long-range >7 aa | {sum(1 for p in crosstalk_pairs if p['commercial_safe'])} commercial-safe)")

    # Cross-check against ALL 122,277 canonical ClinVar variants!
    with gzip.open(proc_dir / "ml_features_150genes_v2.json.gz", "rt", encoding="utf-8") as gz:
        all_vars = json.load(gz)

    for v in all_vars:
        g = v["gene"]
        p = v["pos"]
        v["is_tumor_acetyl_direct"] = int(p in verified_acetyl.get(g, {}))
        v["is_tumor_acetyl_3d_pocket"] = int(p in acetyl_3d_pocket_by_gene.get(g, set()))
        v["is_ptm_crosstalk_3d"] = int(p in crosstalk_res_by_gene.get(g, set()))
        v["is_ptm_crosstalk_com"] = int(p in crosstalk_com_res_by_gene.get(g, set()))

    struct_vars = [v for v in all_vars if v["plddt"] is not None and v["plddt"] >= 70.0]
    exposed_vars = [v for v in all_vars if v["is_exposed_surface"] == 1]

    tests = [
        _fisher_row(all_vars, lambda v: v["is_tumor_acetyl_direct"] == 1 and (v["plddt"] or 0) >= 70, "Structured Direct Human-Tumor Ac-K Site (pLDDT >= 70, Commercial CC0)"),
        _fisher_row(all_vars, lambda v: v["is_tumor_acetyl_3d_pocket"] == 1 and (v["plddt"] or 0) >= 70, "Structured 3D < 8 A Pocket Around Human-Tumor Ac-K (pLDDT >= 70, CC0)"),
        _fisher_row(struct_vars, lambda v: v["is_tumor_acetyl_3d_pocket"] == 1, "Within pLDDT >= 70 ONLY: 3D < 8 A Human-Tumor Ac-K Pocket (CC0)"),
        _fisher_row(all_vars, lambda v: v["is_ptm_crosstalk_3d"] == 1 and (v["plddt"] or 0) >= 70, "3D Multi-PTM Crosstalk Pocket (Tumor Ac-K <-> Structured Phospho < 8 A)"),
        _fisher_row(struct_vars, lambda v: v["is_ptm_crosstalk_3d"] == 1, "Within pLDDT >= 70 ONLY: 3D Multi-PTM Phospho-Acetyl Crosstalk Pocket"),
        _fisher_row(all_vars, lambda v: v["is_ptm_crosstalk_com"] == 1 and (v["plddt"] or 0) >= 70, "Commercial-Safe 3D Multi-PTM Crosstalk (Tumor Ac-K <-> Curated pS/pT/pY < 8 A)"),
        _fisher_row(exposed_vars, lambda v: v["is_ptm_crosstalk_3d"] == 1, "EXPOSED SURFACE ONLY: 3D Multi-PTM Phospho-Acetyl Crosstalk Pocket"),
    ]

    print("\n=== EXPERIMENT I-2: MULTI-PTM 3D PHOSPHO-ACETYL CROSSTALK ENRICHMENT (122,277 VARIANTS) ===")
    for t in tests:
        print(f"  {t['label']:78s} | Path {t['path_hit']:3d}/{t['n_path']} ({t['path_pct']:5.2f}%) vs Ben {t['ben_hit']:3d}/{t['n_ben']} ({t['ben_pct']:5.2f}%) | OR={str(t['or']):>6s} p={t['p_value']:.2e}")

    # Flagship Multi-PTM Crosstalk AlphaMissense-Blindspot VUS!
    crosstalk_vus = []
    pair_by_gene = {}
    for cp in crosstalk_pairs:
        pair_by_gene.setdefault(cp["gene"], []).append(cp)

    for v in all_vars:
        if v["clinsig"] == "VUS" and v["is_ptm_crosstalk_3d"] == 1 and (v["plddt"] or 0) >= 70 and v["am_score"] is not None and v["am_score"] < 0.564:
            # Find closest crosstalk pair
            best_cp = min(pair_by_gene[v["gene"]], key=lambda c: min(abs(v["pos"] - c["acetyl_pos"]), abs(v["pos"] - c["phospho_pos"])))
            crosstalk_vus.append({
                "gene": v["gene"],
                "uniprot": v["uniprot"],
                "variant": v["variant"],
                "plddt": v["plddt"],
                "nv_exposure": v["nv_exposure"],
                "is_exposed": bool(v["is_exposed_surface"]),
                "am_score": round(float(v["am_score"]), 4),
                "direct_acetyl_hit": bool(v["is_tumor_acetyl_direct"]),
                "acetyl_site": best_cp["acetyl_site"],
                "phospho_site": best_cp["phospho_site"],
                "ptm_pair_dist_3d": best_cp["distance_3d"],
                "top_kinase": best_cp["top_kinase"],
                "cptac_acetyl_cohorts": best_cp["cptac_acetyl_cohorts"],
                "pdbe_is_ppi": bool(v["pdbe_is_ppi"]),
                "pdbe_is_drug_pocket": bool(v["pdbe_is_drug_pocket"]),
            })

    crosstalk_vus.sort(key=lambda x: (x["direct_acetyl_hit"], x["is_exposed"], len(x["cptac_acetyl_cohorts"]), -x["am_score"]), reverse=True)
    print(f"\nAlphaMissense-Blindspot ClinVar VUS in 3D Phospho-Acetyl Crosstalk Pockets: {len(crosstalk_vus)}")
    for x in crosstalk_vus[:12]:
        print(f"  {x['gene']:8s} {x['variant']:7s} | AM={x['am_score']:.3f} exp={x['is_exposed']} dirK={x['direct_acetyl_hit']} | {x['acetyl_site']}<->{x['phospho_site']} ({x['ptm_pair_dist_3d']}A) | {x['cptac_acetyl_cohorts']}")

    crosstalk_pairs.sort(key=lambda x: (len(x["cptac_acetyl_cohorts"]), -x["distance_3d"]), reverse=True)
    out = {
        "experiment": "Experiment I-2: Multi-PTM 3D Phosphorylation x Lysine Acetylation Crosstalk (492 NCI CPTAC Tumors)",
        "total_acetyl_cohorts": len(CPTAC_ACETYL_PROFILES),
        "total_acetyl_tumors": sum(x[3] for x in CPTAC_ACETYL_PROFILES),
        "cohort_summary": cohort_summary,
        "total_verified_tumor_acetyl_sites_150g": total_ver_k,
        "genes_with_tumor_acetyl_sites": len(verified_acetyl),
        "total_3d_crosstalk_pairs": len(crosstalk_pairs),
        "long_range_3d_crosstalk_pairs": sum(1 for p in crosstalk_pairs if p["is_long_range_3d"]),
        "commercial_safe_crosstalk_pairs": sum(1 for p in crosstalk_pairs if p["commercial_safe"]),
        "fisher_enrichment_tests": tests,
        "top_3d_crosstalk_pairs": crosstalk_pairs[:40],
        "am_blindspot_crosstalk_vus_count": len(crosstalk_vus),
        "top_am_blindspot_crosstalk_vus": crosstalk_vus[:30],
    }
    out_path = proc_dir / "experiment_i2_ptm_crosstalk_acetyl.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved Experiment I-2 -> {out_path}")


if __name__ == "__main__":
    main()
