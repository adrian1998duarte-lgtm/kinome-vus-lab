"""Experiment A: Isolating Pure Surface Kinase Signaling vs. Buried Core Folding Damage.

Computes Durham Neighbor Vector (NV) surface exposure and 10A C-beta packing density (CN_10A)
directly on all 100 AlphaFold DB v6 3D PDB structures via scipy.spatial.cKDTree.

Tests:
1. Within STRUCTURED EXPOSED SURFACE ONLY (pLDDT >= 70, NV >= 0.45, CN_10A <= 14):
   Are phosphosites & 3D <8A contacts STILL enriched for pathogenic cancer mutations?
2. Within STRUCTURED BURIED CORE ONLY (pLDDT >= 70, CN_10A > 14):
   Compare effect size in buried core vs exposed surface.
3. Multivariable Logistic Regression adjusting simultaneously for:
   continuous pLDDT + Surface Exposure (NV) + Packing Density (CN_10A) + LOO Gene Baseline!
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.spatial import cKDTree
from scipy.stats import fisher_exact, norm

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.academic_plugins.alphafold_kinome import fetch_alphafold_kinome, fetch_alphamissense_scores
from src.core.analyzer import analyze_gene
from src.core.clients_commercial import fetch_alphafold_plddt, fetch_clinvar_missense, fetch_uniprot_protein
from src.core.panel_100 import load_panel_100
from src.core.spatial_and_clinical import fetch_alphafold_pdb, parse_pdb_residue_coords


def compute_surface_exposure(coords: dict[int, dict]) -> dict[int, tuple[float, int]]:
    """Compute Durham Neighbor Vector (NV in [0,1], higher = more exposed) and 10A neighbor count (CN_10A)."""
    if not coords:
        return {}
    res_ids = sorted(coords.keys())
    pts = np.array([coords[r].get("cb") or coords[r].get("ca") for r in res_ids], dtype=float)
    tree = cKDTree(pts)
    # Query neighbors within 11.1 A (Durham et al. 2009 cutoff)
    nbr_lists = tree.query_ball_point(pts, r=11.1)

    out: dict[int, tuple[float, int]] = {}
    low, high = 3.3, 11.1
    for i, r_id in enumerate(res_ids):
        nbrs = [j for j in nbr_lists[i] if j != i]
        if not nbrs:
            out[r_id] = (1.0, 0)
            continue
        diffs = pts[nbrs] - pts[i]
        dists = np.linalg.norm(diffs, axis=1)
        valid = dists > 1e-6
        diffs, dists = diffs[valid], dists[valid]
        if len(dists) == 0:
            out[r_id] = (1.0, 0)
            continue

        cn_10 = int(np.sum(dists <= 10.0))
        # Smooth cosine weighting from 1 at <=3.3 A to 0 at 11.1 A
        w = np.where(
            dists <= low,
            1.0,
            0.5 * (np.cos(np.pi * (dists - low) / (high - low)) + 1.0),
        )
        unit_vecs = diffs / dists[:, None]
        weighted_sum = np.sum(unit_vecs * w[:, None], axis=0)
        nv = float(np.linalg.norm(weighted_sum) / (np.sum(w) + 1e-9))
        out[r_id] = (round(nv, 4), cn_10)
    return out


def fisher_row(subset, pred_fn, label):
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
    ci = [round(math.exp(lor - 1.96 * se), 3), round(math.exp(lor + 1.96 * se), 3)]
    return {
        "label": label,
        "n_path": len(path),
        "n_ben": len(ben),
        "path_hit": a,
        "path_pct": round(a / len(path) * 100, 2) if path else 0.0,
        "ben_hit": c,
        "ben_pct": round(c / len(ben) * 100, 2) if ben else 0.0,
        "or": round(float(orv), 3) if math.isfinite(orv) else "inf",
        "ci_95": ci,
        "p_value": float(f"{pv:.4e}"),
        "sig": bool(pv < 0.05),
    }


def logistic_surface_adjusted(subset, feat_fn, label):
    """Fit MLE logistic regression: P(Pathogenic) ~ feat + pLDDT + NV_exposure + CN_10A + LOO_Gene_LogOdds."""
    gene_counts = {}
    for v in subset:
        g = v["gene"]
        p, b = gene_counts.get(g, (0, 0))
        if v["clinsig"] == "Pathogenic":
            p += 1
        elif v["clinsig"] == "Benign":
            b += 1
        gene_counts[g] = (p, b)

    rows = [
        v for v in subset
        if v["clinsig"] in ("Pathogenic", "Benign")
        and v["plddt"] is not None
        and v.get("nv_exposure") is not None
    ]
    y = np.array([1.0 if v["clinsig"] == "Pathogenic" else 0.0 for v in rows])
    x_feat = np.array([1.0 if feat_fn(v) else 0.0 for v in rows])

    def zscore(arr):
        a = np.array(arr, dtype=float)
        return (a - a.mean()) / (a.std() + 1e-8)

    plddt_z = zscore([v["plddt"] for v in rows])
    nv_z = zscore([v["nv_exposure"] for v in rows])
    cn_z = zscore([v["cn_10a"] for v in rows])

    gene_lo = []
    for v in rows:
        p, b = gene_counts[v["gene"]]
        if v["clinsig"] == "Pathogenic":
            p -= 1
        else:
            b -= 1
        gene_lo.append(math.log((p + 1.0) / (b + 1.0)))
    gene_lo = np.array(gene_lo)

    X = np.column_stack([np.ones(len(rows)), x_feat, plddt_z, nv_z, cn_z, gene_lo])

    def neg_ll(beta):
        z = np.clip(X @ beta, -30, 30)
        return float(np.sum(np.logaddexp(0, z) - y * z) + 1e-4 * np.sum(beta[1:] ** 2))

    def grad(beta):
        z = np.clip(X @ beta, -30, 30)
        p = 1.0 / (1.0 + np.exp(-z))
        g = X.T @ (p - y)
        g[1:] += 2e-4 * beta[1:]
        return g

    res = minimize(neg_ll, np.zeros(X.shape[1]), jac=grad, method="BFGS")
    beta = res.x
    z = np.clip(X @ beta, -30, 30)
    p = 1.0 / (1.0 + np.exp(-z))
    W = p * (1.0 - p)
    H = (X.T * W) @ X + np.diag([0.0] + [2e-4] * (X.shape[1] - 1))
    cov = np.linalg.inv(H)
    se = np.sqrt(np.diag(cov))

    b1, se1 = float(beta[1]), float(se[1])
    z1 = b1 / se1
    p1 = float(2 * (1 - norm.cdf(abs(z1))))
    return {
        "label": label,
        "n_obs": int(len(rows)),
        "adj_or": round(math.exp(b1), 3),
        "ci_95": [round(math.exp(b1 - 1.96 * se1), 3), round(math.exp(b1 + 1.96 * se1), 3)],
        "z_stat": round(z1, 3),
        "p_value": float(f"{p1:.4e}"),
        "sig": bool(p1 < 0.05),
        "betas": {
            "feat": round(b1, 3),
            "plddt_z": round(float(beta[2]), 3),
            "nv_exposure_z": round(float(beta[3]), 3),
            "cn_10a_packing_z": round(float(beta[4]), 3),
            "gene_lo": round(float(beta[5]), 3),
        },
    }


def main():
    raw_dir = ROOT / "data" / "raw"
    panel = load_panel_100(raw_dir)
    all_ac, all_com = [], []

    for item in panel:
        up = fetch_uniprot_protein(item["uniprot"], raw_dir)
        pl = fetch_alphafold_plddt(item["uniprot"], raw_dir)
        cv = fetch_clinvar_missense(item["gene"], up["sequence"], raw_dir)
        coords = parse_pdb_residue_coords(fetch_alphafold_pdb(item["uniprot"], raw_dir))
        surf = compute_surface_exposure(coords)
        kn = fetch_alphafold_kinome(item["uniprot"], raw_dir)
        am = fetch_alphamissense_scores(item["uniprot"], raw_dir)

        ann_ac, _ = analyze_gene(item, up, pl, cv, kn, am, "academic", pdb_coords=coords)
        ann_com, _ = analyze_gene(item, up, pl, cv, None, None, "commercial", pdb_coords=coords)
        for v in ann_ac:
            if v["pos"] in surf:
                v["nv_exposure"], v["cn_10a"] = surf[v["pos"]]
        for v in ann_com:
            if v["pos"] in surf:
                v["nv_exposure"], v["cn_10a"] = surf[v["pos"]]
        all_ac.extend(ann_ac)
        all_com.extend(ann_com)

    strong = lambda v: v["impact_type"] in ("DIRECT_PHOSPHO_ABOLITION", "DIRECT_PHOSPHOMIMETIC", "DIRECT_PHOSPHO_SWAP", "MOTIF_KEY_POSITION")
    comb = lambda v: strong(v) or v["impact_type"] == "SPATIAL_3D_PROXIMAL"
    lr3d = lambda v: v["impact_type"] == "SPATIAL_3D_PROXIMAL"
    direct = lambda v: v["impact_type"].startswith("DIRECT_")

    out = {}
    for mode_name, dataset in [("academic", all_ac), ("commercial", all_com)]:
        struct = [v for v in dataset if v["plddt"] is not None and v["plddt"] >= 70.0 and v.get("nv_exposure") is not None]
        exposed_surface = [v for v in struct if v["nv_exposure"] >= 0.45 and v["cn_10a"] <= 14]
        buried_core = [v for v in struct if v["cn_10a"] > 14]

        # Also list top EXPOSED SURFACE VUS candidates (pure signaling switch disruption, NOT folding damage!)
        surf_vus = [
            v for v in exposed_surface
            if v["clinsig"] == "VUS" and comb(v)
        ]
        surf_vus.sort(key=lambda x: (x["priority_score"], x["nv_exposure"], x["site_confidence"] or 0), reverse=True)

        fisher_res = [
            fisher_row(exposed_surface, direct, "EXPOSED SURFACE ONLY (pLDDT>=70, NV>=0.45, CN<=14): Direct Phosphosite"),
            fisher_row(exposed_surface, strong, "EXPOSED SURFACE ONLY: Direct OR Canonical Motif"),
            fisher_row(exposed_surface, lr3d,   "EXPOSED SURFACE ONLY: 3D Long-Range Contact (<8A)"),
            fisher_row(exposed_surface, comb,   "EXPOSED SURFACE ONLY: Combined Direct + Motif + 3D <8A"),
            fisher_row(buried_core,     comb,   "BURIED CORE ONLY (pLDDT>=70, CN>14): Combined Direct + Motif + 3D <8A"),
        ]
        if mode_name == "academic":
            surf_am_low = [v for v in exposed_surface if v["am_pathogenicity"] is not None and v["am_pathogenicity"] < 0.564]
            fisher_res.append(
                fisher_row(surf_am_low, comb, "EXPOSED SURFACE & AM<0.564 (Pure Signaling Blindspots): Combined Direct+Motif+3D")
            )

        reg_res = [
            logistic_surface_adjusted(struct, comb, "Logistic (pLDDT>=70, adj. pLDDT + NV_surface + CN_10A_burial + Gene): Combined Direct+Motif+3D"),
            logistic_surface_adjusted(struct, lr3d, "Logistic (pLDDT>=70, adj. pLDDT + NV_surface + CN_10A_burial + Gene): 3D Long-Range <8A"),
            logistic_surface_adjusted(exposed_surface, comb, "Logistic (EXPOSED SURFACE ONLY, adj. pLDDT + NV + CN + Gene): Combined Direct+Motif+3D"),
        ]

        out[mode_name] = {
            "counts": {
                "structured_total": len(struct),
                "exposed_surface_total": len(exposed_surface),
                "buried_core_total": len(buried_core),
                "exposed_surface_vus_candidates": len(surf_vus),
            },
            "fisher_surface_vs_core": fisher_res,
            "logistic_surface_adjusted": reg_res,
            "top_exposed_surface_vus": [
                {
                    "gene": v["gene"], "variant": v["variant"], "score": v["priority_score"],
                    "impact": v["impact_type"], "site": f"{v['phosphosite_aa']}{v['phosphosite_pos']}",
                    "kinase": v["top_kinase"], "novel": v["is_novel_kinome_site"],
                    "plddt": v["plddt"], "nv_exposure": v["nv_exposure"], "cn_10a": v["cn_10a"],
                    "dist_3d": v["distance_3d_angstroms"], "am": v["am_pathogenicity"], "am_class": v["am_class"],
                }
                for v in surf_vus[:25]
            ],
        }

    out_path = ROOT / "data" / "processed" / "experiment_a_surface_vs_core.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")

    for mode_name in ("academic", "commercial"):
        print(f"\n================ EXPERIMENT A (SURFACE vs CORE): {mode_name.upper()} ================")
        print("Counts:", out[mode_name]["counts"])
        for r in out[mode_name]["fisher_surface_vs_core"]:
            flag = "PASS [SIG]" if r["sig"] else "ns"
            print(f"  {r['label']}:\n    P={r['path_hit']}/{r['n_path']} ({r['path_pct']}%) vs B={r['ben_hit']}/{r['n_ben']} ({r['ben_pct']}%) | OR={r['or']} {r['ci_95']} | p={r['p_value']} [{flag}]")
        print("  --- Logistic Regression Adjusted for pLDDT + Surface Exposure (NV) + Packing Density (CN_10A) + Gene ---")
        for r in out[mode_name]["logistic_surface_adjusted"]:
            flag = "PASS [SIG]" if r["sig"] else "ns"
            print(f"  {r['label']}:\n    Adj_OR={r['adj_or']} {r['ci_95']} | z={r['z_stat']} | p={r['p_value']} [{flag}] (n={r['n_obs']})")
    print("\nTop 10 Pure Exposed-Surface Signaling VUS (Academic):")
    for x in out["academic"]["top_exposed_surface_vus"][:10]:
        print(f"  {x['gene']:6s} {x['variant']:7s} | {x['impact']:23s} | site={x['site']} ({x['kinase']}, novel={x['novel']}) | pLDDT={x['plddt']} | NV={x['nv_exposure']} CN={x['cn_10a']} | AM={x['am']}({x['am_class']})")


if __name__ == "__main__":
    main()
