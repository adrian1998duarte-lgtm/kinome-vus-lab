"""Reviewer #2 Rigorous Confounder Audit on the 100-Gene / 102,688-Variant Oncology Cohort.

Tests whether phosphorylation & 3D spatial proximity effects survive strict conditioning:
1. Conditioned strictly within pLDDT >= 70 (structured domains ONLY).
2. Conditioned strictly within pLDDT >= 90 (very-high confidence cores ONLY).
3. Conditioned on exact amino acid type (Ser/Thr residues ONLY within pLDDT >= 70).
4. Multivariable logistic regression: Pathogenic ~ phospho_feature + pLDDT + gene_prior_logit.
5. AlphaMissense independence test: strictly within structured variants where AM < 0.564.
"""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import minimize
from scipy.stats import fisher_exact, norm

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.academic_plugins.alphafold_kinome import fetch_alphafold_kinome, fetch_alphamissense_scores
from src.core.analyzer import analyze_gene
from src.core.clients_commercial import fetch_alphafold_plddt, fetch_clinvar_missense, fetch_uniprot_protein
from src.core.panel_100 import load_panel_100
from src.core.spatial_and_clinical import fetch_alphafold_pdb, parse_pdb_residue_coords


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


def logistic_adjusted(subset, feat_fn, label):
    """Fit MLE logistic regression: P(Pathogenic) = sigmoid(b0 + b1*feat + b2*plddt_z + b3*gene_logodds)."""
    # Compute smoothed gene-level pathogenic log-odds (controls for gene-specific baseline!)
    gene_counts = {}
    for v in subset:
        g = v["gene"]
        p, b = gene_counts.get(g, (0, 0))
        if v["clinsig"] == "Pathogenic":
            p += 1
        elif v["clinsig"] == "Benign":
            b += 1
        gene_counts[g] = (p, b)

    rows = [v for v in subset if v["clinsig"] in ("Pathogenic", "Benign") and v["plddt"] is not None]
    y = np.array([1.0 if v["clinsig"] == "Pathogenic" else 0.0 for v in rows])
    x_feat = np.array([1.0 if feat_fn(v) else 0.0 for v in rows])
    plddts = np.array([float(v["plddt"]) for v in rows])
    plddt_z = (plddts - plddts.mean()) / (plddts.std() + 1e-8)

    # Leave-one-out smoothed gene baseline log-odds to avoid target leakage!
    gene_lo = []
    for v in rows:
        p, b = gene_counts[v["gene"]]
        if v["clinsig"] == "Pathogenic":
            p -= 1
        else:
            b -= 1
        gene_lo.append(math.log((p + 1.0) / (b + 1.0)))
    gene_lo = np.array(gene_lo)

    X = np.column_stack([np.ones(len(rows)), x_feat, plddt_z, gene_lo])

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
    H = (X.T * W) @ X + np.diag([0.0, 2e-4, 2e-4, 2e-4])
    cov = np.linalg.inv(H)
    se = np.sqrt(np.diag(cov))

    b1, se1 = float(beta[1]), float(se[1])
    z1 = b1 / se1
    p1 = float(2 * (1 - norm.cdf(abs(z1))))
    adj_or = math.exp(b1)
    ci = [round(math.exp(b1 - 1.96 * se1), 3), round(math.exp(b1 + 1.96 * se1), 3)]

    return {
        "label": label,
        "n_obs": int(len(rows)),
        "adj_or": round(adj_or, 3),
        "ci_95": ci,
        "z_stat": round(z1, 3),
        "p_value": float(f"{p1:.4e}"),
        "sig": bool(p1 < 0.05),
        "plddt_beta": round(float(beta[2]), 3),
        "gene_lo_beta": round(float(beta[3]), 3),
    }


def main():
    raw_dir = ROOT / "data" / "raw"
    panel = load_panel_100(raw_dir)
    all_ac = []
    all_com = []

    for item in panel:
        up = fetch_uniprot_protein(item["uniprot"], raw_dir)
        pl = fetch_alphafold_plddt(item["uniprot"], raw_dir)
        cv = fetch_clinvar_missense(item["gene"], up["sequence"], raw_dir)
        coords = parse_pdb_residue_coords(fetch_alphafold_pdb(item["uniprot"], raw_dir))
        kn = fetch_alphafold_kinome(item["uniprot"], raw_dir)
        am = fetch_alphamissense_scores(item["uniprot"], raw_dir)

        ann_ac, _ = analyze_gene(item, up, pl, cv, kn, am, "academic", pdb_coords=coords)
        ann_com, _ = analyze_gene(item, up, pl, cv, None, None, "commercial", pdb_coords=coords)
        all_ac.extend(ann_ac)
        all_com.extend(ann_com)

    strong = lambda v: v["impact_type"] in ("DIRECT_PHOSPHO_ABOLITION", "DIRECT_PHOSPHOMIMETIC", "DIRECT_PHOSPHO_SWAP", "MOTIF_KEY_POSITION")
    comb = lambda v: strong(v) or v["impact_type"] == "SPATIAL_3D_PROXIMAL"
    lr3d = lambda v: v["impact_type"] == "SPATIAL_3D_PROXIMAL"
    direct = lambda v: v["impact_type"].startswith("DIRECT_")

    audit = {"academic": {}, "commercial": {}}

    for mode_name, dataset in [("academic", all_ac), ("commercial", all_com)]:
        struct70 = [v for v in dataset if v["plddt"] is not None and v["plddt"] >= 70.0]
        struct90 = [v for v in dataset if v["plddt"] is not None and v["plddt"] >= 90.0]
        st_struct70 = [v for v in struct70 if v["ref"] in ("S", "T")]
        st_all_struct70_y = [v for v in struct70 if v["ref"] in ("S", "T", "Y")]

        fisher_controls = [
            fisher_row(struct70, direct, "WITHIN pLDDT>=70 ONLY: Direct Phosphosite Hit"),
            fisher_row(struct70, strong, "WITHIN pLDDT>=70 ONLY: Direct OR Canonical Motif"),
            fisher_row(struct70, lr3d,   "WITHIN pLDDT>=70 ONLY: 3D Long-Range Contact (<8A, |lin|>7)"),
            fisher_row(struct70, comb,   "WITHIN pLDDT>=70 ONLY: Combined Direct + Motif + 3D <8A"),
            fisher_row(struct90, comb,   "WITHIN pLDDT>=90 CORE ONLY: Combined Direct + Motif + 3D <8A"),
            fisher_row(st_struct70, direct, "WITHIN pLDDT>=70 SER/THR RESIDUES ONLY: Phosphorylated S/T vs Non-Phospho S/T"),
            fisher_row(st_all_struct70_y, direct, "WITHIN pLDDT>=70 S/T/Y RESIDUES ONLY: Phosphorylated S/T/Y vs Non-Phospho S/T/Y"),
        ]

        if mode_name == "academic":
            am_low_struct = [v for v in struct70 if v["am_pathogenicity"] is not None and v["am_pathogenicity"] < 0.564]
            fisher_controls.extend([
                fisher_row(struct70, lambda v: v["is_novel_kinome_site"] and strong(v), "WITHIN pLDDT>=70 ONLY: NOVEL AlphaFold Kinome Site/Motif"),
                fisher_row(am_low_struct, comb, "ALPHAMISSENSE INDEPENDENCE (pLDDT>=70 & AM<0.564): Combined Direct+Motif+3D"),
                fisher_row(am_low_struct, strong, "ALPHAMISSENSE INDEPENDENCE (pLDDT>=70 & AM<0.564): Direct OR Motif"),
            ])

        reg_controls = [
            logistic_adjusted(dataset, comb,   "Multivariable Logistic (All variants, adj. pLDDT + Gene): Combined Direct+Motif+3D"),
            logistic_adjusted(struct70, comb,  "Multivariable Logistic (pLDDT>=70 ONLY, adj. pLDDT + Gene): Combined Direct+Motif+3D"),
            logistic_adjusted(struct70, lr3d,  "Multivariable Logistic (pLDDT>=70 ONLY, adj. pLDDT + Gene): 3D Long-Range <8A"),
            logistic_adjusted(struct70, direct,"Multivariable Logistic (pLDDT>=70 ONLY, adj. pLDDT + Gene): Direct Phosphosite"),
        ]

        audit[mode_name] = {
            "fisher_conditioned_controls": fisher_controls,
            "multivariable_logistic_controls": reg_controls,
        }

    out_path = ROOT / "data" / "processed" / "reviewer_confounder_audit.json"
    out_path.write_text(json.dumps(audit, indent=2), encoding="utf-8")

    for mode_name in ("academic", "commercial"):
        print(f"\n================ REVIEWER #2 AUDIT: {mode_name.upper()} ================")
        for r in audit[mode_name]["fisher_conditioned_controls"]:
            flag = "PASS [SIG]" if r["sig"] else "ns"
            print(f"  {r['label']}:\n    P={r['path_hit']}/{r['n_path']} ({r['path_pct']}%) vs B={r['ben_hit']}/{r['n_ben']} ({r['ben_pct']}%) | OR={r['or']} {r['ci_95']} | p={r['p_value']} [{flag}]")
        print("  --- Multivariable Logistic Regression (Adjusted for continuous pLDDT + Gene LOO baseline) ---")
        for r in audit[mode_name]["multivariable_logistic_controls"]:
            flag = "PASS [SIG]" if r["sig"] else "ns"
            print(f"  {r['label']}:\n    Adj_OR={r['adj_or']} {r['ci_95']} | z={r['z_stat']} | p={r['p_value']} [{flag}] (n={r['n_obs']})")


if __name__ == "__main__":
    main()
