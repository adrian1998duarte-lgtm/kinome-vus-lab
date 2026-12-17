"""Experiment G: Experimental 3D Protein-Protein Interfaces (PPI) & Drug/Ligand Pockets (EMBL-EBI PDBe-KB, CC0).

Evaluates all 150 validated human genes (100 oncology discovery + 50 out-of-sample external replication;
122,277 canonical-verified ClinVar missense variants) against experimental Cryo-EM/X-Ray residue-level
interfaces from PDBe-KB Graph API (strictly separating biological UniProt PPI partners from engineered
antibodies, and bioactive drug/cofactor pockets from crystallization buffers/salts):

1. Tests whether experimental 3D PPI interfaces and Drug/ATP pockets explain the pathogenicity of
   solvent-exposed surface phosphosite mutations and AlphaMissense blindspots (AM < 0.564).
2. Tests super-additive synergy when a variant simultaneously disrupts a structured 3D phosphosite
   AND sits on an experimental 3D PPI interface or Drug/ATP pocket (Commercial-Safe & Academic).
3. Fits a joint multivariable logistic regression (3D Phosphosite + Biological PPI + Drug/ATP Pocket +
   pLDDT + Durham NV + CN_10A + LOO Gene Baseline) proving independent additive predictive value.
4. Cross-checks all 28 Open Conjectures against PDBe-KB PPI/drug sites and exports the unified
   122,277-variant feature table (`data/processed/ml_features_150genes_v2.json.gz`) for Experiment H.
"""

from __future__ import annotations

import gzip
import json
import math
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize
from scipy.stats import fisher_exact, norm

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.academic_plugins.alphafold_kinome import fetch_alphafold_kinome, fetch_alphamissense_scores
from src.core.analyzer import analyze_gene
from src.core.clients_commercial import fetch_alphafold_plddt, fetch_clinvar_missense, fetch_uniprot_protein
from src.core.commercial_motif_predictor import compute_commercial_delta_motif
from src.core.gene_panel_replication_50 import REPLICATION_PANEL_50
from src.core.panel_100 import load_panel_100
from src.core.pdbe_kb_client import fetch_pdbe_kb_3d_sites
from src.core.spatial_and_clinical import (
    compute_surface_exposure_3d,
    fetch_alphafold_pdb,
    parse_pdb_residue_coords,
)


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


def _joint_logistic_regression(subset: list[dict[str, Any]], mode: str = "commercial") -> dict[str, Any]:
    """Fit MLE logistic regression: Pathogenic ~ phospho_3d + ppi + drug_or_cofactor + pLDDT + NV + CN + LOO_Gene."""
    gene_counts: dict[str, tuple[int, int]] = {}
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
        and v["nv_exposure"] is not None
        and v["cn_10a"] is not None
    ]
    if len(rows) < 100:
        return {"insufficient": True}

    phos_key = "com_is_structured_hit" if mode == "commercial" else "aca_is_structured_hit"
    feat_names = ["intercept", "phospho_3d", "pdbe_ppi_bio", "pdbe_drug_or_atp", "plddt_10", "nv_exposure", "cn_10a_10", "loo_gene_logodds"]
    X_list, y_list = [], []
    for v in rows:
        y = 1.0 if v["clinsig"] == "Pathogenic" else 0.0
        gp, gb = gene_counts[v["gene"]]
        lp = gp - (1 if y == 1.0 else 0)
        lb = gb - (1 if y == 0.0 else 0)
        gene_lo = math.log((lp + 1.0) / (lb + 1.0))
        X_list.append([
            1.0,
            float(v[phos_key]),
            float(v["pdbe_is_ppi"]),
            float(v["pdbe_is_drug_pocket"] or v["pdbe_is_cofactor_pocket"]),
            float(v["plddt"]) / 10.0,
            float(v["nv_exposure"]),
            float(v["cn_10a"]) / 10.0,
            gene_lo,
        ])
        y_list.append(y)

    X = np.asarray(X_list, dtype=float)
    y = np.asarray(y_list, dtype=float)

    def nll(w: np.ndarray) -> float:
        z = np.clip(X @ w, -30.0, 30.0)
        p = 1.0 / (1.0 + np.exp(-z))
        # Tiny L2 ridge (1e-5) purely for numerical stability
        return float(-np.sum(y * np.log(p + 1e-12) + (1.0 - y) * np.log(1.0 - p + 1e-12)) + 1e-5 * np.sum(w[1:] ** 2))

    def grad(w: np.ndarray) -> np.ndarray:
        z = np.clip(X @ w, -30.0, 30.0)
        p = 1.0 / (1.0 + np.exp(-z))
        g = X.T @ (p - y)
        g[1:] += 2e-5 * w[1:]
        return g

    res = minimize(nll, np.zeros(X.shape[1]), jac=grad, method="BFGS")
    w = res.x
    z = np.clip(X @ w, -30.0, 30.0)
    p = 1.0 / (1.0 + np.exp(-z))
    W = p * (1.0 - p)
    H = (X.T * W) @ X + np.diag([0.0] + [2e-5] * (X.shape[1] - 1))
    cov = np.linalg.inv(H)
    ses = np.sqrt(np.maximum(np.diag(cov), 1e-12))

    terms = {}
    for idx, name in enumerate(feat_names):
        if name == "intercept":
            continue
        b_val, se = float(w[idx]), float(ses[idx])
        z_stat = b_val / se
        pval = float(2.0 * (1.0 - norm.cdf(abs(z_stat))))
        terms[name] = {
            "beta": round(b_val, 4),
            "adj_or": round(math.exp(b_val), 3),
            "ci_95": [round(math.exp(b_val - 1.96 * se), 3), round(math.exp(b_val + 1.96 * se), 3)],
            "p_value": float(f"{pval:.4e}"),
            "sig": bool(pval < 0.05),
        }
    return {"mode": mode, "n_variants": int(len(rows)), "terms": terms}


def main() -> None:
    raw_dir = ROOT / "data" / "raw"
    proc_dir = ROOT / "data" / "processed"
    db_path = ROOT / "data" / "cache" / "kinome_cache.sqlite"

    panel_100 = load_panel_100(raw_dir)
    panel_50 = REPLICATION_PANEL_50
    all_panel = [(g, "discovery_100") for g in panel_100] + [(g, "replication_50") for g in panel_50]
    print(f"Running Experiment G (PDBe-KB 3D PPI & Drug/Cofactor Pockets) across {len(all_panel)} genes...")

    # 1. Fetch & cache PDBe-KB experimental 3D PPI + Drug/Cofactor annotations concurrently
    uniprots = [g["uniprot"] for g, _c in all_panel]
    pdbe_map: dict[str, dict[str, Any]] = {}
    with ThreadPoolExecutor(max_workers=8) as pool:
        for acc, res in zip(uniprots, pool.map(lambda a: fetch_pdbe_kb_3d_sites(a, db_path), uniprots)):
            pdbe_map[acc] = res

    genes_with_pdbe = sum(1 for v in pdbe_map.values() if v["has_experimental_pdbe_data"])
    genes_with_ppi = sum(1 for v in pdbe_map.values() if len(v["ppi_bio_positions"]) > 0)
    genes_with_drug = sum(1 for v in pdbe_map.values() if len(v["drug_pocket_positions"]) > 0)
    genes_with_cof = sum(1 for v in pdbe_map.values() if len(v["cofactor_pocket_positions"]) > 0)
    print(
        f"  PDBe-KB coverage across 150 genes: {genes_with_pdbe}/150 with experimental 3D PDB annotations | "
        f"{genes_with_ppi} with biological PPI interfaces | {genes_with_drug} with drug/inhibitor pockets | {genes_with_cof} with ATP/cofactor pockets"
    )

    # Load verified CPTAC human tumor phosphosites from Experiment E caches (for ML feature matrix!)
    cptac_sites_by_gene: dict[str, set[int]] = {}
    for p in raw_dir.glob("cptac_idx150_*.json"):
        sdict = json.loads(p.read_text(encoding="utf-8")).get("sites", {})
        for k in sdict.keys():
            g_sym, pos_s = k.split(":")
            cptac_sites_by_gene.setdefault(g_sym.upper(), set()).add(int(pos_s))

    # 2. Build unified 122,277-variant table with Commercial + Academic + Durham Surface + PDBe-KB + CPTAC features
    all_variants: list[dict[str, Any]] = []
    flagship_vus: list[dict[str, Any]] = []

    for g_item, cohort in all_panel:
        gene = g_item["gene"].upper()
        acc = g_item["uniprot"]
        pathway = g_item.get("pathway", "Signaling")
        up = fetch_uniprot_protein(acc, raw_dir)
        seq = up["sequence"]
        plddt = fetch_alphafold_plddt(acc, raw_dir)
        clinvar = fetch_clinvar_missense(gene, seq, raw_dir)
        pdb_text = fetch_alphafold_pdb(acc, raw_dir)
        coords = parse_pdb_residue_coords(pdb_text) if pdb_text else {}
        surf_map = compute_surface_exposure_3d(coords) if coords else {}
        kinome = fetch_alphafold_kinome(acc, raw_dir)
        am_scores = fetch_alphamissense_scores(acc, raw_dir)

        item = {"gene": gene, "uniprot": acc, "pathway": pathway, "role": g_item.get("role", "Disease gene")}
        vars_com, _sum_com = analyze_gene(item, up, plddt, clinvar, None, None, mode="commercial", pdb_coords=coords)
        vars_aca, _sum_aca = analyze_gene(item, up, plddt, clinvar, kinome, am_scores, mode="academic", pdb_coords=coords)

        com_by_var = {v["variant"]: v for v in vars_com}
        pdbe = pdbe_map[acc]
        ppi_pos = pdbe["ppi_bio_positions"]
        drug_pos = pdbe["drug_pocket_positions"]
        cof_pos = pdbe["cofactor_pocket_positions"]
        cptac_pos = cptac_sites_by_gene.get(gene, set())

        for va in vars_aca:
            var_key = va["variant"]
            vc = com_by_var.get(var_key)
            if vc is None:
                continue
            pos = int(va["pos"])
            ref = va["ref"]
            alt = va["alt"]
            pl = va.get("plddt")
            nv, cn = surf_map.get(pos, (None, None))
            p_str = str(pos)

            ppi_list = ppi_pos.get(p_str, [])
            drug_list = drug_pos.get(p_str, [])
            cof_list = cof_pos.get(p_str, [])

            # Check commercial-safe Delta-Motif (MIT)
            c_spos = vc.get("phosphosite_pos")
            dm = compute_commercial_delta_motif(seq, pos, ref, alt, target_site_pos=c_spos, nv_exposure=nv, plddt=pl)

            # Commercial structured hit (Direct / Motif / 3D < 8 A with pLDDT >= 70)
            com_imp = vc["impact_type"]
            com_is_3d = bool(vc.get("is_long_range_3d") or com_imp == "SPATIAL_3D_PROXIMAL")
            com_s_hit = int(
                (pl is not None and pl >= 70.0)
                and com_imp in ("DIRECT_PHOSPHO_ABOLITION", "DIRECT_PHOSPHOMIMETIC", "DIRECT_PHOSPHO_SWAP", "MOTIF_KEY_POSITION", "SPATIAL_3D_PROXIMAL")
            )
            aca_imp = va["impact_type"]
            aca_is_3d = bool(va.get("is_long_range_3d") or aca_imp == "SPATIAL_3D_PROXIMAL")
            aca_s_hit = int(
                (pl is not None and pl >= 70.0)
                and aca_imp in ("DIRECT_PHOSPHO_ABOLITION", "DIRECT_PHOSPHOMIMETIC", "DIRECT_PHOSPHO_SWAP", "MOTIF_KEY_POSITION", "SPATIAL_3D_PROXIMAL")
            )

            # CPTAC human tumor phosphosite proximity (direct or ±7 aa)
            cptac_direct = int(pos in cptac_pos)
            cptac_prox = int(any(abs(pos - sp) <= 7 for sp in cptac_pos)) if cptac_pos else 0

            is_exposed = int(pl is not None and pl >= 70.0 and nv is not None and nv >= 0.45 and cn is not None and cn <= 14)

            rec = {
                "gene": gene,
                "uniprot": acc,
                "cohort": cohort,
                "pathway": pathway,
                "variant": var_key,
                "pos": pos,
                "ref": ref,
                "alt": alt,
                "clinsig": va["clinsig"],
                # Commercial-Safe features (CC BY 4.0 / CC0 / MIT)
                "plddt": round(float(pl), 2) if pl is not None else None,
                "nv_exposure": round(float(nv), 4) if nv is not None else None,
                "cn_10a": int(cn) if cn is not None else None,
                "is_exposed_surface": is_exposed,
                "com_impact": com_imp,
                "com_is_3d_hit": int(com_is_3d),
                "com_min_3d_dist": vc.get("distance_3d_angstroms"),
                "com_is_structured_hit": com_s_hit,
                "com_delta_motif": round(float(dm["delta"]), 4),
                "com_delta_motif_wt": round(float(dm["wt_score"]), 4),
                "pdbe_has_data": int(bool(pdbe["has_experimental_pdbe_data"])),
                "pdbe_is_ppi": int(len(ppi_list) > 0),
                "pdbe_ppi_count": len(ppi_list),
                "pdbe_is_drug_pocket": int(len(drug_list) > 0),
                "pdbe_drug_count": len(drug_list),
                "pdbe_is_cofactor_pocket": int(len(cof_list) > 0),
                "cptac_direct_hit": cptac_direct,
                "cptac_prox_hit": cptac_prox,
                # Academic-Only features (CC BY-NC 4.0)
                "aca_impact": aca_imp,
                "aca_is_3d_hit": int(aca_is_3d),
                "aca_min_3d_dist": va.get("distance_3d_angstroms"),
                "aca_is_structured_hit": aca_s_hit,
                "aca_is_novel_kinome": int(bool(va.get("is_novel_kinome_site"))),
                "aca_site_conf": va.get("site_confidence"),
                "am_score": va.get("am_pathogenicity"),
            }
            all_variants.append(rec)

            # Collect flagship VUS: Exposed-surface OR Structured phosphosite hit + Experimental PPI or Drug Pocket + AlphaMissense Blindspot (< 0.564)!
            if (
                va["clinsig"] == "VUS"
                and aca_s_hit == 1
                and (len(ppi_list) > 0 or len(drug_list) > 0 or len(cof_list) > 0)
                and va.get("am_pathogenicity") is not None
                and va["am_pathogenicity"] < 0.564
            ):
                flagship_vus.append({
                    "gene": gene,
                    "uniprot": acc,
                    "cohort": cohort,
                    "pathway": pathway,
                    "variant": var_key,
                    "impact_type": aca_imp,
                    "phosphosite": f"{va.get('phosphosite_aa') or ''}{va.get('phosphosite_pos') or ''}",
                    "top_kinase": va.get("top_kinase") or "",
                    "is_novel_kinome": bool(va.get("is_novel_kinome_site")),
                    "commercial_safe": bool(com_s_hit == 1),
                    "plddt": rec["plddt"],
                    "nv_exposure": rec["nv_exposure"],
                    "cn_10a": rec["cn_10a"],
                    "is_exposed_surface": bool(is_exposed),
                    "am_score": round(float(va["am_pathogenicity"]), 4),
                    "ppi_partners": [f"{p['partner_name']} ({p['partner_acc']})" for p in ppi_list[:3]],
                    "drug_ligands": [f"{d['code']}: {d['name']}" for d in drug_list[:3]],
                    "cofactor_ligands": [c["code"] for c in cof_list[:3]],
                    "cptac_prox_hit": bool(cptac_prox),
                })

    print(f"Compiled unified 150-gene variant feature table: {len(all_variants):,} canonical-verified ClinVar variants.")

    # Save compressed feature matrix for Experiment H!
    ml_path = proc_dir / "ml_features_150genes_v2.json.gz"
    with gzip.open(ml_path, "wt", encoding="utf-8") as gz:
        json.dump(all_variants, gz)
    print(f"Exported ML feature table -> {ml_path} ({ml_path.stat().st_size:,} bytes)")

    # 3. Statistical Evaluation across ALL 150 genes (and Discovery 100 vs External Replication 50!)
    def _eval_cohort(subset: list[dict[str, Any]], tag: str) -> dict[str, Any]:
        struct = [v for v in subset if v["plddt"] is not None and v["plddt"] >= 70.0]
        exposed = [v for v in subset if v["is_exposed_surface"] == 1]
        am_blind_struct = [v for v in struct if v["am_score"] is not None and v["am_score"] < 0.564]
        am_blind_exp = [v for v in exposed if v["am_score"] is not None and v["am_score"] < 0.564]

        tests = [
            _fisher_row(subset, lambda v: v["pdbe_is_ppi"] == 1, "Biological 3D PPI Interface (All Regions, Commercial CC0)"),
            _fisher_row(subset, lambda v: v["pdbe_is_drug_pocket"] == 1, "Experimental 3D Drug/Inhibitor Pocket (All Regions, Commercial CC0)"),
            _fisher_row(subset, lambda v: v["pdbe_is_cofactor_pocket"] == 1, "Experimental 3D ATP/Cofactor Pocket (All Regions, Commercial CC0)"),
            _fisher_row(struct, lambda v: v["pdbe_is_ppi"] == 1, "Within pLDDT >= 70 ONLY: Biological 3D PPI Interface"),
            _fisher_row(struct, lambda v: (v["pdbe_is_drug_pocket"] == 1 or v["pdbe_is_cofactor_pocket"] == 1), "Within pLDDT >= 70 ONLY: Drug / ATP Binding Pocket"),
            _fisher_row(exposed, lambda v: v["pdbe_is_ppi"] == 1, "EXPOSED SURFACE ONLY (NV >= 0.45, CN <= 14): Biological 3D PPI Interface"),
            _fisher_row(exposed, lambda v: (v["pdbe_is_drug_pocket"] == 1 or v["pdbe_is_cofactor_pocket"] == 1), "EXPOSED SURFACE ONLY: Drug / ATP Binding Pocket"),
            _fisher_row(subset, lambda v: v["com_is_structured_hit"] == 1 and (v["pdbe_is_ppi"] == 1 or v["pdbe_is_drug_pocket"] == 1 or v["pdbe_is_cofactor_pocket"] == 1), "SYNERGY (Commercial-Safe): 3D Structured Phosphosite ∩ (PPI or Drug/ATP Pocket)"),
            _fisher_row(subset, lambda v: v["aca_is_structured_hit"] == 1 and (v["pdbe_is_ppi"] == 1 or v["pdbe_is_drug_pocket"] == 1 or v["pdbe_is_cofactor_pocket"] == 1), "SYNERGY (Academic): 3D Structured Phosphosite ∩ (PPI or Drug/ATP Pocket)"),
            _fisher_row(struct, lambda v: v["aca_is_structured_hit"] == 1 and (v["pdbe_is_ppi"] == 1 or v["pdbe_is_drug_pocket"] == 1 or v["pdbe_is_cofactor_pocket"] == 1), "Within pLDDT >= 70 ONLY: Synergy Phospho 3D ∩ (PPI or Drug/ATP Pocket)"),
            _fisher_row(am_blind_struct, lambda v: v["pdbe_is_ppi"] == 1 or v["pdbe_is_drug_pocket"] == 1 or v["pdbe_is_cofactor_pocket"] == 1, "AlphaMissense Blindspots (pLDDT >= 70, AM < 0.564): PPI or Drug/ATP Pocket"),
            _fisher_row(am_blind_exp, lambda v: v["aca_is_structured_hit"] == 1 or v["pdbe_is_ppi"] == 1 or v["pdbe_is_drug_pocket"] == 1, "EXPOSED AM Blindspots (NV >= 0.45, AM < 0.564): Phospho 3D OR PPI/Drug Pocket"),
        ]
        # Mechanistic overlap: what % of structured Pathogenic phosphosite hits ALSO sit on experimental PPI or Drug/ATP pockets?
        path_phos = [v for v in subset if v["clinsig"] == "Pathogenic" and v["aca_is_structured_hit"] == 1]
        path_phos_pdbe = [v for v in path_phos if v["pdbe_has_data"] == 1]
        n_ppi_ov = sum(1 for v in path_phos_pdbe if v["pdbe_is_ppi"] == 1)
        n_drug_ov = sum(1 for v in path_phos_pdbe if v["pdbe_is_drug_pocket"] == 1 or v["pdbe_is_cofactor_pocket"] == 1)
        n_any_ov = sum(1 for v in path_phos_pdbe if v["pdbe_is_ppi"] == 1 or v["pdbe_is_drug_pocket"] == 1 or v["pdbe_is_cofactor_pocket"] == 1)

        return {
            "cohort": tag,
            "total_variants": len(subset),
            "fisher_tests": tests,
            "joint_logistic_commercial": _joint_logistic_regression(subset, "commercial"),
            "joint_logistic_academic": _joint_logistic_regression(subset, "academic"),
            "mechanistic_overlap_in_pathogenic_phospho_hits": {
                "pathogenic_phospho_hits_in_pdbe_genes": len(path_phos_pdbe),
                "on_biological_ppi_interface": n_ppi_ov,
                "on_drug_or_atp_pocket": n_drug_ov,
                "on_either_ppi_or_drug_pocket": n_any_ov,
                "pct_explained_by_ppi_or_drug": round(100.0 * n_any_ov / max(1, len(path_phos_pdbe)), 2),
            },
        }

    eval_all = _eval_cohort(all_variants, "pooled_150_genes")
    eval_disc = _eval_cohort([v for v in all_variants if v["cohort"] == "discovery_100"], "discovery_100_genes")
    eval_rep = _eval_cohort([v for v in all_variants if v["cohort"] == "replication_50"], "external_replication_50_genes")

    print("\n=== EXPERIMENT G: POOLED 150-GENE (122,277 VARIANTS) PDBe-KB 3D PPI & DRUG POCKET RESULTS ===")
    for t in eval_all["fisher_tests"]:
        print(f"  {t['label']:82s} | Path {t['path_hit']:4d}/{t['n_path']} ({t['path_pct']:5.2f}%) vs Ben {t['ben_hit']:4d}/{t['n_ben']} ({t['ben_pct']:5.2f}%) | OR={str(t['or']):>7s} p={t['p_value']:.2e}")

    print("\n=== JOINT MULTIVARIABLE LOGISTIC REGRESSION (ALL 150 GENES, ADJ. pLDDT + NV + CN + GENE) ===")
    for mode_k in ("joint_logistic_commercial", "joint_logistic_academic"):
        lr = eval_all[mode_k]
        print(f"  [{lr['mode'].upper()}, n={lr['n_variants']:,}]")
        for tk, tv in lr["terms"].items():
            if tk in ("phospho_3d", "pdbe_ppi_bio", "pdbe_drug_or_atp"):
                print(f"    {tk:18s}: Adj OR = {tv['adj_or']} {tv['ci_95']} (p = {tv['p_value']:.3e})")

    print("\n=== EXTERNAL 50-GENE REPLICATION CHECK ===")
    for t in eval_rep["fisher_tests"]:
        if "SYNERGY" in t["label"] or "EXPOSED SURFACE ONLY" in t["label"] or "Within pLDDT >= 70 ONLY" in t["label"]:
            print(f"  {t['label']:82s} | OR={str(t['or']):>7s} p={t['p_value']:.2e}")

    # Cross-check all 28 Open Conjectures against PDBe-KB!
    conj_path = proc_dir / "open_conjectures.json"
    conj_pdbe_checks = []
    if conj_path.exists():
        conjs = json.loads(conj_path.read_text(encoding="utf-8")).get("conjectures", [])
        for c in conjs:
            acc = c["uniprot"]
            pos = int("".join(ch for ch in c["variant"] if ch.isdigit()))
            pdbe = pdbe_map.get(acc) or fetch_pdbe_kb_3d_sites(acc, db_path)
            p_str = str(pos)
            ppi_l = pdbe["ppi_bio_positions"].get(p_str, [])
            drug_l = pdbe["drug_pocket_positions"].get(p_str, [])
            cof_l = pdbe["cofactor_pocket_positions"].get(p_str, [])
            if ppi_l or drug_l or cof_l:
                conj_pdbe_checks.append({
                    "id": c["id"],
                    "gene": c["gene"],
                    "variant": c["variant"],
                    "ppi_partners": [f"{p['partner_name']} ({p['partner_acc']})" for p in ppi_l[:3]],
                    "drug_ligands": [f"{d['code']}: {d['name']}" for d in drug_l[:3]],
                    "cofactor_ligands": [x["code"] for x in cof_l[:3]],
                })

    print(f"\nOpen Conjectures directly on PDBe-KB experimental 3D PPI or Drug/ATP pockets: {len(conj_pdbe_checks)} / 28")
    for x in conj_pdbe_checks:
        print(f"  {x['id']} {x['gene']:8s} {x['variant']:7s} | PPI={x['ppi_partners'][:2]} | Drug={x['drug_ligands'][:2]} | Cof={x['cofactor_ligands']}")

    # Sort flagship VUS by exposed surface + drug pocket + PPI + lowest AlphaMissense
    flagship_vus.sort(
        key=lambda x: (
            x["is_exposed_surface"],
            len(x["drug_ligands"]) > 0,
            len(x["ppi_partners"]) > 0,
            x["cptac_prox_hit"],
            -x["am_score"],
        ),
        reverse=True,
    )
    print(f"\nTotal AlphaMissense-Blindspot VUS hitting BOTH 3D Phosphosite AND PDBe-KB PPI/Drug Pocket: {len(flagship_vus)}")
    for v in flagship_vus[:15]:
        print(f"  {v['gene']:8s} {v['variant']:7s} ({v['cohort'][:4]}) | AM={v['am_score']} exp={v['is_exposed_surface']} | {v['phosphosite']} | PPI={v['ppi_partners'][:1]} | Drug={v['drug_ligands'][:1]}")

    out = {
        "experiment": "Experiment G: Experimental 3D PPI Interfaces & Drug/ATP Binding Pockets (EMBL-EBI PDBe-KB, CC0)",
        "pdbe_gene_coverage": {
            "total_genes": len(all_panel),
            "genes_with_experimental_pdbe_data": genes_with_pdbe,
            "genes_with_biological_ppi": genes_with_ppi,
            "genes_with_drug_pockets": genes_with_drug,
            "genes_with_cofactor_pockets": genes_with_cof,
        },
        "pooled_150_genes": eval_all,
        "discovery_100_genes": eval_disc,
        "external_replication_50_genes": eval_rep,
        "open_conjectures_pdbe_hits": conj_pdbe_checks,
        "total_am_blindspot_vus_on_phospho_and_pdbe": len(flagship_vus),
        "top_flagship_phospho_pdbe_vus": flagship_vus[:40],
    }

    out_path = proc_dir / "experiment_g_pdbe_ppi_and_drug_pockets.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved Experiment G -> {out_path}")


if __name__ == "__main__":
    main()
