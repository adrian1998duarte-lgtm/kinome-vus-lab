"""Experiment D: Independent 50-Gene Out-of-Sample External Replication & Multi-Disease Discovery.

Tests the locked Kinome-VUS 3D structural gating + Durham surface exposure hypothesis on
50 completely unseen human signaling, immunology, RASopathy, TGF-beta, DNA-repair, and
neurodevelopmental kinase genes (ZERO overlap with the 100-gene oncology discovery cohort).

Evaluates BOTH Academic and Commercial-Safe modes, verifies out-of-sample replication of:
- Disordered-region depletion (pLDDT < 70)
- Structured (pLDDT >= 70) + 3D < 8 A enrichment
- Strict Within-pLDDT >= 70 control & Exact S/T/Y amino acid control
- Pure Exposed Surface (NV >= 0.45, CN_10A <= 14) enrichment
- AlphaMissense-independent blindspot enrichment (AM < 0.564)

Surfaces top brand-new ClinVar VUS conjectures enriched with cBioPortal MSK-IMPACT tumors & gnomAD AF.
"""

from __future__ import annotations

import json
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.academic_plugins.alphafold_kinome import fetch_alphafold_kinome, fetch_alphamissense_scores
from src.core.analyzer import analyze_gene
from src.core.cbioportal_client import lookup_somatic_tumor_recurrence
from src.core.clients_commercial import fetch_alphafold_plddt, fetch_clinvar_missense, fetch_uniprot_protein
from src.core.gene_panel_replication_50 import REPLICATION_PANEL_50
from src.core.spatial_and_clinical import (
    classify_surface_zone,
    compute_surface_exposure_3d,
    fetch_alphafold_pdb,
    fetch_gnomad_and_clinvar_variant,
    fetch_opentargets_drugs,
    parse_pdb_residue_coords,
)


def _fisher(p_hit: int, p_tot: int, b_hit: int, b_tot: int, label: str) -> dict[str, Any]:
    table = [[p_hit, max(0, p_tot - p_hit)], [b_hit, max(0, b_tot - b_hit)]]
    res = fisher_exact(table, alternative="two-sided")
    odds = float(res.statistic) if res.statistic != float("inf") else 999.0
    pval = float(res.pvalue)
    return {
        "label": label,
        "p_hit": p_hit,
        "p_tot": p_tot,
        "p_pct": round(100.0 * p_hit / p_tot, 2) if p_tot else 0.0,
        "b_hit": b_hit,
        "b_tot": b_tot,
        "b_pct": round(100.0 * b_hit / b_tot, 2) if b_tot else 0.0,
        "or": round(odds, 3),
        "p_value": float(f"{pval:.4e}"),
        "sig": pval < 0.05,
    }


def _process_one_gene(item: dict[str, str], raw_dir: Path) -> dict[str, Any]:
    gene = item["gene"]
    acc = item["uniprot"]
    try:
        up = fetch_uniprot_protein(acc, raw_dir)
        pl = fetch_alphafold_plddt(acc, raw_dir)
        cv = fetch_clinvar_missense(gene, up["sequence"], raw_dir)
        coords = parse_pdb_residue_coords(fetch_alphafold_pdb(acc, raw_dir))
        surf = compute_surface_exposure_3d(coords) if coords else {}
        kn = fetch_alphafold_kinome(acc, raw_dir)
        am = fetch_alphamissense_scores(acc, raw_dir)

        ann_ac, sum_ac = analyze_gene(item, up, pl, cv, kn, am, "academic", pdb_coords=coords)
        ann_co, sum_co = analyze_gene(item, up, pl, cv, None, None, "commercial", pdb_coords=coords)

        for v in ann_ac:
            nv, cn = surf.get(v["pos"], (None, None))
            v["nv_exposure"] = nv
            v["cn_10a"] = cn
            v["surface_zone"] = classify_surface_zone(v["plddt"], nv, cn)
        for v in ann_co:
            nv, cn = surf.get(v["pos"], (None, None))
            v["nv_exposure"] = nv
            v["cn_10a"] = cn
            v["surface_zone"] = classify_surface_zone(v["plddt"], nv, cn)

        return {"gene": gene, "ok": True, "ac": ann_ac, "co": ann_co, "sum_ac": sum_ac, "sum_co": sum_co}
    except Exception as exc:
        return {"gene": gene, "ok": False, "error": str(exc), "ac": [], "co": []}


def _eval_mode(all_vars: list[dict[str, Any]], mode: str) -> dict[str, Any]:
    strong = {
        "DIRECT_PHOSPHO_ABOLITION", "DIRECT_PHOSPHOMIMETIC",
        "DIRECT_PHOSPHO_SWAP", "MOTIF_KEY_POSITION", "SPATIAL_3D_PROXIMAL",
    }
    direct = {"DIRECT_PHOSPHO_ABOLITION", "DIRECT_PHOSPHOMIMETIC", "DIRECT_PHOSPHO_SWAP"}
    direct_motif = direct | {"MOTIF_KEY_POSITION"}
    any_lin = direct_motif | {"FLANKING_WINDOW_7AA"}

    P = [v for v in all_vars if v["clinsig"] == "Pathogenic"]
    B = [v for v in all_vars if v["clinsig"] == "Benign"]
    V = [v for v in all_vars if v["clinsig"] == "VUS"]

    Ps = [v for v in P if v["plddt"] is not None and v["plddt"] >= 70.0]
    Bs = [v for v in B if v["plddt"] is not None and v["plddt"] >= 70.0]

    P_exp = [v for v in Ps if v["surface_zone"] == "EXPOSED_SURFACE"]
    B_exp = [v for v in Bs if v["surface_zone"] == "EXPOSED_SURFACE"]

    P_sty = [v for v in Ps if v["ref"] in ("S", "T", "Y")]
    B_sty = [v for v in Bs if v["ref"] in ("S", "T", "Y")]

    tests = [
        _fisher(
            sum(1 for v in P if v["impact_type"] in any_lin), len(P),
            sum(1 for v in B if v["impact_type"] in any_lin), len(B),
            "Unfiltered Linear ±7aa Window (All Regions)",
        ),
        _fisher(
            sum(1 for v in P if (v["plddt"] is not None and v["plddt"] < 70.0) and v["impact_type"] in direct_motif), len(P),
            sum(1 for v in B if (v["plddt"] is not None and v["plddt"] < 70.0) and v["impact_type"] in direct_motif), len(B),
            "Disordered Region (pLDDT < 70) Direct/Motif Depletion Control",
        ),
        _fisher(
            sum(1 for v in P if (v["plddt"] is not None and v["plddt"] >= 70.0) and v["impact_type"] in strong), len(P),
            sum(1 for v in B if (v["plddt"] is not None and v["plddt"] >= 70.0) and v["impact_type"] in strong), len(B),
            "Combined Structured (pLDDT >= 70) Direct + Motif + 3D < 8A",
        ),
        _fisher(
            sum(1 for v in P if (v["plddt"] is not None and v["plddt"] >= 70.0) and v["impact_type"] == "SPATIAL_3D_PROXIMAL"), len(P),
            sum(1 for v in B if (v["plddt"] is not None and v["plddt"] >= 70.0) and v["impact_type"] == "SPATIAL_3D_PROXIMAL"), len(B),
            "3D Long-Range Spatial Contact (< 8A, |lin| > 7, pLDDT >= 70)",
        ),
        _fisher(
            sum(1 for v in Ps if v["impact_type"] in strong), len(Ps),
            sum(1 for v in Bs if v["impact_type"] in strong), len(Bs),
            "STRICT CONTROL — Within pLDDT >= 70 ONLY: Combined Direct+Motif+3D",
        ),
        _fisher(
            sum(1 for v in P_sty if v["impact_type"] in direct), len(P_sty),
            sum(1 for v in B_sty if v["impact_type"] in direct), len(B_sty),
            "STRICT CONTROL — Exact S/T/Y Amino Acid Match (pLDDT >= 70)",
        ),
        _fisher(
            sum(1 for v in P_exp if v["impact_type"] in strong), len(P_exp),
            sum(1 for v in B_exp if v["impact_type"] in strong), len(B_exp),
            "STRICT CONTROL — EXPOSED SURFACE ONLY (NV >= 0.45, CN <= 14)",
        ),
    ]

    if mode == "academic":
        P_am = [v for v in Ps if v["am_pathogenicity"] is not None and v["am_pathogenicity"] < 0.564]
        B_am = [v for v in Bs if v["am_pathogenicity"] is not None and v["am_pathogenicity"] < 0.564]
        tests.append(
            _fisher(
                sum(1 for v in P_am if v["impact_type"] in strong), len(P_am),
                sum(1 for v in B_am if v["impact_type"] in strong), len(B_am),
                "STRICT CONTROL — AlphaMissense Blindspots (pLDDT >= 70 & AM < 0.564)",
            )
        )

    vus_strong = [v for v in V if (v["plddt"] is not None and v["plddt"] >= 70.0) and v["impact_type"] in strong]
    vus_exposed = [v for v in vus_strong if v["surface_zone"] == "EXPOSED_SURFACE"]
    vus_blindspots = [v for v in vus_strong if v["am_pathogenicity"] is not None and v["am_pathogenicity"] < 0.564]

    return {
        "totals": {
            "total_missense": len(all_vars),
            "pathogenic": len(P),
            "benign": len(B),
            "vus": len(V),
            "structured_vus_hits": len(vus_strong),
            "exposed_surface_vus_hits": len(vus_exposed),
            "am_blindspot_vus_hits": len(vus_blindspots),
        },
        "replication_tests": tests,
    }


def main() -> None:
    raw_dir = ROOT / "data" / "raw"
    proc_dir = ROOT / "data" / "processed"
    db_path = ROOT / "data" / "cache" / "kinome_cache.sqlite"

    print(f"Running Experiment D across {len(REPLICATION_PANEL_50)} ZERO-OVERLAP external replication genes...")
    all_ac: list[dict[str, Any]] = []
    all_co: list[dict[str, Any]] = []
    gene_summaries = []
    errors = []

    with ThreadPoolExecutor(max_workers=6) as pool:
        futs = [pool.submit(_process_one_gene, item, raw_dir) for item in REPLICATION_PANEL_50]
        for f in futs:
            res = f.result()
            if not res["ok"]:
                errors.append(f"{res['gene']}: {res['error']}")
                print(f"  [ERR] {res['gene']}: {res['error']}")
                continue
            all_ac.extend(res["ac"])
            all_co.extend(res["co"])
            gene_summaries.append(res["sum_ac"])

    ac_eval = _eval_mode(all_ac, "academic")
    co_eval = _eval_mode(all_co, "commercial")

    # Surface top brand-new exposed-surface & AlphaMissense-blindspot VUS discoveries from the 50 unseen genes!
    strong = {
        "DIRECT_PHOSPHO_ABOLITION", "DIRECT_PHOSPHOMIMETIC",
        "DIRECT_PHOSPHO_SWAP", "MOTIF_KEY_POSITION", "SPATIAL_3D_PROXIMAL",
    }
    cand_vus = [
        v for v in all_ac
        if v["clinsig"] == "VUS" and v["plddt"] is not None and v["plddt"] >= 70.0 and v["impact_type"] in strong
    ]
    cand_vus.sort(
        key=lambda v: (
            v["surface_zone"] == "EXPOSED_SURFACE",
            v["impact_type"] in ("DIRECT_PHOSPHO_ABOLITION", "DIRECT_PHOSPHOMIMETIC"),
            bool(v["am_pathogenicity"] is not None and v["am_pathogenicity"] < 0.564),
            v["priority_score"],
        ),
        reverse=True,
    )

    # Enrich top 30 discoveries across diverse genes with cBioPortal MSK-IMPACT, gnomAD AF & Open Targets drugs
    selected = []
    gene_cap: dict[str, int] = {}
    for v in cand_vus:
        if gene_cap.get(v["gene"], 0) >= 2:
            continue
        gene_cap[v["gene"]] = gene_cap.get(v["gene"], 0) + 1
        som = lookup_somatic_tumor_recurrence(v["gene"], v["variant"], v["pos"], db_path)
        gn = fetch_gnomad_and_clinvar_variant(v["gene"], v["ref"], v["pos"], v["alt"], raw_dir)
        drugs = fetch_opentargets_drugs(v["top_kinase"] or v["gene"], raw_dir)
        selected.append({
            "gene": v["gene"],
            "uniprot": v["uniprot"],
            "pathway": v["pathway"],
            "variant": v["variant"],
            "pos": v["pos"],
            "ref": v["ref"],
            "alt": v["alt"],
            "impact_type": v["impact_type"],
            "motif_detail": v["motif_detail"],
            "phosphosite": f"{v['phosphosite_aa']}{v['phosphosite_pos']}",
            "phosphosite_aa": v["phosphosite_aa"],
            "phosphosite_pos": v["phosphosite_pos"],
            "is_tyrosine": v["phosphosite_aa"] == "Y",
            "top_kinase": v["top_kinase"] or ("Tyrosine Kinase (UniProt pY)" if v["phosphosite_aa"] == "Y" else "UniProt"),
            "is_novel_kinome": v["is_novel_kinome_site"],
            "distance_3d": v["distance_3d_angstroms"],
            "plddt": v["plddt"],
            "nv_exposure": v["nv_exposure"],
            "cn_10a": v["cn_10a"],
            "surface_zone": v["surface_zone"],
            "am_pathogenicity": v["am_pathogenicity"],
            "am_class": v["am_class"],
            "is_am_blindspot": bool(v["am_pathogenicity"] is not None and v["am_pathogenicity"] < 0.564),
            "priority_score": v["priority_score"],
            "conditions": v.get("conditions", []),
            "gnomad_af": gn.get("max_gnomad_af"),
            "pm2_rare": gn.get("pm2_rare", True),
            "cbioportal_exact_tumors": som["exact_variant_tumors"],
            "cbioportal_codon_tumors": som["same_codon_tumors"],
            "drugs": [d["name"] for d in drugs.get("drugs", [])[:4]],
        })
        if len(selected) >= 30:
            break

    payload = {
        "panel_size": len(gene_summaries),
        "zero_overlap_with_100gene_panel": True,
        "errors": errors,
        "academic": ac_eval,
        "commercial": co_eval,
        "gene_summaries": sorted(gene_summaries, key=lambda x: x.get("total_missense", x.get("vus", 0)), reverse=True),
        "top_new_discoveries": selected,
    }

    out_path = proc_dir / "experiment_d_external_replication_50.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print(f"\n=== EXPERIMENT D: 50-GENE EXTERNAL REPLICATION ({ac_eval['totals']['total_missense']:,} VERIFIED CLINVAR VARIANTS) ===")
    print(f"Totals: Pathogenic={ac_eval['totals']['pathogenic']:,}, Benign={ac_eval['totals']['benign']:,}, VUS={ac_eval['totals']['vus']:,}")
    print("\n--- ACADEMIC MODE ---")
    for t in ac_eval["replication_tests"]:
        print(f"  {t['label']:65s} | P={t['p_hit']}/{t['p_tot']} ({t['p_pct']}%) vs B={t['b_hit']}/{t['b_tot']} ({t['b_pct']}%) | OR={t['or']} | p={t['p_value']}")
    print("\n--- COMMERCIAL-SAFE MODE (ZERO CC BY-NC) ---")
    for t in co_eval["replication_tests"]:
        print(f"  {t['label']:65s} | P={t['p_hit']}/{t['p_tot']} ({t['p_pct']}%) vs B={t['b_hit']}/{t['b_tot']} ({t['b_pct']}%) | OR={t['or']} | p={t['p_value']}")
    print("\n--- TOP 12 BRAND-NEW DISCOVERY VUS FROM 50 UNSEEN GENES ---")
    for d in selected[:12]:
        bs = " [AM BLINDSPOT]" if d["is_am_blindspot"] else ""
        print(f"  {d['gene']:8s} {d['variant']:8s} | {d['impact_type']:23s} | {d['phosphosite']}({d['top_kinase']}) | {d['surface_zone']:15s} NV={d['nv_exposure']} | AM={d['am_pathogenicity']}{bs} | MSK={d['cbioportal_exact_tumors']}(cod={d['cbioportal_codon_tumors']}) | {d['pathway']}")
    print(f"\nSaved -> {out_path}")


if __name__ == "__main__":
    main()
