"""Kinome-VUS Lab — Reproducible Precision Oncology Pipeline.

Usage:
    .venv\\Scripts\\python.exe run_pipeline.py --mode academic
    .venv\\Scripts\\python.exe run_pipeline.py --mode commercial
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from src.core.analyzer import analyze_gene, compute_statistical_validation
from src.core.clients_commercial import (
    fetch_alphafold_plddt,
    fetch_clinvar_missense,
    fetch_uniprot_protein,
)
from src.core.gene_panel import ONCOLOGY_PANEL
from src.core.panel_100 import load_panel_100
from src.core.spatial_and_clinical import fetch_alphafold_pdb, parse_pdb_residue_coords


def run(mode: str, panel_name: str = "100", limit: int | None = None, with_3d: bool = True) -> None:
    raw_dir = ROOT / "data" / "raw"
    out_dir = ROOT / "data" / "processed"
    raw_dir.mkdir(parents=True, exist_ok=True)
    out_dir.mkdir(parents=True, exist_ok=True)

    fetch_kinome = None
    fetch_am = None
    if mode == "academic":
        from src.academic_plugins.alphafold_kinome import (
            fetch_alphafold_kinome,
            fetch_alphamissense_scores,
        )
        fetch_kinome = fetch_alphafold_kinome
        fetch_am = fetch_alphamissense_scores

    base_panel = load_panel_100(raw_dir) if panel_name == "100" else ONCOLOGY_PANEL
    panel = base_panel[:limit] if limit else base_panel
    all_variants = []
    gene_summaries = []

    print(f"=== Kinome-VUS Lab | Mode: {mode.upper()} | Panel: {panel_name} ({len(panel)} genes) | 3D={with_3d} ===")

    def process_one(item):
        gene = item["gene"]
        uniprot = item["uniprot"]
        up = fetch_uniprot_protein(uniprot, raw_dir)
        plddt = fetch_alphafold_plddt(uniprot, raw_dir)
        clinvar = fetch_clinvar_missense(gene, up["sequence"], raw_dir)
        pdb_coords = parse_pdb_residue_coords(fetch_alphafold_pdb(uniprot, raw_dir)) if with_3d else None
        kinome = fetch_kinome(uniprot, raw_dir) if fetch_kinome else None
        am = fetch_am(uniprot, raw_dir) if fetch_am else None
        return analyze_gene(item, up, plddt, clinvar, kinome, am, mode, pdb_coords=pdb_coords)

    completed = 0
    with ThreadPoolExecutor(max_workers=6) as pool:
        futures = {pool.submit(process_one, item): item for item in panel}
        for fut in as_completed(futures):
            item = futures[fut]
            completed += 1
            try:
                annotated, gstats = fut.result()
                all_variants.extend(annotated)
                gene_summaries.append(gstats)
                if completed <= 10 or completed % 10 == 0 or completed == len(panel):
                    print(
                        f"[{completed:03d}/{len(panel):03d}] {gstats['gene']} ({gstats['uniprot']}) "
                        f"vars={gstats['clinvar_missense_total']} "
                        f"(P={gstats['pathogenic_count']}, B={gstats['benign_count']}, VUS={gstats['vus_count']}) | "
                        f"KinomeHC={gstats['kinome_high_vhigh_sites']} (Novel={gstats['novel_high_vhigh_sites']})",
                        flush=True,
                    )
            except Exception as exc:
                print(f"[{completed:03d}/{len(panel):03d}] WARN {item['gene']}: {exc}", flush=True)

    gene_order = {item["gene"]: idx for idx, item in enumerate(panel)}
    gene_summaries.sort(key=lambda g: gene_order.get(g["gene"], 999))

    validation = compute_statistical_validation(all_variants)

    # Prioritized VUS findings (Direct, Motif, OR 3D Long-Range Spatial Contact <8A)
    vus_findings = sorted(
        [
            v for v in all_variants
            if v["clinsig"] == "VUS"
            and v["impact_type"] in (
                "DIRECT_PHOSPHO_ABOLITION",
                "DIRECT_PHOSPHOMIMETIC",
                "DIRECT_PHOSPHO_SWAP",
                "MOTIF_KEY_POSITION",
                "SPATIAL_3D_PROXIMAL",
            )
        ],
        key=lambda x: (x["priority_score"], x["site_confidence"] or 0.0, -(x["am_pathogenicity"] if x["am_pathogenicity"] is not None else 1.0)),
        reverse=True,
    )

    # Known Pathogenic phosphosite hits (positive controls)
    pathogenic_controls = sorted(
        [
            v for v in all_variants
            if v["clinsig"] == "Pathogenic"
            and v["impact_type"] in (
                "DIRECT_PHOSPHO_ABOLITION",
                "DIRECT_PHOSPHOMIMETIC",
                "DIRECT_PHOSPHO_SWAP",
                "MOTIF_KEY_POSITION",
                "SPATIAL_3D_PROXIMAL",
            )
        ],
        key=lambda x: (x["priority_score"], x["site_confidence"] or 0.0),
        reverse=True,
    )

    prefix = f"{mode}_"

    # Save prioritized VUS CSV
    csv_path = out_dir / f"{prefix}vus_kinome_findings.csv"
    if vus_findings:
        with csv_path.open("w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(f, fieldnames=list(vus_findings[0].keys()))
            writer.writeheader()
            writer.writerows(vus_findings)

    # Save full validation & dashboard JSON bundle
    report = {
        "generated_utc": datetime.now(timezone.utc).isoformat(),
        "mode": mode,
        "license_notice": (
            "ACADEMIC / NON-COMMERCIAL ONLY (includes AlphaFold Kinome & AlphaMissense CC BY-NC 4.0)."
            if mode == "academic"
            else "COMMERCIAL-SAFE CORE (UniProtKB CC BY 4.0, AlphaFold DB pLDDT CC BY 4.0, NCBI ClinVar Public Domain)."
        ),
        "panel_size": len(panel),
        "validation": validation,
        "gene_summaries": gene_summaries,
        "top_vus_findings": vus_findings[:250],
        "top_pathogenic_controls": pathogenic_controls[:100],
    }

    report_path = out_dir / f"{prefix}report.json"
    report_path.write_text(json.dumps(report, indent=2), encoding="utf-8")

    print("\n=== STATISTICAL VALIDATION SUMMARY ===")
    ct = validation["cohort_totals"]
    print(f"Total verified ClinVar missense variants: {ct['total_missense_variants']} (Pathogenic={ct['pathogenic']}, Benign={ct['benign']}, VUS={ct['vus']})")
    for t in validation["fisher_enrichment_tests"]:
        sig = "SIGNIFICANT" if t["significant_p05"] else "ns"
        print(
            f"  - {t['test']}:\n"
            f"      Path={t['pathogenic_hit']}/{t['pathogenic_total']} ({t['pathogenic_rate_pct']}%) vs "
            f"Ben={t['benign_hit']}/{t['benign_total']} ({t['benign_rate_pct']}%) | "
            f"OR={t['odds_ratio']} (95% CI {t['ci_95']}) | p={t['p_value']} [{sig}]"
        )
    bs = validation["blindspot_validation_on_known_pathogenic"]
    print(
        f"\nKnown Pathogenic Blindspot Audit: {bs['pathogenic_phospho_or_motif_total']} phospho/motif hits -> "
        f"{bs['pathogenic_in_disordered_idr']} ({bs['pathogenic_idr_pct']}%) in IDR (pLDDT<70), "
        f"{bs['pathogenic_underscored_by_alphamissense_lt_0564']}/{bs['pathogenic_with_alphamissense']} "
        f"({bs['pathogenic_am_blindspot_pct']}%) under-scored by AlphaMissense (<0.564)."
    )
    ds = validation["vus_discovery_summary"]
    print(
        f"VUS Discoveries: {ds['vus_direct_or_key_motif_total']} strong hits "
        f"(Direct={ds['vus_direct_phosphosite']}, Phosphomimetic={ds['vus_direct_phosphomimetic']}, "
        f"Motif={ds['vus_motif_key_disruption']}, NovelKinome={ds['vus_hitting_novel_unannotated_kinome_sites']}, "
        f"AlphaMissenseBlindspots={ds['vus_alphamissense_blindspots']})"
    )
    print(f"\nSaved: {csv_path}")
    print(f"Saved: {report_path}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Kinome-VUS Lab Pipeline")
    parser.add_argument("--mode", choices=["academic", "commercial"], default="academic")
    parser.add_argument("--panel", choices=["25", "100"], default="100")
    parser.add_argument("--limit", type=int, default=None, help="Optional limit on number of genes")
    parser.add_argument("--no-3d", action="store_true", help="Skip 3D PDB spatial contacts")
    args = parser.parse_args()
    run(mode=args.mode, panel_name=args.panel, limit=args.limit, with_3d=not args.no_3d)
