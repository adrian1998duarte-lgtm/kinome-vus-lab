"""Experiment C: Direct Phosphomimetic (S/T/Y -> D/E) Locks & De Novo Phosphosite Creation Scan.

Mines all 102,688 canonical-sequence-verified ClinVar missense variants across the 100-gene
oncology cohort for two underexplored gain-of-function / rewiring phosphorylation mechanisms:
1. Direct Phosphomimetic Locks (S/T/Y -> D/E at high-confidence structured phosphosites)
2. De Novo Phosphosite Creation (non-S/T/Y -> S/T/Y creating canonical kinase motifs in folded 3D space)

Tests statistical enrichment (two-sided Fisher's exact test) and cross-references top ClinVar VUS
with Durham 3D surface exposure (NV/CN_10A), AlphaMissense, cBioPortal MSK-IMPACT somatic tumors,
and MaveDB wet-lab functional scores.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

from scipy.stats import fisher_exact

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.academic_plugins.alphafold_kinome import fetch_alphafold_kinome, fetch_alphamissense_scores
from src.core.analyzer import analyze_gene
from src.core.cbioportal_client import lookup_somatic_tumor_recurrence
from src.core.clients_commercial import fetch_alphafold_plddt, fetch_clinvar_missense, fetch_uniprot_protein
from src.core.mavedb_client import lookup_mavedb_wetlab
from src.core.spatial_and_clinical import (
    classify_surface_zone,
    compute_surface_exposure_3d,
    detect_denovo_phosphosite,
    fetch_alphafold_pdb,
    parse_pdb_residue_coords,
)


def _fisher(p_hit: int, p_tot: int, b_hit: int, b_tot: int) -> dict:
    table = [[p_hit, max(0, p_tot - p_hit)], [b_hit, max(0, b_tot - b_hit)]]
    res = fisher_exact(table, alternative="two-sided")
    odds = float(res.statistic) if res.statistic != float("inf") else 999.0
    pval = float(res.pvalue)
    return {
        "p_hit": p_hit,
        "p_tot": p_tot,
        "p_pct": round(100.0 * p_hit / p_tot, 3) if p_tot else 0.0,
        "b_hit": b_hit,
        "b_tot": b_tot,
        "b_pct": round(100.0 * b_hit / b_tot, 3) if b_tot else 0.0,
        "or": round(odds, 3),
        "p_value": float(f"{pval:.4e}"),
        "sig": pval < 0.05,
    }


def main() -> None:
    raw_dir = ROOT / "data" / "raw"
    proc_dir = ROOT / "data" / "processed"
    db_path = ROOT / "data" / "cache" / "kinome_cache.sqlite"

    ac_rep = json.loads((proc_dir / "academic_report.json").read_text(encoding="utf-8"))
    genes = [
        {"gene": g["gene"], "uniprot": g["uniprot"], "pathway": g["pathway"], "role": g.get("role", "Oncology driver")}
        for g in ac_rep["gene_summaries"]
    ]

    p_tot = b_tot = p_struct_tot = b_struct_tot = 0
    mim_p = mim_b = mim_s_p = mim_s_b = 0
    dn_all_p = dn_all_b = dn_s_p = dn_s_b = dn_exp_p = dn_exp_b = 0
    dn_am_p = dn_am_b = p_am_tot = b_am_tot = 0

    phosphomimetic_hits = []
    denovo_vus_hits = []
    denovo_path_hits = []

    for item in genes:
        gene = item["gene"]
        acc = item["uniprot"]
        up = fetch_uniprot_protein(acc, raw_dir)
        pl = fetch_alphafold_plddt(acc, raw_dir)
        cv = fetch_clinvar_missense(gene, up["sequence"], raw_dir)
        coords = parse_pdb_residue_coords(fetch_alphafold_pdb(acc, raw_dir))
        surf = compute_surface_exposure_3d(coords) if coords else {}
        kn = fetch_alphafold_kinome(acc, raw_dir)
        am = fetch_alphamissense_scores(acc, raw_dir)

        ann, _ = analyze_gene(item, up, pl, cv, kn, am, "academic", pdb_coords=coords)
        seq = up["sequence"]

        for v in ann:
            cs = v["clinsig"]
            pos = v["pos"]
            plddt = v["plddt"]
            is_s = plddt is not None and plddt >= 70.0
            nv, cn = surf.get(pos, (None, None))
            zone = classify_surface_zone(plddt, nv, cn)
            is_exp = zone == "EXPOSED_SURFACE"
            am_val = v["am_pathogenicity"]

            if cs == "Pathogenic":
                p_tot += 1
                if is_s:
                    p_struct_tot += 1
                    if am_val is not None and am_val < 0.564:
                        p_am_tot += 1
            elif cs == "Benign":
                b_tot += 1
                if is_s:
                    b_struct_tot += 1
                    if am_val is not None and am_val < 0.564:
                        b_am_tot += 1

            # 1. Direct Phosphomimetic (S/T/Y -> D/E)
            if v["impact_type"] == "DIRECT_PHOSPHOMIMETIC":
                if cs == "Pathogenic":
                    mim_p += 1
                    if is_s:
                        mim_s_p += 1
                elif cs == "Benign":
                    mim_b += 1
                    if is_s:
                        mim_s_b += 1
                if is_s or cs in ("Pathogenic", "VUS"):
                    phosphomimetic_hits.append({
                        "gene": gene,
                        "uniprot": acc,
                        "variant": v["variant"],
                        "clinsig": cs,
                        "site": f"{v['phosphosite_aa']}{v['phosphosite_pos']}",
                        "kinase": v["top_kinase"] or ("UniProt pY" if v["phosphosite_aa"] == "Y" else "UniProt"),
                        "novel_kinome": v["is_novel_kinome_site"],
                        "plddt": plddt,
                        "surface_zone": zone,
                        "nv_exposure": nv,
                        "cn_10a": cn,
                        "am": am_val,
                        "am_class": v["am_class"],
                        "is_am_blindspot": bool(am_val is not None and am_val < 0.564),
                        "conditions": v.get("conditions", []),
                    })

            # 2. De Novo Phosphosite Creation (non-S/T/Y -> S/T/Y creating canonical motif)
            dn = detect_denovo_phosphosite(pos, v["ref"], v["alt"], seq)
            if dn:
                if cs == "Pathogenic":
                    dn_all_p += 1
                    if is_s:
                        dn_s_p += 1
                        if am_val is not None and am_val < 0.564:
                            dn_am_p += 1
                    if is_exp:
                        dn_exp_p += 1
                    if is_s:
                        denovo_path_hits.append({
                            "gene": gene, "variant": v["variant"], "created": dn["created_residue"],
                            "motifs": dn["motifs"], "plddt": plddt, "surface_zone": zone,
                            "nv": nv, "cn": cn, "am": am_val,
                        })
                elif cs == "Benign":
                    dn_all_b += 1
                    if is_s:
                        dn_s_b += 1
                        if am_val is not None and am_val < 0.564:
                            dn_am_b += 1
                    if is_exp:
                        dn_exp_b += 1
                elif cs == "VUS" and is_s:
                    denovo_vus_hits.append({
                        "gene": gene,
                        "uniprot": acc,
                        "variant": v["variant"],
                        "pos": pos,
                        "created_residue": dn["created_residue"],
                        "motifs": dn["motifs"],
                        "mutated_window": dn["mutated_window"],
                        "plddt": plddt,
                        "surface_zone": zone,
                        "nv_exposure": nv,
                        "cn_10a": cn,
                        "am": am_val,
                        "am_class": v["am_class"],
                        "is_am_blindspot": bool(am_val is not None and am_val < 0.564),
                    })

    # Enrich all structured phosphomimetic hits + top exposed de novo VUS with cBioPortal MSK-IMPACT & MaveDB!
    for rec in phosphomimetic_hits:
        pos_num = int("".join(ch for ch in rec["variant"] if ch.isdigit()))
        rec["cbioportal"] = lookup_somatic_tumor_recurrence(rec["gene"], rec["variant"], pos_num, db_path)
        rec["mavedb"] = lookup_mavedb_wetlab(rec["gene"], rec["variant"], raw_dir, db_path)

    # Prioritize exposed-surface de novo VUS and enrich top 60 with cBioPortal + MaveDB
    denovo_vus_hits.sort(
        key=lambda x: (
            x["surface_zone"] == "EXPOSED_SURFACE",
            len(x["motifs"]),
            x["is_am_blindspot"],
            x["plddt"] or 0.0,
        ),
        reverse=True,
    )
    enriched_denovo_vus = []
    for rec in denovo_vus_hits[:60]:
        som = lookup_somatic_tumor_recurrence(rec["gene"], rec["variant"], rec["pos"], db_path)
        mave = lookup_mavedb_wetlab(rec["gene"], rec["variant"], raw_dir, db_path)
        rec["cbioportal"] = som
        rec["mavedb"] = mave
        enriched_denovo_vus.append(rec)

    enriched_denovo_vus.sort(
        key=lambda x: (
            x["mavedb"]["any_damaging"],
            x["cbioportal"]["exact_variant_tumors"] >= 1,
            x["surface_zone"] == "EXPOSED_SURFACE",
            x["cbioportal"]["same_codon_tumors"],
            x["is_am_blindspot"],
        ),
        reverse=True,
    )

    stats = {
        "phosphomimetic_all": _fisher(mim_p, p_tot, mim_b, b_tot),
        "phosphomimetic_structured_within_plddt70": _fisher(mim_s_p, p_struct_tot, mim_s_b, b_struct_tot),
        "denovo_all_regions": _fisher(dn_all_p, p_tot, dn_all_b, b_tot),
        "denovo_structured_all_baseline": _fisher(dn_s_p, p_tot, dn_s_b, b_tot),
        "denovo_within_plddt70_only": _fisher(dn_s_p, p_struct_tot, dn_s_b, b_struct_tot),
        "denovo_exposed_surface": _fisher(dn_exp_p, p_struct_tot, dn_exp_b, b_struct_tot),
        "denovo_am_blindspots_within_plddt70": _fisher(dn_am_p, p_am_tot, dn_am_b, b_am_tot),
    }

    payload = {
        "cohort_genes": len(genes),
        "totals": {
            "pathogenic": p_tot,
            "benign": b_tot,
            "pathogenic_structured": p_struct_tot,
            "benign_structured": b_struct_tot,
            "total_phosphomimetic_hits": len(phosphomimetic_hits),
            "total_structured_denovo_vus": len(denovo_vus_hits),
            "exposed_surface_denovo_vus": sum(1 for x in denovo_vus_hits if x["surface_zone"] == "EXPOSED_SURFACE"),
        },
        "enrichment_stats": stats,
        "phosphomimetic_hits": sorted(
            phosphomimetic_hits,
            key=lambda x: (x["plddt"] is not None and x["plddt"] >= 70, x["clinsig"] == "VUS", x["cbioportal"]["exact_variant_tumors"]),
            reverse=True,
        ),
        "top_denovo_vus": enriched_denovo_vus[:35],
        "sample_denovo_pathogenic": denovo_path_hits[:15],
    }

    out_path = proc_dir / "experiment_c_phosphomimetic_and_denovo.json"
    out_path.write_text(json.dumps(payload, indent=2), encoding="utf-8")

    print("=== EXPERIMENT C: PHOSPHOMIMETIC & DE NOVO PHOSPHOSITE CREATION ===")
    for k, s in stats.items():
        print(f"  {k:42s}: P={s['p_hit']}/{s['p_tot']} ({s['p_pct']}%) vs B={s['b_hit']}/{s['b_tot']} ({s['b_pct']}%) | OR={s['or']} | p={s['p_value']}")
    print(f"\nPhosphomimetic hits total={len(phosphomimetic_hits)} (Structured VUS={sum(1 for x in phosphomimetic_hits if x['clinsig']=='VUS' and (x['plddt'] or 0)>=70)})")
    for x in payload["phosphomimetic_hits"][:12]:
        print(f"  [MIM {x['clinsig']:10s}] {x['gene']:7s} {x['variant']:7s} | site={x['site']}({x['kinase']}) | pLDDT={x['plddt']} | {x['surface_zone']:16s} | AM={x['am']} | MSK={x['cbioportal']['exact_variant_tumors']}(cod={x['cbioportal']['same_codon_tumors']}) | MaveLOF={x['mavedb']['any_damaging']}")
    print(f"\nTop De Novo Structured VUS (total structured={len(denovo_vus_hits)}, exposed={payload['totals']['exposed_surface_denovo_vus']}):")
    for x in enriched_denovo_vus[:12]:
        print(f"  [DENOVO VUS] {x['gene']:7s} {x['variant']:7s} | {x['surface_zone']:16s} | pLDDT={x['plddt']} | AM={x['am']} | MSK={x['cbioportal']['exact_variant_tumors']}(cod={x['cbioportal']['same_codon_tumors']}) | MaveLOF={x['mavedb']['any_damaging']} | {x['motifs'][0]}")
    print(f"\nSaved -> {out_path}")


if __name__ == "__main__":
    main()
