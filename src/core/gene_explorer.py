"""Proteome-Wide Human Gene Explorer (20,000+ Swiss-Prot Genes) & 2D Lollipop Data Builder.

Given ANY human gene symbol (e.g. ERBB2, STK11, KRAS, SCN1A, SYNGAP1, BRCA1, IDH1):
1. Dynamically resolves canonical reviewed human Swiss-Prot UniProtKB accession & protein sequence (CC BY 4.0).
2. Fetches AlphaFold DB v6 pLDDT confidence profile (downsampled to <= 200 crisp plotting points).
3. Collects UniProt protein domains, unified high-confidence phosphosites (strictly license-isolated!),
   PDBe-KB experimental 3D PPI & Drug/ATP pocket spans (CC0), and CPTAC tumor Ac-K sites if available.
4. Fetches canonical-sequence-verified ClinVar missense variants (Pathogenic, Benign, VUS, Conflicting)
   and flags every variant hitting a structured phosphosite, PPI interface, or drug/ATP pocket so the
   interactive 2D SVG Lollipop plot lets users click straight into 3D inspection!
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from src.core.analyzer import build_unified_phosphosites
from src.core.clients_commercial import fetch_alphafold_plddt, fetch_clinvar_missense, fetch_uniprot_protein
from src.core.gene_panel import ONCOLOGY_PANEL
from src.core.gene_panel_replication_50 import REPLICATION_PANEL_50
from src.core.pdbe_kb_client import fetch_pdbe_kb_3d_sites
from src.core.spatial_and_clinical import resolve_gene_to_uniprot

_KNOWN_GENE_ACC: dict[str, tuple[str, str]] = {
    g["gene"].upper(): (g["uniprot"], g.get("pathway", "Oncology"))
    for g in (ONCOLOGY_PANEL + REPLICATION_PANEL_50)
}


def _compress_positions_to_ranges(positions: list[int], max_gap: int = 2) -> list[list[int]]:
    """Compress sorted residue indices into compact [start, end] spans for fast 2D SVG rendering."""
    if not positions:
        return []
    ps = sorted(set(positions))
    ranges: list[list[int]] = [[ps[0], ps[0]]]
    for p in ps[1:]:
        if p <= ranges[-1][1] + max_gap:
            ranges[-1][1] = p
        else:
            ranges.append([p, p])
    return ranges


def _load_cptac_acetyl_for_gene(gene: str, raw_dir: Path) -> list[int]:
    """Return cached NCI CPTAC human tumor Ac-K sites if present for this gene (fast local read)."""
    g_u = gene.upper()
    out: set[int] = set()
    for p in raw_dir.glob("cptac_acetyl150_*.json"):
        try:
            sites = json.loads(p.read_text(encoding="utf-8")).get("sites", {})
            prefix = f"{g_u}:"
            for k in sites.keys():
                if k.startswith(prefix):
                    out.add(int(k.split(":")[1]))
        except Exception:
            continue
    return sorted(out)


def build_gene_lollipop_payload(symbol: str, mode: str, raw_dir: Path) -> dict[str, Any]:
    """Build complete 2D Lollipop & Proteome Explorer JSON for ANY human gene with strict license isolation."""
    gene = symbol.strip().upper()
    if not gene or len(gene) > 24:
        raise ValueError(f"Invalid gene symbol: '{symbol}'.")

    if gene in _KNOWN_GENE_ACC:
        uniprot, pathway = _KNOWN_GENE_ACC[gene]
    else:
        resolved = resolve_gene_to_uniprot(gene, raw_dir)
        if not resolved:
            raise ValueError(f"Human gene '{gene}' was not found in reviewed Swiss-Prot (taxon 9606).")
        uniprot = resolved["uniprot"]
        pathway = "Human Proteome (Live Swiss-Prot Lookup)"

    db_path = raw_dir.parent / "cache" / "kinome_cache.sqlite"
    up = fetch_uniprot_protein(uniprot, raw_dir)
    seq = up["sequence"]
    length = len(seq)
    plddt_map = fetch_alphafold_plddt(uniprot, raw_dir)
    clinvar = fetch_clinvar_missense(gene, seq, raw_dir)
    pdbe = fetch_pdbe_kb_3d_sites(uniprot, db_path)

    kinome = None
    am_scores = None
    if mode == "academic":
        from src.academic_plugins.alphafold_kinome import fetch_alphafold_kinome, fetch_alphamissense_scores
        kinome = fetch_alphafold_kinome(uniprot, raw_dir)
        am_scores = fetch_alphamissense_scores(uniprot, raw_dir)

    unified = build_unified_phosphosites(up, kinome, mode)
    hc_sites = [
        {
            "pos": s["pos"],
            "aa": s["aa"],
            "is_novel": bool(s["is_novel_kinome"]) if mode == "academic" else False,
            "is_tyrosine": s["aa"] == "Y",
            "kinase": (s.get("top_kinase_name") or ("Tyrosine (UniProt pY)" if s["aa"] == "Y" else "UniProt")) if mode == "academic" else ("UniProt pY" if s["aa"] == "Y" else "UniProt"),
            "plddt": round(plddt_map[s["pos"]], 1) if s["pos"] in plddt_map else None,
        }
        for s in sorted(unified.values(), key=lambda x: x["pos"])
        if s["is_high_confidence"]
    ]
    hc_pos_set = {s["pos"] for s in hc_sites}
    ppi_set = {int(k) for k in pdbe.get("ppi_bio_positions", {}).keys()}
    drug_set = {int(k) for k in pdbe.get("drug_pocket_positions", {}).keys()} | {int(k) for k in pdbe.get("cofactor_pocket_positions", {}).keys()}
    acetyl_positions = [p for p in _load_cptac_acetyl_for_gene(gene, raw_dir) if 1 <= p <= length and seq[p - 1] == "K"]

    # Downsample pLDDT profile to ~180 crisp bins for instant SVG path rendering
    step = max(1, length // 180)
    plddt_curve = []
    for p in range(1, length + 1, step):
        vals = [plddt_map[k] for k in range(p, min(length + 1, p + step)) if k in plddt_map]
        if vals:
            plddt_curve.append([p, round(sum(vals) / len(vals), 1)])

    # Group ClinVar missense variants by position + class for crisp lollipop stacks, preserving clickable exact variants!
    # Also compute summary counts
    counts = {"Pathogenic": 0, "Benign": 0, "VUS": 0, "Conflicting": 0}
    lollipops_by_pos: dict[int, dict[str, Any]] = {}
    functional_vus_list: list[dict[str, Any]] = []

    for v in clinvar:
        cs = v["clinsig"]
        counts[cs] = counts.get(cs, 0) + 1
        pos = int(v["pos"])
        vlabel = v["variant_label"]
        pl = plddt_map.get(pos)
        is_struct = pl is not None and pl >= 70.0
        near_phos = any(abs(pos - sp) <= 7 for sp in hc_pos_set)
        direct_phos = pos in hc_pos_set
        on_ppi = pos in ppi_set
        on_drug = pos in drug_set
        is_func = bool(is_struct and (near_phos or on_ppi or on_drug))

        am_val = None
        if mode == "academic" and am_scores and vlabel in am_scores:
            am_val = round(float(am_scores[vlabel][0]), 3)

        slot = lollipops_by_pos.get(pos)
        if slot is None:
            slot = {
                "pos": pos,
                "ref": v["ref"],
                "plddt": round(pl, 1) if pl is not None else None,
                "n_path": 0,
                "n_ben": 0,
                "n_vus": 0,
                "n_conf": 0,
                "total": 0,
                "direct_phos": direct_phos,
                "near_phos": near_phos,
                "on_ppi": on_ppi,
                "on_drug": on_drug,
                "top_variant": vlabel,
                "top_clinsig": cs,
                "variants": [],
            }
            lollipops_by_pos[pos] = slot

        slot["total"] += 1
        if cs == "Pathogenic":
            slot["n_path"] += 1
        elif cs == "Benign":
            slot["n_ben"] += 1
        elif cs == "VUS":
            slot["n_vus"] += 1
        else:
            slot["n_conf"] += 1

        # Prioritize Pathogenic > VUS > Conflicting > Benign for the primary click target at this codon
        prio_map = {"Pathogenic": 4, "VUS": 3, "Conflicting": 2, "Benign": 1}
        if prio_map.get(cs, 0) > prio_map.get(slot["top_clinsig"], 0):
            slot["top_variant"] = vlabel
            slot["top_clinsig"] = cs
        if len(slot["variants"]) < 5:
            slot["variants"].append({"v": vlabel, "c": cs, **({"am": am_val} if mode == "academic" and am_val is not None else {})})

        if cs == "VUS" and is_func:
            functional_vus_list.append({
                "variant": vlabel,
                "pos": pos,
                "plddt": round(pl, 1) if pl is not None else None,
                "direct_phos": direct_phos,
                "near_phos": near_phos,
                "on_ppi": on_ppi,
                "on_drug": on_drug,
                **({"am": am_val} if mode == "academic" else {}),
            })

    # Keep up to 450 highest-signal lollipop positions (prioritizing Pathogenic, functional hits, and highest count)
    all_lollis = sorted(
        lollipops_by_pos.values(),
        key=lambda x: (x["n_path"] > 0, x["direct_phos"] or x["on_drug"], x["near_phos"] or x["on_ppi"], x["total"]),
        reverse=True,
    )[:450]
    all_lollis.sort(key=lambda x: x["pos"])

    functional_vus_list.sort(
        key=lambda x: (x["direct_phos"], x["on_drug"], x["on_ppi"], x["near_phos"], -(x.get("am") or 0.5)),
        reverse=True,
    )

    return {
        "gene": gene,
        "uniprot": uniprot,
        "protein_name": up["protein_name"],
        "pathway": pathway,
        "length": length,
        "mode": mode,
        "license_tier": "ACADEMIC_NON_COMMERCIAL_CC_BY_NC_4.0" if mode == "academic" else "COMMERCIAL_SAFE_CC_BY_4.0_AND_CC0",
        "domains": up.get("domains", [])[:25],
        "plddt_curve": plddt_curve,
        "phosphosites": hc_sites,
        "acetyl_sites": acetyl_positions,
        "ppi_ranges": _compress_positions_to_ranges(list(ppi_set)),
        "drug_ranges": _compress_positions_to_ranges(list(drug_set)),
        "clinvar_counts": counts,
        "total_verified_variants": len(clinvar),
        "lollipops": all_lollis,
        "top_functional_vus": functional_vus_list[:40],
    }
