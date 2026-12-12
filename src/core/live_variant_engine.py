"""Live BYOD Variant Analyzer v1.1 supporting ANY human gene (including >2,700 aa giant proteins via PDBe/RCSB 3D fallback).

Combines:
- Canonical UniProtKB sequence verification + Ser/Thr/Tyr (pY) phosphosites (CC BY 4.0)
- AlphaFold DB v6 3D PDB + Experimental RCSB/PDBe Cryo-EM/X-Ray fallback (ATM, NF1, BRCA2, APC)
- True 3D Euclidean distances (< 8 A) + Durham Surface Exposure (NV / CN_10A: Exposed Surface vs Buried Core)
- Commercial-Safe (MIT) Quantitative Delta-Motif Kinase Predictor (Ser/Thr + Tyrosine)
- De Novo Phosphosite creation detection
- Live gnomAD AF + ClinVar + CIViC v2 + Open Targets v4 + cBioPortal MSK-IMPACT somatic tumors + MaveDB wet-lab DMS
- Optional isolated Academic Plugin: AlphaFold Kinome + AlphaMissense (CC BY-NC 4.0)
"""

from __future__ import annotations

import re
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

from src.core.analyzer import _classify_motif_disruption, _compute_priority_score, _get_domain_context, build_unified_phosphosites
from src.core.cbioportal_client import lookup_somatic_tumor_recurrence
from src.core.clients_commercial import fetch_alphafold_plddt, fetch_uniprot_protein
from src.core.commercial_motif_predictor import compute_commercial_delta_motif
from src.core.gene_panel import ONCOLOGY_PANEL
from src.core.mavedb_client import lookup_mavedb_wetlab
from src.core.spatial_and_clinical import (
    AA3_TO_AA1,
    classify_surface_zone,
    compute_3d_spatial_neighbors,
    compute_acmg_research_tags,
    compute_surface_exposure_3d,
    detect_denovo_phosphosite,
    fetch_best_3d_structure,
    fetch_civic_evidence,
    fetch_gnomad_and_clinvar_variant,
    fetch_opentargets_drugs,
    resolve_gene_to_uniprot,
)

KNOWN_PANEL_MAP = {item["gene"].upper(): item for item in ONCOLOGY_PANEL}
VAR_1LETTER_RE = re.compile(r"^(?:p\.)?([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$", re.IGNORECASE)
VAR_3LETTER_RE = re.compile(r"^(?:p\.)?([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")


def parse_variant_text_lines(text: str) -> list[tuple[str, str, int, str]]:
    """Parse flexible user inputs: 'TP53 T140A', 'PTEN,p.Thr232Ala', 'STK11:S307N', CSV rows, etc."""
    parsed = []
    seen = set()
    for raw_line in text.splitlines():
        line = raw_line.strip()
        if not line or line.startswith("#"):
            continue
        low = line.lower()
        if "gene" in low and ("variant" in low or "mutation" in low or "hgvs" in low):
            continue
        tokens = [t.strip() for t in re.split(r"[\s,;:\t]+", line) if t.strip()]
        if len(tokens) < 2:
            continue
        gene = tokens[0].upper()
        var_tok = tokens[1]
        m1 = VAR_1LETTER_RE.match(var_tok)
        m3 = VAR_3LETTER_RE.match(var_tok)
        ref = alt = None
        pos = None
        if m1:
            ref, pos, alt = m1.group(1).upper(), int(m1.group(2)), m1.group(3).upper()
        elif m3:
            r3, p3, a3 = m3.groups()
            if r3 in AA3_TO_AA1 and a3 in AA3_TO_AA1:
                ref, pos, alt = AA3_TO_AA1[r3], int(p3), AA3_TO_AA1[a3]
        if ref and alt and pos and ref != alt:
            k = (gene, ref, pos, alt)
            if k not in seen:
                seen.add(k)
                parsed.append(k)
    return parsed


def analyze_user_variants(
    variants: list[tuple[str, str, int, str]],
    mode: str,
    raw_dir: Path,
    max_variants: int = 500,
) -> dict[str, Any]:
    """Analyze up to 500 (gene, ref, pos, alt) tuples concurrently with full 3D, surface, wet-lab & clinical enrichment."""
    db_path = raw_dir.parent / "cache" / "kinome_cache.sqlite"
    fetch_kinome = None
    fetch_am = None
    if mode == "academic":
        from src.academic_plugins.alphafold_kinome import fetch_alphafold_kinome, fetch_alphamissense_scores
        fetch_kinome = fetch_alphafold_kinome
        fetch_am = fetch_alphamissense_scores

    batch = variants[:max_variants]
    unique_genes = sorted({v[0] for v in batch})
    gene_first_pos = {}
    for g, _r, p, _a in batch:
        gene_first_pos.setdefault(g, p)

    gene_cache: dict[str, dict[str, Any]] = {}
    errors: list[str] = []

    # Step 1: Load per-gene reference resources concurrently (UniProt, 3D PDB/Cryo-EM, surface exposure, Kinome/AM)
    def load_gene_resources(gene: str) -> tuple[str, dict[str, Any] | None, str | None]:
        panel_item = KNOWN_PANEL_MAP.get(gene)
        if panel_item:
            uniprot = panel_item["uniprot"]
            pathway = panel_item["pathway"]
        else:
            resolved = resolve_gene_to_uniprot(gene, raw_dir)
            if not resolved:
                return gene, None, f"{gene}: Gene symbol not found in human reviewed Swiss-Prot."
            uniprot = resolved["uniprot"]
            pathway = "Human Proteome (Live Lookup)"

        try:
            up = fetch_uniprot_protein(uniprot, raw_dir)
        except Exception as exc:
            return gene, None, f"{gene} ({uniprot}): Failed to fetch canonical UniProt sequence ({exc})."

        plddt = fetch_alphafold_plddt(uniprot, raw_dir)
        struct = fetch_best_3d_structure(
            uniprot, raw_dir, target_pos=gene_first_pos.get(gene), canonical_seq=up["sequence"]
        )
        coords = struct["coords"]
        surface = compute_surface_exposure_3d(coords) if coords else {}
        kinome = fetch_kinome(uniprot, raw_dir) if fetch_kinome else None
        am = fetch_am(uniprot, raw_dir) if fetch_am else None
        unified = build_unified_phosphosites(up, kinome, mode)
        # Pre-warm gene-level caches once per unique gene to prevent duplicate concurrent API calls
        lookup_somatic_tumor_recurrence(gene, "__WARM__", 0, db_path)
        lookup_mavedb_wetlab(gene, "__WARM__", raw_dir, db_path)
        return gene, {
            "uniprot": uniprot,
            "pathway": pathway,
            "up": up,
            "plddt": plddt,
            "struct": struct,
            "coords": coords,
            "surface": surface,
            "am": am,
            "unified": unified,
        }, None

    with ThreadPoolExecutor(max_workers=min(6, max(1, len(unique_genes)))) as pool:
        for gene, gobj, err in pool.map(load_gene_resources, unique_genes):
            if err:
                errors.append(err)
            elif gobj:
                gene_cache[gene] = gobj

    # Step 2: Analyze individual variants concurrently (cached SQLite makes repeat lookups <1 ms!)
    def analyze_one(tup: tuple[str, str, int, str]) -> tuple[dict[str, Any] | None, str | None]:
        gene, ref, pos, alt = tup
        vlabel = f"{ref}{pos}{alt}"
        g = gene_cache.get(gene)
        if not g:
            return None, None

        seq = g["up"]["sequence"]
        if not (1 <= pos <= len(seq)):
            return None, f"{gene} {vlabel}: Position {pos} out of bounds for canonical length {len(seq)}."
        actual_ref = seq[pos - 1]
        if actual_ref != ref:
            return None, f"{gene} {vlabel}: Canonical UniProt {g['uniprot']} has '{actual_ref}' at pos {pos}, not '{ref}'."

        # If target pos isn't covered by initial structure (giant proteins or partial AFDB like NF1), try covering PDB
        coords = g["coords"]
        surface = g["surface"]
        struct = g["struct"]
        if pos not in coords:
            alt_struct = fetch_best_3d_structure(
                g["uniprot"], raw_dir, target_pos=pos, canonical_seq=seq
            )
            if alt_struct["has_3d"] and pos in alt_struct["coords"]:
                struct = alt_struct
                coords = alt_struct["coords"]
                surface = compute_surface_exposure_3d(coords)

        plddt_val = g["plddt"].get(pos)
        if plddt_val is None and pos in coords:
            plddt_val = coords[pos].get("plddt")
        is_structured = (plddt_val is not None) and (plddt_val >= 70.0)

        nv_exp, cn_10a = surface.get(pos, (None, None))
        surface_zone = classify_surface_zone(plddt_val, nv_exp, cn_10a)

        am_pair = g["am"].get(vlabel) if (mode == "academic" and g["am"]) else None
        am_score = am_pair[0] if am_pair else None
        am_class = am_pair[1] if am_pair else ""

        unified = g["unified"]
        hc_positions = sorted(p for p, s in unified.items() if s["is_high_confidence"])
        best_site = None
        best_delta = None
        best_impact = "NONE"
        best_motif_detail = ""
        best_rank = (-1, -1, -1, -1.0)

        for sp in hc_positions:
            delta = pos - sp
            if abs(delta) > 7:
                continue
            site = unified[sp]
            impact, motif_detail = _classify_motif_disruption(delta, ref, alt, site)
            imp_rank = {
                "DIRECT_PHOSPHO_ABOLITION": 5,
                "DIRECT_PHOSPHOMIMETIC": 5,
                "DIRECT_PHOSPHO_SWAP": 4,
                "MOTIF_KEY_POSITION": 3,
                "FLANKING_WINDOW_7AA": 1,
            }.get(impact, 0)
            sc = site["site_confidence"] if site["site_confidence"] is not None else 2.2
            rank = (imp_rank, 1 if site["is_high_confidence"] else 0, -abs(delta), sc)
            if rank > best_rank:
                best_rank = rank
                best_site = site
                best_delta = delta
                best_impact = impact
                best_motif_detail = motif_detail or ""

        # True 3D Spatial Phosphosite Proximity (< 8.0 A)
        spatial_3d = compute_3d_spatial_neighbors(pos, unified, coords, max_angstroms=8.0)
        long_range_3d = [h for h in spatial_3d if h["is_long_range_3d"]]

        if best_impact in ("NONE", "FLANKING_WINDOW_7AA") and long_range_3d:
            nearest_lr = long_range_3d[0]
            best_impact = "SPATIAL_3D_PROXIMAL"
            best_motif_detail = (
                f"3D spatial proximity ({nearest_lr['distance_angstroms']} Å) to "
                f"{nearest_lr['site_aa']}{nearest_lr['site_pos']} ({nearest_lr['linear_distance']} aa away in linear sequence)"
            )
            best_site = unified[nearest_lr["site_pos"]]
            best_delta = pos - nearest_lr["site_pos"]

        denovo = detect_denovo_phosphosite(pos, ref, alt, seq)

        # Commercial-Safe MIT Quantitative Delta-Motif Score (Ser/Thr + Tyrosine!)
        delta_motif = compute_commercial_delta_motif(
            seq, pos, ref, alt,
            target_site_pos=best_site["pos"] if best_site else None,
            nv_exposure=nv_exp,
            plddt=plddt_val,
        )

        # Live enrichment: gnomAD/ClinVar, CIViC v2, Open Targets v4, cBioPortal MSK-IMPACT, MaveDB wet-lab
        gnomad_cv = fetch_gnomad_and_clinvar_variant(gene, ref, pos, alt, raw_dir)
        civic = fetch_civic_evidence(gene, vlabel, raw_dir)
        somatic = lookup_somatic_tumor_recurrence(gene, vlabel, pos, db_path)
        mavedb = lookup_mavedb_wetlab(gene, vlabel, raw_dir, db_path)

        kinase_target = (best_site.get("top_kinase_name") if best_site else None) or gene
        drugs_target = fetch_opentargets_drugs(kinase_target, raw_dir)
        if drugs_target["drug_count"] == 0 and kinase_target != gene:
            drugs_target = fetch_opentargets_drugs(gene, raw_dir)

        is_am_blindspot = False
        priority_score = 0
        flags: list[str] = []
        if best_site is not None:
            is_strong = best_impact in (
                "DIRECT_PHOSPHO_ABOLITION", "DIRECT_PHOSPHOMIMETIC",
                "DIRECT_PHOSPHO_SWAP", "MOTIF_KEY_POSITION", "SPATIAL_3D_PROXIMAL",
            )
            if is_strong and am_score is not None and am_score < 0.564:
                is_am_blindspot = True
            eff_imp = "MOTIF_KEY_POSITION" if best_impact == "SPATIAL_3D_PROXIMAL" else best_impact
            priority_score, flags = _compute_priority_score(eff_imp, best_site, is_am_blindspot, is_structured, am_score)
            if best_impact == "SPATIAL_3D_PROXIMAL":
                flags.insert(0, f"3D Long-Range Contact ({long_range_3d[0]['distance_angstroms']} Å)")
        elif denovo:
            priority_score = 45 if is_structured else 25
            flags = ["De novo phosphosite creation"] + denovo["motifs"]
        elif delta_motif["effect"] in ("SEVERE_MOTIF_LOSS", "DE_NOVO_MOTIF_GAIN") and is_structured:
            priority_score = 40
            flags = [f"Commercial Δ-Motif: {delta_motif['best_family']} ({delta_motif['delta']:+.2f})"]

        if surface_zone == "EXPOSED_SURFACE" and priority_score >= 40:
            priority_score = min(100, priority_score + 6)
            flags.append(f"Pure Exposed Surface (NV={nv_exp}, CN={cn_10a})")
        if mavedb["any_damaging"]:
            priority_score = min(100, priority_score + 10)
            flags.append("Wet-Lab CONFIRMED LOF (MaveDB PS3)")
        if somatic["exact_variant_tumors"] >= 2:
            priority_score = min(100, priority_score + 6)
            flags.append(f"Recurrent in {somatic['exact_variant_tumors']} MSK-IMPACT tumors")

        acmg_tags = compute_acmg_research_tags(
            is_structured=is_structured,
            surface_zone=surface_zone,
            impact_type=best_impact,
            spatial_3d_hits=spatial_3d,
            denovo_hit=denovo,
            gnomad_info=gnomad_cv,
            am_score=am_score,
            mavedb_info=mavedb,
            somatic_info=somatic,
            delta_motif=delta_motif,
        )

        dist_3d = None
        if best_site and spatial_3d:
            for sh in spatial_3d:
                if sh["site_pos"] == best_site["pos"]:
                    dist_3d = sh["distance_angstroms"]
                    break
        if dist_3d is None and spatial_3d:
            dist_3d = spatial_3d[0]["distance_angstroms"]

        return {
            "gene": gene,
            "uniprot": g["uniprot"],
            "protein_name": g["up"]["protein_name"],
            "pathway": g["pathway"],
            "variant": vlabel,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "has_3d_pdb": struct["has_3d"],
            "target_pos_resolved_3d": pos in coords,
            "structure_source": struct["source"],
            "structure_pdb_id": struct["pdb_id"],
            "structure_chain": struct["chain"],
            "structure_resolution": struct["resolution"],
            "plddt": round(plddt_val, 2) if plddt_val is not None else None,
            "is_structured": is_structured,
            "nv_exposure": nv_exp,
            "cn_10a": cn_10a,
            "surface_zone": surface_zone,
            "domain_context": _get_domain_context(pos, g["up"]["domains"]),
            "impact_type": best_impact,
            "motif_detail": best_motif_detail,
            "phosphosite_pos": best_site["pos"] if best_site else None,
            "phosphosite_aa": best_site["aa"] if best_site else "",
            "is_tyrosine_site": (best_site["aa"] == "Y") if best_site else False,
            "offset_linear": best_delta,
            "distance_3d_angstroms": dist_3d,
            "spatial_3d_neighbors": spatial_3d[:5],
            "denovo_phosphosite": denovo,
            "commercial_delta_motif": delta_motif,
            "site_confidence": round(best_site["site_confidence"], 3) if (best_site and best_site["site_confidence"] is not None) else None,
            "site_confidence_class": best_site["confidence_class"] if best_site else "",
            "is_novel_kinome_site": best_site["is_novel_kinome"] if best_site else False,
            "top_kinase": (best_site.get("top_kinase_name") or ("Tyrosine Kinase (UniProt pY)" if best_site and best_site["aa"] == "Y" else "")) if best_site else "",
            "top_kinase_score": best_site.get("top_kinase_score") if best_site else None,
            "am_pathogenicity": round(am_score, 4) if am_score is not None else None,
            "am_class": am_class,
            "is_am_blindspot": is_am_blindspot,
            "priority_score": priority_score,
            "evidence_flags": flags,
            "clinvar_id": gnomad_cv["clinvar_id"],
            "clinvar_significance": gnomad_cv["clinvar_significance"],
            "conditions": gnomad_cv["conditions"],
            "max_gnomad_af": gnomad_cv["max_gnomad_af"],
            "pm2_rare": gnomad_cv["pm2_rare"],
            "civic": civic,
            "mavedb_wetlab": mavedb,
            "cbioportal_somatic": somatic,
            "drug_context": drugs_target,
            "acmg_research_tags": acmg_tags,
            "license_tier": (
                "ACADEMIC_NON_COMMERCIAL_CC_BY_NC_4.0"
                if mode == "academic"
                else "COMMERCIAL_SAFE_CC_BY_4.0_AND_CC0"
            ),
        }, None

    results = []
    with ThreadPoolExecutor(max_workers=6) as pool:
        for res, err in pool.map(analyze_one, batch):
            if err:
                errors.append(err)
            elif res:
                results.append(res)

    results.sort(key=lambda x: x["priority_score"], reverse=True)
    return {
        "mode": mode,
        "version": "1.1.0",
        "license_notice": (
            "ACADEMIC RESEARCH MODE — Includes AlphaFold Kinome & AlphaMissense (CC BY-NC 4.0, Non-Commercial Only)."
            if mode == "academic"
            else "COMMERCIAL-SAFE MODE — Strictly uses UniProtKB (CC BY 4.0), AlphaFold DB v6 / RCSB PDB (CC BY 4.0 / CC0), MIT Δ-Motif, ClinVar, gnomAD, MaveDB (CC0), cBioPortal, CIViC v2 (CC0/MIT) & Open Targets v4 (CC0)."
        ),
        "analyzed_count": len(results),
        "truncated": len(variants) > max_variants,
        "errors": errors,
        "results": results,
    }
