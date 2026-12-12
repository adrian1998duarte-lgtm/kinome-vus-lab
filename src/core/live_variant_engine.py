"""Live BYOD Variant Analyzer supporting ANY human gene in Commercial or Academic mode.

Combines:
- Canonical UniProtKB sequence verification + Ser/Thr/Tyr (pY) phosphosites (CC BY 4.0)
- AlphaFold DB v6 3D PDB coordinates & true 3D Euclidean distances in Angstroms (CC BY 4.0)
- De Novo Phosphosite creation detection
- Live gnomAD allele frequency + ClinVar clinical significance
- Live CIViC v2 oncology evidence (CC0/MIT)
- Live Open Targets v4 FDA/clinical kinase drugs (CC0)
- Optional isolated Academic Plugin: AlphaFold Kinome + AlphaMissense (CC BY-NC 4.0)
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

from src.core.analyzer import _classify_motif_disruption, _compute_priority_score, _get_domain_context, build_unified_phosphosites
from src.core.clients_commercial import fetch_alphafold_plddt, fetch_uniprot_protein
from src.core.gene_panel import ONCOLOGY_PANEL
from src.core.spatial_and_clinical import (
    AA3_TO_AA1,
    compute_3d_spatial_neighbors,
    compute_acmg_research_tags,
    detect_denovo_phosphosite,
    fetch_alphafold_pdb,
    fetch_civic_evidence,
    fetch_gnomad_and_clinvar_variant,
    fetch_opentargets_drugs,
    parse_pdb_residue_coords,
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
        # Skip header line if CSV
        low = line.lower()
        if ("gene" in low and ("variant" in low or "mutation" in low or "hgvs" in low)):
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
) -> dict[str, Any]:
    """Analyze a list of (gene, ref, pos, alt) tuples with full 3D + clinical enrichment."""
    fetch_kinome = None
    fetch_am = None
    if mode == "academic":
        from src.academic_plugins.alphafold_kinome import fetch_alphafold_kinome, fetch_alphamissense_scores
        fetch_kinome = fetch_alphafold_kinome
        fetch_am = fetch_alphamissense_scores

    gene_cache: dict[str, dict[str, Any]] = {}
    results = []
    errors = []

    for gene, ref, pos, alt in variants[:50]:
        vlabel = f"{ref}{pos}{alt}"
        # 1. Resolve gene -> UniProt + load protein resources once per gene
        if gene not in gene_cache:
            panel_item = KNOWN_PANEL_MAP.get(gene)
            if panel_item:
                uniprot = panel_item["uniprot"]
                pathway = panel_item["pathway"]
            else:
                resolved = resolve_gene_to_uniprot(gene, raw_dir)
                if not resolved:
                    errors.append(f"{gene} {vlabel}: Gene symbol not found in human reviewed Swiss-Prot.")
                    continue
                uniprot = resolved["uniprot"]
                pathway = "Human Proteome (Live Lookup)"

            up = fetch_uniprot_protein(uniprot, raw_dir)
            plddt = fetch_alphafold_plddt(uniprot, raw_dir)
            pdb_text = fetch_alphafold_pdb(uniprot, raw_dir)
            coords = parse_pdb_residue_coords(pdb_text)
            kinome = fetch_kinome(uniprot, raw_dir) if fetch_kinome else None
            am = fetch_am(uniprot, raw_dir) if fetch_am else None
            unified = build_unified_phosphosites(up, kinome, mode)
            gene_cache[gene] = {
                "uniprot": uniprot,
                "pathway": pathway,
                "up": up,
                "plddt": plddt,
                "has_pdb": pdb_text is not None,
                "coords": coords,
                "am": am,
                "unified": unified,
            }

        g = gene_cache[gene]
        seq = g["up"]["sequence"]
        if not (1 <= pos <= len(seq)):
            errors.append(f"{gene} {vlabel}: Position {pos} out of bounds for canonical length {len(seq)}.")
            continue
        actual_ref = seq[pos - 1]
        if actual_ref != ref:
            errors.append(
                f"{gene} {vlabel}: Canonical UniProt {g['uniprot']} has '{actual_ref}' at pos {pos}, not '{ref}' (possible non-canonical isoform)."
            )
            continue

        plddt_val = g["plddt"].get(pos)
        if plddt_val is None and pos in g["coords"]:
            plddt_val = g["coords"][pos].get("plddt")
        is_structured = (plddt_val is not None) and (plddt_val >= 70.0)

        am_pair = g["am"].get(vlabel) if (mode == "academic" and g["am"]) else None
        am_score = am_pair[0] if am_pair else None
        am_class = am_pair[1] if am_pair else ""

        # Linear +/-7aa phosphosite & canonical motif matching (includes S, T, AND Tyrosine Y!)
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

        # True 3D Spatial Phosphosite Proximity (< 8.0 Angstroms!)
        spatial_3d = compute_3d_spatial_neighbors(pos, unified, g["coords"], max_angstroms=8.0)
        long_range_3d = [h for h in spatial_3d if h["is_long_range_3d"]]

        # Upgrade impact if no linear hit (or weak flanking) but touches a phosphosite in 3D (< 8 A)!
        if best_impact in ("NONE", "FLANKING_WINDOW_7AA") and long_range_3d:
            nearest_lr = long_range_3d[0]
            best_impact = "SPATIAL_3D_PROXIMAL"
            best_motif_detail = (
                f"3D spatial proximity ({nearest_lr['distance_angstroms']} Å) to "
                f"{nearest_lr['site_aa']}{nearest_lr['site_pos']} ({nearest_lr['linear_distance']} aa away in linear sequence!)"
            )
            best_site = unified[nearest_lr["site_pos"]]
            best_delta = pos - nearest_lr["site_pos"]

        # De Novo Phosphosite Creation detection
        denovo = detect_denovo_phosphosite(pos, ref, alt, seq)

        # Priority score
        is_am_blindspot = False
        priority_score = 0
        flags: list[str] = []
        if best_site is not None:
            is_strong = best_impact in (
                "DIRECT_PHOSPHO_ABOLITION",
                "DIRECT_PHOSPHOMIMETIC",
                "DIRECT_PHOSPHO_SWAP",
                "MOTIF_KEY_POSITION",
                "SPATIAL_3D_PROXIMAL",
            )
            if is_strong and am_score is not None and am_score < 0.564:
                is_am_blindspot = True
            if best_impact == "SPATIAL_3D_PROXIMAL":
                priority_score, flags = _compute_priority_score(
                    "MOTIF_KEY_POSITION", best_site, is_am_blindspot, is_structured, am_score
                )
                flags.insert(0, f"3D Long-Range Contact ({long_range_3d[0]['distance_angstroms']} Å)")
            else:
                priority_score, flags = _compute_priority_score(
                    best_impact, best_site, is_am_blindspot, is_structured, am_score
                )
        elif denovo:
            priority_score = 45 if is_structured else 25
            flags = ["De novo phosphosite creation"] + denovo["motifs"]

        # Live clinical & drug enrichment (100% Commercial-Safe: ClinVar, gnomAD, CIViC v2, Open Targets v4)
        gnomad_cv = fetch_gnomad_and_clinvar_variant(gene, ref, pos, alt, raw_dir)
        civic = fetch_civic_evidence(gene, vlabel, raw_dir)

        kinase_target = (best_site.get("top_kinase_name") if best_site else None) or gene
        drugs_target = fetch_opentargets_drugs(kinase_target, raw_dir)
        # If upstream kinase had no drugs, also check the mutated gene itself (e.g. EGFR, BRAF, ALK, MTOR)
        if drugs_target["drug_count"] == 0 and kinase_target != gene:
            drugs_target = fetch_opentargets_drugs(gene, raw_dir)

        acmg_tags = compute_acmg_research_tags(
            is_structured=is_structured,
            impact_type=best_impact,
            spatial_3d_hits=spatial_3d,
            denovo_hit=denovo,
            gnomad_info=gnomad_cv,
            am_score=am_score,
        )

        # Nearest 3D distance to matched site
        dist_3d = None
        if best_site and spatial_3d:
            for sh in spatial_3d:
                if sh["site_pos"] == best_site["pos"]:
                    dist_3d = sh["distance_angstroms"]
                    break
        if dist_3d is None and spatial_3d:
            dist_3d = spatial_3d[0]["distance_angstroms"]

        results.append({
            "gene": gene,
            "uniprot": g["uniprot"],
            "protein_name": g["up"]["protein_name"],
            "pathway": g["pathway"],
            "variant": vlabel,
            "pos": pos,
            "ref": ref,
            "alt": alt,
            "has_3d_pdb": g["has_pdb"],
            "plddt": round(plddt_val, 2) if plddt_val is not None else None,
            "is_structured": is_structured,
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
            "drug_context": drugs_target,
            "acmg_research_tags": acmg_tags,
            "license_tier": (
                "ACADEMIC_NON_COMMERCIAL_CC_BY_NC_4.0"
                if mode == "academic"
                else "COMMERCIAL_SAFE_CC_BY_4.0_AND_CC0"
            ),
        })

    results.sort(key=lambda x: x["priority_score"], reverse=True)
    return {
        "mode": mode,
        "license_notice": (
            "ACADEMIC RESEARCH MODE — Includes AlphaFold Kinome & AlphaMissense (CC BY-NC 4.0, Non-Commercial Only)."
            if mode == "academic"
            else "COMMERCIAL-SAFE MODE — Strictly uses UniProtKB (CC BY 4.0), AlphaFold DB v6 PDB/pLDDT (CC BY 4.0), ClinVar (Public Domain), CIViC v2 (CC0/MIT), gnomAD (Open Summary) & Open Targets v4 (CC0)."
        ),
        "analyzed_count": len(results),
        "errors": errors,
        "results": results,
    }
