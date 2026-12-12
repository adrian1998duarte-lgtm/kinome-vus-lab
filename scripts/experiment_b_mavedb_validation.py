"""Experiment B: Wet-Lab Experimental Validation against MaveDB (Deep Mutational Scanning).

Downloads real published experimental scores from MaveDB REST API v1 for:
- PTEN  (urn:mavedb:00000054-a-1 Lipid Phosphatase activity & urn:mavedb:00000102-0-1 VAMP-seq stability)
- TP53  (urn:mavedb:00001234-c-1 BAX transactivation)
- VHL   (urn:mavedb:00000675-a-1 Human SGE — Saturation Genome Editing)
- MSH2  (urn:mavedb:00000050-a-1 Human HAP1 Loss-of-Function)
- BRCA1 (urn:mavedb:00000097-0-2 Human HAP1 SGE)
- CHEK2 (urn:mavedb:00001205-a-1 Functional complementation in MMS)

Evaluates:
1. Mann-Whitney U test: Do structured phosphosite/motif/3D<8A variants show significantly
   worse experimental wet-lab scores than non-phosphosite structured variants?
2. Direct wet-lab lookup of our prioritized ClinVar VUS and AlphaMissense Blindspots!
"""

from __future__ import annotations

import csv
import io
import json
import re
import sys
from pathlib import Path

import numpy as np
import requests
from scipy.stats import mannwhitneyu

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.academic_plugins.alphafold_kinome import fetch_alphafold_kinome, fetch_alphamissense_scores
from src.core.analyzer import analyze_gene
from src.core.clients_commercial import fetch_alphafold_plddt, fetch_clinvar_missense, fetch_uniprot_protein
from src.core.gene_panel import ONCOLOGY_PANEL
from src.core.spatial_and_clinical import AA3_TO_AA1, fetch_alphafold_pdb, parse_pdb_residue_coords
from scripts.experiment_a_surface_vs_core import compute_surface_exposure

HEADERS = {"User-Agent": "KinomeVUSLab-MaveDBValidation/1.2"}
HGVS_P3 = re.compile(r"p\.([A-Z][a-z]{2})(\d+)([A-Z][a-z]{2})$")
HGVS_P1 = re.compile(r"^(?:p\.)?([A-Z])(\d+)([A-Z])$")
HGVS_C_SNV = re.compile(r"(?:^|:)c\.(\d+)([ACGT])>([ACGT])$")

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

# Exact curated MaveDB assays + canonical Ensembl transcript (for hgvs_nt -> protein translation where hgvs_pro is NA)
# Note: Direction is verified empirically against ClinVar Pathogenic vs Benign medians inside each assay!
ASSAYS = [
    {"gene": "PTEN",  "uniprot": "P60484", "urn": "urn:mavedb:00000054-a-1", "assay_name": "PTEN Lipid Phosphatase Activity (Mighell)", "cds_enst": None},
    {"gene": "PTEN",  "uniprot": "P60484", "urn": "urn:mavedb:00000102-0-1", "assay_name": "PTEN VAMP-seq Protein Stability (Matreyek)", "cds_enst": None},
    {"gene": "TP53",  "uniprot": "P04637", "urn": "urn:mavedb:00001234-c-1", "assay_name": "TP53 BAX Promoter Transactivation", "cds_enst": None},
    {"gene": "VHL",   "uniprot": "P40337", "urn": "urn:mavedb:00000675-a-1", "assay_name": "VHL Human Saturation Genome Editing (Buckley)", "cds_enst": "ENST00000256474"},
    {"gene": "MSH2",  "uniprot": "P43246", "urn": "urn:mavedb:00000050-a-1", "assay_name": "MSH2 Human HAP1 LOF (Jia et al.)", "cds_enst": None},
    {"gene": "BRCA1", "uniprot": "P38398", "urn": "urn:mavedb:00000097-0-2", "assay_name": "BRCA1 Human HAP1 SGE (Findlay Nature)", "cds_enst": "ENST00000357654"},
    {"gene": "CHEK2", "uniprot": "O96017", "urn": "urn:mavedb:00001205-a-1", "assay_name": "CHEK2 Functional Complementation in MMS", "cds_enst": None},
]


def _fetch_verified_cds(enst_id: str, canonical_prot: str, cache_dir: Path) -> str:
    cds_path = cache_dir / f"ensembl_cds_{enst_id}.txt"
    if cds_path.exists():
        cds = cds_path.read_text(encoding="utf-8").strip().upper()
    else:
        r = requests.get(
            f"https://rest.ensembl.org/sequence/id/{enst_id}?type=cds",
            headers={"Accept": "text/plain", **HEADERS},
            timeout=25,
        )
        r.raise_for_status()
        cds = r.text.strip().upper()
        cds_path.parent.mkdir(parents=True, exist_ok=True)
        cds_path.write_text(cds, encoding="utf-8")
    # Strict 100% translation check against canonical UniProt sequence
    aa_list = []
    for i in range(0, len(cds) - 2, 3):
        aa = CODON_TABLE.get(cds[i : i + 3], "X")
        if aa == "*":
            break
        aa_list.append(aa)
    if "".join(aa_list) != canonical_prot:
        raise ValueError(f"CDS {enst_id} translation does not match canonical UniProt protein!")
    return cds


def fetch_mavedb_scores(
    urn: str,
    cache_dir: Path,
    cds_enst: str | None = None,
    canonical_prot: str | None = None,
) -> dict[str, float]:
    """Download and cache MaveDB score-set CSV and map single missense variants (hgvs_pro or CDS-verified hgvs_nt) -> float score."""
    safe = urn.replace(":", "_")
    cache_path = cache_dir / f"mavedb_{safe}.csv"
    if cache_path.exists():
        text = cache_path.read_text(encoding="utf-8", errors="replace")
    else:
        url = f"https://api.mavedb.org/api/v1/score-sets/{urn}/scores"
        r = requests.get(url, headers=HEADERS, timeout=45)
        r.raise_for_status()
        text = r.text
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        cache_path.write_text(text, encoding="utf-8")

    cds_seq = _fetch_verified_cds(cds_enst, canonical_prot, cache_dir) if (cds_enst and canonical_prot) else None

    scores: dict[str, list[float]] = {}
    reader = csv.DictReader(io.StringIO(text))
    for row in reader:
        sc_raw = row.get("score")
        if sc_raw is None or sc_raw in ("", "NA", "NaN", "nan", "None"):
            continue
        try:
            sc = float(sc_raw)
        except ValueError:
            continue

        var_key = None
        hgvs = (row.get("hgvs_pro") or "").strip()
        if hgvs and hgvs != "NA" and ";" not in hgvs and "=" not in hgvs and "Ter" not in hgvs and "*" not in hgvs:
            m3 = HGVS_P3.match(hgvs)
            m1 = HGVS_P1.match(hgvs)
            if m3:
                r3, p, a3 = m3.groups()
                if r3 in AA3_TO_AA1 and a3 in AA3_TO_AA1 and r3 != a3:
                    var_key = f"{AA3_TO_AA1[r3]}{p}{AA3_TO_AA1[a3]}"
            elif m1:
                r1, p, a1 = m1.groups()
                if r1 != a1:
                    var_key = f"{r1}{p}{a1}"

        # Fallback: exact codon translation from hgvs_nt (unlocks BRCA1 & VHL SGE!)
        if var_key is None and cds_seq is not None:
            nt = (row.get("hgvs_nt") or "").strip()
            mc = HGVS_C_SNV.search(nt)
            if mc:
                pos_nt, r_nt, a_nt = int(mc.group(1)), mc.group(2), mc.group(3)
                if 1 <= pos_nt <= len(cds_seq) and cds_seq[pos_nt - 1] == r_nt:
                    aa_idx = (pos_nt - 1) // 3
                    c_start = aa_idx * 3
                    wt_codon = cds_seq[c_start : c_start + 3]
                    if len(wt_codon) == 3:
                        mut_list = list(wt_codon)
                        mut_list[(pos_nt - 1) % 3] = a_nt
                        wt_aa = CODON_TABLE.get(wt_codon, "X")
                        mt_aa = CODON_TABLE.get("".join(mut_list), "X")
                        if wt_aa not in ("*", "X") and mt_aa not in ("*", "X") and wt_aa != mt_aa:
                            var_key = f"{wt_aa}{aa_idx + 1}{mt_aa}"

        if var_key:
            scores.setdefault(var_key, []).append(sc)

    return {k: float(np.median(v)) for k, v in scores.items()}


def main():
    raw_dir = ROOT / "data" / "raw"
    panel_map = {p["gene"]: p for p in ONCOLOGY_PANEL}
    gene_ann_cache = {}
    summary = []
    confirmed_vus_rescues = []

    for assay in ASSAYS:
        gene = assay["gene"]
        urn = assay["urn"]
        print(f"\n=== {gene} | {assay['assay_name']} ({urn}) ===")
        try:
            canon_seq = fetch_uniprot_protein(assay["uniprot"], raw_dir)["sequence"] if assay.get("cds_enst") else None
            mave = fetch_mavedb_scores(urn, raw_dir, cds_enst=assay.get("cds_enst"), canonical_prot=canon_seq)
        except Exception as exc:
            print(f"  ERROR fetching {urn}: {exc}")
            continue
        print(f"  Loaded {len(mave)} unique single-missense experimental measurements.")
        if len(mave) == 0:
            print(f"  SKIPPING {urn}: assay does not provide single-missense hgvs_pro column.")
            continue

        if gene not in gene_ann_cache:
            item = panel_map[gene]
            up = fetch_uniprot_protein(item["uniprot"], raw_dir)
            pl = fetch_alphafold_plddt(item["uniprot"], raw_dir)
            cv = fetch_clinvar_missense(gene, up["sequence"], raw_dir)
            coords = parse_pdb_residue_coords(fetch_alphafold_pdb(item["uniprot"], raw_dir))
            surf = compute_surface_exposure(coords)
            kn = fetch_alphafold_kinome(item["uniprot"], raw_dir)
            am = fetch_alphamissense_scores(item["uniprot"], raw_dir)
            ann, _ = analyze_gene(item, up, pl, cv, kn, am, "academic", pdb_coords=coords)
            for v in ann:
                if v["pos"] in surf:
                    v["nv_exposure"], v["cn_10a"] = surf[v["pos"]]
            gene_ann_cache[gene] = ann

        ann = gene_ann_cache[gene]

        # Calibrate damaging direction empirically using ClinVar Pathogenic vs Benign medians!
        p_scores = [mave[v["variant"]] for v in ann if v["clinsig"] == "Pathogenic" and v["variant"] in mave]
        b_scores = [mave[v["variant"]] for v in ann if v["clinsig"] == "Benign" and v["variant"] in mave]
        if len(p_scores) < 3 or len(b_scores) < 3:
            # Fallback using all assay distribution if few benign in ClinVar (like PTEN only has 9 benign)
            all_vals = list(mave.values())
            p_med = float(np.median(p_scores)) if p_scores else 0.0
            b_med = float(np.median(b_scores)) if b_scores else float(np.percentile(all_vals, 75))
        else:
            p_med = float(np.median(p_scores))
            b_med = float(np.median(b_scores))

        lower_is_damaging = p_med < b_med
        # Objective damaging threshold = midpoint between Pathogenic median and Benign median (or 25th/75th of P/B)
        damaging_thresh = (p_med + b_med) / 2.0
        is_exp_damaging = (lambda s: s <= damaging_thresh) if lower_is_damaging else (lambda s: s >= damaging_thresh)

        print(f"  Calibrated on ClinVar: Pathogenic median={p_med:.3f} (n={len(p_scores)}), Benign median={b_med:.3f} (n={len(b_scores)}) -> lower_is_damaging={lower_is_damaging}, cutoff={damaging_thresh:.3f}")

        # Test structured phosphosite/motif/3D hits vs non-phospho structured ClinVar VUS in MaveDB!
        comb = lambda v: v["impact_type"] in ("DIRECT_PHOSPHO_ABOLITION", "DIRECT_PHOSPHOMIMETIC", "DIRECT_PHOSPHO_SWAP", "MOTIF_KEY_POSITION", "SPATIAL_3D_PROXIMAL")
        struct_vus_hit = [v for v in ann if v["clinsig"] == "VUS" and v["plddt"] is not None and v["plddt"] >= 70 and comb(v) and v["variant"] in mave]
        struct_vus_bg = [v for v in ann if v["clinsig"] == "VUS" and v["plddt"] is not None and v["plddt"] >= 70 and not comb(v) and v["variant"] in mave]

        hit_vals = [mave[v["variant"]] for v in struct_vus_hit]
        bg_vals = [mave[v["variant"]] for v in struct_vus_bg]

        mw_p = None
        if len(hit_vals) >= 3 and len(bg_vals) >= 5:
            alt_dir = "less" if lower_is_damaging else "greater"
            _, mw_p = mannwhitneyu(hit_vals, bg_vals, alternative=alt_dir)
            hit_dmg_pct = sum(1 for x in hit_vals if is_exp_damaging(x)) / len(hit_vals) * 100
            bg_dmg_pct = sum(1 for x in bg_vals if is_exp_damaging(x)) / len(bg_vals) * 100
            print(
                f"  Structured ClinVar VUS in MaveDB: Phospho/3D hits median={np.median(hit_vals):.3f} (n={len(hit_vals)}, {hit_dmg_pct:.1f}% exp. damaging) "
                f"vs Non-Phospho bg median={np.median(bg_vals):.3f} (n={len(bg_vals)}, {bg_dmg_pct:.1f}% exp. damaging) | Mann-Whitney p={mw_p:.3e}"
            )
        else:
            hit_dmg_pct = bg_dmg_pct = None

        # Inspect top prioritized VUS & AlphaMissense Blindspots that are EXPERIMENTALLY DAMAGING in wet-lab MaveDB!
        exp_confirmed = []
        for v in struct_vus_hit:
            sc = mave[v["variant"]]
            if is_exp_damaging(sc):
                rec = {
                    "gene": gene,
                    "assay": assay["assay_name"],
                    "urn": urn,
                    "variant": v["variant"],
                    "impact": v["impact_type"],
                    "site": f"{v['phosphosite_aa']}{v['phosphosite_pos']}",
                    "kinase": v["top_kinase"],
                    "novel_kinome": v["is_novel_kinome_site"],
                    "plddt": v["plddt"],
                    "nv_exposure": v.get("nv_exposure"),
                    "dist_3d": v["distance_3d_angstroms"],
                    "am": v["am_pathogenicity"],
                    "am_class": v["am_class"],
                    "mave_score": round(sc, 4),
                    "path_median": round(p_med, 3),
                    "ben_median": round(b_med, 3),
                    "is_am_blindspot": (v["am_pathogenicity"] is not None and v["am_pathogenicity"] < 0.564),
                }
                exp_confirmed.append(rec)
                if rec["is_am_blindspot"]:
                    confirmed_vus_rescues.append(rec)

        exp_confirmed.sort(key=lambda x: (x["is_am_blindspot"], x["novel_kinome"], x["impact"].startswith("DIRECT_")), reverse=True)
        print(f"  Wet-lab CONFIRMED damaging ClinVar VUS (in Phospho/3D): {len(exp_confirmed)}/{len(struct_vus_hit)} (of which {sum(1 for x in exp_confirmed if x['is_am_blindspot'])} are AlphaMissense BLINDSPOTS <0.564!)")
        for r in exp_confirmed[:8]:
            bs = " [AM BLINDSPOT!]" if r["is_am_blindspot"] else ""
            print(f"    -> {r['gene']} {r['variant']:7s} | {r['impact']:22s} | site={r['site']}({r['kinase']}, novel={r['novel_kinome']}) | MaveScore={r['mave_score']} (PathMed={r['path_median']}, BenMed={r['ben_median']}) | AM={r['am']}({r['am_class']}){bs}")

        # Also check specifically PTEN T232A/I/K or TP53 T140A/S215C/S106R even if benign in assay (honest reporting!)
        for watch in ("T232A", "T232I", "T232K", "T140A", "S215C", "S106R", "S72F", "S111I", "S357C", "S357F", "S140G", "S435L", "S540R"):
            if watch in mave and any(v["variant"] == watch for v in ann):
                v0 = next(v for v in ann if v["variant"] == watch)
                print(f"    [WATCHLIST] {gene} {watch} ({v0['clinsig']}): MaveScore={mave[watch]:.4f} (damaging={is_exp_damaging(mave[watch])}, PathMed={p_med:.3f}, BenMed={b_med:.3f}) | AM={v0['am_pathogenicity']}({v0['am_class']})")

        summary.append({
            "gene": gene,
            "assay": assay["assay_name"],
            "urn": urn,
            "mave_variants_loaded": len(mave),
            "clinvar_path_median": round(p_med, 4),
            "clinvar_ben_median": round(b_med, 4),
            "lower_is_damaging": lower_is_damaging,
            "cutoff": round(damaging_thresh, 4),
            "vus_phospho3d_n": len(hit_vals),
            "vus_phospho3d_median": round(float(np.median(hit_vals)), 4) if hit_vals else None,
            "vus_phospho3d_damaging_pct": round(hit_dmg_pct, 1) if hit_dmg_pct is not None else None,
            "vus_bg_n": len(bg_vals),
            "vus_bg_median": round(float(np.median(bg_vals)), 4) if bg_vals else None,
            "vus_bg_damaging_pct": round(bg_dmg_pct, 1) if bg_dmg_pct is not None else None,
            "mannwhitney_p": float(f"{mw_p:.4e}") if mw_p is not None else None,
            "confirmed_damaging_vus": exp_confirmed[:30],
        })

    out_path = ROOT / "data" / "processed" / "experiment_b_mavedb_validation.json"
    out_path.write_text(json.dumps({
        "assays_evaluated": summary,
        "wetlab_confirmed_am_blindspot_vus": confirmed_vus_rescues,
    }, indent=2), encoding="utf-8")
    print(f"\nTOTAL WET-LAB CONFIRMED ALPHAMISSENSE-BLINDSPOT VUS RESCUES: {len(confirmed_vus_rescues)}")
    print(f"Saved -> {out_path}")


if __name__ == "__main__":
    main()
