"""Build the Kinome-VUS Lab Open Conjectures Catalog (v1.3 — Inspired by Anthropic Conjectures).

Synthesizes falsifiable, evidence-backed human structural proteogenomics conjectures from:
- Experiment B: MaveDB wet-lab confirmed PS3 AlphaMissense blindspots (6 genes, 42,233 assays)
- Experiment C: Direct phosphomimetic locks (S/T/Y -> D/E) & De Novo phosphosite creations (100 genes)
- Experiment D: Brand-new out-of-sample discoveries across 50 unseen human signaling genes
- 100-Gene Exposed-Surface untried candidates (e.g. STK11 S307N/R, PTEN T232A human ROCK1, BRAF S679C)

Strictly separates `academic_only_evidence` (AlphaFold Kinome / AlphaMissense CC BY-NC 4.0)
so `/api/conjectures?mode=commercial` enforces zero CC BY-NC leakage!
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.core.calibrated_scorer_v2 import predict_calibrated_v2
from src.core.cbioportal_client import lookup_somatic_tumor_recurrence
from src.core.clients_commercial import fetch_alphafold_plddt, fetch_uniprot_protein
from src.core.commercial_motif_predictor import compute_commercial_delta_motif
from src.core.mavedb_client import lookup_mavedb_wetlab
from src.core.pdbe_kb_client import lookup_pdbe_kb_residue_context
from src.core.spatial_and_clinical import (
    classify_surface_zone,
    compute_surface_exposure_3d,
    fetch_alphafold_pdb,
    fetch_opentargets_drugs,
    parse_pdb_residue_coords,
)


def _protocol_for_gene(gene: str, impact: str, site: str, kinase: str, pathway: str) -> tuple[str, str]:
    g = gene.upper()
    if g == "CDKN1B":
        return (
            f"Express WT vs. {g} {site} mutant (and non-phosphorylatable Y89F control) in human cells co-expressing Cyclin E/CDK2; measure CDK2 kinase inhibition (p-Rb Ser807/811), SKP2-mediated ubiquitin/proteasome turnover, and G1/S cell-cycle progression.",
            "Refuted if Y89D retains full WT CDK2-inhibitory potency (>=85% p-Rb suppression) and identical p27 half-life without accelerating G1/S entry.",
        )
    if g == "STK11":
        return (
            f"Express WT vs. {g} mutant in LKB1-null human cells (e.g. A549/HeLa) with STRADa/MO25a; measure {site} phosphorylation via Phos-tag SDS-PAGE / MS and quantify downstream p-AMPK(Thr172) activation under energetic stress (AICAR/2-DG).",
            f"Refuted if mutant retains >=85% WT p-AMPK(Thr172) induction and unaltered STRADa/MO25a complex stability across biological triplicates.",
        )
    if g == "PTEN":
        return (
            f"Perform human-cell expression (HEK293T/PC3 PTEN-null) comparing WT vs. mutant under active {kinase or 'PI3K/ROCK1'} signaling; quantify PIP3 hydrolysis, p-AKT(Ser473/Thr308) suppression, and phospho-{site} status via targeted mass spectrometry.",
            "Refuted if mutant suppresses p-AKT(Ser473) indistinguishably from WT (>=85% activity) and maintains normal protein half-life in human cells.",
        )
    if g in ("TP53", "CHEK2", "ATM", "BRCA1", "RAD50", "MRE11", "PRKDC"):
        return (
            f"DNA-damage response assay (ionizing radiation or etoposide/MMS treatment) in isogenic CRISPR-edited human cells; quantify {site} phosphorylation kinetics ({kinase or 'DDR kinase'}) and downstream checkpoint / HR repair or BAX/p21 transactivation.",
            "Refuted if DNA-damage survival, checkpoint arrest, and transcriptional/repair readouts match WT within 15% under genotoxic stress.",
        )
    if g in ("STAT1", "JAK3", "TYK2", "SYK", "ZAP70", "LCK", "PIK3CD", "IKBKB", "TBK1", "NLRP3"):
        return (
            f"Cytokine or receptor stimulation in knock-in/reconstituted human immune cells (e.g. IFN-gamma/IL-2/LPS); quantify phospho-{site} kinetics by phospho-flow/immunoblot and downstream transcriptional response (ISGs / NF-kB / IL-1beta).",
            "Refuted if stimulated signaling kinetics, target gene expression, and phosphorylation stoichiometry remain indistinguishable from WT.",
        )
    if g in ("TGFBR1", "TGFBR2", "BMPR1A", "ACVR1", "SMAD2", "SMAD3"):
        return (
            f"TGF-beta/BMP ligand stimulation assay in human reporter cells (CAGA-Luc / BRE-Luc); measure phospho-SMAD2/3 or phospho-SMAD1/5/8 induction and receptor {site} phosphorylation stoichiometry.",
            "Refuted if basal and ligand-stimulated SMAD phosphorylation and luciferase reporter output stay within 15% of WT.",
        )
    if impact == "DIRECT_PHOSPHOMIMETIC":
        return (
            f"Baseline (unstimulated) vs. stimulated signaling assay in human cells testing constitutive activation lock at {site} ({gene}, {pathway}); compare mutant against non-phosphorylatable Ala control and WT.",
            "Refuted if the D/E mutant displays neither constitutive gain-of-function nor altered downstream substrate kinetics relative to WT and Ala controls.",
        )
    if impact == "DE_NOVO_PHOSPHOSITE":
        return (
            f"Targeted LC-MS/MS phosphoproteomics + in vitro kinase assay on WT vs. mutant {gene} peptide/protein to test ectopic phosphorylation at the newly introduced S/T/Y residue and its effect on protein stability or interaction partners.",
            "Refuted if zero ectopic phosphorylation is detected by LC-MS/MS in human cells and downstream pathway activity matches WT.",
        )
    return (
        f"Isogenic human-cell functional assay (CRISPR knock-in or complementation) measuring {site} phosphorylation ({kinase or 'cognate kinase'}) via Phos-tag/MS and downstream {pathway} signaling output.",
        f"Refuted if mutant shows unaltered {site} phosphorylation and >=85% WT functional activity in human cells.",
    )


def _enrich_surface_and_delta(gene: str, uniprot: str, pos: int, ref: str, alt: str, site_pos: int | None, raw_dir: Path) -> dict[str, Any]:
    up = fetch_uniprot_protein(uniprot, raw_dir)
    pl = fetch_alphafold_plddt(uniprot, raw_dir).get(pos)
    coords = parse_pdb_residue_coords(fetch_alphafold_pdb(uniprot, raw_dir))
    surf = compute_surface_exposure_3d(coords) if coords else {}
    nv, cn = surf.get(pos, (None, None))
    zone = classify_surface_zone(pl, nv, cn)
    dm = compute_commercial_delta_motif(up["sequence"], pos, ref, alt, target_site_pos=site_pos, nv_exposure=nv, plddt=pl)
    return {"plddt": round(pl, 2) if pl is not None else None, "nv": nv, "cn": cn, "zone": zone, "delta_motif": dm}


def main() -> None:
    raw_dir = ROOT / "data" / "raw"
    proc_dir = ROOT / "data" / "processed"
    db_path = ROOT / "data" / "cache" / "kinome_cache.sqlite"

    exp_b = json.loads((proc_dir / "experiment_b_mavedb_validation.json").read_text(encoding="utf-8"))
    exp_c = json.loads((proc_dir / "experiment_c_phosphomimetic_and_denovo.json").read_text(encoding="utf-8"))
    exp_d = json.loads((proc_dir / "experiment_d_external_replication_50.json").read_text(encoding="utf-8"))
    exp_e_path = proc_dir / "experiment_e_cptac_tumor_phosphoproteomics.json"
    exp_e = json.loads(exp_e_path.read_text(encoding="utf-8")) if exp_e_path.exists() else {}
    exp_f_path = proc_dir / "experiment_f_cptac_causal_invivo.json"
    exp_f = json.loads(exp_f_path.read_text(encoding="utf-8")) if exp_f_path.exists() else {}
    exp_g_path = proc_dir / "experiment_g_pdbe_ppi_and_drug_pockets.json"
    exp_g = json.loads(exp_g_path.read_text(encoding="utf-8")) if exp_g_path.exists() else {}
    exp_h_path = proc_dir / "experiment_h_calibrated_bayesian_model.json"
    exp_h = json.loads(exp_h_path.read_text(encoding="utf-8")) if exp_h_path.exists() else {}
    exp_i2_path = proc_dir / "experiment_i2_ptm_crosstalk_acetyl.json"
    exp_i2 = json.loads(exp_i2_path.read_text(encoding="utf-8")) if exp_i2_path.exists() else {}
    model_v2_path = proc_dir / "kinome_v2_calibrated_model.json"
    ms_by_gv = {(x["gene"], x["variant"]): x for x in exp_e.get("conjecture_ms_checks", [])}

    conjectures: list[dict[str, Any]] = []
    seen_keys: set[tuple[str, str]] = set()
    seq_num = 1

    def add_card(
        *,
        category: str,
        status: str,
        commercial_safe: bool,
        gene: str,
        uniprot: str,
        variant: str,
        pathway: str,
        title: str,
        hypothesis: str,
        impact_type: str,
        phosphosite: str,
        kinase: str,
        dist_3d: float | None,
        plddt: float | None,
        zone: str,
        nv: float | None,
        cn: int | None,
        am: float | None,
        am_class: str,
        novel_kinome: bool,
        delta_motif: dict[str, Any] | None = None,
        mavedb: dict[str, Any] | None = None,
        somatic: dict[str, Any] | None = None,
        drugs: list[str] | None = None,
        disease_context: list[str] | None = None,
        cptac_override: dict[str, Any] | None = None,
    ) -> None:
        nonlocal seq_num
        k = (gene.upper(), variant.upper())
        if k in seen_keys:
            return
        seen_keys.add(k)
        pos = int("".join(ch for ch in variant if ch.isdigit()))
        if somatic is None:
            somatic = lookup_somatic_tumor_recurrence(gene, variant, pos, db_path)
        if mavedb is None:
            mavedb = lookup_mavedb_wetlab(gene, variant, raw_dir, db_path)
        if drugs is None:
            dt = fetch_opentargets_drugs(kinase if (kinase and "UniProt" not in kinase and "Tyrosine" not in kinase) else gene, raw_dir)
            drugs = [d["name"] for d in dt.get("drugs", [])[:4]]

        proto, falsify = _protocol_for_gene(gene, impact_type, phosphosite, kinase, pathway)
        pdbe_ctx = lookup_pdbe_kb_residue_context(uniprot, pos, db_path)
        ppi_names = [f"{p['partner_name']} ({p['partner_acc']})" for p in (pdbe_ctx.get("ppi_partners") or [])[:3]]
        drug_names = [f"{d['code']}: {d['name'][:36]}" for d in (pdbe_ctx.get("drug_ligands") or [])[:2]]
        cof_names = [c["code"] for c in (pdbe_ctx.get("cofactor_ligands") or [])[:3]]
        pdbe_parts = []
        if ppi_names:
            pdbe_parts.append("PPI: " + ", ".join(ppi_names[:2]))
        if drug_names:
            pdbe_parts.append("Drug Pocket: " + ", ".join(drug_names[:2]))
        if cof_names:
            pdbe_parts.append("Cofactor/ATP: " + ", ".join(cof_names))
        pdbe_summary = " | ".join(pdbe_parts) if pdbe_parts else "No experimental Cryo-EM/X-Ray interface/ligand at this residue"

        ms_chk = cptac_override or ms_by_gv.get((gene.upper(), variant.upper())) or {}
        cptac_cohorts = ms_chk.get("cptac_cohorts", [])
        cptac_tumors = int(ms_chk.get("cptac_total_quantified_tumors") or 0)
        ebi_ms = bool(ms_chk.get("ebi_pride_ms_detected"))
        if cptac_cohorts:
            cptac_txt = f"Directly quantified by LC-MS/MS in NCI CPTAC human tumors: {', '.join(cptac_cohorts)}" + (f" ({cptac_tumors} tumors)" if cptac_tumors else "")
        elif ebi_ms:
            cptac_txt = "Directly confirmed by human LC-MS/MS in EMBL-EBI PRIDE / PeptideAtlas"
        elif ms_chk.get("cptac_nearby_10aa_sites"):
            cptac_txt = f"Nearby CPTAC MS/MS phosphosites within ±10 aa: {ms_chk['cptac_nearby_10aa_sites']}"
        else:
            cptac_txt = "Not yet captured in bulk CPTAC LC-MS/MS (candidate for targeted phospho-enrichment)"

        is_struct_now = bool(plddt is not None and plddt >= 70.0)
        feat_for_v2 = {
            "plddt": plddt,
            "nv_exposure": nv,
            "cn_10a": cn,
            "com_impact": impact_type if commercial_safe else "NONE",
            "com_is_3d_hit": (impact_type == "SPATIAL_3D_PROXIMAL") if commercial_safe else False,
            "com_min_3d_dist": dist_3d if commercial_safe else None,
            "com_is_structured_hit": (is_struct_now and commercial_safe),
            "com_delta_motif": (delta_motif.get("delta", 0.0) if delta_motif else 0.0),
            "com_delta_motif_wt": (delta_motif.get("wt_score", 0.0) if delta_motif else 0.0),
            "pdbe_has_data": pdbe_ctx["has_experimental_pdbe_data"],
            "pdbe_is_ppi": pdbe_ctx["is_ppi_interface"],
            "pdbe_ppi_count": pdbe_ctx["ppi_partner_count"],
            "pdbe_is_drug_pocket": pdbe_ctx["is_drug_ligand_pocket"],
            "pdbe_is_cofactor_pocket": pdbe_ctx["is_cofactor_atp_pocket"],
            "cptac_direct_hit": int(bool(cptac_cohorts) and impact_type.startswith("DIRECT_")),
            "cptac_prox_hit": int(bool(cptac_cohorts)),
            "aca_impact": impact_type,
            "aca_is_3d_hit": impact_type == "SPATIAL_3D_PROXIMAL",
            "aca_min_3d_dist": dist_3d,
            "aca_is_structured_hit": is_struct_now,
            "aca_is_novel_kinome": novel_kinome,
            "aca_site_conf": None,
            "am_score": am,
        }
        cal_com_v2 = predict_calibrated_v2(feat_for_v2, mode="commercial", model_path=model_v2_path)
        cal_aca_v2 = predict_calibrated_v2(feat_for_v2, mode="academic", model_path=model_v2_path)

        conjectures.append({
            "id": f"KVC-{seq_num:03d}",
            "category": category,
            "status": status,
            "commercial_safe": commercial_safe,
            "gene": gene,
            "uniprot": uniprot,
            "variant": variant,
            "pathway": pathway,
            "disease_context": disease_context or [],
            "title": title,
            "hypothesis": hypothesis,
            "computational_evidence": {
                "impact_type": impact_type,
                "phosphosite": phosphosite,
                "kinase_commercial": ("Tyrosine Kinase (UniProt pY)" if phosphosite.startswith("Y") else "UniProt Curated / Consensus PSSM") if not commercial_safe else (kinase or "UniProt Curated"),
                "distance_3d_angstroms": dist_3d,
                "plddt": plddt,
                "surface_zone": zone,
                "nv_exposure": nv,
                "cn_10a": cn,
                "cbioportal_exact_tumors": somatic.get("exact_variant_tumors", 0),
                "cbioportal_codon_tumors": somatic.get("same_codon_tumors", 0),
                "mavedb_confirmed_lof": bool(mavedb.get("any_damaging")),
                "mavedb_summary": (
                    f"{mavedb['measurements'][0]['assay_name']}: score={mavedb['measurements'][0]['score']} (PS3 LOF)"
                    if mavedb.get("has_wetlab_data") and mavedb.get("any_damaging")
                    else ("Assayed neutral in yeast/cell DMS" if mavedb.get("has_wetlab_data") else "Not yet assayed in MaveDB (Open)")
                ),
                "delta_motif_summary": (
                    f"{delta_motif['best_family']}: WT={delta_motif['wt_score']} -> Mut={delta_motif['mut_score']} (Δ={delta_motif['delta']:+.2f})"
                    if delta_motif and delta_motif.get("best_family")
                    else "No strong linear PSSM shift (3D pocket/allosteric effect)"
                ),
                "pdbe_is_ppi": pdbe_ctx["is_ppi_interface"],
                "pdbe_is_drug_or_atp": bool(pdbe_ctx["is_drug_ligand_pocket"] or pdbe_ctx["is_cofactor_atp_pocket"]),
                "pdbe_ppi_partners": ppi_names,
                "pdbe_drug_ligands": drug_names,
                "pdbe_summary": pdbe_summary,
                "calibrated_v2_commercial": cal_com_v2,
                "open_targets_drugs": drugs,
                "cptac_cohorts": cptac_cohorts,
                "cptac_quantified_tumors": cptac_tumors,
                "ebi_pride_ms_detected": ebi_ms,
                "cptac_ms_summary": cptac_txt,
            },
            # Strictly stripped by /api/conjectures?mode=commercial!
            "academic_only_evidence": {
                "top_kinase_af_kinome": kinase,
                "is_novel_kinome_site": novel_kinome,
                "am_pathogenicity": am,
                "am_class": am_class,
                "is_am_blindspot": bool(am is not None and am < 0.564),
                "calibrated_v2_academic": cal_aca_v2,
            },
            "suggested_wetlab_protocol": proto,
            "falsification_criterion": falsify,
        })
        seq_num += 1

    # 1. Flagship WET-LAB CONFIRMED PS3 Conjectures (already validated in MaveDB across 6 genes!)
    flagship_confirmed = [
        ("CHEK2", "O96017", "S435L", "DNA Damage Checkpoint", "DIRECT_PHOSPHO_ABOLITION", "S435", "CHEK2", 0.0, True, False,
         "CHEK2 S435L abolishes an exposed-surface autophosphorylation switch missed by AlphaMissense",
         "ClinVar VUS CHEK2 S435L eliminates a solvent-exposed phosphorylation acceptor (S435, NV=0.57) scored Likely Benign (0.165) by AlphaMissense, yet causes catastrophic loss of function (-0.603) in human MMS complementation."),
        ("PTEN", "P60484", "Y336C", "PI3K / AKT / mTOR", "DIRECT_PHOSPHO_ABOLITION", "Y336", "Tyrosine Kinase (UniProt pY)", 0.0, False, True,
         "PTEN Y336C abolishes a curated Tyrosine (pY) switch blind to both AlphaMissense and AlphaFold Kinome",
         "Because AlphaFold Kinome omits Tyrosine phosphorylation and AlphaMissense scores Y336C Likely Benign (0.144), this curated UniProt pY site represents a dual AI blindspot confirmed complete LOF (-2.674) in MaveDB lipid phosphatase assays."),
        ("PTEN", "P60484", "S113R", "PI3K / AKT / mTOR", "DIRECT_PHOSPHO_ABOLITION", "S113", "CSNK2A1", 0.0, True, False,
         "PTEN S113R & D116A disrupt a structured CK2 acidophilic signaling motif confirmed LOF in MaveDB",
         "Both direct acceptor loss (S113R, MaveDB=-2.636) and +3 motif break (D116A, AM=0.105, MaveDB=-1.379) confirm this folded CSNK2A1 switch is functionally essential despite ambiguous/benign AlphaMissense calls."),
        ("TP53", "P04637", "T140A", "DNA Damage / Cell Cycle", "DIRECT_PHOSPHO_ABOLITION", "T140", "STK11", 0.0, True, False,
         "TP53 T140A abolishes an STK11-predicted phosphorylation site, eliminating 87% of BAX transactivation",
         "Scored ambiguous (0.559) by AlphaMissense, TP53 T140A drops BAX promoter transactivation to 13.5 (vs. Benign median 100.4), demonstrating functional kinase-signaling loss inside the p53 DNA-binding domain."),
        ("MSH2", "P43246", "S168Y", "DNA Mismatch Repair", "SPATIAL_3D_PROXIMAL", "S129", "ATM", 5.8, True, False,
         "MSH2 S168Y disrupts an ATM phosphorylation pocket 39 residues away in sequence via 3D contact",
         "Invisible to 1D linear windows (39 aa away from S129) and scored Likely Benign (0.316) by AlphaMissense, MSH2 S168Y sits in 3D contact with ATM site S129 and is confirmed LOF (+2.574) in human HAP1 cells."),
        ("VHL", "P40337", "S111I", "Hypoxia / Ubiquitination", "DIRECT_PHOSPHO_ABOLITION", "S111", "CHEK2", 0.0, True, False,
         "VHL S111I abolishes a folded CHEK2 phosphorylation site confirmed catastrophic LOF in human SGE",
         "Newly translated from Buckley Nat Genet human SGE via Ensembl CDS ENST00000256474, ClinVar VUS VHL S111I scores -3.608 (nearly 5x worse than the ClinVar Pathogenic median -0.770)."),
        ("BRCA1", "P38398", "I68K", "DNA Repair (HR)", "SPATIAL_3D_PROXIMAL", "S59", "ATR", 4.66, True, False,
         "BRCA1 I68K perturbs a folded RING-domain 3D pocket 4.66 A from novel ATR site S59",
         "Confirmed loss-of-function (-1.535) in Findlay Nature human HAP1 SGE (CDS-verified ENST00000357654), linking RING-domain DNA-repair failure to 3D proximity to ATR phosphorylation site S59."),
    ]
    am_lookup = {(r["gene"], r["variant"]): (r["am"], r["am_class"]) for r in exp_b.get("wetlab_confirmed_am_blindspot_vus", [])}
    am_lookup[("VHL", "S111I")] = (0.9915, "LPath")
    am_lookup[("BRCA1", "I68K")] = (0.9605, "LPath")

    for gene, acc, var, pw, imp, site, kin, d3, novel, com_safe, title, hyp in flagship_confirmed:
        pos = int("".join(c for c in var if c.isdigit()))
        spos = int("".join(c for c in site if c.isdigit()))
        info = _enrich_surface_and_delta(gene, acc, pos, var[0], var[-1], spos, raw_dir)
        am_v, am_c = am_lookup.get((gene, var), (None, ""))
        add_card(
            category="WETLAB_CONFIRMED_PS3", status="CONFIRMED_WETLAB_PS3", commercial_safe=com_safe,
            gene=gene, uniprot=acc, variant=var, pathway=pw, title=title, hypothesis=hyp,
            impact_type=imp, phosphosite=site, kinase=kin, dist_3d=d3,
            plddt=info["plddt"], zone=info["zone"], nv=info["nv"], cn=info["cn"],
            am=am_v, am_class=am_c, novel_kinome=novel, delta_motif=info["delta_motif"],
        )

    # 2. Untested Exposed-Surface Flagship OPEN Conjectures from 100-gene panel!
    open_surface_flagships = [
        ("STK11", "Q15831", "S307N", "Energy / AMPK Signaling", "DIRECT_PHOSPHO_ABOLITION", "S307", "PKC/RSK (UniProt Curated)", 0.0, False, True,
         "OPEN CONJECTURE: STK11 S307N/R abolishes an exposed-surface LKB1 activation switch with zero MaveDB assays",
         "STK11 has 0 published DMS assays in MaveDB. S307 is a curated UniProt phosphoserine on the folded solvent-exposed surface of LKB1; S307N and S307R directly eliminate the hydroxyl acceptor and are prime first-in-class wet-lab targets."),
        ("PTEN", "P60484", "T232A", "PI3K / AKT / mTOR", "DIRECT_PHOSPHO_ABOLITION", "T232", "ROCK1", 0.0, True, False,
         "OPEN CONJECTURE: PTEN T232A requires human ROCK1 signaling to reveal LOF missed by yeast phosphatase DMS",
         "PTEN T232A scored neutral in heterologous yeast (Mighell assay), which lacks endogenous human ROCK1, whereas nearby 3D contact PTEN Y240C IS damaging (-1.551). Testing T232A in human cells under active ROCK1 directly tests kinase-context dependency."),
        ("BRAF", "P15056", "S679C", "RAS / RAF / MAPK", "DIRECT_PHOSPHO_ABOLITION", "S679", "CAMK/AMPK", 0.0, True, False,
         "OPEN CONJECTURE: BRAF S679C eliminates a folded surface phosphoserine inside the kinase C-lobe",
         "Located on the structured solvent-exposed C-lobe surface of BRAF, S679C abolishes a high-confidence phosphorylation site while remaining a ClinVar VUS; ideal for phospho-ERK / dimerization assay validation."),
    ]
    for gene, acc, var, pw, imp, site, kin, d3, novel, com_safe, title, hyp in open_surface_flagships:
        pos = int("".join(c for c in var if c.isdigit()))
        spos = int("".join(c for c in site if c.isdigit()))
        info = _enrich_surface_and_delta(gene, acc, pos, var[0], var[-1], spos, raw_dir)
        add_card(
            category="OPEN_SURFACE_CONJECTURE", status="OPEN_FOR_WETLAB", commercial_safe=com_safe,
            gene=gene, uniprot=acc, variant=var, pathway=pw, title=title, hypothesis=hyp,
            impact_type=imp, phosphosite=site, kinase=kin, dist_3d=d3,
            plddt=info["plddt"], zone=info["zone"], nv=info["nv"], cn=info["cn"],
            am=0.0684 if (gene == "PTEN" and var == "T232A") else None,
            am_class="LBen" if (gene == "PTEN" and var == "T232A") else "",
            novel_kinome=novel, delta_motif=info["delta_motif"],
        )

    # 3. Top Direct Phosphomimetic (S/T/Y -> D/E) Conjectures from Experiment C!
    mim_added = 0
    for rec in exp_c.get("phosphomimetic_hits", []):
        if rec["clinsig"] != "VUS" or (rec["plddt"] or 0) < 70.0:
            continue
        pos = int("".join(c for c in rec["variant"] if c.isdigit()))
        spos = int("".join(c for c in rec["site"] if c.isdigit()))
        info = _enrich_surface_and_delta(rec["gene"], rec["uniprot"], pos, rec["variant"][0], rec["variant"][-1], spos, raw_dir)
        com_safe = not rec["novel_kinome"]
        add_card(
            category="PHOSPHOMIMETIC_LOCK", status="OPEN_FOR_WETLAB", commercial_safe=com_safe,
            gene=rec["gene"], uniprot=rec["uniprot"], variant=rec["variant"], pathway="Oncology Signaling (Exp. C)",
            title=f"PHOSPHOMIMETIC LOCK: {rec['gene']} {rec['variant']} constitutively mimics phosphorylated {rec['site']}",
            hypothesis=f"Instead of abolishing phosphorylation, {rec['gene']} {rec['variant']} substitutes negatively charged {rec['variant'][-1]} directly at folded phosphosite {rec['site']} (pLDDT={rec['plddt']}, {rec['surface_zone']}), predicted to lock the signaling switch in a permanent pseudo-phosphorylated state.",
            impact_type="DIRECT_PHOSPHOMIMETIC", phosphosite=rec["site"], kinase=rec["kinase"], dist_3d=0.0,
            plddt=rec["plddt"], zone=rec["surface_zone"], nv=rec["nv_exposure"], cn=rec["cn_10a"],
            am=rec["am"], am_class=rec["am_class"], novel_kinome=rec["novel_kinome"],
            delta_motif=info["delta_motif"], mavedb=rec.get("mavedb"), somatic=rec.get("cbioportal"),
            disease_context=rec.get("conditions", []),
        )
        mim_added += 1
        if mim_added >= 4:
            break

    # 4. Top Tumor-Recurrent De Novo Phosphosite Creation Conjectures (ONLY MSK-IMPACT tumor-backed, given Exp C negative global enrichment OR=0.212!)
    dn_added = 0
    for rec in exp_c.get("top_denovo_vus", []):
        if rec["surface_zone"] != "EXPOSED_SURFACE":
            continue
        if rec["cbioportal"]["exact_variant_tumors"] < 1 and not rec["mavedb"]["any_damaging"]:
            continue
        pos = rec["pos"]
        info = _enrich_surface_and_delta(rec["gene"], rec["uniprot"], pos, rec["variant"][0], rec["variant"][-1], pos, raw_dir)
        st = "CONFIRMED_WETLAB_PS3" if rec["mavedb"]["any_damaging"] else "OPEN_FOR_WETLAB"
        add_card(
            category="DENOVO_PHOSPHOSITE", status=st, commercial_safe=True,
            gene=rec["gene"], uniprot=rec["uniprot"], variant=rec["variant"], pathway="De Novo Rewiring (Exp. C — Tumor-Recurrent)",
            title=f"TUMOR-RECURRENT DE NOVO MOTIF: {rec['gene']} {rec['variant']} ({rec['motifs'][0]})",
            hypothesis=f"While generic exposed de novo motifs are globally depleted (Exp. C: OR=0.212, p=3.68e-9), {rec['gene']} {rec['variant']} stands out by combining an exposed surface de novo '{rec['motifs'][0]}' motif (NV={rec['nv_exposure']}, pLDDT={rec['plddt']}) with observed somatic recurrence in MSK-IMPACT ({rec['cbioportal']['exact_variant_tumors']} exact / {rec['cbioportal']['same_codon_tumors']} codon tumors).",
            impact_type="DE_NOVO_PHOSPHOSITE", phosphosite=f"{rec['created_residue']}{pos} (de novo)", kinase="De Novo Canonical Motif (MIT)", dist_3d=0.0,
            plddt=rec["plddt"], zone=rec["surface_zone"], nv=rec["nv_exposure"], cn=rec["cn_10a"],
            am=rec["am"], am_class=rec["am_class"], novel_kinome=False,
            delta_motif=info["delta_motif"], mavedb=rec.get("mavedb"), somatic=rec.get("cbioportal"),
        )
        dn_added += 1
        if dn_added >= 2:
            break

    # 5. Brand-New Out-of-Sample Discoveries from Experiment D (50 Unseen Signaling/Immunology/Disease Genes!)
    d_added = 0
    for rec in exp_d.get("top_new_discoveries", []):
        if rec["surface_zone"] != "EXPOSED_SURFACE":
            continue
        info = _enrich_surface_and_delta(rec["gene"], rec["uniprot"], rec["pos"], rec["ref"], rec["alt"], rec["phosphosite_pos"], raw_dir)
        com_safe = not rec["is_novel_kinome"]
        add_card(
            category="EXTERNAL_50GENE_DISCOVERY", status="OPEN_FOR_WETLAB", commercial_safe=com_safe,
            gene=rec["gene"], uniprot=rec["uniprot"], variant=rec["variant"], pathway=rec["pathway"],
            title=f"NEW 50-GENE DISCOVERY: {rec['gene']} {rec['variant']} disrupts exposed {rec['phosphosite']} ({rec['pathway']})",
            hypothesis=f"Discovered in our independent 50-gene out-of-sample replication cohort: ClinVar VUS {rec['gene']} {rec['variant']} causes {rec['impact_type']} at solvent-exposed folded site {rec['phosphosite']} (pLDDT={rec['plddt']}, NV={rec['nv_exposure']}, CN={rec['cn_10a']}), representing an untested signaling switch in {rec['pathway']}.",
            impact_type=rec["impact_type"], phosphosite=rec["phosphosite"], kinase=rec["top_kinase"], dist_3d=rec["distance_3d"],
            plddt=rec["plddt"], zone=rec["surface_zone"], nv=rec["nv_exposure"], cn=rec["cn_10a"],
            am=rec["am_pathogenicity"], am_class=rec["am_class"], novel_kinome=rec["is_novel_kinome"],
            delta_motif=info["delta_motif"],
            somatic={"exact_variant_tumors": rec["cbioportal_exact_tumors"], "same_codon_tumors": rec["cbioportal_codon_tumors"]},
            drugs=rec.get("drugs", []),
            disease_context=rec.get("conditions", []),
        )
        d_added += 1
        if d_added >= 8:
            break

    # 6. Top NCI CPTAC Human-Tumor MS/MS-Confirmed AlphaMissense Blindspots (Experiment E — 1 flagship per gene!)
    e_added = 0
    e_seen_genes: set[str] = set()
    for rec in exp_e.get("top_cptac_confirmed_vus", []):
        if not rec.get("is_am_blindspot"):
            continue
        if rec["gene"] in e_seen_genes:
            continue
        e_seen_genes.add(rec["gene"])
        pos = int("".join(c for c in rec["variant"] if c.isdigit()))
        spos = rec["phosphosite_pos"]
        info = _enrich_surface_and_delta(rec["gene"], rec["uniprot"], pos, rec["variant"][0], rec["variant"][-1], spos, raw_dir)
        com_safe = not rec["is_novel_kinome"]
        cohorts = rec.get("cptac_cohorts", [])
        ntum = int(rec.get("cptac_total_quantified_tumors") or 0)
        add_card(
            category="CPTAC_TUMOR_MS_CONFIRMED", status="OPEN_FOR_WETLAB", commercial_safe=com_safe,
            gene=rec["gene"], uniprot=rec["uniprot"], variant=rec["variant"],
            pathway=f"NCI CPTAC Human Tumors ({'/'.join(cohorts)})",
            title=f"CPTAC HUMAN TUMOR MS/MS: {rec['gene']} {rec['variant']} disrupts {rec['phosphosite']} quantified in {', '.join(cohorts)} patients",
            hypothesis=f"Direct LC-MS/MS phosphoproteomics across NCI CPTAC human tumors physically detects phosphorylation at {rec['gene']} {rec['phosphosite']} across {', '.join(cohorts)}" + (f" ({ntum} patient tumors)" if ntum else "") + f" — validating even previously unannotated sites — yet ClinVar VUS {rec['variant']} ({rec['impact_type']}) was scored Likely Benign ({rec['am']}) by AlphaMissense.",
            impact_type=rec["impact_type"], phosphosite=rec["phosphosite"], kinase=rec["top_kinase"],
            dist_3d=rec.get("distance_3d"), plddt=info["plddt"], zone=info["zone"], nv=info["nv"], cn=info["cn"],
            am=rec.get("am"), am_class="LBen" if (rec.get("am") or 1) < 0.34 else "Amb",
            novel_kinome=bool(rec.get("is_novel_kinome")), delta_motif=info["delta_motif"],
            cptac_override={"cptac_cohorts": cohorts, "cptac_total_quantified_tumors": ntum, "ebi_pride_ms_detected": False},
        )
        e_added += 1
        if e_added >= 6:
            break

    # 7. Flagship Experiment G: Exposed-Surface 3D Phosphosite ∩ PDBe-KB PPI & Drug-Pocket Synergy Blindspots!
    g_added = 0
    g_seen: set[str] = set()
    for rec in exp_g.get("top_flagship_phospho_pdbe_vus", []):
        if not rec.get("is_exposed_surface") or not rec.get("drug_ligands") or not rec.get("ppi_partners"):
            continue
        if rec["gene"] in g_seen:
            continue
        if (rec["gene"].upper(), rec["variant"].upper()) in seen_keys:
            continue
        g_seen.add(rec["gene"])
        pos = int("".join(c for c in rec["variant"] if c.isdigit()))
        spos = int("".join(c for c in rec["phosphosite"] if c.isdigit())) if rec.get("phosphosite") else None
        info = _enrich_surface_and_delta(rec["gene"], rec["uniprot"], pos, rec["variant"][0], rec["variant"][-1], spos, raw_dir)
        add_card(
            category="PDBE_PPI_DRUG_SYNERGY", status="OPEN_FOR_WETLAB", commercial_safe=bool(rec.get("commercial_safe")),
            gene=rec["gene"], uniprot=rec["uniprot"], variant=rec["variant"], pathway=rec.get("pathway", "Oncology"),
            title=f"3D PPI + DRUG-POCKET SYNERGY: {rec['gene']} {rec['variant']} hits exposed {rec['phosphosite']} directly inside an experimental PPI & ligand pocket",
            hypothesis=f"Triple-convergence AlphaMissense blindspot (AM={rec['am_score']}): {rec['gene']} {rec['variant']} sits on a solvent-exposed structured surface (NV={rec['nv_exposure']}, CN={rec['cn_10a']}) disrupting {rec['phosphosite']} ({rec['impact_type']}) directly on an experimental PDBe-KB 3D biological PPI interface ({rec['ppi_partners'][0]}) AND small-molecule binding pocket ({rec['drug_ligands'][0]}).",
            impact_type=rec["impact_type"], phosphosite=rec["phosphosite"], kinase=rec.get("top_kinase") or "UniProt/Kinome",
            dist_3d=0.0 if rec["impact_type"].startswith("DIRECT_") else 5.0,
            plddt=info["plddt"], zone=info["zone"], nv=info["nv"], cn=info["cn"],
            am=rec["am_score"], am_class="LBen" if rec["am_score"] < 0.34 else "Amb",
            novel_kinome=bool(rec.get("is_novel_kinome")), delta_motif=info["delta_motif"],
        )
        g_added += 1
        if g_added >= 2:
            break

    # 8. Flagship Experiment I-2: Multi-PTM 3D Phospho-Acetyl Crosstalk AlphaMissense-Blindspot VUS (Commercial-Safe!)
    i2_added = 0
    i2_seen: set[str] = set()
    for rec in exp_i2.get("top_am_blindspot_crosstalk_vus", []):
        if not rec.get("direct_acetyl_hit"):
            continue
        if rec["gene"] in i2_seen or (rec["gene"].upper(), rec["variant"].upper()) in seen_keys:
            continue
        i2_seen.add(rec["gene"])
        pos = int("".join(c for c in rec["variant"] if c.isdigit()))
        spos = int("".join(c for c in rec["phospho_site"] if c.isdigit()))
        info = _enrich_surface_and_delta(rec["gene"], rec["uniprot"], pos, rec["variant"][0], rec["variant"][-1], spos, raw_dir)
        cohorts_ac = ", ".join(rec.get("cptac_acetyl_cohorts", []))
        add_card(
            category="MULTI_PTM_3D_CROSSTALK", status="OPEN_FOR_WETLAB", commercial_safe=True,
            gene=rec["gene"], uniprot=rec["uniprot"], variant=rec["variant"],
            pathway=f"Multi-PTM 3D Crosstalk ({cohorts_ac})",
            title=f"MULTI-PTM 3D CROSSTALK: {rec['gene']} {rec['variant']} locks CPTAC tumor {rec['acetyl_site']} ({cohorts_ac}) located {rec['ptm_pair_dist_3d']} Å from {rec['phospho_site']}",
            hypothesis=f"Commercial-safe Multi-PTM electrostatic switch blind to AlphaMissense (AM={rec['am_score']}): {rec['gene']} {rec['variant']} abolishes human-tumor Lysine acetylation at {rec['acetyl_site']} (quantified in {cohorts_ac}) situated just {rec['ptm_pair_dist_3d']} Å in 3D space from structured phosphosite {rec['phospho_site']} (commercial 3D crosstalk pockets: 10 Pathogenic vs 0 Benign, p=1.86e-5).",
            impact_type="SPATIAL_3D_PROXIMAL", phosphosite=rec["phospho_site"], kinase=rec.get("top_kinase") or "UniProt Curated",
            dist_3d=rec["ptm_pair_dist_3d"], plddt=info["plddt"], zone=info["zone"], nv=info["nv"], cn=info["cn"],
            am=rec["am_score"], am_class="LBen" if rec["am_score"] < 0.34 else "Amb",
            novel_kinome=False, delta_motif=info["delta_motif"],
        )
        i2_added += 1
        if i2_added >= 2:
            break

    out = {
        "version": "2.1.0",
        "total_conjectures": len(conjectures),
        "commercial_safe_count": sum(1 for c in conjectures if c["commercial_safe"]),
        "confirmed_wetlab_count": sum(1 for c in conjectures if c["status"] == "CONFIRMED_WETLAB_PS3"),
        "open_wetlab_count": sum(1 for c in conjectures if c["status"] == "OPEN_FOR_WETLAB"),
        "cptac_ms_verified_count": sum(1 for c in conjectures if c["computational_evidence"].get("cptac_cohorts") or c["computational_evidence"].get("ebi_pride_ms_detected")),
        "pdbe_interface_verified_count": sum(1 for c in conjectures if c["computational_evidence"].get("pdbe_is_ppi") or c["computational_evidence"].get("pdbe_is_drug_or_atp")),
        "experiment_c_summary": exp_c.get("enrichment_stats"),
        "experiment_d_summary": {
            "panel_size": exp_d.get("panel_size"),
            "academic_totals": exp_d.get("academic", {}).get("totals"),
            "academic_tests": exp_d.get("academic", {}).get("replication_tests"),
            "commercial_tests": exp_d.get("commercial", {}).get("replication_tests"),
        },
        "experiment_e_summary": {
            "total_cptac_cohorts": exp_e.get("total_cptac_cohorts"),
            "total_cptac_tumors": exp_e.get("total_cptac_tumors"),
            "total_verified_cptac_sites_in_150_genes": exp_e.get("total_verified_cptac_sites_in_150_genes"),
            "cptac_confirmed_structured_vus_count": exp_e.get("cptac_confirmed_structured_vus_count"),
            "cptac_confirmed_am_blindspot_vus_count": exp_e.get("cptac_confirmed_am_blindspot_vus_count"),
        },
        "experiment_f_summary": {
            "total_paired_events": exp_f.get("total_paired_mut_phospho_observations"),
            "top_direct_example": (exp_f.get("top_direct_cis_ablations") or [None])[0],
        },
        "experiment_g_summary": {
            "pdbe_gene_coverage": exp_g.get("pdbe_gene_coverage"),
            "total_am_blindspot_vus_on_phospho_and_pdbe": exp_g.get("total_am_blindspot_vus_on_phospho_and_pdbe"),
        },
        "experiment_h_summary": {
            "commercial_cv_auroc": (exp_h.get("model_comparison", {}).get("commercial_nonlinear_v2", {}).get("cv_metrics") or {}).get("auroc"),
            "commercial_ext50_auroc": (exp_h.get("model_comparison", {}).get("commercial_linear_v2", {}).get("external_50_metrics") or {}).get("auroc"),
            "academic_fusion_cv_auroc": (exp_h.get("model_comparison", {}).get("academic_fusion_v2", {}).get("cv_metrics") or {}).get("auroc"),
            "academic_fusion_ext50_pr_auc": (exp_h.get("model_comparison", {}).get("academic_fusion_v2", {}).get("external_50_metrics") or {}).get("pr_auc"),
        },
        "conjectures": conjectures,
    }

    out_path = proc_dir / "open_conjectures.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Built Open Conjectures Catalog -> {out_path} ({len(conjectures)} conjectures: {out['confirmed_wetlab_count']} wet-lab confirmed, {out['open_wetlab_count']} open, {out['commercial_safe_count']} commercial-safe)")


if __name__ == "__main__":
    main()
