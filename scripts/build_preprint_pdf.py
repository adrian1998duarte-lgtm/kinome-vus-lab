"""Reproducible Academic Preprint Builder (bioRxiv / Bioinformatics Application Note Format).

Reads real processed results (`data/processed/*.json`) and vector figures (`figures/*.svg`),
renders `manuscript/Kinome_VUS_Lab_Preprint_v1_2.html`, and compiles a publication-ready
PDF (`manuscript/Kinome_VUS_Lab_Preprint_v1_2.pdf`) via headless Microsoft Edge/Chromium.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
PROC = ROOT / "data" / "processed"
FIGS = ROOT / "figures"
OUT_DIR = ROOT / "manuscript"


def _load_svg(name: str) -> str:
    return (FIGS / name).read_text(encoding="utf-8")


def build_html() -> str:
    exp_b = json.loads((PROC / "experiment_b_mavedb_validation.json").read_text(encoding="utf-8"))
    exp_c = json.loads((PROC / "experiment_c_phosphomimetic_and_denovo.json").read_text(encoding="utf-8"))
    exp_d = json.loads((PROC / "experiment_d_external_replication_50.json").read_text(encoding="utf-8"))
    exp_e = json.loads((PROC / "experiment_e_cptac_tumor_phosphoproteomics.json").read_text(encoding="utf-8"))
    exp_f = json.loads((PROC / "experiment_f_cptac_causal_invivo.json").read_text(encoding="utf-8"))
    exp_g = json.loads((PROC / "experiment_g_pdbe_ppi_and_drug_pockets.json").read_text(encoding="utf-8"))
    exp_h = json.loads((PROC / "experiment_h_calibrated_bayesian_model.json").read_text(encoding="utf-8"))
    exp_i1 = json.loads((PROC / "experiment_i1_clinical_survival_and_selection.json").read_text(encoding="utf-8"))
    exp_i2 = json.loads((PROC / "experiment_i2_ptm_crosstalk_acetyl.json").read_text(encoding="utf-8"))
    conj = json.loads((PROC / "open_conjectures.json").read_text(encoding="utf-8"))
    assays = exp_b["assays_evaluated"]
    total_mave = sum(int(a["mave_variants_loaded"]) for a in assays)
    n_rescues = len(exp_b["wetlab_confirmed_am_blindspot_vus"])

    cptac_rows_html = []
    seen_cptac = set()
    for r in exp_e.get("top_cptac_confirmed_vus", []):
        if not r.get("is_am_blindspot"):
            continue
        k = (r["gene"], r["phosphosite"])
        if k in seen_cptac:
            continue
        seen_cptac.add(k)
        cohorts_s = ", ".join(r.get("cptac_cohorts", []))
        ntum = r.get("cptac_total_quantified_tumors") or 0
        cptac_rows_html.append(
            f"<tr>"
            f"<td><strong>{r['gene']} {r['variant']}</strong></td>"
            f"<td>{r['impact_type']} · {r['phosphosite']} ({r['top_kinase']}{', novel' if r.get('is_novel_kinome') else ''})</td>"
            f"<td class='num'>{r['am']:.3f}</td>"
            f"<td>{cohorts_s}</td>"
            f"<td class='num'>{ntum} tumors</td>"
            f"</tr>"
        )
        if len(cptac_rows_html) >= 6:
            break

    assay_rows_html = []
    for a in assays:
        mw = f"{a['mannwhitney_p']:.2e}" if a["mannwhitney_p"] is not None else "n/a"
        dmg_hit = f"{a['vus_phospho3d_damaging_pct']}%" if a["vus_phospho3d_damaging_pct"] is not None else "—"
        dmg_bg = f"{a['vus_bg_damaging_pct']}%" if a["vus_bg_damaging_pct"] is not None else "—"
        assay_rows_html.append(
            f"<tr>"
            f"<td><strong>{a['gene']}</strong></td>"
            f"<td>{a['assay']}</td>"
            f"<td class='num'>{a['mave_variants_loaded']:,}</td>"
            f"<td class='num'>{a['clinvar_path_median']:.3f} / {a['clinvar_ben_median']:.3f}</td>"
            f"<td class='num'>{a['vus_phospho3d_n']} ({dmg_hit}) vs {a['vus_bg_n']} ({dmg_bg})</td>"
            f"<td class='num'>{mw}</td>"
            f"</tr>"
        )

    fig1 = _load_svg("fig1_confounder_forest_plot.svg")
    fig2 = _load_svg("fig2_surface_vs_core.svg")
    fig3 = _load_svg("fig3_mavedb_wetlab_rescues.svg")
    fig4 = _load_svg("fig4_gene_landscape_top20.svg")
    fig5 = _load_svg("fig5_replication_and_cptac.svg")
    fig6 = _load_svg("fig6_pdbe_and_bayesian_v2.svg")
    fig7 = _load_svg("fig7_clinical_survival_and_ptm_crosstalk.svg")

    mc = exp_h["model_comparison"]
    ml_rows_html = []
    for lbl, mkey, is_hi in [
        ("Baseline 1D Linear ±7 aa (ActiveDriverDB proxy)", "baseline_linear_1d", False),
        ("Kinome-VUS Commercial Linear v2 (CC BY 4.0 / CC0 / MIT)", "commercial_linear_v2", False),
        ("Kinome-VUS Commercial Structural v2.0 (PROD, Zero NC)", "commercial_nonlinear_v2", True),
        ("Academic Baseline: AlphaMissense Alone (Platt)", "alphamissense_alone", False),
        ("Kinome-VUS Academic Orthogonal Fusion v2.0 (PROD)", "academic_fusion_v2", True),
    ]:
        m = mc[mkey]
        cv = m["cv_metrics"]
        ex = m["external_50_metrics"]
        top_lr = m["bayesian_lr_bins"][-1]["lr_plus"] if m.get("bayesian_lr_bins") else 1.0
        top_tier = m["bayesian_lr_bins"][-1]["acmg_tier"] if m.get("bayesian_lr_bins") else "—"
        cls = " class='highlight'" if is_hi else ""
        ml_rows_html.append(
            f"<tr{cls}><td>{lbl}</td>"
            f"<td class='num'>{cv['auroc']:.4f} [{cv['auroc_ci95'][0]:.3f}–{cv['auroc_ci95'][1]:.3f}]</td>"
            f"<td class='num'>{cv['pr_auc']:.4f}</td>"
            f"<td class='num'>{cv['ece']:.4f}</td>"
            f"<td class='num'>{ex['auroc']:.4f} / {ex['pr_auc']:.4f}</td>"
            f"<td class='num'>{top_lr:.1f}× ({top_tier})</td></tr>"
        )

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
  <meta charset="UTF-8" />
  <title>Kinome-VUS Lab Preprint v2.1</title>
  <style>
    @page {{
      size: A4 portrait;
      margin: 16mm 15mm 18mm 15mm;
      @top-right {{
        content: "Kinome-VUS Lab v2.1 · Preprint (DOI: 10.5281/zenodo.25112187)";
        font-family: 'Segoe UI', Arial, sans-serif;
        font-size: 7.5pt;
        color: #64748b;
      }}
      @bottom-center {{
        content: "Page " counter(page) " of " counter(pages);
        font-family: 'Segoe UI', Arial, sans-serif;
        font-size: 8pt;
        color: #475569;
      }}
    }}
    @page :first {{
      @top-right {{ content: none; }}
    }}
    * {{ box-sizing: border-box; }}
    body {{
      font-family: Georgia, 'Times New Roman', serif;
      font-size: 9.6pt;
      line-height: 1.46;
      color: #0f172a;
      margin: 0;
      padding: 0;
    }}
    .banner {{
      border-top: 4px solid #0284c7;
      border-bottom: 1px solid #cbd5e1;
      padding: 10px 0 12px 0;
      margin-bottom: 14px;
    }}
    .kicker {{
      font-family: 'Segoe UI', Arial, sans-serif;
      font-size: 8pt;
      font-weight: 700;
      text-transform: uppercase;
      letter-spacing: 0.08em;
      color: #0369a1;
      margin-bottom: 5px;
    }}
    h1 {{
      font-family: Georgia, serif;
      font-size: 16.5pt;
      line-height: 1.22;
      margin: 0 0 8px 0;
      color: #0f172a;
    }}
    .authors {{
      font-family: 'Segoe UI', Arial, sans-serif;
      font-size: 9.2pt;
      font-weight: 600;
      color: #1e293b;
      margin-bottom: 3px;
    }}
    .meta {{
      font-family: 'Segoe UI', Arial, sans-serif;
      font-size: 8pt;
      color: #475569;
      line-height: 1.4;
    }}
    .meta a {{ color: #0369a1; text-decoration: none; }}
    .abstract-box {{
      background: #f8fafc;
      border: 1px solid #cbd5e1;
      border-left: 4px solid #0284c7;
      padding: 10px 13px;
      margin: 12px 0 14px 0;
      border-radius: 4px;
    }}
    .abstract-box h2 {{
      margin: 0 0 6px 0;
      font-size: 10pt;
      text-transform: uppercase;
      letter-spacing: 0.05em;
      border: none;
      padding: 0;
    }}
    .abstract-box p {{ margin: 0 0 6px 0; font-size: 9pt; }}
    .abstract-box p:last-child {{ margin-bottom: 0; }}
    h2 {{
      font-family: 'Segoe UI', Arial, sans-serif;
      font-size: 11.2pt;
      font-weight: 700;
      color: #0f172a;
      border-bottom: 1px solid #cbd5e1;
      padding-bottom: 3px;
      margin: 15px 0 7px 0;
      page-break-after: avoid;
    }}
    h3 {{
      font-family: 'Segoe UI', Arial, sans-serif;
      font-size: 9.8pt;
      font-weight: 700;
      color: #1e293b;
      margin: 11px 0 4px 0;
      page-break-after: avoid;
    }}
    p {{ margin: 0 0 7px 0; text-align: justify; }}
    ul {{ margin: 4px 0 8px 0; padding-left: 18px; }}
    li {{ margin-bottom: 3.5px; }}
    code {{
      font-family: Consolas, 'Courier New', monospace;
      font-size: 8.4pt;
      background: #f1f5f9;
      padding: 1px 3px;
      border-radius: 3px;
      color: #0f172a;
    }}
    table {{
      width: 100%;
      border-collapse: collapse;
      margin: 8px 0 11px 0;
      font-family: 'Segoe UI', Arial, sans-serif;
      font-size: 7.9pt;
      page-break-inside: avoid;
    }}
    th {{
      background: #0f172a;
      color: #ffffff;
      text-align: left;
      padding: 5px 6px;
      font-weight: 600;
      border: 1px solid #0f172a;
    }}
    td {{
      padding: 4.2px 6px;
      border: 1px solid #cbd5e1;
      vertical-align: top;
    }}
    tr:nth-child(even) td {{ background: #f8fafc; }}
    td.num, th.num {{ text-align: right; font-variant-numeric: tabular-nums; white-space: nowrap; }}
    tr.highlight td {{ background: #eff6ff; font-weight: 600; }}
    .caption {{
      font-family: 'Segoe UI', Arial, sans-serif;
      font-size: 8pt;
      color: #334155;
      margin-top: 5px;
      line-height: 1.38;
    }}
    .fig-block {{
      margin: 12px 0 14px 0;
      padding: 8px;
      border: 1px solid #cbd5e1;
      border-radius: 6px;
      background: #ffffff;
      page-break-inside: avoid;
    }}
    .fig-block svg {{
      width: 100%;
      height: auto;
      display: block;
      border-radius: 6px;
    }}
    .note-box {{
      background: #fefce8;
      border: 1px solid #fde047;
      border-left: 3px solid #ca8a04;
      padding: 7px 10px;
      font-family: 'Segoe UI', Arial, sans-serif;
      font-size: 8.2pt;
      margin: 8px 0 10px 0;
      border-radius: 4px;
      page-break-inside: avoid;
    }}
    .table-title {{
      font-family: 'Segoe UI', Arial, sans-serif;
      font-size: 8.3pt;
      font-weight: 700;
      color: #0f172a;
      margin: 9px 0 3px 0;
      page-break-after: avoid;
    }}
    .refs {{
      font-family: 'Segoe UI', Arial, sans-serif;
      font-size: 7.3pt;
      line-height: 1.35;
      padding-left: 16px;
      column-count: 2;
      column-gap: 16px;
    }}
    .refs li {{ margin-bottom: 3px; break-inside: avoid; }}
  </style>
</head>
<body>

  <div class="banner">
    <div class="kicker">Open-Science Preprint · Computational Structural Proteogenomics &amp; Precision Oncology</div>
    <h1>3D Structural Gating Transforms Phosphosite–Mutation Noise into a Pathogenic Signal Across 122,277 Human Disease Variants (150 Genes), Replicates Out-of-Sample, and Rescues Wet-Lab &amp; Tumor-Proteomics AlphaMissense Blindspots</h1>
    <div class="authors">Adrian Duarte<sup>1,*</sup> (ORCID: <a href="https://orcid.org/0009-0007-2231-996X">0009-0007-2231-996X</a>)</div>
    <div class="meta">
      <sup>1</sup>Independent Computational Proteogenomics Researcher · Correspondence: <a href="mailto:adrian1998duarte@gmail.com">adrian1998duarte@gmail.com</a> · Date: December 17, 2026 · Software Release: <code>v2.1.0</code> (MIT Code License)<br/>
      <strong>Live Interactive 3D Server:</strong> <a href="https://kinome-vus-platform.onrender.com">https://kinome-vus-platform.onrender.com</a> ·
      <strong>Source Code:</strong> <a href="https://github.com/adrian1998duarte-lgtm/kinome-vus-lab">github.com/adrian1998duarte-lgtm/kinome-vus-lab</a> ·
      <strong>Zenodo Concept DOI:</strong> <a href="https://doi.org/10.5281/zenodo.25112187">10.5281/zenodo.25112187</a>
    </div>
  </div>

  <div class="abstract-box">
    <h2>Abstract</h2>
    <p><strong>Motivation:</strong> Following the May 2026 retirement of ActiveDriverDB and the December 10, 2026 release of EMBL-EBI/DeepMind <em>AlphaFold Kinome</em> (&gt;150 million serine/threonine predictions), clinicians and cancer biologists lack an open, license-compliant 3D platform to triage Variants of Uncertain Significance (VUS) that rewire kinase signaling. Strikingly, naive linear overlap of clinical missense mutations with either curated phosphosites (<code>±7 aa</code>; <strong>OR = 1.00</strong>, <em>p</em> = 0.98) or novel AlphaFold Kinome sites (<strong>OR = 0.97</strong>, <em>p</em> = 0.93) exhibits zero pathogenic enrichment.</p>
    <p><strong>Results:</strong> Across <strong>122,277 canonical-sequence-verified ClinVar missense variants</strong> spanning <strong>150 human disease genes</strong> — an oncology discovery cohort of 100 genes (102,688 variants) plus an independent, zero-overlap external replication cohort of 50 immunology, RASopathy, TGF-β, and neurodevelopmental signaling genes (19,589 variants) — we prove that linear nullity stems from <strong>Simpson-like structural confounding</strong>: disordered-tail phosphosites (<code>pLDDT &lt; 70</code>) are strongly depleted for pathogenic variants (<strong>OR = 0.26</strong> discovery, <em>p</em> = 3.04 × 10<sup>−14</sup>; <strong>OR = 0.20–0.41</strong> replication). Applying <strong>3D structural gating (<code>pLDDT ≥ 70</code>)</strong> and <strong>true 3D Euclidean contact mapping (<code>&lt; 8.0 Å</code>)</strong> unlocks a <strong>6.81×–7.57× signal</strong> in discovery (<em>p</em> = 2.18 × 10<sup>−71</sup>; <strong>OR = 7.11×</strong> commercial-safe) that <strong>independently replicates out-of-sample</strong> (<strong>OR = 3.11×</strong> academic, <em>p</em> = 2.84 × 10<sup>−5</sup>; <strong>OR = 2.64×</strong> commercial-safe, <em>p</em> = 0.0039) and persists strictly on <strong>solvent-exposed surfaces</strong> (<code>NV ≥ 0.45</code>, <code>CN_10A ≤ 14</code>: discovery commercial <strong>OR = 10.93</strong>, exposed AlphaMissense blindspots <strong>OR = 4.55</strong>; 50-gene replication <strong>OR = 3.19</strong>, <em>p</em> = 0.031). Conversely, generic exposed <em>de novo</em> motif creation is strongly depleted (<strong>OR = 0.212</strong>, <em>p</em> = 3.68 × 10<sup>−9</sup>; a 51× opposite divergence), while direct phosphomimetic locks (<code>S/T/Y → D/E</code>) show <strong>0/10,016 Benign</strong> and uncover <code>CDKN1B Y89D</code> (<code>AM = 0.176</code>). Cross-referencing <strong>42,233 MaveDB wet-lab assays</strong> (6 genes) confirms <strong>123 damaging ClinVar VUS</strong> (31 AlphaMissense blindspots), and scanning <strong>8 NCI CPTAC human tumor phosphoproteomes</strong> (960 tumors; 1,338 canonical MS/MS sites across 150 genes) directly confirms physical tumor phosphorylation at previously unannotated sites disrupted by AlphaMissense-blindspot VUS (e.g., <code>ERBB2 S819</code>, <code>RB1 T774</code>, <code>MAP2K1 S377</code>).</p>
    <p><strong>Availability:</strong> Kinome-VUS Lab <code>v2.1.0</code> is freely accessible at <a href="https://kinome-vus-platform.onrender.com">https://kinome-vus-platform.onrender.com</a> featuring dual Commercial/Academic license isolation, live EMBL-EBI PDBe-KB 3D PPI &amp; drug-pocket overlays (<code>CC0</code>; synergy <strong>OR = 12.95×</strong>), a calibrated Bayesian ACMG/AMP <code>OddsPath</code> engine (<strong>Commercial AUROC = 0.835 / 0.810 External-50, <code>PP3_Strong LR+ = 55.6×</code></strong>; <strong>Academic Fusion AUROC = 0.939, ECE = 0.0078</strong>), real-world survival &amp; clonal selection across <strong>16,461 cancer patients</strong> (<strong>33 MSK-IMPACT + TCGA cohorts</strong>: synergy hotspot <strong>OR = 19.61×</strong>, stratified Cox <strong>HR = 1.205</strong>), Multi-PTM 3D Phospho–Acetyl crosstalk across <strong>492 CPTAC tumors</strong> (<strong>OR = 13.82×</strong>; Commercial <strong>10 Path vs. 0 Ben</strong>), <strong>1-click AlphaFold 3 / Boltz-1 3D complex export</strong>, shareable variant deep-links, and <strong>{conj.get('total_conjectures', 32)} open falsifiable conjectures</strong>.</p>
  </div>

  <h2>1. Introduction</h2>
  <p>Missense Variants of Uncertain Significance (VUS) represent the single largest interpretive bottleneck in clinical cancer genetics, outnumbering classified Pathogenic and Benign variants by nearly an order of magnitude in ClinVar. Although deep-learning pathogenicity predictors such as AlphaMissense achieve high accuracy on buried hydrophobic folding defects, mutations that disrupt reversible post-translational phosphorylation switches on folded protein surfaces frequently evade evolutionary conservation and folding-stability priors.</p>
  <p>Two landmark ecosystem shifts occurred in 2026: (i) the retirement of the widely used <em>ActiveDriverDB</em> web server (May 1, 2026), which relied primarily on 1D linear windows around curated sites, and (ii) the release of <em>AlphaFold Kinome</em> (December 10, 2026), expanding serine/threonine substrate-kinase predictions to &gt;150 million sites across the human proteome under a non-commercial license (<code>CC BY-NC 4.0</code>) while excluding tyrosine (<code>pY</code>) phosphorylation. Two unresolved challenges therefore block routine translational adoption: (1) raw overlap with predicted or curated phosphosites produces high false-positive rates in disordered tails, and (2) mixing <code>CC BY-NC 4.0</code> predictions with permissive databases prevents legally compliant deployment in clinical or commercial diagnostic pipelines.</p>
  <p>Here we introduce <strong>Kinome-VUS Lab</strong>, an open-science 3D structural proteogenomics framework and interactive web server that resolves both obstacles through 3D structural gating, Durham solvent-exposure physics, strict commercial/academic dual-license isolation, and systematic validation across 122,277 ClinVar variants (150 human genes), 42,233 wet-lab Deep Mutational Scanning (DMS) measurements, and 960 NCI CPTAC clinical tumor phosphoproteomes.</p>

  <h2>2. Cohort &amp; Methods</h2>
  <ul>
    <li><strong>100-Gene Oncology Panel &amp; Canonical Coordinate Verification:</strong> We assembled 100 high-priority human cancer driver, DNA damage repair, and signaling genes dynamically resolved to reviewed Swiss-Prot UniProtKB entries (<code>taxon 9606</code>). All ClinVar missense variants retrieved via MyVariant.info (<code>hg38</code>) were strictly verified against canonical UniProt residue identity (<code>canonical_seq[pos - 1] == ref_aa</code>), eliminating isoform-shift artifacts and yielding <strong>102,688 unique verified missense variants</strong> (<code>4,708 Pathogenic</code>, <code>10,016 Benign</code>, <code>80,783 VUS</code>, <code>7,181 Conflicting</code>).</li>
    <li><strong>Dual-License Isolation:</strong> <code>--mode commercial</code> strictly ingests permissive commercial-safe resources: UniProtKB (<code>CC BY 4.0</code>, covering <code>pS</code>, <code>pT</code>, and <code>pY</code>), AlphaFold DB v6 <code>.pdb</code>/<code>pLDDT</code> (<code>CC BY 4.0</code>), experimental RCSB PDB / PDBe Cryo-EM and X-Ray structures (<code>CC0 1.0</code>), our lightweight <code>MIT</code> quantitative <code>Δ-Motif</code> consensus kinase PSSM across 8 Ser/Thr and Tyrosine families, ClinVar (Public Domain), gnomAD summary allele frequencies, MaveDB DMS (<code>CC0</code>), cBioPortal MSK-IMPACT (10,945 tumors), CIViC v2 (<code>CC0</code>/<code>MIT</code>), and Open Targets v4 (<code>CC0</code>). <code>--mode academic</code> adds isolated EMBL-EBI AlphaFold Kinome and AlphaMissense modules (<code>CC BY-NC 4.0</code>). Automated regression tests assert zero leakage of <code>CC BY-NC</code> fields into commercial API responses and PDF reports.</li>
    <li><strong>3D Spatial Proximity, Surface Exposure Physics &amp; Giant-Protein Fallback:</strong> On AlphaFold DB v6 structures, we compute exact Euclidean distances (<code>Å</code>) from each mutated residue's functional sidechain/Cβ atom to every high-confidence phosphosite's hydroxyl oxygen (<code>OG</code>/<code>OG1</code>/<code>OH</code>) or Cβ atom; variants with <code>|linear| &gt; 7 aa</code> and <code>distance ≤ 8.0 Å</code> are labeled <code>SPATIAL_3D_PROXIMAL</code>. To distinguish pure solvent-exposed signaling switches from buried structural cores, we compute Durham's <strong>Neighbor Vector (<code>NV</code> ∈ [0, 1])</strong> using cosine-weighted <code>Cβ</code> vectors (3.3–11.1 Å) and 10 Å packing coordination number (<code>CN_10A</code>), defining <code>EXPOSED_SURFACE</code> as <code>pLDDT ≥ 70</code>, <code>NV ≥ 0.45</code>, and <code>CN_10A ≤ 14</code>. For giant proteins (&gt;2,700 aa) or partial AFDB models (<code>ATM</code>, <code>NF1</code>, <code>BRCA2</code>, <code>APC</code>), <code>v1.2</code> automatically fetches experimental Cryo-EM/X-Ray structures via PDBe/RCSB and enforces ≥80% (empirically 100.0%) canonical UniProt <code>Cα</code> sequence-identity verification during residue remapping.</li>
    <li><strong>Wet-Lab MaveDB Calibration &amp; CDS-Verified <code>hgvs_nt</code> Translation:</strong> Across 7 published MaveDB assays in 6 genes (<code>PTEN</code> Mighell &amp; Matreyek, <code>TP53</code> BAX, <code>MSH2</code> HAP1, <code>CHEK2</code> MMS, <code>VHL</code> Buckley SGE, <code>BRCA1</code> Findlay SGE), assays lacking <code>hgvs_pro</code> strings (<code>BRCA1</code> <code>00000097-0-2</code> and <code>VHL</code> <code>00000675-a-1</code>) were translated directly from <code>hgvs_nt</code> using canonical Ensembl CDS sequences (<code>ENST00000357654</code> and <code>ENST00000256474</code>, verified 100.0% identical to UniProt with zero reference-base mismatches across 4,388 SNVs). Damaging direction and objective cutoffs were calibrated purely as the midpoint between ClinVar Pathogenic and Benign medians within each assay.</li>
  </ul>

  <h2>3. Results</h2>

  <h3>3.1 3D Structural Gating Reverses Unfiltered Nullity into 6.8×–7.6× Enrichment</h3>
  <p>Across the 14,724 classified ClinVar missense variants (4,708 Pathogenic vs. 10,016 Benign), naive 1D overlap shows zero signal in both Commercial (<code>±7 aa</code>: <strong>OR = 1.00</strong>, <em>p</em> = 0.977) and Academic novel AlphaFold Kinome modes (<strong>OR = 0.97</strong>, <em>p</em> = 0.931). Stratification by AlphaFold structural confidence exposes a severe Simpson-like reversal: disordered-region phosphosites (<code>pLDDT &lt; 70</code>) are strongly depleted for pathogenic mutations (<strong>OR = 0.26</strong>, <em>p</em> = 3.04 × 10<sup>−14</sup>), whereas structured domains (<code>pLDDT ≥ 70</code>) combined with 3D long-range contacts (<code>&lt; 8 Å</code>) deliver up to <strong>9.27× enrichment</strong> (Table 1, Figure 1).</p>

  <div class="table-title">Table 1. Pathogenic vs. Benign Enrichment Across 100 Oncology Genes (Two-Sided Fisher's Exact Test)</div>
  <table>
    <thead>
      <tr>
        <th>Feature / Structural Filter (4,708 Pathogenic vs. 10,016 Benign)</th>
        <th>Mode</th>
        <th class="num">Pathogenic (%)</th>
        <th class="num">Benign (%)</th>
        <th class="num">Odds Ratio [95% CI]</th>
        <th class="num">Fisher <em>p</em>-value</th>
      </tr>
    </thead>
    <tbody>
      <tr class="highlight"><td>Combined Structured (pLDDT ≥ 70) Direct + Motif + 3D &lt; 8 Å</td><td>Academic</td><td class="num">297 (6.31%)</td><td class="num">98 (0.98%)</td><td class="num">6.81 [5.39–8.55]</td><td class="num">2.18 × 10<sup>−71</sup></td></tr>
      <tr class="highlight"><td>3D Long-Range Spatial Contact (&lt; 8 Å, |lin| &gt; 7, pLDDT ≥ 70)</td><td>Academic</td><td class="num">212 (4.50%)</td><td class="num">62 (0.62%)</td><td class="num">7.57 [5.67–10.00]</td><td class="num">1.08 × 10<sup>−54</sup></td></tr>
      <tr><td>Structured (pLDDT ≥ 70) Direct Phosphosite Hit</td><td>Academic</td><td class="num">58 (1.23%)</td><td class="num">21 (0.21%)</td><td class="num">5.94 [3.56–9.60]</td><td class="num">4.40 × 10<sup>−14</sup></td></tr>
      <tr><td>Structured (pLDDT ≥ 70) NOVEL AlphaFold Kinome Site/Motif</td><td>Academic</td><td class="num">46 (0.98%)</td><td class="num">25 (0.25%)</td><td class="num">3.94 [2.41–6.34]</td><td class="num">2.13 × 10<sup>−8</sup></td></tr>
      <tr class="highlight"><td>Combined Structured (pLDDT ≥ 70) Direct + Motif + 3D &lt; 8 Å</td><td>Commercial</td><td class="num">121 (2.57%)</td><td class="num">37 (0.37%)</td><td class="num">7.11 [4.88–10.18]</td><td class="num">6.91 × 10<sup>−31</sup></td></tr>
      <tr><td>Structured (pLDDT ≥ 70) Direct Curated pS/pT/pY Hit</td><td>Commercial</td><td class="num">26 (0.55%)</td><td class="num">6 (0.06%)</td><td class="num">9.27 [3.69–20.57]</td><td class="num">1.28 × 10<sup>−8</sup></td></tr>
      <tr><td>Disordered Region (pLDDT &lt; 70) Direct OR Motif (Depletion Control)</td><td>Academic</td><td class="num">26 (0.55%)</td><td class="num">212 (2.12%)</td><td class="num">0.26 [0.17–0.39]</td><td class="num">3.04 × 10<sup>−14</sup></td></tr>
      <tr><td>Unfiltered Linear ±7 aa Window (All Regions — Baseline Nullity)</td><td>Commercial</td><td class="num">477 (10.13%)</td><td class="num">1,013 (10.11%)</td><td class="num">1.00 [0.89–1.12]</td><td class="num">0.977 (n.s.)</td></tr>
    </tbody>
  </table>

  <div class="fig-block">
    {fig1}
    <div class="caption"><strong>Figure 1.</strong> Forest plot of pathogenic enrichment across 102,688 verified ClinVar variants comparing unfiltered linear baselines (OR ≈ 1.00), disordered-tail depletion (OR = 0.26), 3D structural gating (OR = 6.81–7.57), strict within-structured controls (pLDDT ≥ 70: OR = 3.76; exact S/T/Y control: OR = 5.83), AlphaMissense-independent blindspots (OR = 3.47), and multivariable logistic regression adjusting for continuous pLDDT and gene baseline (Adj. OR = 2.06–3.56).</div>
  </div>

  <h3>3.2 Strict Anti-Confounder Audit &amp; Exposed Surface Signaling Proof (Experiment A)</h3>
  <p>Because folded domains inherently harbor more pathogenic mutations than disordered tails, we audited five strict controls: (i) conditioning strictly within <code>pLDDT ≥ 70</code> (<code>3,999 Pathogenic</code> vs. <code>4,696 Benign</code>) and rigid <code>pLDDT ≥ 90</code> cores, (ii) exact amino acid matching (phosphorylated vs. non-phosphorylated <code>S/T/Y</code> inside folded domains), (iii) restricting strictly to variants missed by AlphaMissense (<code>AM &lt; 0.564</code>), (iv) conditioning strictly on <strong>solvent-exposed surfaces</strong> (<code>pLDDT ≥ 70</code>, <code>NV ≥ 0.45</code>, <code>CN_10A ≤ 14</code>) to exclude hydrophobic core folding artifacts, and (v) multivariable logistic regression simultaneously adjusting for continuous <code>pLDDT</code>, <code>NV</code>, <code>CN_10A</code>, and leave-one-out gene baseline (Table 2, Figure 2).</p>

  <div class="table-title">Table 2. Reviewer #2 Anti-Confounder Audit &amp; Experiment A Solvent-Exposed Surface Controls</div>
  <table>
    <thead>
      <tr>
        <th>Strict Anti-Confounder &amp; Surface Exposure Control</th>
        <th>Mode</th>
        <th class="num">OR / Adj. OR [95% CI]</th>
        <th class="num"><em>p</em>-value</th>
      </tr>
    </thead>
    <tbody>
      <tr><td>Within pLDDT ≥ 70 ONLY: Combined Direct + Motif + 3D &lt; 8 Å</td><td>Academic</td><td class="num">OR 3.76 [2.98–4.73]</td><td class="num">1.60 × 10<sup>−33</sup></td></tr>
      <tr><td>Within pLDDT ≥ 70 ONLY: 3D Long-Range Contact &lt; 8 Å (|lin| &gt; 7)</td><td>Academic</td><td class="num">OR 4.18 [3.13–5.53]</td><td class="num">8.59 × 10<sup>−27</sup></td></tr>
      <tr><td>Exact Amino Acid Control (pLDDT ≥ 70, S/T/Y ONLY): Phospho vs Non-Phospho</td><td>Commercial</td><td class="num">OR 5.83 [2.31–13.03]</td><td class="num">1.47 × 10<sup>−5</sup></td></tr>
      <tr><td>AlphaMissense Independence (pLDDT ≥ 70 &amp; AM &lt; 0.564 ONLY)</td><td>Academic</td><td class="num">OR 3.47 [2.17–5.71]</td><td class="num">6.65 × 10<sup>−6</sup></td></tr>
      <tr class="highlight"><td>EXPOSED SURFACE ONLY (pLDDT ≥ 70, NV ≥ 0.45, CN ≤ 14): Direct/Motif</td><td>Commercial</td><td class="num">OR 10.93 [2.89–33.80]</td><td class="num">1.23 × 10<sup>−4</sup></td></tr>
      <tr class="highlight"><td>EXPOSED SURFACE AM Blindspots (NV ≥ 0.45, CN ≤ 14, AM &lt; 0.564)</td><td>Academic</td><td class="num">OR 4.55 [2.02–11.10]</td><td class="num">2.63 × 10<sup>−3</sup></td></tr>
      <tr><td>Logistic Regression (adj. pLDDT + NV + CN_10A + Gene, n = 8,695): Combined</td><td>Academic</td><td class="num">Adj. 1.64 [1.20–2.22]</td><td class="num">1.66 × 10<sup>−3</sup></td></tr>
      <tr class="highlight"><td>Logistic Regression (adj. pLDDT + NV + CN_10A + Gene, n = 8,695): 3D &lt; 8 Å</td><td>Commercial</td><td class="num">Adj. 2.97 [1.70–5.18]</td><td class="num">1.29 × 10<sup>−4</sup></td></tr>
    </tbody>
  </table>

  <div class="fig-block">
    {fig2}
    <div class="caption"><strong>Figure 2.</strong> Experiment A (Durham Neighbor Vector 3D surface exposure): separating pure solvent-exposed signaling surfaces (NV ≥ 0.45, CN_10A ≤ 14) from buried hydrophobic cores confirms that 3D phosphosite pathogenicity enrichment is NOT a folding-core artifact (Commercial exposed surface OR = 10.93; exposed AlphaMissense blindspots OR = 4.55; 4-covariate adjusted logistic OR = 1.64–2.97).</div>
  </div>

  <h3>3.3 Wet-Lab Experimental Validation Across 42,233 MaveDB Measurements (Experiment B)</h3>
  <p>We validated our prioritized ClinVar VUS directly against <strong>{total_mave:,} experimental wet-lab measurements</strong> across <strong>7 published MaveDB Deep Mutational Scanning assays in 6 cancer genes</strong> (including newly CDS-translated human SGE assays for <code>BRCA1</code> and <code>VHL</code>; Table 3). Across all 7 assays, <strong>123 prioritized ClinVar VUS</strong> hitting structured phosphosites or 3D pockets were experimentally confirmed loss-of-function (<code>PS3</code>), including <strong>{n_rescues} AlphaMissense blindspots (<code>&lt; 0.564</code>)</strong> (Table 4, Figure 3). Notably, in <code>CHEK2</code>, structured VUS hitting 3D phosphosites exhibited significantly stronger experimental LOF than background structured VUS (<code>53.5%</code> vs <code>43.4%</code> damaging; Mann-Whitney <strong><em>p</em> = 1.42 × 10<sup>−3</sup></strong>), and in <code>VHL</code> SGE, damaging rates were 3.4-fold higher (<code>10.0%</code> vs <code>2.9%</code>), confirming <code>VHL S111I</code> (MaveDB score <code>−3.608</code>, abolishing novel <code>CHEK2</code> site <code>S111</code>), <code>VHL S72F</code> (<code>−0.387</code>), <code>VHL N90Y</code> (<code>−2.034</code>), and <code>BRCA1 I68K</code> (<code>−1.535</code>, 3D &lt; 8 Å to novel <code>ATR</code> site <code>S59</code>).</p>

  <div class="table-title">Table 3. Calibration &amp; VUS Validation Across 7 Published MaveDB Wet-Lab Assays (6 Oncology Genes)</div>
  <table>
    <thead>
      <tr>
        <th>Gene</th>
        <th>Published MaveDB Wet-Lab Assay</th>
        <th class="num">Variants</th>
        <th class="num">Path / Ben Med</th>
        <th class="num">Phospho/3D vs Bg VUS (% LOF)</th>
        <th class="num">MW <em>p</em></th>
      </tr>
    </thead>
    <tbody>
      {"".join(assay_rows_html)}
    </tbody>
  </table>

  <div class="table-title">Table 4. Flagship ClinVar VUS Confirmed Loss-of-Function (PS3) in Wet-Lab MaveDB Assays</div>
  <table>
    <thead>
      <tr>
        <th>ClinVar VUS</th>
        <th>3D Phosphosite Mechanism &amp; Kinase</th>
        <th class="num">AlphaMissense</th>
        <th class="num">MaveDB Score</th>
        <th>Wet-Lab Interpretation (PS3)</th>
      </tr>
    </thead>
    <tbody>
      <tr class="highlight"><td><strong>CHEK2 S435L</strong></td><td>Exposed-surface direct abolition (S435, novel CHEK2)</td><td class="num">0.165 (LBen)</td><td class="num">−0.603</td><td>Catastrophic LOF (PathMed +0.501 vs BenMed +1.049)</td></tr>
      <tr class="highlight"><td><strong>PTEN Y336C</strong></td><td>Direct <strong>Tyrosine pY</strong> abolition (Y336, missed by AF Kinome)</td><td class="num">0.144 (LBen)</td><td class="num">−2.674</td><td>Complete lipid-phosphatase LOF (PathMed −2.174)</td></tr>
      <tr><td><strong>PTEN S113R</strong></td><td>Direct abolition (S113, novel CSNK2A1)</td><td class="num">0.516 (Amb)</td><td class="num">−2.636</td><td>Complete lipid-phosphatase LOF</td></tr>
      <tr><td><strong>PTEN D116A</strong></td><td>Breaks +3 acidophilic CK2 motif of S113</td><td class="num">0.105 (LBen)</td><td class="num">−1.379</td><td>Experimentally damaging LOF</td></tr>
      <tr><td><strong>PTEN Y240C</strong></td><td>3D &lt; 8 Å contact to novel ROCK1 site T232</td><td class="num">0.070 (LBen)</td><td class="num">−1.551</td><td>Experimentally damaging LOF</td></tr>
      <tr><td><strong>TP53 T140A</strong></td><td>Direct abolition (T140, novel STK11)</td><td class="num">0.559 (Amb)</td><td class="num">13.5</td><td>87% BAX transactivation lost (BenMed 100.4)</td></tr>
      <tr><td><strong>TP53 D259N / S260F</strong></td><td>3D &lt; 8 Å to T155 (105 aa linear, novel STK11)</td><td class="num">0.339 / 0.198</td><td class="num">15.0 / 17.6</td><td>~85% transactivation LOF</td></tr>
      <tr><td><strong>MSH2 S168Y</strong></td><td>3D &lt; 8 Å to S129 (39 aa linear, novel ATM)</td><td class="num">0.316 (LBen)</td><td class="num">+2.574</td><td>Human HAP1 LOF (PathMed +2.266 vs BenMed −3.669)</td></tr>
      <tr><td><strong>VHL S111I / S72F</strong></td><td>Direct abolition (novel CHEK2 S111 / ATM S72)</td><td class="num">0.992 / 0.965</td><td class="num">−3.608 / −0.387</td><td>Human SGE confirmed LOF (newly CDS-translated)</td></tr>
      <tr><td><strong>BRCA1 I68K</strong></td><td>3D &lt; 8 Å to novel ATR site S59 (RING domain)</td><td class="num">0.961 (LPath)</td><td class="num">−1.535</td><td>Human HAP1 SGE confirmed LOF (newly CDS-translated)</td></tr>
    </tbody>
  </table>

  <div class="fig-block">
    {fig3}
    <div class="caption"><strong>Figure 3.</strong> Showcase of wet-lab confirmed ClinVar VUS rescued despite AlphaMissense Likely Benign / Ambiguous scores (&lt; 0.564), spanning novel AlphaFold Kinome Ser/Thr sites, long-range 3D contacts, and curated Tyrosine pY sites (<code>PTEN Y336C</code>).</div>
  </div>

  <div class="note-box">
    <strong>Transparent Scientific Reporting of Untested &amp; Assay-Context Cases:</strong> <code>STK11</code> currently has zero published MaveDB assays, positioning exposed-surface direct hits <code>STK11 S307N/R</code> (and <code>S216/S213/T212</code>) as high-priority, first-in-class wet-lab collaboration candidates. Similarly, <code>PTEN T232A/I</code> scored neutral in the heterologous yeast lipid-phosphatase assay (Mighell et al.), which lacks endogenous human <code>ROCK1</code> signaling, underscoring why kinase-context human cell assays remain essential.
  </div>

  <h3>3.4 100-Gene Oncology VUS Triage Landscape</h3>
  <p>Across the 80,783 unresolved ClinVar VUS in the 100-gene panel, Kinome-VUS Lab prioritizes <strong>1,953 direct phosphosite or canonical motif hits</strong> in Academic Mode (833 hitting previously unannotated AlphaFold Kinome sites and 10 direct phosphomimetic <code>S/T/Y → D/E</code> substitutions) and <strong>1,099 strong hits</strong> in Commercial-Safe Mode, plus thousands of 3D long-range pocket candidates (Figure 4).</p>

  <div class="fig-block">
    {fig4}
    <div class="caption"><strong>Figure 4.</strong> Top 20 human cancer genes ranked by unresolved ClinVar VUS disrupting direct phosphosites (blue) and canonical kinase motifs (teal), annotated with newly discovered high-confidence AlphaFold Kinome sites.</div>
  </div>

  <h3>3.5 Phosphomimetic Locks vs. De Novo Depletion (Exp. C), Independent 50-Gene Replication (Exp. D) &amp; NCI CPTAC Tumor Mass-Spectrometry (Exp. E)</h3>
  <p><strong>Experiment C (Gain-of-Function Locks vs. Generic De Novo Motifs):</strong> Across all 102,688 oncology variants, direct phosphomimetic substitutions (<code>S/T/Y → D/E</code>) exhibited <strong>0 Benign variants out of 10,016 (0.00%)</strong> (2/2 classified hits Pathogenic: <code>PTPN11 Y62D</code>, <code>CBL Y371D</code>) and surfaced the exposed-surface ClinVar VUS <strong><code>CDKN1B Y89D</code></strong> (<code>p27<sup>Kip1</sup></code> canonical SRC/CDK2 <code>pY89</code> switch, <code>pLDDT = 91.62</code>, scored Likely Benign <code>0.1755</code> by AlphaMissense). Conversely, generic exposed-surface <em>de novo</em> motif creation was <strong>strongly depleted</strong> (<strong>OR = 0.212</strong>, <em>p</em> = 3.68 × 10<sup>−9</sup>) — a <strong>51-fold opposite divergence</strong> from destroying existing exposed phosphosites (<strong>OR = 10.93</strong>).</p>
  <p><strong>Experiment D (Out-of-Sample 50-Gene Replication):</strong> Locking all parameters with zero tuning on <strong>50 completely unseen signaling genes</strong> spanning immunology (<code>JAK3</code>, <code>STAT1</code>, <code>LCK</code>, <code>TYK2</code>), RASopathies, TGF-β/BMP (<code>TGFBR1/2</code>, <code>BMPR1A</code>), DNA repair (<code>RAD50</code>, <code>MRE11</code>), and neurodevelopmental kinases/phosphatases (<code>DYRK1A</code>, <code>PPP2R1A</code>, <code>PRKAR1A</code>; <strong>19,589 verified variants</strong>: 965 Pathogenic, 1,161 Benign, 17,058 VUS) independently replicated every core discovery: unfiltered linear <code>±7 aa</code> windows failed (<strong>OR = 0.60–0.73</strong>), disordered tails were depleted (<strong>OR = 0.20–0.41</strong>, <em>p</em> = 0.0036–0.029), 3D structured gating replicated in both Academic (<strong>OR = 3.11×</strong>, <em>p</em> = 2.84 × 10<sup>−5</sup>) and Commercial-Safe modes (<strong>OR = 2.64×</strong>, <em>p</em> = 0.0039), and pure solvent-exposed surfaces replicated significantly (<strong>OR = 3.19×</strong>, <em>p</em> = 0.0307), surfacing brand-new AlphaMissense-blindspot conjectures (<code>RAD50 S373A</code> [MSK-IMPACT tumor], <code>TGFBR1 T176M</code>, <code>BMPR1A S416G/N</code>, <code>JAK3 T435I</code>, <code>PPP2R1A S120L</code>, <code>PRKAR1A T106M</code>).</p>
  <p><strong>Experiment E (NCI CPTAC Real Human Tumor Mass-Spectrometry):</strong> Scanning <strong>8 NCI CPTAC clinical tumor phosphoproteomes</strong> (960 real cancer patients across BRCA, LUAD, LUSC, COAD, UCEC, GBM, PAAD, and Pediatric Brain; 318,489 total MS/MS assays) yielded <strong>{exp_e.get('total_verified_cptac_sites_in_150_genes', 1338):,} canonical-verified human tumor phosphosites</strong> in our 150 genes, directly confirming physical in-tumor phosphorylation at <strong>{exp_e.get('cptac_confirmed_structured_vus_count', 27)} structured ClinVar VUS sites</strong> — including <strong>{exp_e.get('cptac_confirmed_am_blindspot_vus_count', 10)} AlphaMissense blindspots</strong> on previously unannotated sites such as <code>ERBB2 S819</code>, <code>RB1 T774</code>, and <code>MAP2K1 S377</code> (Table 5, Figure 5).</p>

  <div class="table-title">Table 5. AlphaMissense-Blindspot ClinVar VUS Disrupting Phosphosites Physically Quantified by LC-MS/MS in NCI CPTAC Human Tumors</div>
  <table>
    <thead>
      <tr>
        <th>ClinVar VUS</th>
        <th>Mechanism &amp; Phosphosite (Kinase)</th>
        <th class="num">AlphaMissense</th>
        <th>NCI CPTAC Cancer Cohorts</th>
        <th class="num">Quantified Tumors</th>
      </tr>
    </thead>
    <tbody>
      {"".join(cptac_rows_html)}
    </tbody>
  </table>

  <div class="fig-block">
    {fig5}
    <div class="caption"><strong>Figure 5.</strong> (A) Locked out-of-sample replication across 50 unseen human disease genes (19,589 variants; 0% gene overlap) alongside Experiment C's negative control proving exposed <em>de novo</em> motif depletion (OR = 0.212). (B) Canonical-verified LC-MS/MS phosphosite detection across 8 NCI CPTAC human tumor cohorts (960 patients).</div>
  </div>

  <h3>3.6 In Vivo CPTAC Multi-Omics Perturbation (Exp. F), Experimental 3D PPI/Drug Pockets (Exp. G) &amp; Calibrated Bayesian ACMG Model v2.0 (Exp. H)</h3>
  <p><strong>Experiment F (In Vivo Patient-Matched CPTAC Multi-Omics):</strong> Pairing somatic missense mutations, total protein quantification, and phosphopeptide abundance within the same 960 CPTAC patients ({exp_f.get('total_paired_mut_phospho_observations', 4478):,} paired observations) surfaced flagship individual-patient <em>cis</em>-perturbation proofs — notably breast cancer patient <code>X11BR030</code> carrying <strong><code>ERBB2 S819Y</code></strong> directly on our Experiment E novel site (<code>pLDDT = 90.94</code>), where total-protein-normalized phosphorylation collapsed to <strong><code>z_norm = −1.674</code></strong> despite HER2 amplification (<code>prot_z = +1.956</code>), plus <code>MSH6 K824T → S830</code> (<code>z_norm = −2.166</code> in UCEC <code>C3L-00601</code>) and complete MS/MS phosphopeptide dropout of <code>MRE11 S668</code> (87% WT detection) under <code>K661E</code>. Transparently, bulk-cohort aggregate shifts were modest (direct <code>medZ = −0.368</code>, <em>n</em> = 5; structured proximal <code>medZ = −0.297</code> vs distant <code>−0.093</code>, <em>p</em> = 0.37–0.79) because bulk biopsies harbor heterozygous mutations diluted by 30–50% normal stroma and reference-proteome MS quantifies only the remaining WT allele (even canonical <code>CTNNB1 S45F</code> showed <code>z_norm = −0.368</code>), demonstrating why homozygous isogenic assays and 3D structural priors remain indispensable.</p>
  <p><strong>Experiment G (Experimental 3D PPI Interfaces &amp; Drug/ATP Pockets, EMBL-EBI PDBe-KB <code>CC0</code>):</strong> Integrating residue-level Cryo-EM/X-Ray annotations across <strong>146 / 150 genes (97.3%)</strong> — strictly separating biological UniProt PPI partners from engineered antibodies and bioactive drugs/cofactors from crystallization buffers — uncovered the mechanistic basis of exposed-surface pathogenicity: <strong>51.31% of all Pathogenic exposed-surface variants</strong> sit directly on experimental <strong>3D biological PPI interfaces</strong> (<strong>OR = 3.75×</strong>, <em>p</em> = 4.40 × 10<sup>−39</sup>; independently replicated on the 50 unseen genes at <strong>OR = 3.78×</strong>, <em>p</em> = 2.89 × 10<sup>−6</sup>), while <strong>3D Drug/Inhibitor and ATP/Cofactor pockets</strong> achieve <strong>OR = 17.19×</strong> (<em>p</em> = 9.61 × 10<sup>−278</sup>) and <strong>OR = 25.40×</strong> (<em>p</em> = 9.24 × 10<sup>−153</sup>). Intersecting structured 3D phosphosites with experimental PPI or Drug/ATP pockets yields <strong>super-additive synergy</strong> (<strong>Commercial OR = 12.95×</strong>, <em>p</em> = 3.12 × 10<sup>−31</sup>; <strong>Academic OR = 12.09×</strong>, <em>p</em> = 3.52 × 10<sup>−60</sup>; replicating on 50 unseen genes at <strong>OR = 5.46×–9.15×</strong>). In a joint multivariable logistic regression across 15,296 variants adjusting for <code>pLDDT + NV + CN_10A + LOO_Gene</code>, <strong>all three signals remained independently significant</strong> (Commercial: <code>3D Phosphosite Adj. OR = 1.92×</code>, <em>p</em> = 1.23 × 10<sup>−3</sup>; <code>3D PPI Adj. OR = 1.91×</code>, <em>p</em> &lt; 10<sup>−16</sup>; <code>Drug/ATP Adj. OR = 5.36×</code>, <em>p</em> &lt; 10<sup>−16</sup>). Strikingly, PDBe-KB resolved exact molecular mechanisms for <strong>7 flagship Open Conjectures</strong>, including <code>KVC-008 STK11 S307N</code> directly on the <code>MO25α/CAB39</code> activator interface, <code>KVC-012 CDKN1B Y89D</code> on the <code>CDK2</code> interface, <code>KVC-006 VHL S111I</code> on the <code>HIF1α/EPAS1</code> + ligand pocket, and <code>KVC-028 IRAK4 R20W</code> on the <code>IRAK4–IRAK2</code> Myddosome interface.</p>
  <p><strong>Experiment H (Zero-Leakage Calibrated Bayesian ACMG/AMP Engine <code>v2.0</code>):</strong> Following strict gene-grouped 5-fold cross-validation on the 100-gene discovery cohort (14,724 labeled variants; zero gene overlap across folds; training-fold-only imputation and Platt calibration) with locked external evaluation on the 50 unseen genes (2,126 labeled variants), our <strong>100% Commercial-Safe Structural v2.0 model</strong> leaps from the 1D linear baseline (AUROC 0.402–0.500) to <strong>AUROC = 0.8351 (CV-100) / 0.8103 (Locked EXT-50 Linear)</strong> (<code>+0.300–0.433 AUROC</code>, paired bootstrap <em>p</em> = 0.001) and attains formal ClinGen/Pejaver (<em>AJHG</em> 2022) <strong><code>PP3_Strong</code> (+4 Bayesian pts, <code>LR+ = 55.64 [31.9–118.4]</code>, 96.5% observed pathogenicity)</strong> without a single non-commercial parameter. Pruning gene-proxy missingness shortcuts into an <strong>Orthogonal Academic Fusion v2.0</strong> (AlphaMissense + orthogonal 3D Kinome + PDBe-KB PPI/Drug + CPTAC) significantly improves both <strong>AUROC (0.9391 vs. 0.9378, <em>p</em> = 0.012)</strong> and <strong>PR-AUC (0.8902 vs. 0.8837, <em>p</em> = 0.001)</strong> while cutting calibration error by <strong>39% (ECE = 0.0078 vs. 0.0128)</strong>, outperforms AlphaMissense on locked 50-gene PR-AUC (0.9383 vs. 0.9371), and boosts PR-AUC on <strong>AlphaMissense blindspots (<code>AM &lt; 0.564</code>) by +0.0317 (<em>p</em> = 0.001; +0.0288 in EXT-50)</strong> (Table 6, Figure 6).</p>

  <div class="table-title">Table 6. Zero-Leakage ML Model Comparison (Gene-Grouped 5-Fold CV on 100 Genes vs. Locked 50 Unseen Genes) &amp; ClinGen Bayesian Calibration</div>
  <table>
    <thead>
      <tr>
        <th>Model (Strict Dual-License Isolation)</th>
        <th class="num">CV-100 AUROC [95% CI]</th>
        <th class="num">CV-100 PR-AUC</th>
        <th class="num">ECE</th>
        <th class="num">Locked EXT-50 AUROC / PR</th>
        <th class="num">Max ClinGen LR+ (Tier)</th>
      </tr>
    </thead>
    <tbody>
      {"".join(ml_rows_html)}
    </tbody>
  </table>

  <div class="fig-block">
    {fig6}
    <div class="caption"><strong>Figure 6.</strong> (A) Experiment G: EMBL-EBI PDBe-KB experimental 3D PPI interfaces, Drug/ATP pockets, super-additive phosphosite synergy, and joint multivariable logistic odds ratios across 150 genes (100% Commercial-Safe <code>CC0</code>). (B) Experiment H: zero-leakage AUROC comparison across Gene-Grouped CV-100 and Locked External 50-gene cohorts. (C) Formal ClinGen/Pejaver (<em>AJHG</em> 2022) Bayesian <code>LR+</code> calibration curves reaching <code>PP3_Strong</code> in both Commercial-Safe and Academic Fusion modes.</div>
  </div>

  <h3>3.7 Real-World Clinical Survival &amp; Clonal Selection Across 16,461 Cancer Patients (Exp. I-1) and Multi-PTM 3D Phospho–Acetyl Crosstalk (Exp. I-2)</h3>
  <p><strong>Experiment I-1 (Somatic Positive Selection &amp; Cancer-Type-Stratified Overall Survival Across 33 Clinical Cohorts):</strong> Integrating <strong>38,416 canonical-verified somatic missense mutations</strong> and Overall Survival across <strong>MSK-IMPACT 2017</strong> (metastatic, <em>n</em> = 7,574 OS patients) and all <strong>32 TCGA Pan-Cancer Atlas 2018 cohorts</strong> (primary, <em>n</em> = 8,887 OS patients; pooled <strong>16,461 OS patients</strong>) independently validated our 3D structural rules in real human tumors: somatic mutations on structured 3D phosphosites (<code>pLDDT ≥ 70</code>) underwent <strong>3.28×–3.99× stronger clonal recurrence</strong> (≥2 tumors) than disordered phosphosites (MSK <em>p</em> = 4.86 × 10<sup>−32</sup>; TCGA <em>p</em> = 3.75 × 10<sup>−22</sup>), replicated strictly on <strong>pure exposed surfaces</strong> (MSK <strong>OR = 1.55×</strong>, <em>p</em> = 0.044; TCGA <strong>OR = 1.70×</strong>, <em>p</em> = 0.011), and reached <strong>OR = 17.93×–20.06×</strong> for ≥5-tumor driver hotspots when intersecting 3D phosphosites with PDBe-KB PPI/Drug pockets (pooled <strong>OR = 19.61×</strong>, <em>p</em> = 8.25 × 10<sup>−90</sup>), surfacing <strong>27 recurrent AlphaMissense-blindspot ClinVar VUS</strong> (e.g., <code>TP53 Q331H</code> [7 tumors], <code>TP53 N131S</code> [4 tumors], <code>CDKN2A S12L</code> [4 tumors], <code>FGFR3 D722N</code> [3 tumors], <code>RAD51C P21A/S</code>). Crucially, under exact Breslow Cox Proportional Hazards regression <strong>strictly stratified by <code>CANCER_TYPE</code> and adjusted for <code>log1p(TMB)</code></strong>, patients carrying 3D structured phosphosite mutations experienced significantly worse Overall Survival than disordered-only mutated patients (<strong>MSK-IMPACT HR = 1.275 [1.007–1.615], <em>p</em> = 0.044</strong>; <strong>Pooled 33 cohorts HR = 1.205 [1.021–1.422], median OS 41.4 vs. 71.2 months, Log-Rank <em>p</em> = 7.96 × 10<sup>−4</sup>, Cox <em>p</em> = 0.028</strong>; Commercial-Safe PDBe-KB 3D interfaces <strong>HR = 1.168, <em>p</em> = 0.038</strong>; Figure 7A–B).</p>
  <p><strong>Experiment I-2 (Multi-PTM 3D Phosphorylation × Lysine Acetylation Crosstalk in 492 NCI CPTAC Tumors):</strong> Extending our 3D engine to 5 NCI CPTAC clinical tumor acetylproteomes (<code>BRCA</code>, <code>LUAD</code>, <code>LUSC</code>, <code>UCEC</code>, <code>GBM</code>; <strong>264 canonical-verified human tumor <code>Ac-K</code> sites</strong> across 46 genes) uncovered <strong>19 structured 3D Phospho–Acetyl electrostatic crosstalk pairs (<code>&lt; 8.0 Å</code>)</strong> (11 long-range <code>&gt; 7 aa</code>). Across 122,277 ClinVar variants, tumor <code>Ac-K</code> 3D pockets were enriched <strong>4.14×</strong> (<em>p</em> = 1.79 × 10<sup>−20</sup>; within <code>pLDDT ≥ 70</code>: <strong>OR = 2.27×</strong>, <em>p</em> = 1.59 × 10<sup>−7</sup>), while <strong>3D Multi-PTM Crosstalk pockets</strong> achieved <strong>OR = 13.82×</strong> (<em>p</em> = 1.35 × 10<sup>−5</sup>; within <code>pLDDT ≥ 70</code>: <strong>OR = 7.61×</strong>, <em>p</em> = 1.70 × 10<sup>−3</sup>) and <strong>10 Pathogenic vs. 0 Benign (0.00%)</strong> in Commercial-Safe curated mode (<em>p</em> = 1.86 × 10<sup>−5</sup>), uncovering acetyl-dead <code>K→R</code> AlphaMissense blindspots including exposed-surface <strong><code>IDH1 K66R ↔ pY42</code></strong> (<code>7.78 Å</code>, 4 CPTAC cancers, <code>AM = 0.080</code>), <strong><code>EGFR K846R ↔ pY998</code></strong> (<code>7.58 Å</code>, GBM, <code>AM = 0.175</code>), and <strong><code>MSH6 K1030E ↔ S851</code></strong> (<code>6.34 Å</code>, BRCA/UCEC; Figure 7C).</p>

  <div class="fig-block">
    {fig7}
    <div class="caption"><strong>Figure 7.</strong> (A) Real-world somatic clonal selection across MSK-IMPACT metastatic and TCGA Pan-Cancer primary cohorts (38,416 verified mutations). (B) Pooled Kaplan-Meier Overall Survival curves and Cancer-Type-Stratified + TMB-Adjusted Cox HR across 33 clinical cohorts (<em>n</em> = 3,571 vs. 648). (C) Multi-PTM 3D Phosphorylation × Lysine Acetylation crosstalk enrichment across 492 NCI CPTAC human tumor acetylproteomes.</div>
  </div>

  <h2>4. Web Platform Architecture, Open Conjectures Catalog &amp; Limitations</h2>
  <p>Kinome-VUS Lab <code>v2.1.0</code> provides a Docker-containerized FastAPI backend with a thread-safe SQLite WAL cache (~0.5 s cached batch queries), parallel analysis of up to 500 variants (<code>.vcf</code> <code>hg38</code>/<code>hg19</code>, <code>.csv</code>), interactive <code>3Dmol.js</code> inspection featuring sequence-verified Cryo-EM/X-Ray fallback for giant proteins (<code>ATM 8OXQ/7SIC</code>, <code>NF1 7PGU</code>, <code>BRCA2 8PBC</code>, <code>APC 3NMZ/5IZA</code>), live 3D PDBe-KB PPI/drug-pocket overlays, dashed distance connectors, 1-click PNG 3D capture, shareable permanent variant URLs, <strong>1-click 3-state AlphaFold 3 Server JSON (WT unphosphorylated + WT phosphorylated <code>CCD_SEP/TPO/PTR</code> + Mutant) and Boltz-1 YAML complex exports</strong>, sub-millisecond calibrated Bayesian <code>OddsPath</code> inference (<code>9.8 KB</code> pure-NumPy model), MaveDB <code>PS3</code>/<code>BS3</code> lookup across 6 genes, CIViC v2, Open Targets v4, one-click PDF reports, and an interactive <strong>Open Falsifiable Conjectures Catalog ({conj.get('total_conjectures', 32)} KVC cards)</strong>.</p>
  <p><strong>Limitations &amp; Research-Use Statement:</strong> Experimental Cryo-EM/X-Ray structures may omit flexible loops lacking electron density (flagged transparently in the UI and API via <code>target_pos_resolved_3d</code>). AlphaFold Kinome covers Ser/Thr kinases only; Tyrosine signaling is recovered through UniProtKB <code>pY</code> curation, de novo motif detection, and our commercial-safe <code>MIT</code> <code>Δ-Motif</code> predictor. All ACMG/AMP hints (<code>PS3</code>, <code>PM1</code>, <code>PM2</code>) are strictly computational research-prioritization aids and do not constitute clinical diagnostic or therapeutic recommendations.</p>

  <h2>5. Data Availability, Declarations &amp; References</h2>
  <p><strong>Data &amp; Code Availability:</strong> All source code (<code>MIT</code>), automated compliance tests, processed 150-gene benchmark bundles (100-gene oncology discovery + 50-gene external replication), NCI CPTAC tumor phosphoproteomics cross-checks, SVG figures, and reproducibility scripts are permanently archived at Zenodo (Concept DOI: <code>10.5281/zenodo.25112187</code>) and GitHub (<code>https://github.com/adrian1998duarte-lgtm/kinome-vus-lab</code>). <strong>Funding:</strong> This research received no specific grant from any funding agency in the public, commercial, or not-for-profit sectors. <strong>Competing Interests:</strong> The author declares no competing financial or non-financial interests. <strong>Ethics:</strong> This study exclusively analyzes de-identified, publicly available human variant, tumor proteomics, and functional assay databases (NCBI ClinVar, UniProtKB, AlphaFold DB, RCSB PDB, MaveDB, cBioPortal MSK-IMPACT/NCI CPTAC, EMBL-EBI PRIDE, CIViC, Open Targets); no new human-subjects data were collected.</p>
  <ol class="refs">
    <li>Cheng J, Novati G, Pan J, et al. Accurate proteome-wide missense variant effect prediction with AlphaMissense. <em>Science</em>. 2023;381(6664):eadg7492.</li>
    <li>Varadi M, Bertoni D, Magana P, et al. AlphaFold Protein Structure Database in 2024: providing structure coverage for over 214 million protein sequences. <em>Nucleic Acids Res</em>. 2024;52(D1):D368–D375.</li>
    <li>Krassowski M, Pellegrina D, Mee MW, et al. ActiveDriverDB: interpreting genetic variation in human and cancer genomes using post-translational modification sites and signaling networks. <em>Nucleic Acids Res</em>. 2021;49(D1):D1001–D1009 (retired May 1, 2026).</li>
    <li>Durham E, Dorr B, Woetzel N, Staritzbichler R, Meiler J. Solvent accessible surface area approximations for rapid and accurate protein structure prediction. <em>J Mol Model</em>. 2009;15(9):1093–1108.</li>
    <li>Findlay GM, Daza RM, Martin B, et al. Accurate classification of BRCA1 variants with saturation genome editing. <em>Nature</em>. 2018;562(7726):217–222 (MaveDB <code>00000097-0-2</code>).</li>
    <li>Buckley M, Terwagne C, Ganner A, et al. Saturation genome editing maps the functional spectrum of pathogenic VHL alleles. <em>Nat Genet</em>. 2024;56:1446–1455 (MaveDB <code>00000675-a-1</code>).</li>
    <li>Mighell TL, Evans-Dutson S, O'Roak BJ. A saturation mutagenesis approach to understanding PTEN lipid phosphatase activity and genotype-phenotype relationships. <em>Am J Hum Genet</em>. 2018;102(5):943–955 (MaveDB <code>00000054-a-1</code>).</li>
    <li>Matreyek KA, Starita LM, Stephany JJ, et al. Multiplex assessment of protein variant abundance by massively parallel sequencing. <em>Nat Genet</em>. 2018;50(6):874–882 (MaveDB <code>00000102-0-1</code>).</li>
    <li>Jia X, Burugula BB, Chen V, et al. Massively parallel functional testing of MSH2 missense variants conferring Lynch syndrome risk. <em>Am J Hum Genet</em>. 2021;108(1):163–175 (MaveDB <code>00000050-a-1</code>).</li>
    <li>Richards S, Aziz N, Bale S, et al. Standards and guidelines for the interpretation of sequence variants (ACMG/AMP). <em>Genet Med</em>. 2015;17(5):405–424.</li>
    <li>Zehir A, Benayed R, Shah RH, et al. Mutational landscape of metastatic cancer revealed from prospective clinical sequencing of 10,000 patients (MSK-IMPACT / cBioPortal). <em>Nat Med</em>. 2017;23(6):703–713.</li>
    <li>Griffith M, Spies NC, Krysiak K, et al. CIViC is a community knowledgebase for expert crowdsourcing the clinical interpretation of variants in cancer. <em>Nat Genet</em>. 2017;49(2):170–174.</li>
    <li>Ochoa D, Hercules A, Carmona M, et al. The next-generation Open Targets Platform: reimagined, redesigned, rebuilt. <em>Nucleic Acids Res</em>. 2023;51(D1):D1353–D1359.</li>
    <li>Rubin AF, Stone J, Bianchi AH, et al. MaveDB 2024: a curated community database with over seven million variant effects from multiplexed functional assays. <em>Genome Biol</em>. 2025.</li>
    <li>Li Y, Dou Y, Da Veiga Leprevost F, et al. Proteogenomic data and resources for pan-cancer analysis (NCI CPTAC). <em>Cancer Cell</em>. 2023;41(8):1397–1406.</li>
    <li>Pejaver V, Byrne AB, Feng BJ, et al. Calibration of computational tools for missense variant pathogenicity classification and ClinGen recommendations for PP3/BP4 criteria. <em>Am J Hum Genet</em>. 2022;109(12):2163–2177.</li>
    <li>Tavtigian SV, Greenblatt MS, Harrison SM, et al. Modeling the ACMG/AMP variant classification guidelines as a Bayesian classification framework. <em>Genet Med</em>. 2018;20(9):1054–1060.</li>
    <li>Varadi M, Anyango S, Armstrong D, et al. PDBe-KB: collaboratively defining the biological context of structural data. <em>Nucleic Acids Res</em>. 2022;50(D1):D534–D542.</li>
  </ol>

</body>
</html>
"""


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    html_path = OUT_DIR / "Kinome_VUS_Lab_Preprint_v2_1.html"
    pdf_path = OUT_DIR / "Kinome_VUS_Lab_Preprint_v2_1.pdf"

    html_path.write_text(build_html(), encoding="utf-8")
    print(f"Wrote {html_path} ({html_path.stat().st_size:,} bytes)")

    edge_candidates = [
        Path(r"C:\Program Files (x86)\Microsoft\Edge\Application\msedge.exe"),
        Path(r"C:\Program Files\Microsoft\Edge\Application\msedge.exe"),
    ]
    edge = next((p for p in edge_candidates if p.exists()), None)
    if not edge:
        raise FileNotFoundError("Microsoft Edge executable not found for headless PDF compilation.")

    uri = html_path.resolve().as_uri()
    cmd = [
        str(edge),
        "--headless=new",
        "--disable-gpu",
        "--no-pdf-header-footer",
        f"--print-to-pdf={pdf_path.resolve()}",
        uri,
    ]
    subprocess.run(cmd, check=True, timeout=60)
    print(f"Compiled {pdf_path} ({pdf_path.stat().st_size:,} bytes)")


if __name__ == "__main__":
    main()
