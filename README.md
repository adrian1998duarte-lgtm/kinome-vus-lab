# Kinome-VUS Lab v2.0: 3D Structural Proteogenomics, PDBe-KB PPI/Drug Pockets, Calibrated Bayesian ACMG Score & Open Conjectures Platform

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25112187.svg)](https://doi.org/10.5281/zenodo.25112187)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Live App](https://img.shields.io/badge/Live_3D_Platform-Render-10b981.svg)](https://kinome-vus-platform.onrender.com)

**Live Public 3D Platform:** https://kinome-vus-platform.onrender.com

An open-science computational platform and interactive 3D web server built to prioritize **clinically unresolved human cancer variants (ClinVar VUS)** by integrating:
- **3D Structural Gating (`pLDDT ≥ 70`)** + **true 3D Euclidean proximity (`< 8 Å`)** to Ser/Thr/Tyr (`pY`) phosphosites
- **Durham 3D Surface Exposure (`Neighbor Vector NV` & `CN_10A`)** separating pure exposed signaling switches from buried structural cores
- **Sequence-Verified Experimental Cryo-EM / X-Ray 3D Fallback (RCSB PDB / PDBe, `CC0`)** unlocking full-length 3D structures for giant `>2,700 aa` oncology proteins (`ATM`, `NF1`, `APC`, `BRCA2`)
- **Wet-Lab Functional Validation (`MaveDB` DMS, `CC0`)** across **6 flagship oncology genes / 7 assays / 42,233 measurements** (`PTEN`, `TP53`, `MSH2`, `CHEK2`, plus CDS-verified `hgvs_nt` translation for **`BRCA1`** and **`VHL`**) supporting research-only ACMG/AMP `PS3` / `BS3` tags
- **Experimental 3D Protein-Protein Interfaces (PPI) & Drug/ATP Pockets (`EMBL-EBI PDBe-KB`, `CC0 1.0`):** Residue-level experimental Cryo-EM/X-Ray biological PPI partners and bioactive small-molecule ligand/ATP binding pockets across 146/150 genes, highlighted directly in `3Dmol.js` with dashed Å distance connectors.
- **Zero-Leakage Calibrated Bayesian ACMG/AMP Engine (`Kinome-VUS Score v2.0`):** Pure-NumPy `< 0.2 ms` calibrated probability & ClinGen/Pejaver (*AJHG* 2022) Bayesian `OddsPath / LR+` scorer (`PP3_Strong` to `BP4_Moderate`) with strict dual-license isolation (**Commercial-Safe AUROC `0.835` CV / `0.810` External-50, `PP3_Strong LR+ = 55.6×`**; **Academic Orthogonal Fusion AUROC `0.939`, ECE `0.0078`, `+0.032 PR-AUC` on AlphaMissense blindspots**).
- **Open Falsifiable Conjectures Catalog (`GET /api/conjectures` & Tab 5):** **30 structured hypothesis cards (`KVC-001`–`KVC-030`)** pairing 3D surface evidence, PDBe-KB PPI/drug pockets, calibrated Bayesian `LR+`, MSK-IMPACT somatic tumor counts, **NCI CPTAC / EMBL-EBI PRIDE real tumor LC-MS/MS phosphoproteomics**, MaveDB `PS3` status, explicit wet-lab validation protocols, and objective falsification criteria.
- **One-Click Dual-License PDF Reports** (`POST /api/report/pdf`) + **Submission-Ready Academic Preprint PDF v2.0** ([`manuscript/Kinome_VUS_Lab_Preprint_v2_0.pdf`](manuscript/Kinome_VUS_Lab_Preprint_v2_0.pdf), 6 SVG Figures, 6 Tables, Author ORCID `0009-0007-2231-996X`) & Community Launch Kit ([`outreach/LAUNCH_AND_COLLABORATION_KIT.md`](outreach/LAUNCH_AND_COLLABORATION_KIT.md))
- **Real Patient Somatic Tumor Recurrence (`cBioPortal MSK-IMPACT`, 10,945 tumors)** + **Commercial-Safe (`MIT`) Quantitative `Δ-Motif` Predictor** across 8 Ser/Thr & Tyrosine kinase families
- **Live Clinical & Therapeutic Enrichment** (`ClinVar`, `gnomAD AF`, `CIViC v2`, `Open Targets v4`) + parallel batch `.vcf` (`hg38`/`hg19`) / `.csv` analysis up to **500 variants** backed by a thread-safe SQLite WAL cache.

## Key Empirical Discoveries (150 Human Genes · 122,277 Verified ClinVar Missense Variants)

1. **3D Structural Gating Unlocks the Kinome Signal (100-Gene Oncology Discovery Cohort, 102,688 Variants):** Unfiltered linear overlap yields **no enrichment** (`OR = 1.00`, *p* = 0.98 commercial; `OR = 0.97`, *p* = 0.93 novel AlphaFold Kinome) because disordered-tail phosphosites (`pLDDT < 70`) are strongly depleted (`OR = 0.26`, *p* = 3.04 × 10⁻¹⁴). Gating on structured domains (`pLDDT ≥ 70`) + 3D long-range contacts (`< 8 Å`) achieves **OR = 7.57×** (*p* = 1.08 × 10⁻⁵⁴, Academic) and **OR = 7.11×** (*p* = 6.91 × 10⁻³¹, Commercial-Safe).
2. **Survives Strict Reviewer #2 Confounder & Exposed-Surface Controls (Experiment A):** Strictly within structured domains (`pLDDT ≥ 70`: `OR = 3.76`, *p* = 1.60 × 10⁻³³), strictly on **pure exposed protein surfaces** (`pLDDT ≥ 70`, `NV ≥ 0.45`, `CN_10A ≤ 14`: **OR = 10.93×**, *p* = 1.23 × 10⁻⁴ commercial; **OR = 4.55×**, *p* = 2.63 × 10⁻³ among AlphaMissense blindspots), and in multivariable logistic regression adjusting for `pLDDT + NV + CN_10A + Gene` (**Adj. OR = 1.64–2.97×**, *p* = 0.0017 to 2.97 × 10⁻⁵).
3. **Wet-Lab Experimental Confirmation Across 6 Flagship Genes (Experiment B):** Across **42,233 real MaveDB wet-lab measurements** (`PTEN` × 2, `TP53`, `MSH2`, `CHEK2`, **`VHL`**, **`BRCA1`**), Kinome-VUS Lab confirms **123 damaging ClinVar VUS** hitting 3D phosphosites/pockets — including **31 wet-lab confirmed AlphaMissense blindspots (`< 0.564`)** such as `CHEK2 S435L`, `PTEN Y336C`, `PTEN S113R`, `TP53 T140A`, and `MSH2 S168Y`, plus newly unlocked `VHL S111I`/`S72F`/`N90Y` and `BRCA1 I68K` (`CHEK2` VUS Mann-Whitney *p* = 1.42 × 10⁻³).
4. **Phosphomimetic Locks vs. De Novo Motif Depletion (Experiment C):** Direct phosphomimetic substitutions (`S/T/Y → D/E`) show **0 Benign variants out of 10,016 (`0.00%`)** and surface the exposed-surface AlphaMissense-blindspot VUS **`CDKN1B Y89D`** (`p27^Kip1` canonical SRC/CDK2 `pY89` switch, `pLDDT = 91.62`, `AM = 0.1755`). Conversely, generic exposed *de novo* motif creation is **strongly depleted (`OR = 0.212`, *p* = 3.68 × 10⁻⁹)** — a **51-fold opposite divergence** from losing existing exposed phosphosites (`OR = 10.93`).
5. **Independent 50-Gene Out-of-Sample Replication Across Human Disease (Experiment D, 19,589 New Variants, 0 % Overlap):** Spanning immunology (`JAK3`, `STAT1`, `LCK`), RASopathies, TGF-β/BMP (`TGFBR1/2`, `BMPR1A`), DNA repair (`RAD50`, `MRE11`), and neurodevelopmental kinases/phosphatases (`DYRK1A`, `PPP2R1A`, `PRKAR1A`), our locked rules independently replicate disordered-tail depletion (`OR = 0.198–0.414`, *p* = 0.0036–0.029), 3D structured enrichment (**Academic `OR = 3.11×`, *p* = 2.84 × 10⁻⁵; Commercial `OR = 2.64×`, *p* = 0.0039**), and **pure exposed-surface enrichment (`OR = 3.19×`, *p* = 0.0307)**, uncovering brand-new AlphaMissense-blindspot conjectures (`TGFBR1 T176M`, `BMPR1A S416G/N`, `RAD50 S373A` [MSK-IMPACT tumor], `JAK3 T435I`, `PPP2R1A S120L`, `PRKAR1A T106M`).
6. **Real Human Tumor Mass-Spectrometry Confirmation Across 960 NCI CPTAC Patients (Experiments E & F):** Scanning 318,489 LC-MS/MS assays yielded **1,338 canonical-verified human tumor phosphosites** across 150 genes, confirming physical in-tumor phosphorylation at **27 structured ClinVar VUS sites** (including **10 AlphaMissense blindspots** on previously unannotated sites: `ERBB2 S819` in **113 tumors**, `ACVR1 S501` in **84 tumors**, `TYK2 S580` in **52 LUAD**, `RB1 T774` in **51 tumors**, `IRAK4 S23` in **26 GBM**, `MAP2K1 S377` in **16 GBM**). Patient-matched multi-omics (Exp. F) confirmed *in vivo* cis-collapse of normalized `ERBB2 S819` phosphorylation (`z_norm = -1.674` despite `prot_z = +1.96`) in BRCA patient `X11BR030` (`ERBB2 S819Y`), `MSH6 K824T → S830` (`z_norm = -2.166`), and `MRE11 K661E → S668` MS/MS dropout.
7. **Experimental 3D PPI Interfaces & Drug/ATP Pockets Explain Exposed-Surface Pathogenicity (Experiment G, PDBe-KB `CC0`, 146/150 Genes):** **51.31%** of all Pathogenic exposed-surface mutations sit directly on experimental **3D biological PPI interfaces** (**`OR = 3.75×`**, *p* = 4.40 × 10⁻³⁹; replicates on 50 unseen genes at **`OR = 3.78×`**), while **Drug/Inhibitor and ATP/Cofactor pockets** reach **`OR = 17.19×–25.40×`** and **3D Phosphosite ∩ PPI/Drug Synergy** reaches **`OR = 12.95×`** (*p* = 3.12 × 10⁻³¹ Commercial-Safe; jointly independent across `n = 15,296` variants), resolving direct interfaces for `STK11 S307N` (`MO25α/CAB39`), `CDKN1B Y89D` (`CDK2`), `VHL S111I` (`HIF1α/EPAS1`), and `IRAK4 R20W` (`IRAK4–IRAK2`).
8. **Zero-Leakage Calibrated Bayesian ACMG/AMP Engine `v2.0` (Experiment H, ClinGen/Pejaver *AJHG* 2022):** Under Gene-Grouped 5-Fold CV (`100` genes) and Locked External Replication (`50` unseen genes, 0% overlap), **Commercial Structural v2.0** achieves **AUROC `0.8351` (CV) / `0.8103` (EXT-50 Linear)** (+0.30–0.43 over 1D baseline, *p* = 0.001) reaching **`PP3_Strong` (`LR+ = 55.6×`)** with zero non-commercial data; **Academic Orthogonal Fusion v2.0** achieves **AUROC `0.9391` / PR-AUC `0.8902` (*p* = 0.001 vs AlphaMissense)**, cuts calibration error **39% (`ECE = 0.0078`)**, beats AlphaMissense on locked 50-gene PR-AUC (`0.9383`), and boosts PR-AUC on **AlphaMissense blindspots (`AM < 0.564`) by `+0.0317` (*p* = 0.001)**.

Six publication-grade vector SVG figures (`fig1`–`fig6`) are included in [`figures/`](figures/) and viewable directly in Tab 4 of the web app. Full submission-ready preprint in [`manuscript/Kinome_VUS_Lab_Preprint_v2_0.pdf`](manuscript/Kinome_VUS_Lab_Preprint_v2_0.pdf).

## Dual-License Clean Architecture
| Mode | Data Sources | License | Commercial SaaS Use |
| :--- | :--- | :--- | :---: |
| **`commercial`** (`--mode commercial`) | UniProtKB (`pS`/`pT`/`pY`), AlphaFold DB v6 `.pdb`/`pLDDT`, RCSB/PDBe Cryo-EM/X-Ray, `MIT` Δ-Motif, ClinVar, gnomAD AF, MaveDB DMS, cBioPortal MSK-IMPACT, CIViC v2, Open Targets v4, 3Dmol.js | `CC BY 4.0` / `CC0` / `MIT` / `BSD-3` | **Permitted** |
| **`academic`** (`--mode academic`) | Adds AlphaFold Kinome (EMBL-EBI) & AlphaMissense | `CC BY-NC 4.0` | **Non-Commercial Research Only** |

## Quickstart
```powershell
# 1. Run full v1.1 automated unit, compliance, 3D & FastAPI test suite
.\.venv\Scripts\python.exe tests\test_compliance_and_engine.py

# 2. Launch interactive 3D web platform (http://127.0.0.1:8780)
.\iniciar_web.bat

# 3. Regenerate publication SVG figures
.\.venv\Scripts\python.exe scripts\generate_publication_figures.py

# 4. Reproduce 100-gene oncology benchmarks
.\.venv\Scripts\python.exe run_pipeline.py --mode academic --panel 100
.\.venv\Scripts\python.exe run_pipeline.py --mode commercial --panel 100
```
