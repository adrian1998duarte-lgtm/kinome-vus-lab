# Kinome-VUS Lab v1.3.1: 3D Structural Proteogenomics, Open Conjectures, NCI CPTAC MS/MS & Precision Oncology Platform

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25112187.svg)](https://doi.org/10.5281/zenodo.25112187)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Live App](https://img.shields.io/badge/Live_3D_Platform-Render-10b981.svg)](https://kinome-vus-platform.onrender.com)

**Live Public 3D Platform:** https://kinome-vus-platform.onrender.com

An open-science computational platform and interactive 3D web server built to prioritize **clinically unresolved human cancer variants (ClinVar VUS)** by integrating:
- **3D Structural Gating (`pLDDT ≥ 70`)** + **true 3D Euclidean proximity (`< 8 Å`)** to Ser/Thr/Tyr (`pY`) phosphosites
- **Durham 3D Surface Exposure (`Neighbor Vector NV` & `CN_10A`)** separating pure exposed signaling switches from buried structural cores
- **Sequence-Verified Experimental Cryo-EM / X-Ray 3D Fallback (RCSB PDB / PDBe, `CC0`)** unlocking full-length 3D structures for giant `>2,700 aa` oncology proteins (`ATM`, `NF1`, `APC`, `BRCA2`)
- **Wet-Lab Functional Validation (`MaveDB` DMS, `CC0`)** across **6 flagship oncology genes / 7 assays / 42,233 measurements** (`PTEN`, `TP53`, `MSH2`, `CHEK2`, plus CDS-verified `hgvs_nt` translation for **`BRCA1`** and **`VHL`**) supporting research-only ACMG/AMP `PS3` / `BS3` tags
- **Open Falsifiable Conjectures Catalog (`GET /api/conjectures` & Tab 5):** **28 structured hypothesis cards (`KVC-001`–`KVC-028`)** pairing 3D surface evidence, MSK-IMPACT somatic tumor counts, **NCI CPTAC / EMBL-EBI PRIDE real tumor LC-MS/MS phosphoproteomics**, MaveDB `PS3` status, explicit wet-lab validation protocols, and objective falsification criteria.
- **One-Click Dual-License PDF Reports** (`POST /api/report/pdf`) + **Submission-Ready Academic Preprint PDF v1.3** ([`manuscript/Kinome_VUS_Lab_Preprint_v1_3.pdf`](manuscript/Kinome_VUS_Lab_Preprint_v1_3.pdf), 5 SVG Figures, Author ORCID `0009-0007-2231-996X`) & Community Launch Kit ([`outreach/LAUNCH_AND_COLLABORATION_KIT.md`](outreach/LAUNCH_AND_COLLABORATION_KIT.md))
- **Real Patient Somatic Tumor Recurrence (`cBioPortal MSK-IMPACT`, 10,945 tumors)** + **Commercial-Safe (`MIT`) Quantitative `Δ-Motif` Predictor** across 8 Ser/Thr & Tyrosine kinase families
- **Live Clinical & Therapeutic Enrichment** (`ClinVar`, `gnomAD AF`, `CIViC v2`, `Open Targets v4`) + parallel batch `.vcf` (`hg38`/`hg19`) / `.csv` analysis up to **500 variants** backed by a thread-safe SQLite WAL cache.

## Key Empirical Discoveries (150 Human Genes · 122,277 Verified ClinVar Missense Variants)

1. **3D Structural Gating Unlocks the Kinome Signal (100-Gene Oncology Discovery Cohort, 102,688 Variants):** Unfiltered linear overlap yields **no enrichment** (`OR = 1.00`, *p* = 0.98 commercial; `OR = 0.97`, *p* = 0.93 novel AlphaFold Kinome) because disordered-tail phosphosites (`pLDDT < 70`) are strongly depleted (`OR = 0.26`, *p* = 3.04 × 10⁻¹⁴). Gating on structured domains (`pLDDT ≥ 70`) + 3D long-range contacts (`< 8 Å`) achieves **OR = 7.57×** (*p* = 1.08 × 10⁻⁵⁴, Academic) and **OR = 7.11×** (*p* = 6.91 × 10⁻³¹, Commercial-Safe).
2. **Survives Strict Reviewer #2 Confounder & Exposed-Surface Controls (Experiment A):** Strictly within structured domains (`pLDDT ≥ 70`: `OR = 3.76`, *p* = 1.60 × 10⁻³³), strictly on **pure exposed protein surfaces** (`pLDDT ≥ 70`, `NV ≥ 0.45`, `CN_10A ≤ 14`: **OR = 10.93×**, *p* = 1.23 × 10⁻⁴ commercial; **OR = 4.55×**, *p* = 2.63 × 10⁻³ among AlphaMissense blindspots), and in multivariable logistic regression adjusting for `pLDDT + NV + CN_10A + Gene` (**Adj. OR = 1.64–2.97×**, *p* = 0.0017 to 2.97 × 10⁻⁵).
3. **Wet-Lab Experimental Confirmation Across 6 Flagship Genes (Experiment B):** Across **42,233 real MaveDB wet-lab measurements** (`PTEN` × 2, `TP53`, `MSH2`, `CHEK2`, **`VHL`**, **`BRCA1`**), Kinome-VUS Lab confirms **123 damaging ClinVar VUS** hitting 3D phosphosites/pockets — including **31 wet-lab confirmed AlphaMissense blindspots (`< 0.564`)** such as `CHEK2 S435L`, `PTEN Y336C`, `PTEN S113R`, `TP53 T140A`, and `MSH2 S168Y`, plus newly unlocked `VHL S111I`/`S72F`/`N90Y` and `BRCA1 I68K` (`CHEK2` VUS Mann-Whitney *p* = 1.42 × 10⁻³).
4. **Phosphomimetic Locks vs. De Novo Motif Depletion (Experiment C):** Direct phosphomimetic substitutions (`S/T/Y → D/E`) show **0 Benign variants out of 10,016 (`0.00%`)** and surface the exposed-surface AlphaMissense-blindspot VUS **`CDKN1B Y89D`** (`p27^Kip1` canonical SRC/CDK2 `pY89` switch, `pLDDT = 91.62`, `AM = 0.1755`). Conversely, generic exposed *de novo* motif creation is **strongly depleted (`OR = 0.212`, *p* = 3.68 × 10⁻⁹)** — a **51-fold opposite divergence** from losing existing exposed phosphosites (`OR = 10.93`).
5. **Independent 50-Gene Out-of-Sample Replication Across Human Disease (Experiment D, 19,589 New Variants, 0 % Overlap):** Spanning immunology (`JAK3`, `STAT1`, `LCK`), RASopathies, TGF-β/BMP (`TGFBR1/2`, `BMPR1A`), DNA repair (`RAD50`, `MRE11`), and neurodevelopmental kinases/phosphatases (`DYRK1A`, `PPP2R1A`, `PRKAR1A`), our locked rules independently replicate disordered-tail depletion (`OR = 0.198–0.414`, *p* = 0.0036–0.029), 3D structured enrichment (**Academic `OR = 3.11×`, *p* = 2.84 × 10⁻⁵; Commercial `OR = 2.64×`, *p* = 0.0039**), and **pure exposed-surface enrichment (`OR = 3.19×`, *p* = 0.0307)**, uncovering brand-new AlphaMissense-blindspot conjectures (`TGFBR1 T176M`, `BMPR1A S416G/N`, `RAD50 S373A` [MSK-IMPACT tumor], `JAK3 T435I`, `PPP2R1A S120L`, `PRKAR1A T106M`).
6. **Real Human Tumor Mass-Spectrometry Confirmation Across 960 NCI CPTAC Patients (Experiment E, 8 Cancer Cohorts + EMBL-EBI PRIDE):** Scanning 318,489 LC-MS/MS phosphoproteomic assays across BRCA, LUAD, LUSC, COAD, UCEC, GBM, PAAD, and Pediatric Brain yielded **1,338 canonical-verified human tumor phosphosites** across our 150 genes and directly confirmed physical in-tumor phosphorylation at **27 structured ClinVar VUS sites** — including **10 AlphaMissense blindspots (`< 0.564`)** on previously unannotated sites (`ERBB2 S819` quantified in **113 tumors**, disrupted by `R816H`/`R816C`/`Q820E`; `ACVR1 S501` in **84 tumors**, `P465S`; `TYK2 S580` in **52 LUAD tumors**, `R992W`; `RB1 T774` in **51 tumors**, `T774A/I`; `IRAK4 S23` in **26 GBM tumors**, `R20W`; `MAP2K1 S377` in **16 GBM tumors**, `S377F`; plus `MAP2K2 S222P` in **452 tumors**, `MRE11 S275F` in **390 tumors**, and `NF2 S315F` in **121 tumors**).

Five publication-grade vector SVG figures (`fig1`–`fig5`) are included in [`figures/`](figures/) and viewable directly in Tab 4 of the web app. Full submission-ready preprint in [`manuscript/Kinome_VUS_Lab_Preprint_v1_3.pdf`](manuscript/Kinome_VUS_Lab_Preprint_v1_3.pdf).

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
