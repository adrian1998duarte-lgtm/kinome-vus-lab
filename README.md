# Kinome-VUS Lab: 3D Structural Proteogenomics & Precision Oncology VUS Platform

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25112188.svg)](https://doi.org/10.5281/zenodo.25112188)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Live App](https://img.shields.io/badge/Live_3D_Platform-Render-10b981.svg)](https://kinome-vus-platform.onrender.com)

**Live Public 3D Platform:** https://kinome-vus-platform.onrender.com

An open-science computational platform and interactive 3D web server built to prioritize **clinically unresolved human cancer variants (ClinVar VUS)** by combining **3D AlphaFold v6 structural gating (`pLDDT ≥ 70`)**, **true 3D Euclidean proximity (`< 8 Å`) to Ser/Thr/Tyr (`pY`) phosphosites**, **canonical & *de novo* kinase motif analysis**, and live **gnomAD + CIViC v2 + Open Targets v4** clinical/drug enrichment.

## Key Empirical Discovery (100 Oncology Genes · 102,688 Verified ClinVar Missense Variants)
* Unfiltered linear overlap with phosphorylation sites yields **no enrichment** (`OR = 1.00`, *p* = 0.98 commercial; `OR = 0.97`, *p* = 0.93 novel AlphaFold Kinome) because disordered-tail phosphosites (`pLDDT < 70`) are strongly depleted for pathogenic mutations (`OR = 0.26`, *p* = 3.04 × 10⁻¹⁴).
* Applying **3D structural gating (`pLDDT ≥ 70`) + long-range 3D contacts (`< 8 Å`)** unlocks a massive pathogenic cancer signal:
  * **Academic Mode (with AlphaFold Kinome, Dec 10, 2026):** **OR = 7.57×** (`p = 1.08 × 10⁻⁵⁴`) for 3D long-range contacts and **OR = 6.81×** (`p = 2.18 × 10⁻⁷¹`) combined.
  * **Commercial-Safe Core (`CC BY 4.0` + Public Domain only):** **OR = 7.11×** (`p = 6.91 × 10⁻³¹`) combined and **OR = 9.27×** (`p = 1.28 × 10⁻⁸`) on direct structured phosphosites.

See full reproducible tables and methodology in [`PAPER_DRAFT_PREPRINT.md`](PAPER_DRAFT_PREPRINT.md).

## Dual-License Clean Architecture
| Mode | Data Sources | License | Commercial SaaS Use |
| :--- | :--- | :--- | :---: |
| **`commercial`** (`--mode commercial`) | UniProtKB (`pS`/`pT`/`pY`), AlphaFold DB v6 `.pdb`/`pLDDT`, ClinVar, gnomAD AF, CIViC v2, Open Targets v4, 3Dmol.js | `CC BY 4.0` / `CC0` / `MIT` / `BSD-3` | **Permitted** |
| **`academic`** (`--mode academic`) | Adds AlphaFold Kinome (EMBL-EBI) & AlphaMissense | `CC BY-NC 4.0` | **Non-Commercial Research Only** |

## Quickstart
```powershell
# 1. Run automated unit & license-compliance tests
.\.venv\Scripts\python.exe tests\test_compliance_and_engine.py

# 2. Launch interactive 3D web platform (http://127.0.0.1:8780)
.\iniciar_web.bat

# 3. Reproduce 100-gene oncology benchmarks
.\.venv\Scripts\python.exe run_pipeline.py --mode academic --panel 100
.\.venv\Scripts\python.exe run_pipeline.py --mode commercial --panel 100
```
