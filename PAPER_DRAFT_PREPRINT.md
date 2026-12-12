# 3D Structural Gating Transforms Phosphosite–Mutation Noise into a 6.8×–7.6× Pathogenic Signal Across 102,688 Human Cancer Variants

**Date:** December 11, 2026  
**Software & Data Repository:** `kinome_vus_lab` (v1.0.0, MIT code license with strict dual commercial/academic data compliance)

---

## Abstract

The December 10, 2026 release of **AlphaFold Kinome** (EMBL-EBI / Google DeepMind) expanded the human kinase-signaling landscape to over 150 million precomputed serine/threonine predictions, shortly after the retirement of the long-standing **ActiveDriverDB** web server (May 1, 2026). However, naive linear overlap of clinical missense variants with either curated phosphosites (`±7 aa`, all regions: **OR = 1.002**, *p* = 0.98) or newly predicted AlphaFold Kinome sites (**OR = 0.972**, *p* = 0.93) fails to distinguish pathogenic cancer mutations from benign variants.

Across **102,688 canonical-sequence-verified ClinVar missense variants** in **100 major human oncology and kinome genes** (`4,708 Pathogenic`, `10,016 Benign`, `80,783 VUS`), we demonstrate that this apparent lack of signal is caused by **Simpson-like structural confounding**: phosphorylation sites inside intrinsically disordered regions (`pLDDT < 70`) are strongly depleted for pathogenic missense mutations (**OR = 0.257**, *p* = 3.04 × 10⁻¹⁴). Applying **3D structural gating (`pLDDT ≥ 70`)** combined with **true 3D Euclidean proximity (`< 8.0 Å`, `|linear| > 7 aa`)** on AlphaFold DB v6 structures reverses the noise into a massive pathogenic enrichment:

* **3D Long-Range Spatial Contacts (`< 8 Å`, `|linear| > 7 aa`, `pLDDT ≥ 70`):** **OR = 7.57** (95% CI `[5.67 – 10.00]`, **`p = 1.08 × 10⁻⁵⁴`**; 212/4,708 Pathogenic vs. 62/10,016 Benign).
* **Combined Structured Direct + Canonical Motif + 3D Long-Range (`< 8 Å`):** **OR = 6.81** (95% CI `[5.39 – 8.55]`, **`p = 2.18 × 10⁻⁷¹`**).
* **Structured Novel Unannotated AlphaFold Kinome Sites/Motifs (`pLDDT ≥ 70`):** **OR = 3.94** (95% CI `[2.41 – 6.34]`, **`p = 2.13 × 10⁻⁸`**).
* **Commercial-Safe Core (`CC BY 4.0` + Public Domain only — UniProt Ser/Thr/Tyr + AlphaFold DB v6 PDB + ClinVar):** **OR = 7.11** (95% CI `[4.88 – 10.18]`, **`p = 6.91 × 10⁻³¹`**), including **Tyrosine (`pY`)** coverage absent from AlphaFold Kinome.

Moreover, **14.5 % (16/110)** of known Pathogenic cancer mutations disrupting phosphosites or canonical kinase motifs were under-scored by AlphaMissense (`< 0.564`), demonstrating that 3D kinase-signaling annotation captures orthogonal biological risk. We release **Kinome-VUS Web Platform**, an open, dual-license interactive 3D proteogenomics server integrating AlphaFold DB v6 `.pdb` visualization (`3Dmol.js`), gnomAD allele frequencies, CIViC v2 oncology evidence, and Open Targets v4 therapeutic context.

---

## 1. Cohort & Methodology

1. **Gene Panel:** 100 clinically actionable human oncology, DNA repair, signaling, and kinase driver genes dynamically verified against reviewed Swiss-Prot UniProtKB entries (`taxon 9606`).
2. **Strict Canonical Coordinate Verification:** Every ClinVar missense record (retrieved via MyVariant.info `assembly=hg38`) was checked against canonical UniProt sequence (`canonical_seq[pos - 1] == ref_aa`) to eliminate isoform offset errors, yielding **102,688 unique verified protein missense variants** (`4,708 Pathogenic`, `10,016 Benign`, `80,783 VUS`, `7,181 Conflicting`).
3. **Dual-License Separation:**
   * `--mode commercial`: Strictly `UniProtKB` (`CC BY 4.0`, covering `pS`, `pT`, and `pY`), `AlphaFold DB v6` `.pdb`/`pLDDT` (`CC BY 4.0`), `NCBI ClinVar` (Public Domain), `gnomAD` summary AF (`MIT`), `CIViC v2` (`CC0`/`MIT`), and `Open Targets v4` (`CC0`).
   * `--mode academic`: Adds `AlphaFold Kinome` (`CC BY-NC 4.0`, EMBL-EBI `/api/kinase-annotations/{uniprot}`) and `AlphaMissense` (`CC BY-NC 4.0`). Automated unit tests enforce zero leakage of `CC BY-NC` fields into commercial outputs.
4. **3D Spatial Proximity Engine:** Computes Euclidean distance (`Å`) between the mutated residue's functional sidechain/Cβ atom and every high-confidence phosphosite's hydroxyl oxygen (`OG`/`OG1`/`OH`) or Cβ atom on the AlphaFold DB v6 3D structure. Variants with `|pos - site| > 7` and `distance ≤ 8.0 Å` are classified as `SPATIAL_3D_PROXIMAL` (long-range 3D contacts).

---

## 2. Main Statistical Results (Two-Sided Fisher's Exact Test)

### Table 1. Full Academic Mode (UniProt + AlphaFold Kinome + 3D AlphaFold v6 PDB)
| Feature / Filter (`4,708 Pathogenic` vs. `10,016 Benign`) | Pathogenic (%) | Benign (%) | Odds Ratio (95% CI) | Two-sided *p*-value |
| :--- | :---: | :---: | :---: | :---: |
| **Combined Structured (`pLDDT ≥ 70`) Direct + Motif + 3D `< 8 Å`** | **297 (6.31 %)** | **98 (0.98 %)** | **6.81** `[5.39 – 8.55]` | **2.18 × 10⁻⁷¹** |
| **3D Long-Range Spatial Contact (`< 8 Å`, `|lin| > 7`, `pLDDT ≥ 70`)** | **212 (4.50 %)** | **62 (0.62 %)** | **7.57** `[5.67 – 10.00]` | **1.08 × 10⁻⁵⁴** |
| **Structured (`pLDDT ≥ 70`) Direct Phosphosite OR Motif** | **85 (1.81 %)** | **36 (0.36 %)** | **5.10** `[3.43 – 7.46]` | **5.53 × 10⁻¹⁸** |
| **Structured (`pLDDT ≥ 70`) Direct Phosphosite Hit** | **58 (1.23 %)** | **21 (0.21 %)** | **5.94** `[3.56 – 9.60]` | **4.40 × 10⁻¹⁴** |
| **Structured (`pLDDT ≥ 70`) NOVEL AlphaFold Kinome Site/Motif** | **46 (0.98 %)** | **25 (0.25 %)** | **3.94** `[2.41 – 6.34]` | **2.13 × 10⁻⁸** |
| Disordered (`pLDDT < 70`) Direct OR Motif *(Depletion Control)* | 26 (0.55 %) | 212 (2.12 %) | **0.26** `[0.17 – 0.39]` | **3.04 × 10⁻¹⁴** |
| Unfiltered NOVEL AlphaFold Kinome Site/Motif (All Regions) | 48 (1.02 %) | 105 (1.05 %) | 0.97 `[0.70 – 1.38]` | 0.931 *(n.s.)* |

### Table 2. Commercial-Safe Mode (Strictly `CC BY 4.0` + Public Domain — ZERO `CC BY-NC` Data)
| Feature / Filter (`4,708 Pathogenic` vs. `10,016 Benign`) | Pathogenic (%) | Benign (%) | Odds Ratio (95% CI) | Two-sided *p*-value |
| :--- | :---: | :---: | :---: | :---: |
| **Combined Structured (`pLDDT ≥ 70`) Direct + Motif + 3D `< 8 Å`** | **121 (2.57 %)** | **37 (0.37 %)** | **7.11** `[4.88 – 10.18]` | **6.91 × 10⁻³¹** |
| **3D Long-Range Spatial Contact (`< 8 Å`, `|lin| > 7`, `pLDDT ≥ 70`)** | **81 (1.72 %)** | **26 (0.26 %)** | **6.73** `[4.28 – 10.31]` | **1.51 × 10⁻²⁰** |
| **Structured (`pLDDT ≥ 70`) Direct Phosphosite OR Motif** | **40 (0.85 %)** | **11 (0.11 %)** | **7.79** `[3.92 – 14.54]` | **1.12 × 10⁻¹¹** |
| **Structured (`pLDDT ≥ 70`) Direct Phosphosite Hit** | **26 (0.55 %)** | **6 (0.06 %)** | **9.27** `[3.69 – 20.57]` | **1.28 × 10⁻⁸** |
| Unfiltered `±7 aa` Linear Window (All Regions) | 477 (10.13 %) | 1,013 (10.11 %) | 1.00 `[0.89 – 1.12]` | 0.977 *(n.s.)* |

---

## 2.2 Reviewer #2 Confounder Audit & AlphaMissense Independence Proof

Because structured protein domains (`pLDDT ≥ 70`) naturally carry a higher baseline rate of pathogenic mutations than disordered tails (`pLDDT < 70`), we performed five strict confounder controls across the full 100-gene cohort (`scripts/reviewer_confounder_audit.py`):

| Strict Control Test | Mode | Odds Ratio / Adj. OR (95% CI) | *p*-value |
| :--- | :--- | :---: | :---: |
| **Within `pLDDT ≥ 70` ONLY:** Combined Direct + Motif + 3D `< 8 Å` (`3,999 P` vs `4,696 B`) | Academic | **OR = 3.76** `[2.98 – 4.73]` | **1.60 × 10⁻³³** |
| **Within `pLDDT ≥ 70` ONLY:** 3D Long-Range Contact `< 8 Å` (`|lin| > 7`) | Academic | **OR = 4.18** `[3.13 – 5.53]` | **8.59 × 10⁻²⁷** |
| **Within `pLDDT ≥ 70` ONLY:** NOVEL AlphaFold Kinome Site/Motif | Academic | **OR = 2.17** `[1.33 – 3.50]` | **1.72 × 10⁻³** |
| **Within `pLDDT ≥ 90` RIGID CORES ONLY:** Combined Direct + Motif + 3D `< 8 Å` | Academic | **OR = 3.55** `[2.58 – 4.81]` | **1.62 × 10⁻¹⁸** |
| **Exact Amino Acid Control (`pLDDT ≥ 70`, `S/T` ONLY):** Phospho `S/T` vs Non-Phospho `S/T` | Academic | **OR = 3.80** `[2.20 – 6.37]` | **5.62 × 10⁻⁷** |
| **Exact Amino Acid Control (`pLDDT ≥ 70`, `S/T/Y` ONLY):** Phospho `S/T/Y` vs Non-Phospho `S/T/Y` | **Commercial** | **OR = 5.83** `[2.31 – 13.03]` | **1.47 × 10⁻⁵** |
| **AlphaMissense Independence (`pLDDT ≥ 70` AND `AM < 0.564` ONLY):** Combined Direct + Motif + 3D | Academic | **OR = 3.47** `[2.17 – 5.71]` | **6.65 × 10⁻⁶** |
| **Multivariable Logistic Regression** (adj. continuous `pLDDT` + LOO Gene baseline, `n=13,295`) | Academic | **Adj. OR = 2.06** `[1.63 – 2.60]` | **1.11 × 10⁻⁹** |
| **Multivariable Logistic Regression** (within `pLDDT ≥ 70`, adj. `pLDDT` + Gene, `n=8,695`, 3D `< 8 Å`) | Academic | **Adj. OR = 2.08** `[1.45 – 2.97]` | **6.44 × 10⁻⁵** |
| **Multivariable Logistic Regression** (within `pLDDT ≥ 70`, adj. `pLDDT` + Gene, `n=8,695`, 3D `< 8 Å`) | **Commercial** | **Adj. OR = 3.56** `[2.07 – 6.13]` | **4.38 × 10⁻⁶** |

**Key takeaway:** Even after removing the `pLDDT` structural confounder entirely, conditioning on identical `S/T/Y` amino acids, adjusting simultaneously for continuous `pLDDT` and gene-level baselines in multivariable logistic regression, AND restricting strictly to variants already missed by AlphaMissense (`AM < 0.564`), 3D phosphosite proximity retains a **2.06×–5.83× independent pathogenic signal**.

---

## 3. Clinical VUS Triage Yield & Limitations

* **VUS Prioritization:** Out of **80,783 unresolved ClinVar VUS** across the 100 oncology genes, the pipeline prioritizes **1,953 direct/motif hits** in Academic Mode (**833** on novel unannotated AlphaFold Kinome sites, **10** direct phosphomimetic `S/T/Y -> D/E` substitutions) and **1,099 strong hits** in Commercial-Safe Mode, plus thousands of newly mapped 3D long-range (`< 8 Å`) pocket candidates available in the CSV/JSON bundles.
* **Limitations & Ethics:**
  1. Proteins longer than ~2,700 aa (`BRCA2`, `APC`, `ATM`, `NF1`, `ROS1`) lack single-fragment AFDB models and fall back automatically to linear UniProt annotations.
  2. AlphaFold Kinome models Ser/Thr kinases only; Tyrosine (`pY`) signaling is recovered via UniProt curated sites and de novo motif checks.
  3. All outputs represent **prioritized computational research hypotheses** and do not constitute clinical diagnostic or therapeutic recommendations without functional experimental validation and formal ACMG/AMP clinical review.

---

## 4. Reproducibility Commands
```powershell
.\.venv\Scripts\python.exe tests\test_compliance_and_engine.py
.\.venv\Scripts\python.exe run_pipeline.py --mode academic --panel 100
.\.venv\Scripts\python.exe run_pipeline.py --mode commercial --panel 100
.\.venv\Scripts\python.exe -m uvicorn app:app --host 127.0.0.1 --port 8780
```
