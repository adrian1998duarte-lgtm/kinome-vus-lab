# Kinome-VUS Lab v1.2 — Launch & Scientific Collaboration Kit

Everything below is ready to copy-paste (just review your contact email/ORCID before sending).
- **Live 3D Platform:** https://kinome-vus-platform.onrender.com
- **GitHub Repository:** https://github.com/adrian1998duarte-lgtm/kinome-vus-lab
- **Zenodo Concept DOI (always resolves to latest version):** https://doi.org/10.5281/zenodo.25112187
- **Preprint PDF:** `manuscript/Kinome_VUS_Lab_Preprint_v1_2.pdf`

---

## 1. Community Launch Post (BioStars / r/bioinformatics / Neurostars-style Technical Forum)

**Title:**
> [Tool + Benchmark] Kinome-VUS Lab v1.2: Open 3D structural gating + AlphaFold Kinome / Cryo-EM VUS triage (102,688 ClinVar variants, 42,233 MaveDB wet-lab assays, dual commercial/academic license)

**Body:**
Hi everyone,

With **ActiveDriverDB** retired earlier this year and **AlphaFold Kinome** (EMBL-EBI / DeepMind) released on Dec 10, 2026 (>150M Ser/Thr predictions under `CC BY-NC 4.0`), I built an open-science 3D structural proteogenomics platform and benchmarked it across **102,688 canonical-sequence-verified ClinVar missense variants** in 100 oncology genes.

### One surprising empirical result
Naive 1D overlap of cancer missense mutations with phosphosites (`±7 aa`) or novel AlphaFold Kinome sites shows **zero pathogenic enrichment** (`OR = 1.00`, *p* = 0.98; novel Kinome `OR = 0.97`, *p* = 0.93) because intrinsically disordered-tail phosphosites (`pLDDT < 70`) are strongly depleted for pathogenic variants (`OR = 0.26`, *p* = 3.04e-14).

Applying **3D structural gating (`pLDDT ≥ 70`) + true 3D Euclidean contacts (`< 8 Å`, `|linear| > 7 aa`)** flips this noise into a **6.81×–7.57× pathogenic signal** (*p* = 2.18e-71 academic; **OR = 7.11×**, *p* = 6.91e-31 in a strictly commercial-safe `CC BY 4.0 / CC0` core).

To check whether this was just a folding-core artifact, we ran strict anti-confounder controls:
- **Strictly within `pLDDT ≥ 70`:** `OR = 3.76` (*p* = 1.60e-33); exact `S/T/Y` amino acid control `OR = 5.83` (*p* = 1.47e-5).
- **Strictly on solvent-exposed surfaces** (Durham Neighbor Vector `NV ≥ 0.45`, `CN_10A ≤ 14`): **Commercial `OR = 10.93`** (*p* = 1.23e-4); **Exposed AlphaMissense blindspots (`AM < 0.564`) `OR = 4.55`** (*p* = 2.63e-3); 4-covariate logistic regression (`pLDDT + NV + CN_10A + Gene`) **Adj. OR = 1.64–2.97** (*p* = 0.0017 to 2.97e-5).
- **Wet-lab validation across 42,233 MaveDB DMS measurements** (7 assays in `PTEN`, `TP53`, `MSH2`, `CHEK2`, `VHL`, `BRCA1`): **123 confirmed damaging ClinVar VUS**, including **31 AlphaMissense blindspots (`< 0.564`)** such as `CHEK2 S435L`, `PTEN Y336C` (Tyrosine `pY`), `PTEN S113R`, `TP53 T140A`, and `MSH2 S168Y` (`CHEK2` VUS Mann-Whitney *p* = 1.42e-3).

### Try it live (free, no login)
- **Web 3D Server:** https://kinome-vus-platform.onrender.com (supports `.vcf` hg38/hg19, `.csv`, giant >2,700 aa proteins via sequence-verified Cryo-EM/X-Ray PDBe fallback like `ATM`, `NF1`, `BRCA2`, `APC`, cBioPortal MSK-IMPACT somatic tumor counts, MaveDB `PS3`, CIViC v2, Open Targets v4, and 1-click PDF reports)
- **Strict Dual-License Toggle:** Switch between **Commercial-Safe (`CC BY 4.0 / CC0 / MIT`)** and **Academic (`CC BY-NC 4.0`)** modes — automated tests enforce zero `CC BY-NC` leakage in commercial outputs.
- **Code & Reproducibility (MIT):** https://github.com/adrian1998duarte-lgtm/kinome-vus-lab
- **Zenodo Concept DOI:** https://doi.org/10.5281/zenodo.25112187

Feedback, bug reports, and wet-lab collaborators interested in untested exposed-surface candidates (e.g., `STK11 S307N/R`) are very welcome!

---

## 2. LinkedIn / X (Twitter) Announcement

### LinkedIn Post
Following the retirement of ActiveDriverDB and the launch of **AlphaFold Kinome**, we built and benchmarked **Kinome-VUS Lab v1.2** — an open 3D structural proteogenomics platform for triaging unresolved cancer mutations (ClinVar VUS).

What we found across **102,688 verified cancer variants** and **42,233 MaveDB wet-lab assays** (`PTEN`, `TP53`, `MSH2`, `CHEK2`, `VHL`, `BRCA1`):
1. Naive 1D overlap with phosphosites looks like pure noise (`OR = 1.00`) because disordered tails dilute the signal (`OR = 0.26`).
2. Gating on 3D folded structure (`pLDDT ≥ 70`) + long-range 3D contacts (`< 8 Å`) unlocks a **6.8×–7.6× pathogenic signal** — and survives strictly on **solvent-exposed surfaces** (`OR = 10.93` commercial; `OR = 4.55` among AlphaMissense blindspots).
3. **31 ClinVar VUS** missed by AlphaMissense (`< 0.564`) are already **confirmed loss-of-function in wet-lab MaveDB assays** (`CHEK2 S435L`, `PTEN Y336C`, `PTEN S113R`, `TP53 T140A`, `MSH2 S168Y`).
4. Includes automatic Cryo-EM/X-Ray 3D coverage for giant >2,700 aa proteins (`ATM`, `NF1`, `BRCA2`, `APC`), strict **Commercial-Safe vs. Academic** dual-license isolation, cBioPortal MSK-IMPACT somatic counts, and 1-click PDF reports.

- Live 3D Platform: https://kinome-vus-platform.onrender.com
- GitHub (MIT): https://github.com/adrian1998duarte-lgtm/kinome-vus-lab
- Zenodo DOI: https://doi.org/10.5281/zenodo.25112187

#Bioinformatics #PrecisionOncology #AlphaFold #Proteogenomics #StructuralBiology #OpenScience #Genomics

### X / Twitter Thread (3 short posts)
- **1/3:** Naive 1D overlap between cancer mutations and phosphosites (including AlphaFold Kinome) shows ZERO enrichment (OR = 1.00). Why? Disordered tails (`pLDDT < 70`, OR = 0.26) drown the signal. Add 3D structural gating + `< 8 Å` contacts across 102,688 ClinVar variants → **OR = 6.81–7.57** (*p* = 2.2e-71).
- **2/3:** Not a hydrophobic-core artifact: strictly on solvent-exposed surfaces (`NV ≥ 0.45`, `CN ≤ 14`), enrichment hits **OR = 10.93** (commercial-safe `CC BY 4.0`) and **OR = 4.55** among AlphaMissense blindspots (`< 0.564`). Cross-checking **42,233 MaveDB wet-lab assays** (`PTEN`, `TP53`, `MSH2`, `CHEK2`, `VHL`, `BRCA1`) confirms **31 AlphaMissense-blindspot VUS** (`CHEK2 S435L`, `PTEN Y336C`, `TP53 T140A`...).
- **3/3:** Try **Kinome-VUS Lab v1.2** live (free 3D viewer, Cryo-EM fallback for `ATM`/`NF1`/`BRCA2`/`APC`, VCF hg38/hg19, MSK-IMPACT tumors, MaveDB PS3 & 1-click PDF reports): https://kinome-vus-platform.onrender.com | Code: https://github.com/adrian1998duarte-lgtm/kinome-vus-lab | DOI: https://doi.org/10.5281/zenodo.25112187

---

## 3. Direct Scientific Collaboration Emails (Wet-Lab Validation Outreach)

### Email A — STK11 / LKB1 Biology Labs (Untested First-in-Class Surface Candidates)
**Subject:** Untested exposed-surface phosphorylation ClinVar VUS in STK11/LKB1 (`S307N/R`) — 3D proteogenomics preprint & live viewer

Dear Prof. [Last Name],

I am writing to share a concise computational finding on **STK11/LKB1** that may align with your lab's work on LKB1 regulation and cancer signaling.

While benchmarking 3D structural gating of phosphosites across **102,688 ClinVar variants** and **42,233 MaveDB functional assays** (Zenodo DOI `10.5281/zenodo.25112187`; preprint attached), we found that mutations hitting solvent-exposed structured phosphosites remain strongly enriched for pathogenicity even among AlphaMissense blindspots (`AM < 0.564`; `OR = 4.55`, *p* = 2.63e-3) and validated **31 wet-lab-confirmed AlphaMissense-blindspot VUS** in `PTEN`, `TP53`, `MSH2`, and `CHEK2`.

Notably, **STK11 currently has no published DMS assay in MaveDB**, yet our 3D surface filter flags **`STK11 S307N`** and **`STK11 S307R`** (plus neighboring catalytic-domain sites `S216`/`S213`/`T212`) as top exposed-surface direct phosphorylation-abolition ClinVar VUS.

You can inspect `STK11 S307N/R` directly in 3D (with surface exposure `NV`, cBioPortal MSK-IMPACT counts, and Open Targets drugs) via our open server:
https://kinome-vus-platform.onrender.com (Preset: *Superficie Expuesta*).

If your group is testing LKB1 functional variants or AMPK-activation assays, I would be delighted to share the full STK11 ranked VUS table and collaborate on validating these candidates.

Best regards,  
Adrian Duarte  
GitHub: https://github.com/adrian1998duarte-lgtm/kinome-vus-lab  
DOI: https://doi.org/10.5281/zenodo.25112187

---

### Email B — PTEN / PI3K / ROCK1 Signaling Labs (Human-Cell Context Rescue)
**Subject:** Wet-lab confirmed AlphaMissense blindspots in PTEN (`Y336C`, `S113R`, `D116A`) & human ROCK1 hypothesis for `T232A/I`

Dear Prof. [Last Name],

In a recent 3D structural proteogenomics study of **102,688 ClinVar missense variants** (DOI `10.5281/zenodo.25112187`, preprint attached), we cross-referenced structured 3D phosphosites against MaveDB PTEN assays (Mighell lipid phosphatase & Matreyek VAMP-seq).

Four ClinVar VUS missed by AlphaMissense (`< 0.564`) were confirmed complete or strong loss-of-function in MaveDB: **`PTEN Y336C`** (`pY`, `AM = 0.144`, MaveDB `-2.674`), **`PTEN S113R`** (`CSNK2A1`, `-2.636`), **`PTEN D116A`** (`+3` CK2 motif, `AM = 0.105`, `-1.379`), and **`PTEN Y240C`** (3D `< 8 Å` to `T232`, `AM = 0.070`, `-1.551`). Intriguingly, **`PTEN T232A/I`** (predicted novel `ROCK1` site) scored neutral in the yeast-based Mighell assay—which lacks endogenous human `ROCK1`—making `T232A/I` a compelling candidate for a human-cell phosphorylation-dependent signaling assay.

All variants can be inspected interactively in 3D at https://kinome-vus-platform.onrender.com. I would welcome your thoughts or potential collaboration if these PTEN phosphosite VUS intersect with your current experiments.

Best regards,  
Adrian Duarte  
DOI: https://doi.org/10.5281/zenodo.25112187

---

### Email C — BRCA1 / VHL / Clinical Genetics Variant Curation Panels (ClinGen VCEP)
**Subject:** Open 3D phosphosite & CDS-verified MaveDB (`BRCA1`, `VHL`, `PTEN`, `TP53`, `MSH2`, `CHEK2`) VUS triage server (v1.2)

Dear Dr. [Last Name],

I wanted to share an open-source, license-separated web tool we just released (**Kinome-VUS Lab v1.2**, MIT code, DOI `10.5281/zenodo.25112187`, live at https://kinome-vus-platform.onrender.com) designed to help research curation teams inspect missense VUS affecting 3D folded phosphosites and kinase motifs.

In `v1.2`, we integrated CDS-verified `hgvs_nt` → protein translation for published human SGE assays in **`BRCA1`** (Findlay *Nature*, 1,837 missense variants) and **`VHL`** (Buckley *Nat Genet*, 1,035 missense variants) alongside `PTEN`, `TP53`, `MSH2`, and `CHEK2` (42,233 total wet-lab measurements), plus sequence-verified Cryo-EM/X-Ray 3D fallback for giant proteins (`BRCA2`, `ATM`, `NF1`, `APC`) and one-click PDF research reports.

If you or your curation team have feedback on features that would make 3D PTM-site inspection more useful alongside ACMG/AMP curation workflows, I would greatly appreciate hearing from you.

Best regards,  
Adrian Duarte  
https://github.com/adrian1998duarte-lgtm/kinome-vus-lab
