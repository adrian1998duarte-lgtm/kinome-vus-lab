"""Fast, Render-safe PDF Variant Prioritization Report Generator (Kinome-VUS Lab v2.2).

Generates clean, publication/research-grade multi-page PDF summaries from live batch
or single-variant analysis outputs, enforcing strict dual-license isolation:
- commercial mode: strips any CC BY-NC fields (AlphaMissense / novel AF Kinome flags)
- academic mode: includes full AlphaFold Kinome + AlphaMissense blindspot diagnostics
"""

from __future__ import annotations

from datetime import datetime, timezone
from typing import Any

from fpdf import FPDF


def _pdf_safe(text: Any) -> str:
    """Convert Unicode symbols outside Latin-1 safely so core Helvetica PDF fonts never fail."""
    s = str(text if text is not None else "")
    replacements = {
        "\u212b": "A",       # Angstrom
        "\u00c5": "A",       # A-ring
        "\u0394": "Delta",   # Delta
        "\u2265": ">=",
        "\u2264": "<=",
        "\u2192": "->",
        "\u2014": "-",
        "\u2013": "-",
        "\u2022": "*",
        "\u00d7": "x",
        "\u2212": "-",
        "\u2018": "'",
        "\u2019": "'",
        "\u201c": '"',
        "\u201d": '"',
        "\u00b7": "|",
        "\u2026": "...",
    }
    for k, v in replacements.items():
        s = s.replace(k, v)
    return s.encode("latin-1", errors="replace").decode("latin-1")


class _KinomeReportPDF(FPDF):
    def __init__(self, mode: str, sample_label: str) -> None:
        super().__init__(orientation="P", unit="mm", format="A4")
        self.mode = mode
        self.sample_label = sample_label
        self.set_auto_page_break(auto=True, margin=18)
        self.alias_nb_pages()

    def header(self) -> None:
        self.set_fill_color(15, 23, 42)  # slate-900
        self.rect(0, 0, 210, 22, "F")
        self.set_fill_color(16, 185, 129) if self.mode == "commercial" else self.set_fill_color(14, 165, 233)
        self.rect(0, 22, 210, 1.5, "F")

        self.set_xy(12, 4.5)
        self.set_font("Helvetica", "B", 13)
        self.set_text_color(255, 255, 255)
        self.cell(125, 6, "Kinome-VUS Lab v2.2 - 3D Proteogenomics Report", ln=0)

        self.set_font("Helvetica", "B", 8)
        badge = "COMMERCIAL-SAFE (CC BY 4.0 / CC0 / MIT)" if self.mode == "commercial" else "ACADEMIC MODE (INCLUDES CC BY-NC 4.0)"
        self.set_text_color(167, 243, 208) if self.mode == "commercial" else self.set_text_color(125, 211, 252)
        self.cell(61, 6, _pdf_safe(badge), align="R", ln=1)

        self.set_x(12)
        self.set_font("Helvetica", "", 8)
        self.set_text_color(203, 213, 225)
        ts = datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
        self.cell(
            186,
            5,
            _pdf_safe(f"Sample: {self.sample_label}  |  Generated: {ts}  |  DOI: 10.5281/zenodo.25112187"),
            ln=1,
        )
        self.set_y(27)
        self.set_text_color(15, 23, 42)

    def footer(self) -> None:
        self.set_y(-14)
        self.set_draw_color(203, 213, 225)
        self.line(12, self.get_y(), 198, self.get_y())
        self.ln(1.5)
        self.set_font("Helvetica", "I", 7)
        self.set_text_color(100, 116, 139)
        self.cell(
            150,
            4,
            "RESEARCH USE ONLY: Computational prioritization report (not a clinical diagnosis; requires formal ACMG/AMP & wet-lab confirmation).",
            ln=0,
        )
        self.cell(36, 4, f"Page {self.page_no()} / {{nb}}", align="R")


def build_variant_report_pdf(payload: dict[str, Any], sample_label: str = "Live Analysis Batch") -> bytes:
    """Build a crisp multi-page PDF report from `/api/analyze` or `/api/upload` payload."""
    mode = "commercial" if str(payload.get("mode", "")).lower() == "commercial" else "academic"
    results: list[dict[str, Any]] = list(payload.get("results") or [])

    pdf = _KinomeReportPDF(mode=mode, sample_label=sample_label[:48] or "Live Analysis Batch")
    pdf.add_page()

    # License compliance notice box
    pdf.set_fill_color(241, 245, 249)
    pdf.set_draw_color(203, 213, 225)
    notice = (
        "COMMERCIAL-SAFE COMPLIANCE: Strictly built from UniProtKB (CC BY 4.0), AlphaFold DB v6 / RCSB PDB (CC BY 4.0 / CC0), "
        "MIT Delta-Motif, ClinVar, gnomAD, MaveDB (CC0), cBioPortal MSK-IMPACT, CIViC v2 & Open Targets v4. Zero CC BY-NC data."
        if mode == "commercial"
        else "ACADEMIC RESEARCH COMPLIANCE: Includes EMBL-EBI AlphaFold Kinome & AlphaMissense (CC BY-NC 4.0, Non-Commercial Research Only)."
    )
    pdf.set_font("Helvetica", "", 8)
    pdf.set_text_color(30, 41, 59)
    pdf.multi_cell(186, 4.3, _pdf_safe(notice), border=1, fill=True)
    pdf.ln(3)

    # KPI summary strip
    n_total = len(results)
    n_high = sum(1 for r in results if int(r.get("priority_score") or 0) >= 70)
    n_ps3 = sum(1 for r in results if (r.get("mavedb_wetlab") or {}).get("any_damaging"))
    n_msk = sum(1 for r in results if int((r.get("cbioportal_somatic") or {}).get("exact_variant_tumors") or 0) >= 1)

    kpis = [
        ("Variants Analyzed", str(n_total)),
        ("High Priority (>=70)", str(n_high)),
        ("Wet-Lab LOF (PS3)", str(n_ps3)),
        ("MSK-IMPACT Tumors", str(n_msk)),
    ]
    y_kpi = pdf.get_y()
    box_w = 44.5
    gap = 2.66
    for idx, (label, val) in enumerate(kpis):
        x = 12 + idx * (box_w + gap)
        pdf.set_fill_color(248, 250, 252)
        pdf.set_draw_color(203, 213, 225)
        pdf.rect(x, y_kpi, box_w, 14, "DF")
        pdf.set_xy(x + 2, y_kpi + 1.8)
        pdf.set_font("Helvetica", "", 7.5)
        pdf.set_text_color(100, 116, 139)
        pdf.cell(box_w - 4, 4, _pdf_safe(label), ln=0)
        pdf.set_xy(x + 2, y_kpi + 6.2)
        pdf.set_font("Helvetica", "B", 12)
        pdf.set_text_color(15, 23, 42)
        pdf.cell(box_w - 4, 6, _pdf_safe(val), ln=0)

    pdf.set_y(y_kpi + 18)

    # Section 1: Prioritized Summary Table
    pdf.set_font("Helvetica", "B", 10.5)
    pdf.set_text_color(15, 23, 42)
    pdf.cell(186, 6, "1. Prioritized Variant Summary", ln=1)

    headers = [
        ("Gene / Variant", 30),
        ("Score", 13),
        ("Impact / Site", 44),
        ("3D Dist & Zone", 35),
        ("MaveDB (PS3)", 32),
        ("MSK / ClinVar", 32),
    ]
    pdf.set_fill_color(30, 41, 59)
    pdf.set_text_color(255, 255, 255)
    pdf.set_font("Helvetica", "B", 7.5)
    for title, w in headers:
        pdf.cell(w, 6, title, border=1, fill=True)
    pdf.ln()

    pdf.set_font("Helvetica", "", 7.2)
    for row_i, v in enumerate(results[:120]):
        if pdf.get_y() > 266:
            pdf.add_page()
            pdf.set_fill_color(30, 41, 59)
            pdf.set_text_color(255, 255, 255)
            pdf.set_font("Helvetica", "B", 7.5)
            for title, w in headers:
                pdf.cell(w, 6, title, border=1, fill=True)
            pdf.ln()
            pdf.set_font("Helvetica", "", 7.2)

        bg = (248, 250, 252) if row_i % 2 == 1 else (255, 255, 255)
        pdf.set_fill_color(*bg)
        pdf.set_text_color(15, 23, 42)

        gv = f"{v.get('gene', '')} {v.get('variant', '')}"
        sc = str(v.get("priority_score", 0))
        site_txt = (
            f"{v.get('phosphosite_aa', '')}{v.get('phosphosite_pos')}"
            if v.get("phosphosite_pos")
            else ("De novo" if v.get("denovo_phosphosite") else "None")
        )
        imp_short = {
            "DIRECT_PHOSPHO_ABOLITION": "Direct Abolition",
            "DIRECT_PHOSPHOMIMETIC": "Phosphomimetic",
            "DIRECT_PHOSPHO_SWAP": "Phospho Swap",
            "MOTIF_KEY_POSITION": "Key Motif Break",
            "SPATIAL_3D_PROXIMAL": "3D Contact <8A",
            "FLANKING_WINDOW_7AA": "Flanking +/-7aa",
            "NONE": "None",
        }.get(str(v.get("impact_type", "NONE")), str(v.get("impact_type", "NONE"))[:18])
        imp = f"{imp_short} ({site_txt})"
        d3 = f"{v['distance_3d_angstroms']}A" if v.get("distance_3d_angstroms") is not None else "-"
        z_map = {
            "EXPOSED_SURFACE": "SURFACE",
            "BURIED_CORE": "CORE",
            "INTERMEDIATE_SURFACE": "INTERMED",
            "DISORDERED_IDR": "IDR",
        }
        zone = z_map.get(str(v.get("surface_zone", "")), str(v.get("surface_zone", "-"))[:8])
        dist_zone = f"{d3} | {zone}"

        mw = v.get("mavedb_wetlab") or {}
        if mw.get("has_wetlab_data") and mw.get("measurements"):
            hit_m = next((m for m in mw["measurements"] if m.get("damaging")), mw["measurements"][0])
            mave_str = f"{'LOF' if mw.get('any_damaging') else 'Neutral'} ({hit_m.get('score')})"
        else:
            mave_str = "-"

        som = v.get("cbioportal_somatic") or {}
        exact_t = int(som.get("exact_variant_tumors") or 0)
        cv_short = str(v.get("clinvar_significance") or "-")[:16]
        msk_cv = f"MSK:{exact_t} | {cv_short}"

        row_vals = [gv, sc, imp, dist_zone, mave_str, msk_cv]
        for val_s, (_h, w) in zip(row_vals, headers):
            pdf.cell(w, 5.5, _pdf_safe(val_s)[: int(w * 0.95)], border=1, fill=True)
        pdf.ln()

    if len(results) > 120:
        pdf.set_font("Helvetica", "I", 7.5)
        pdf.cell(186, 5, f"Showing top 120 of {len(results)} variants in summary table (export CSV/JSON for full cohort).", ln=1)

    # Section 2: Detailed Evidence Cards (top 40)
    pdf.ln(4)
    pdf.set_font("Helvetica", "B", 10.5)
    pdf.set_text_color(15, 23, 42)
    pdf.cell(186, 6, f"2. Detailed Structural, Wet-Lab & Clinical Evidence (Top {min(40, n_total)} Variants)", ln=1)
    pdf.ln(1)

    for v in results[:40]:
        if pdf.get_y() > 232:
            pdf.add_page()

        # Card header
        pdf.set_fill_color(226, 232, 240)
        pdf.set_text_color(15, 23, 42)
        pdf.set_font("Helvetica", "B", 9)
        hdr = (
            f"{v.get('gene')} {v.get('variant')}  |  Score {v.get('priority_score')}/100  |  "
            f"UniProt {v.get('uniprot')}  |  3D: {v.get('structure_source', 'N/A')} ({v.get('structure_pdb_id') or '-'})"
        )
        pdf.cell(186, 6, _pdf_safe(hdr), border=1, fill=True, ln=1)

        pdf.set_font("Helvetica", "", 7.8)
        pdf.set_text_color(30, 41, 59)

        # Structural & Kinome line (strict commercial isolation!)
        if mode == "commercial":
            am_part = "AlphaMissense: Excluded (Commercial-Safe Mode)"
            kin_txt = v.get("top_kinase") or ("UniProt pY" if v.get("is_tyrosine_site") else "UniProt Curated")
        else:
            am_val = v.get("am_pathogenicity")
            am_part = f"AlphaMissense: {am_val} ({v.get('am_class', '')})" if am_val is not None else "AlphaMissense: N/A"
            kin_txt = v.get("top_kinase") or "UniProt/Kinome"

        lines = [
            f"Mechanism: {v.get('impact_type')} | Site: {v.get('phosphosite_aa', '')}{v.get('phosphosite_pos') or '-'} ({kin_txt}) | 3D Dist: {v.get('distance_3d_angstroms') if v.get('distance_3d_angstroms') is not None else '-'} A",
            f"3D Physics: pLDDT={v.get('plddt') if v.get('plddt') is not None else 'N/A'} | Zone={v.get('surface_zone')} | NV={v.get('nv_exposure') if v.get('nv_exposure') is not None else 'N/A'} | CN_10A={v.get('cn_10a') if v.get('cn_10a') is not None else 'N/A'} | {am_part}",
        ]
        if v.get("motif_detail"):
            lines.append(f"Detail: {v['motif_detail']}")

        # MaveDB Wet-Lab
        mw = v.get("mavedb_wetlab") or {}
        if mw.get("has_wetlab_data") and mw.get("measurements"):
            m_parts = [
                f"{m['assay_name']}: score={m['score']} ({'DAMAGING PS3' if m.get('damaging') else 'Neutral BS3'}; cutoff={m.get('cutoff')})"
                for m in mw["measurements"]
            ]
            lines.append("Wet-Lab MaveDB: " + " ; ".join(m_parts))
        else:
            lines.append("Wet-Lab MaveDB: No calibrated assay for this variant.")

        # cBioPortal + Commercial Delta-Motif
        som = v.get("cbioportal_somatic") or {}
        dm = v.get("commercial_delta_motif") or {}
        if dm.get("best_family") and dm.get("delta") is not None:
            dm_txt = f"{dm.get('best_family')} WT={dm.get('wt_score')}->Mut={dm.get('mut_score')} (Delta={float(dm['delta']):+.2f}, {dm.get('effect')})"
        else:
            dm_txt = "No strong Delta-Motif shift"
        exact_n = int(som.get("exact_variant_tumors") or 0)
        lines.append(
            f"Somatic MSK-IMPACT: {exact_n} exact {'tumor' if exact_n == 1 else 'tumors'} ({som.get('same_codon_tumors', 0)} same codon)  |  MIT Delta-Motif: {dm_txt}"
        )

        # WT vs. Mutant Biophysics (MIT Commercial-Safe)
        bio = v.get("biophysics") or {}
        if bio.get("delta_charge") is not None:
            bio_alerts = "; ".join((bio.get("biophysical_alerts") or [])[:2]) or "Moderate physicochemical shift"
            lines.append(
                f"Biophysics (MIT): Charge {bio.get('charge_wt')}->{bio.get('charge_mut')} (dQ={float(bio['delta_charge']):+.1f}) | "
                f"KD d={float(bio.get('delta_kd') or 0):+.1f} | Vol d={float(bio.get('delta_volume_a3') or 0):+.1f} A^3 | {bio_alerts}"
            )

        # PDBe-KB Experimental 3D PPI / Drug Pocket + Kinome-VUS v2.0 Calibrated Bayesian OddsPath
        pk = v.get("pdbe_kb_3d") or {}
        ppi_n = [f"{p['partner_name']} ({p['partner_acc']})" for p in (pk.get("ppi_partners") or [])[:2]]
        drg_n = [d["code"] for d in (pk.get("drug_ligands") or [])[:3]] + [c["code"] for c in (pk.get("cofactor_ligands") or [])[:2]]
        if ppi_n or drg_n:
            lines.append(
                f"PDBe-KB 3D Complex (CC0): PPI={', '.join(ppi_n) if ppi_n else 'None'}  |  Drug/ATP Pocket={', '.join(drg_n) if drg_n else 'None'}"
            )
        cv2 = v.get("calibrated_v2") or {}
        cv2_allowed = (mode == "academic") or ("COMMERCIAL" in str(cv2.get("license_tier") or "").upper())
        if cv2_allowed and cv2.get("p_pathogenic") is not None and cv2.get("lr_plus") is not None:
            ci = cv2.get("lr_ci95") or [1.0, 1.0]
            ci_lo = float(ci[0]) if len(ci) >= 1 and ci[0] is not None else 1.0
            ci_hi = float(ci[1]) if len(ci) >= 2 and ci[1] is not None else 1.0
            b_pts = int(cv2.get("bayesian_points") or 0)
            lines.append(
                f"Kinome-VUS v2.0 Calibrated Bayesian Score: P(Path)={float(cv2['p_pathogenic']):.3f} | LR+={float(cv2['lr_plus']):.2f} [95% CI {ci_lo:.2f}-{ci_hi:.2f}] -> {cv2.get('acmg_bayesian_tier', 'Indeterminate')} ({b_pts:+d} pts)"
            )

        # ClinVar / gnomAD / CIViC / Drugs
        af = v.get("max_gnomad_af")
        af_str = f"{af:.2e}" if isinstance(af, (int, float)) else "Absent (PM2)"
        drugs = [f"{d['name']} ({d['stage']})" for d in ((v.get("drug_context") or {}).get("drugs") or [])[:4]]
        drugs_str = ", ".join(drugs) if drugs else "None listed in Open Targets"
        lines.append(f"ClinVar: {v.get('clinvar_significance')} | gnomAD AF: {af_str} | Open Targets Drugs: {drugs_str}")

        # ACMG Research Tags (filter any AM tag defensively if commercial)
        tags = v.get("acmg_research_tags") or []
        if mode == "commercial":
            tags = [t for t in tags if "AlphaMissense" not in str(t.get("code", "")) and "BLINDSPOT" not in str(t.get("code", ""))]
        if tags:
            lines.append("ACMG/AMP Research Hints: " + " | ".join(str(t.get("code", "")) for t in tags))

        pdf.multi_cell(186, 4.2, _pdf_safe("\n".join(lines)), border="LRB")
        pdf.ln(2.5)

    out = pdf.output()
    return bytes(out) if isinstance(out, (bytes, bytearray)) else out.encode("latin-1")
