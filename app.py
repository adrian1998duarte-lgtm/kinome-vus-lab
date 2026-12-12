"""Kinome-VUS Web Platform v1.1 — FastAPI Backend (Dual Commercial / Academic Architecture).

Features in v1.1:
- Live 3D structure serving with automatic RCSB PDB / PDBe Cryo-EM & X-Ray fallback for giant >2,700 aa proteins (ATM, NF1, BRCA2, APC)
- Durham 3D Surface Exposure (NV / CN_10A), MaveDB Wet-Lab Validation (PS3), cBioPortal Somatic Tumors & Commercial MIT Delta-Motif
- Parallel batch analysis up to 500 variants (.vcf hg38/hg19, .csv, or pasted text) with SQLite WAL persistent cache
- Publication-grade vector SVG figures & full Reviewer #2 / Experiment A / Experiment B endpoints
"""

from __future__ import annotations

import json
import re
import sys
from pathlib import Path
from typing import Literal

import requests
from fastapi import FastAPI, File, Form, HTTPException, Query, UploadFile
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse, Response
from pydantic import BaseModel

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from src.core.analyzer import build_unified_phosphosites
from src.core.clients_commercial import fetch_uniprot_protein
from src.core.live_variant_engine import analyze_user_variants, parse_variant_text_lines
from src.core.pdf_report import build_variant_report_pdf
from src.core.spatial_and_clinical import fetch_best_3d_structure
from src.core.vcf_parser import is_vcf_content, parse_vcf_to_protein_variants

RAW_DIR = ROOT / "data" / "raw"
PROC_DIR = ROOT / "data" / "processed"
WEB_DIR = ROOT / "web"
FIG_DIR = ROOT / "figures"

app = FastAPI(
    title="Kinome-VUS Lab Web Platform",
    description="3D Structural Proteogenomics & Precision Oncology VUS Platform v1.2 (Dual Commercial CC BY 4.0 / Academic CC BY-NC 4.0)",
    version="1.2.0",
)


class AnalyzeRequest(BaseModel):
    variants_text: str
    mode: Literal["commercial", "academic"] = "academic"


class PdfReportRequest(BaseModel):
    mode: Literal["commercial", "academic"] = "academic"
    sample_label: str = "Kinome-VUS Live Batch"
    results: list[dict]


@app.get("/", response_class=HTMLResponse)
def serve_home() -> HTMLResponse:
    html_path = WEB_DIR / "app.html"
    if not html_path.exists():
        raise HTTPException(status_code=404, detail="web/app.html not found")
    return HTMLResponse(html_path.read_text(encoding="utf-8"))


@app.get("/api/health")
def health() -> dict:
    return {
        "status": "ok",
        "version": "1.2.0",
        "service": "Kinome-VUS Web Platform",
        "mavedb_genes": ["PTEN", "TP53", "MSH2", "CHEK2", "BRCA1", "VHL"],
        "pdf_report_enabled": True,
        "academic_report_ready": (PROC_DIR / "academic_report.json").exists(),
        "commercial_report_ready": (PROC_DIR / "commercial_report.json").exists(),
        "experiments_ready": (
            (PROC_DIR / "reviewer_confounder_audit.json").exists()
            and (PROC_DIR / "experiment_a_surface_vs_core.json").exists()
            and (PROC_DIR / "experiment_b_mavedb_validation.json").exists()
        ),
    }


@app.get("/api/overview")
def get_overview(mode: Literal["commercial", "academic"] = Query("academic")) -> JSONResponse:
    report_path = PROC_DIR / f"{mode}_report.json"
    if not report_path.exists():
        raise HTTPException(status_code=404, detail=f"Report for mode '{mode}' not generated yet.")
    return JSONResponse(json.loads(report_path.read_text(encoding="utf-8")))


@app.get("/api/audit")
def get_confounder_audit() -> JSONResponse:
    audit_path = PROC_DIR / "reviewer_confounder_audit.json"
    if not audit_path.exists():
        raise HTTPException(status_code=404, detail="Confounder audit not generated yet.")
    return JSONResponse(json.loads(audit_path.read_text(encoding="utf-8")))


@app.get("/api/experiments")
def get_experiments() -> JSONResponse:
    """Return combined Reviewer #2 Audit + Experiment A (Surface vs Core) + Experiment B (MaveDB wet-lab)."""
    payload: dict = {}
    for key, fname in [
        ("reviewer_audit", "reviewer_confounder_audit.json"),
        ("experiment_a_surface", "experiment_a_surface_vs_core.json"),
        ("experiment_b_mavedb", "experiment_b_mavedb_validation.json"),
    ]:
        p = PROC_DIR / fname
        payload[key] = json.loads(p.read_text(encoding="utf-8")) if p.exists() else None
    return JSONResponse(payload)


@app.post("/api/analyze")
def api_analyze(req: AnalyzeRequest) -> JSONResponse:
    parsed = parse_variant_text_lines(req.variants_text)
    if not parsed:
        raise HTTPException(
            status_code=400,
            detail="No valid variants found. Use formats like 'TP53 T140A', 'PTEN p.Thr232Ala', or CSV 'GENE,VARIANT'.",
        )
    try:
        result = analyze_user_variants(parsed, mode=req.mode, raw_dir=RAW_DIR, max_variants=500)
    except requests.RequestException as exc:
        raise HTTPException(status_code=502, detail=f"Upstream bioinformatics API error: {exc}") from exc
    return JSONResponse(result)


@app.post("/api/upload")
async def api_upload(
    file: UploadFile = File(...),
    mode: Literal["commercial", "academic"] = Form("commercial"),
    assembly: Literal["hg38", "hg19"] = Form("hg38"),
) -> JSONResponse:
    raw_bytes = await file.read()
    if len(raw_bytes) > 5 * 1024 * 1024:
        raise HTTPException(status_code=413, detail="Uploaded file exceeds 5 MB limit.")
    try:
        text = raw_bytes.decode("utf-8", errors="replace")
    except Exception as exc:
        raise HTTPException(status_code=400, detail=f"Could not decode uploaded file: {exc}") from exc

    vcf_warnings: list[str] = []
    vcf_mode = is_vcf_content(text, file.filename or "")
    if vcf_mode:
        parsed, vcf_warnings = parse_vcf_to_protein_variants(text, assembly=assembly, max_snvs=500)
    else:
        parsed = parse_variant_text_lines(text)

    if not parsed:
        detail = "; ".join(vcf_warnings[:3]) if vcf_warnings else "No valid missense rows detected. Upload .vcf (hg38/hg19) or CSV/TXT (GENE,VARIANT)."
        raise HTTPException(status_code=400, detail=detail)

    try:
        result = analyze_user_variants(parsed, mode=mode, raw_dir=RAW_DIR, max_variants=500)
    except requests.RequestException as exc:
        raise HTTPException(status_code=502, detail=f"Upstream bioinformatics API error: {exc}") from exc
    if vcf_warnings:
        result["errors"] = vcf_warnings + result.get("errors", [])
    result["input_format"] = "VCF" if vcf_mode else "CSV/TEXT"
    return JSONResponse(result)


@app.get("/api/structure/{uniprot}")
def api_structure(
    uniprot: str,
    mode: Literal["commercial", "academic"] = Query("academic"),
    pos: int | None = Query(None),
) -> JSONResponse:
    acc = uniprot.strip().upper()
    if not re.match(r"^[A-Z0-9_-]{4,16}$", acc):
        raise HTTPException(status_code=400, detail=f"Invalid UniProt accession format: '{acc}'.")
    try:
        up = fetch_uniprot_protein(acc, RAW_DIR)
    except Exception as exc:
        raise HTTPException(status_code=404, detail=f"UniProt accession '{acc}' not found or unreachable ({exc}).") from exc

    struct = fetch_best_3d_structure(acc, RAW_DIR, target_pos=pos, canonical_seq=up["sequence"])
    if not struct["has_3d"] or not struct["pdb_text"]:
        raise HTTPException(
            status_code=404,
            detail=f"No AlphaFold DB v6 or experimental RCSB/PDBe 3D structure available for {acc}.",
        )

    kinome = None
    if mode == "academic":
        from src.academic_plugins.alphafold_kinome import fetch_alphafold_kinome
        kinome = fetch_alphafold_kinome(acc, RAW_DIR)

    unified = build_unified_phosphosites(up, kinome, mode)
    hc_sites = [
        {
            "pos": s["pos"],
            "aa": s["aa"],
            "confidence_class": s["confidence_class"],
            "is_novel_kinome": s["is_novel_kinome"],
            "is_tyrosine": s["aa"] == "Y",
            "top_kinase": s.get("top_kinase_name") or ("Tyrosine Kinase (UniProt pY)" if s["aa"] == "Y" else ""),
        }
        for s in sorted(unified.values(), key=lambda x: x["pos"])
        if s["is_high_confidence"]
    ]

    return JSONResponse({
        "uniprot": acc,
        "protein_name": up["protein_name"],
        "length": up["length"],
        "mode": mode,
        "structure_source": struct["source"],
        "structure_pdb_id": struct["pdb_id"],
        "structure_chain": struct["chain"],
        "structure_resolution": struct["resolution"],
        "structure_license": struct["license"],
        "target_pos_resolved": struct.get("target_pos_resolved", True),
        "covered_range": struct.get("covered_range"),
        "phosphosites": hc_sites,
        "pdb": struct["pdb_text"],
    })


@app.get("/figures/{filename}")
def serve_figure(filename: str) -> FileResponse:
    safe_name = Path(filename).name
    if not safe_name.endswith(".svg"):
        raise HTTPException(status_code=400, detail="Only SVG figures are served.")
    fpath = FIG_DIR / safe_name
    if not fpath.exists():
        raise HTTPException(status_code=404, detail="Figure not found.")
    return FileResponse(str(fpath), media_type="image/svg+xml")


@app.post("/api/report/pdf")
def api_report_pdf(req: PdfReportRequest) -> Response:
    if not req.results:
        raise HTTPException(status_code=400, detail="No analyzed variants provided for PDF report.")
    if len(req.results) > 500:
        raise HTTPException(status_code=400, detail="PDF report supports up to 500 variants per batch.")
    pdf_bytes = build_variant_report_pdf(
        {"mode": req.mode, "results": req.results},
        sample_label=req.sample_label,
    )
    fname = f"kinome_vus_report_{req.mode}.pdf"
    return Response(
        content=pdf_bytes,
        media_type="application/pdf",
        headers={"Content-Disposition": f'attachment; filename="{fname}"'},
    )


@app.get("/api/export/{mode}")
def api_export(mode: Literal["commercial", "academic"]) -> FileResponse:
    csv_path = PROC_DIR / f"{mode}_vus_kinome_findings.csv"
    if not csv_path.exists():
        raise HTTPException(status_code=404, detail="CSV dataset not found.")
    return FileResponse(
        path=str(csv_path),
        media_type="text/csv",
        filename=f"kinome_vus_{mode}_findings.csv",
    )
