"""Kinome-VUS Web Platform — FastAPI Backend (Dual Commercial / Academic Architecture).

Run locally:
    .venv\\Scripts\\python.exe -m uvicorn app:app --host 127.0.0.1 --port 8765
"""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Literal

from fastapi import FastAPI, File, Form, HTTPException, Query, UploadFile
from fastapi.responses import FileResponse, HTMLResponse, JSONResponse
from pydantic import BaseModel

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from src.core.analyzer import build_unified_phosphosites
from src.core.clients_commercial import fetch_uniprot_protein
from src.core.live_variant_engine import analyze_user_variants, parse_variant_text_lines
from src.core.spatial_and_clinical import fetch_alphafold_pdb
from src.core.vcf_parser import is_vcf_content, parse_vcf_to_protein_variants

RAW_DIR = ROOT / "data" / "raw"
PROC_DIR = ROOT / "data" / "processed"
WEB_DIR = ROOT / "web"

app = FastAPI(
    title="Kinome-VUS Lab Web Platform",
    description="3D Structural Proteogenomics & Precision Oncology VUS Platform (Dual Commercial CC BY 4.0 / Academic CC BY-NC 4.0)",
    version="1.0.0",
)


class AnalyzeRequest(BaseModel):
    variants_text: str
    mode: Literal["commercial", "academic"] = "academic"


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
        "service": "Kinome-VUS Web Platform",
        "academic_report_ready": (PROC_DIR / "academic_report.json").exists(),
        "commercial_report_ready": (PROC_DIR / "commercial_report.json").exists(),
    }


@app.get("/api/overview")
def get_overview(mode: Literal["commercial", "academic"] = Query("academic")) -> JSONResponse:
    report_path = PROC_DIR / f"{mode}_report.json"
    if not report_path.exists():
        raise HTTPException(status_code=404, detail=f"Report for mode '{mode}' not generated yet. Run run_pipeline.py.")
    return JSONResponse(json.loads(report_path.read_text(encoding="utf-8")))


@app.post("/api/analyze")
def api_analyze(req: AnalyzeRequest) -> JSONResponse:
    parsed = parse_variant_text_lines(req.variants_text)
    if not parsed:
        raise HTTPException(
            status_code=400,
            detail="No valid variants found. Use formats like 'TP53 T140A', 'PTEN p.Thr232Ala', or CSV 'GENE,VARIANT'.",
        )
    result = analyze_user_variants(parsed, mode=req.mode, raw_dir=RAW_DIR)
    return JSONResponse(result)


@app.get("/api/audit")
def get_confounder_audit() -> JSONResponse:
    audit_path = PROC_DIR / "reviewer_confounder_audit.json"
    if not audit_path.exists():
        raise HTTPException(status_code=404, detail="Confounder audit not generated yet.")
    return JSONResponse(json.loads(audit_path.read_text(encoding="utf-8")))


@app.post("/api/upload")
async def api_upload(
    file: UploadFile = File(...),
    mode: Literal["commercial", "academic"] = Form("commercial"),
    assembly: Literal["hg38", "hg19"] = Form("hg38"),
) -> JSONResponse:
    raw_bytes = await file.read()
    try:
        text = raw_bytes.decode("utf-8", errors="replace")
    except Exception as exc:
        raise HTTPException(status_code=400, detail=f"Could not decode uploaded file: {exc}") from exc

    vcf_warnings: list[str] = []
    if is_vcf_content(text, file.filename or ""):
        parsed, vcf_warnings = parse_vcf_to_protein_variants(text, assembly=assembly)
    else:
        parsed = parse_variant_text_lines(text)

    if not parsed:
        detail = "; ".join(vcf_warnings[:3]) if vcf_warnings else "No valid missense rows detected in file. Upload a .vcf (hg38/hg19) or CSV/TXT (GENE,VARIANT)."
        raise HTTPException(status_code=400, detail=detail)

    result = analyze_user_variants(parsed, mode=mode, raw_dir=RAW_DIR)
    if vcf_warnings:
        result["errors"] = vcf_warnings + result.get("errors", [])
    result["input_format"] = "VCF" if is_vcf_content(text, file.filename or "") else "CSV/TEXT"
    return JSONResponse(result)


@app.get("/api/structure/{uniprot}")
def api_structure(
    uniprot: str,
    mode: Literal["commercial", "academic"] = Query("academic"),
) -> JSONResponse:
    acc = uniprot.strip().upper()
    pdb_text = fetch_alphafold_pdb(acc, RAW_DIR)
    if not pdb_text:
        raise HTTPException(
            status_code=404,
            detail=f"No single-fragment AlphaFold DB v6 PDB available for {acc} (proteins >2700 aa are fragmented in AFDB).",
        )

    up = fetch_uniprot_protein(acc, RAW_DIR)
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
        "structure_license": "CC BY 4.0 (AlphaFold DB v6)",
        "phosphosites": hc_sites,
        "pdb": pdb_text,
    })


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
