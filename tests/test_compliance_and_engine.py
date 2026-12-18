"""Comprehensive Automated Verification & Regression Suite for Kinome-VUS Lab v2.2:
1. Strict dual-license isolation (Commercial mode MUST NEVER leak CC BY-NC fields in core OR FastAPI endpoints).
2. Canonical sequence coordinate verification & motif disruption logic.
3. 3D Euclidean distance (< 8 A), Durham Surface Exposure (NV / CN_10A), and De Novo phosphosite detection.
4. SQLite WAL thread-safe persistent cache + TTL expiration.
5. Commercial-Safe (MIT) Quantitative Delta-Motif Predictor (Ser/Thr + Tyrosine pY) & WT vs. Mutant Biophysics Comparator.
6. Live MaveDB wet-lab PS3/BS3 client & cBioPortal MSK-IMPACT somatic tumor recurrence client.
7. Sequence-verified Giant Protein (>2,700 aa) 3D Cryo-EM/X-Ray fallback (ATM, NF1, APC, BRCA2).
8. Full FastAPI TestClient end-to-end contract & edge-case tests (20k-Gene Proteome Explorer, /preprint PDF, AF3/Boltz, PDBe-KB, Bayesian v2, invalid gene, bad ref AA, OOB pos, corrupt/oversized upload, VCF, SVG figures).
"""

from __future__ import annotations

import concurrent.futures
import json
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from fastapi.testclient import TestClient

from app import app
from src.core.analyzer import _classify_motif_disruption, build_unified_phosphosites
from src.core.biophysics import compute_wt_vs_mut_biophysics
from src.core.cache_db import cache_get, cache_set, close_cache_connections
from src.core.cbioportal_client import lookup_somatic_tumor_recurrence
from src.core.commercial_motif_predictor import compute_commercial_delta_motif
from src.core.live_variant_engine import parse_variant_text_lines
from src.core.mavedb_client import lookup_mavedb_wetlab
from src.core.spatial_and_clinical import (
    classify_surface_zone,
    compute_3d_spatial_neighbors,
    compute_acmg_research_tags,
    compute_surface_exposure_3d,
    detect_denovo_phosphosite,
)
from src.core.vcf_parser import is_vcf_content

RAW_DIR = ROOT / "data" / "raw"
DB_PATH = ROOT / "data" / "cache" / "kinome_cache.sqlite"
CLIENT = TestClient(app)


def test_variant_text_parser():
    sample = """
    # comment
    gene,variant
    TP53 T140A
    PTEN,p.Thr232Ala
    STK11:S307N
    ALK Y1131D
    """
    parsed = parse_variant_text_lines(sample)
    assert parsed == [
        ("TP53", "T", 140, "A"),
        ("PTEN", "T", 232, "A"),
        ("STK11", "S", 307, "N"),
        ("ALK", "Y", 1131, "D"),
    ]


def test_commercial_mode_blocks_nc_kinome_data():
    fake_uniprot = {
        "curated_phosphosites": {
            15: {"pos": 15, "aa": "S", "description": "Phosphoserine; by ATM", "source": "UniProtKB", "license": "CC BY 4.0"}
        }
    }
    fake_nc_kinome = {
        106: {
            "pos": 106, "aa": "S", "site_confidence": 2.9, "confidence_class": "very high",
            "top_kinases": [], "top_kinase_name": "CHEK1", "top_kinase_group": "CAMK", "top_kinase_score": 0.5,
        }
    }
    commercial = build_unified_phosphosites(fake_uniprot, fake_nc_kinome, mode="commercial")
    assert 15 in commercial
    assert 106 not in commercial, "COMMERCIAL MODE LEAKED CC BY-NC KINOME SITE!"
    assert commercial[15]["license_tier"] == "COMMERCIAL_SAFE_CC_BY_4.0"

    academic = build_unified_phosphosites(fake_uniprot, fake_nc_kinome, mode="academic")
    assert 106 in academic
    assert academic[106]["is_novel_kinome"] is True
    assert "CC_BY_NC" in academic[106]["license_tier"]


def test_motif_disruption_rules():
    site_atm = {"top_kinase_group": "PIKK", "top_kinase_name": "ATM"}
    imp, detail = _classify_motif_disruption(1, "Q", "L", site_atm)
    assert imp == "MOTIF_KEY_POSITION" and "ATM/ATR" in detail

    site_cdk = {"top_kinase_group": "CMGC", "top_kinase_name": "CDK2"}
    imp2, detail2 = _classify_motif_disruption(1, "P", "S", site_cdk)
    assert imp2 == "MOTIF_KEY_POSITION" and "Proline" in detail2

    imp3, _ = _classify_motif_disruption(0, "S", "D", site_cdk)
    assert imp3 == "DIRECT_PHOSPHOMIMETIC"

    imp4, _ = _classify_motif_disruption(0, "T", "A", site_cdk)
    assert imp4 == "DIRECT_PHOSPHO_ABOLITION"


def test_3d_spatial_and_surface_exposure_edge_cases():
    coords = {
        50: {"ca": (0.0, 0.0, 0.0), "phos_atom": (0.0, 0.0, 0.0), "plddt": 95.0},
        200: {"ca": (5.0, 0.0, 0.0), "cb": (5.0, 0.0, 0.0), "plddt": 92.0},
        201: {"phos_atom": (6.0, 1.0, 0.0), "plddt": 92.0},  # Missing CA & CB edge case!
        300: {"ca": (25.0, 0.0, 0.0), "cb": (25.0, 0.0, 0.0), "plddt": 90.0},
    }
    sites = {
        50: {
            "pos": 50, "aa": "S", "is_high_confidence": True,
            "confidence_class": "very high", "site_confidence": 3.5,
            "top_kinase_name": "CHEK1", "is_novel_kinome": True,
        }
    }
    hits_200 = compute_3d_spatial_neighbors(200, sites, coords, max_angstroms=8.0)
    assert len(hits_200) == 1
    assert hits_200[0]["distance_angstroms"] == 5.0
    assert hits_200[0]["is_long_range_3d"] is True
    assert hits_200[0]["linear_distance"] == 150

    hits_direct = compute_3d_spatial_neighbors(50, sites, coords, max_angstroms=8.0)
    assert hits_direct[0]["distance_angstroms"] == 0.0

    hits_far = compute_3d_spatial_neighbors(300, sites, coords, max_angstroms=8.0)
    assert len(hits_far) == 0

    # Must not crash on partial residue 201 (phos_atom only)
    surf = compute_surface_exposure_3d(coords)
    assert 50 in surf and 201 in surf and 300 in surf
    assert classify_surface_zone(92.0, 0.65, 8) == "EXPOSED_SURFACE"
    assert classify_surface_zone(92.0, 0.20, 22) == "BURIED_CORE"
    assert classify_surface_zone(55.0, 0.80, 4) == "DISORDERED_IDR"


def test_denovo_and_commercial_delta_motif():
    # S/T-P creation
    seq = "AAAAAAAAAAPAAAAAAAAA"
    res = detect_denovo_phosphosite(10, "A", "S", seq)
    assert res is not None and any("S/T-P" in m for m in res["motifs"])

    dm_gain = compute_commercial_delta_motif(seq, 10, "A", "S", plddt=90.0, nv_exposure=0.6)
    assert dm_gain["effect"] == "DE_NOVO_MOTIF_GAIN"
    assert dm_gain["delta"] > 0.5
    assert "MIT" in dm_gain["license"]

    # Severe Ser/Thr motif loss (SQ -> SL)
    seq_sq = "AAAASQAAAA"
    dm_loss = compute_commercial_delta_motif(seq_sq, 6, "Q", "L", target_site_pos=5, plddt=91.0)
    assert dm_loss["effect"] == "SEVERE_MOTIF_LOSS"
    assert dm_loss["delta"] <= -0.5

    # Tyrosine pY loss (EEEYM -> EEEAM)
    seq_py = "AAEEEYMAAA"
    dm_py = compute_commercial_delta_motif(seq_py, 6, "Y", "A", target_site_pos=6, plddt=90.0)
    assert dm_py["is_tyrosine_family"] is True
    assert dm_py["effect"] == "SEVERE_MOTIF_LOSS"


def test_sqlite_wal_cache_concurrency_and_ttl():
    with tempfile.TemporaryDirectory() as tmp:
        db = Path(tmp) / "test_cache.sqlite"
        try:
            cache_set(db, "ns1", "k1", {"hello": "world"})
            assert cache_get(db, "ns1", "k1") == {"hello": "world"}
            assert cache_get(db, "ns1", "k1", max_age_seconds=-1) is None

            def worker(i: int) -> bool:
                cache_set(db, "conc", f"k{i}", {"val": i})
                return cache_get(db, "conc", f"k{i}") == {"val": i}

            with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
                assert all(pool.map(worker, range(40)))

            # Verify generation-safe reconnect across threads after close_cache_connections
            close_cache_connections(db)
            with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
                assert all(pool.map(worker, range(12)))
        finally:
            close_cache_connections(db)


def test_acmg_tags_signature_and_levels():
    tags = compute_acmg_research_tags(
        is_structured=True,
        surface_zone="EXPOSED_SURFACE",
        impact_type="DIRECT_PHOSPHO_ABOLITION",
        spatial_3d_hits=[{"distance_angstroms": 0.0}],
        denovo_hit=None,
        gnomad_info={"pm2_rare": True, "bs1_common": False, "max_gnomad_af": None},
        am_score=None,
        mavedb_info={"has_wetlab_data": True, "any_damaging": True, "measurements": [
            {"assay_name": "Test", "score": -2.0, "damaging": True, "cutoff": -1.0, "path_median": -2.1, "ben_median": 0.0}
        ]},
        somatic_info={"exact_variant_tumors": 4, "same_codon_tumors": 10, "is_somatic_hotspot": True},
        delta_motif={"effect": "SEVERE_MOTIF_LOSS", "best_family": "CMGC", "wt_score": 0.8, "mut_score": 0.0, "delta": -0.8},
    )
    codes = [t["code"] for t in tags]
    assert any("PS3" in c for c in codes)
    assert any("PM1" in c for c in codes)
    assert any("PM2" in c for c in codes)
    assert any("SOMATIC_TUMOR" in c for c in codes)
    assert any("DELTA_MOTIF" in c for c in codes)
    assert not any("AlphaMissense" in c or "BLINDSPOT" in c for c in codes), "Should not emit AM tags when am_score is None!"


def test_vcf_detection():
    vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\nchr10\t87958007\t.\tA\tG\n"
    assert is_vcf_content(vcf, "sample.vcf") is True
    assert is_vcf_content("TP53 T140A\n", "variants.txt") is False


def test_live_mavedb_and_cbioportal():
    m_chek2 = lookup_mavedb_wetlab("CHEK2", "S435L", RAW_DIR, DB_PATH)
    assert m_chek2["has_wetlab_data"] is True
    assert m_chek2["any_damaging"] is True

    m_pten = lookup_mavedb_wetlab("PTEN", "Y336C", RAW_DIR, DB_PATH)
    assert m_pten["has_wetlab_data"] is True
    assert m_pten["any_damaging"] is True

    m_none = lookup_mavedb_wetlab("STK11", "S307N", RAW_DIR, DB_PATH)
    assert m_none["has_wetlab_data"] is False

    # v1.2: CDS-translated hgvs_nt MaveDB wet-lab assays for BRCA1 & VHL!
    m_vhl = lookup_mavedb_wetlab("VHL", "S111I", RAW_DIR, DB_PATH)
    assert m_vhl["has_wetlab_data"] is True
    assert m_vhl["any_damaging"] is True

    m_brca1 = lookup_mavedb_wetlab("BRCA1", "I68K", RAW_DIR, DB_PATH)
    assert m_brca1["has_wetlab_data"] is True
    assert m_brca1["any_damaging"] is True

    s_braf = lookup_somatic_tumor_recurrence("BRAF", "V600E", 600, DB_PATH)
    assert s_braf["exact_variant_tumors"] >= 100
    assert s_braf["is_somatic_hotspot"] is True

    s_unk = lookup_somatic_tumor_recurrence("NOTAREALGENE999", "A1V", 1, DB_PATH)
    assert s_unk["exact_variant_tumors"] == 0


def test_wt_vs_mut_biophysics():
    coords = {
        89: {"ca": (0.0, 0.0, 0.0), "cb": (0.0, 0.0, 0.0), "plddt": 91.6},
        120: {"ca": (4.2, 0.0, 0.0), "cb": (4.2, 0.0, 0.0), "plddt": 90.0},
        160: {"ca": (18.0, 0.0, 0.0), "cb": (18.0, 0.0, 0.0), "plddt": 88.0},
    }
    seq = "A" * 88 + "Y" + "A" * 30 + "R" + "A" * 39 + "L"
    bio_pm = compute_wt_vs_mut_biophysics("Y", "D", 89, seq, coords=coords)
    assert bio_pm["delta_charge"] == -1.0
    assert bio_pm["delta_volume_a3"] < -70.0
    assert any("Phosphomimetic" in a for a in bio_pm["biophysical_alerts"])
    assert len(bio_pm["shell_neighbors_3d"]) == 1
    assert bio_pm["shell_neighbors_3d"][0]["pos"] == 120
    assert bio_pm["shell_neighbors_3d"][0]["aa"] == "R"
    assert bio_pm["license"] == "MIT (Commercial-Safe)"

    bio_ack = compute_wt_vs_mut_biophysics("K", "R", 66, "A" * 65 + "K" + "A" * 20, coords=None)
    assert bio_ack["delta_charge"] == 0.0
    assert any("Acetyl-dead" in a for a in bio_ack["biophysical_alerts"])


def test_fastapi_endpoints_and_commercial_isolation():
    # Health, Home, Preprint PDF, Overview, Audit, Experiments, SVG Figures
    r_home = CLIENT.get("/")
    assert r_home.status_code == 200 and "Kinome-VUS Web Platform v2.2" in r_home.text
    assert '<html lang="en">' in r_home.text and "let APP_LANG = 'en';" in r_home.text
    assert "const _initLang = (_qp.get('lang') === 'es') ? 'es' : 'en';" in r_home.text
    assert "data-i18n=" in r_home.text and "setLang(" in r_home.text
    assert "renderLollipopSvg" in r_home.text and "toggle3DLayer" in r_home.text

    r_health = CLIENT.get("/api/health")
    assert r_health.status_code == 200
    h = r_health.json()
    assert h["version"] == "2.2.0" and h["experiments_ready"] is True and h["pdf_report_enabled"] is True
    assert h["af3_boltz_export_enabled"] is True and h["clinical_survival_ready"] is True and h["ptm_crosstalk_ready"] is True
    assert h["conjectures_ready"] is True and h["external_replication_ready"] is True and h["cptac_ms_ready"] is True
    assert h["pdbe_kb_ready"] is True and h["calibrated_model_v2_ready"] is True
    assert h["gene_explorer_20k_enabled"] is True and h["bilingual_ui_enabled"] is True
    assert "BRCA1" in h["mavedb_genes"] and "VHL" in h["mavedb_genes"]

    # v2.2 Preprint PDF direct route
    r_pre = CLIENT.get("/preprint")
    assert r_pre.status_code == 200
    assert r_pre.headers["content-type"] == "application/pdf"
    assert r_pre.content.startswith(b"%PDF-") and len(r_pre.content) > 50_000

    # v2.2 20,000-Gene Proteome Explorer & 2D Lollipop API — STRICT dual-license isolation!
    r_gene_com = CLIENT.get("/api/gene/ERBB2?mode=commercial")
    assert r_gene_com.status_code == 200
    g_com = r_gene_com.json()
    assert g_com["uniprot"] == "P04626" and g_com["length"] == 1255
    assert "COMMERCIAL_SAFE" in g_com["license_tier"]
    assert len(g_com["lollipops"]) > 50 and len(g_com["plddt_curve"]) > 50
    assert all(not s["is_novel"] for s in g_com["phosphosites"]), "COMMERCIAL /api/gene LEAKED NOVEL KINOME SITE!"
    for lp in g_com["lollipops"]:
        assert all("am" not in v for v in lp["variants"]), "COMMERCIAL /api/gene LEAKED ALPHAMISSENSE IN LOLLIPOP!"
    assert all("am" not in fv for fv in g_com["top_functional_vus"]), "COMMERCIAL /api/gene LEAKED ALPHAMISSENSE IN TOP VUS!"

    r_gene_aca = CLIENT.get("/api/gene/STK11?mode=academic")
    assert r_gene_aca.status_code == 200
    g_aca = r_gene_aca.json()
    assert g_aca["uniprot"] == "Q15831" and len(g_aca["ppi_ranges"]) > 0 and len(g_aca["phosphosites"]) > 0
    assert CLIENT.get("/api/gene/FAKEGENE999?mode=commercial").status_code == 404
    assert CLIENT.get("/api/gene/BAD!!SYM?mode=commercial").status_code == 400

    # v2.1 Open Conjectures endpoint — STRICT dual-license isolation + PDBe-KB + Multi-PTM + Calibrated v2 check!
    r_cj_com = CLIENT.get("/api/conjectures?mode=commercial")
    assert r_cj_com.status_code == 200
    cj_com = r_cj_com.json()
    assert cj_com["mode"] == "commercial" and cj_com["total_conjectures"] >= 9
    for card in cj_com["conjectures"]:
        assert card["commercial_safe"] is True
        assert "academic_only_evidence" not in card, "COMMERCIAL CONJECTURES LEAKED CC BY-NC!"
        cv2 = card["computational_evidence"].get("calibrated_v2_commercial")
        assert cv2 is not None and "COMMERCIAL_SAFE" in cv2["license_tier"]

    r_cj_aca = CLIENT.get("/api/conjectures?mode=academic")
    assert r_cj_aca.status_code == 200
    cj_aca = r_cj_aca.json()
    assert cj_aca["total_conjectures"] >= 32
    assert any(c["gene"] == "CDKN1B" and c["variant"] == "Y89D" for c in cj_aca["conjectures"])
    assert any(c["gene"] == "ERBB2" and c["variant"] == "R816H" for c in cj_aca["conjectures"])
    assert any(c["gene"] == "RB1" and c["variant"] == "T774A" for c in cj_aca["conjectures"])
    assert any(c["category"] == "PDBE_PPI_DRUG_SYNERGY" for c in cj_aca["conjectures"])
    assert any(c["category"] == "MULTI_PTM_3D_CROSSTALK" for c in cj_aca["conjectures"])

    for mode in ("academic", "commercial"):
        r_ov = CLIENT.get(f"/api/overview?mode={mode}")
        assert r_ov.status_code == 200

    r_exp = CLIENT.get("/api/experiments")
    assert r_exp.status_code == 200
    exp = r_exp.json()
    assert exp["reviewer_audit"] and exp["experiment_a_surface"] and exp["experiment_b_mavedb"]
    assert exp["experiment_c_phosphomimetic"] and exp["experiment_d_replication50"] and exp["experiment_e_cptac"]
    assert exp["experiment_f_cptac_causal"] and exp["experiment_g_pdbe_ppi_drug"] and exp["experiment_h_bayesian_v2"]
    assert exp["experiment_i1_clinical_survival"] and exp["experiment_i2_ptm_crosstalk"]

    for fname in [
        "fig1_confounder_forest_plot.svg",
        "fig2_surface_vs_core.svg",
        "fig3_mavedb_wetlab_rescues.svg",
        "fig4_gene_landscape_top20.svg",
        "fig5_replication_and_cptac.svg",
        "fig6_pdbe_and_bayesian_v2.svg",
        "fig7_clinical_survival_and_ptm_crosstalk.svg",
    ]:
        rf = CLIENT.get(f"/figures/{fname}")
        assert rf.status_code == 200
        ET.fromstring(rf.text)

    # v2.1 1-Click AlphaFold 3 Server JSON & Boltz-1 YAML Complex Export endpoints!
    r_af3 = CLIENT.get("/api/export/af3?gene=STK11&variant=S307N&mode=commercial&phosphosite_pos=307")
    assert r_af3.status_code == 200
    af3_jobs = r_af3.json()
    assert isinstance(af3_jobs, list) and len(af3_jobs) == 3
    assert af3_jobs[0]["dialect"] == "alphafoldserver"
    assert af3_jobs[1]["sequences"][0]["proteinChain"]["modifications"][0]["ptmType"] == "CCD_SEP"

    r_bz = CLIENT.get("/api/export/boltz?gene=CDKN1B&variant=Y89D&mode=commercial&phosphosite_pos=89&state=wt")
    assert r_bz.status_code == 200 and "ccd: PTR" in r_bz.text and "version: 1" in r_bz.text
    assert CLIENT.get("/api/export/af3?gene=TP53&variant=INVALID").status_code == 400
    assert CLIENT.get("/api/export/af3?gene=STK11&variant=S307S").status_code == 400

    # Path traversal / non-SVG rejection
    assert CLIENT.get("/figures/app.py").status_code == 400
    assert CLIENT.get("/figures/nonexistent.svg").status_code == 404

    # Live Commercial analysis — STRICT zero CC BY-NC leakage check!
    r_com = CLIENT.post("/api/analyze", json={"variants_text": "CHEK2 S435L\nPTEN Y336C\nNF1 R1276Q", "mode": "commercial"})
    assert r_com.status_code == 200
    d_com = r_com.json()
    assert d_com["mode"] == "commercial" and d_com["analyzed_count"] == 3
    for item in d_com["results"]:
        assert item["am_pathogenicity"] is None, "COMMERCIAL MODE LEAKED ALPHAMISSENSE SCORE!"
        assert item["is_novel_kinome_site"] is False, "COMMERCIAL MODE LEAKED NOVEL KINOME SITE!"
        assert "COMMERCIAL_SAFE" in item["license_tier"]
        assert item["pdbe_kb_3d"] is not None
        assert item["calibrated_v2"] is not None and "COMMERCIAL_SAFE" in item["calibrated_v2"]["license_tier"]
        assert item["biophysics"] is not None and item["biophysics"]["license"] == "MIT (Commercial-Safe)"
        assert "delta_charge" in item["biophysics"] and "delta_volume_a3" in item["biophysics"]
        if item["gene"] == "NF1":
            assert item["has_3d_pdb"] is True
            assert item["target_pos_resolved_3d"] is True
            assert "Experimental PDB" in item["structure_source"]

    # Live Academic analysis
    r_aca = CLIENT.post("/api/analyze", json={"variants_text": "CHEK2 S435L\nSTK11 S307N", "mode": "academic"})
    assert r_aca.status_code == 200
    res_aca = {x["gene"]: x for x in r_aca.json()["results"]}
    v0 = res_aca["CHEK2"]
    assert v0["am_pathogenicity"] is not None
    assert v0["mavedb_wetlab"]["any_damaging"] is True
    assert v0["surface_zone"] in ("EXPOSED_SURFACE", "BURIED_CORE", "INTERMEDIATE_SURFACE", "DISORDERED_IDR")
    assert v0["calibrated_v2"] is not None and "ACADEMIC" in v0["calibrated_v2"]["license_tier"]
    assert res_aca["STK11"]["pdbe_kb_3d"]["is_ppi_interface"] is True

    # 3D Structure endpoints: standard AFDB + giant Cryo-EM + PDBe-KB overlays + invalid UniProt
    r_st_pten = CLIENT.get("/api/structure/P60484?mode=commercial&pos=336")
    assert r_st_pten.status_code == 200 and r_st_pten.json()["target_pos_resolved"] is True
    assert "pdbe_ppi_positions" in r_st_pten.json() and "pdbe_drug_positions" in r_st_pten.json()

    r_st_nf1 = CLIENT.get("/api/structure/P21359?mode=commercial&pos=1276")
    assert r_st_nf1.status_code == 200
    nf1_st = r_st_nf1.json()
    assert nf1_st["target_pos_resolved"] is True and "Experimental PDB" in nf1_st["structure_source"]

    assert CLIENT.get("/api/structure/INVALID!!ACC").status_code == 400
    assert CLIENT.get("/api/structure/ZZZZ999999?mode=commercial").status_code == 404
    assert CLIENT.get("/api/structure/P04626?mode=commercial&pos=-5").status_code == 422

    # Edge cases: empty input, wrong ref AA, out-of-bounds pos, unknown gene
    assert CLIENT.post("/api/analyze", json={"variants_text": "not valid text", "mode": "commercial"}).status_code == 400
    r_err = CLIENT.post("/api/analyze", json={"variants_text": "TP53 A140V\nTP53 T9999A\nFAKEGENE99 S10A", "mode": "commercial"})
    assert r_err.status_code == 200
    assert r_err.json()["analyzed_count"] == 0 and len(r_err.json()["errors"]) == 3

    # Upload edge cases: valid CSV, empty/corrupt file, oversized >5MB
    r_up_csv = CLIENT.post(
        "/api/upload",
        data={"mode": "commercial", "assembly": "hg38"},
        files={"file": ("panel.csv", b"gene,variant\nPTEN,Y336C\n", "text/csv")},
    )
    assert r_up_csv.status_code == 200 and r_up_csv.json()["analyzed_count"] == 1

    r_up_bad = CLIENT.post(
        "/api/upload",
        data={"mode": "commercial", "assembly": "hg38"},
        files={"file": ("empty.txt", b"just garbage text\n", "text/plain")},
    )
    assert r_up_bad.status_code == 400

    r_up_big = CLIENT.post(
        "/api/upload",
        data={"mode": "commercial", "assembly": "hg38"},
        files={"file": ("huge.vcf", b"A" * (5 * 1024 * 1024 + 10), "text/plain")},
    )
    assert r_up_big.status_code == 413

    # v1.2 PDF Variant Report endpoint (both Commercial & Academic + empty rejection)
    r_pdf_com = CLIENT.post(
        "/api/report/pdf",
        json={"mode": "commercial", "sample_label": "Commercial Test", "results": d_com["results"]},
    )
    assert r_pdf_com.status_code == 200
    assert r_pdf_com.headers["content-type"] == "application/pdf"
    assert r_pdf_com.content.startswith(b"%PDF-") and len(r_pdf_com.content) > 2000

    r_pdf_aca = CLIENT.post(
        "/api/report/pdf",
        json={"mode": "academic", "sample_label": "Academic Test", "results": r_aca.json()["results"]},
    )
    assert r_pdf_aca.status_code == 200 and r_pdf_aca.content.startswith(b"%PDF-")

    assert CLIENT.post("/api/report/pdf", json={"mode": "commercial", "results": []}).status_code == 400

    # Commercial PDF defensive check: injected academic calibrated_v2 must never leak into commercial PDF!
    r_pdf_guard = CLIENT.post(
        "/api/report/pdf",
        json={
            "mode": "commercial",
            "sample_label": "Guard Δ Å Test",
            "results": [{
                "gene": "TP53", "variant": "T140A",
                "calibrated_v2": {"license_tier": "ACADEMIC_RESEARCH_CC_BY_NC_4.0", "p_pathogenic": 0.991, "lr_plus": 88.88, "bayesian_points": 4},
            }],
        },
    )
    assert r_pdf_guard.status_code == 200 and r_pdf_guard.content.startswith(b"%PDF-")
    assert b"88.88" not in r_pdf_guard.content, "COMMERCIAL PDF LEAKED INJECTED ACADEMIC calibrated_v2!"


if __name__ == "__main__":
    tests = [
        test_variant_text_parser,
        test_commercial_mode_blocks_nc_kinome_data,
        test_motif_disruption_rules,
        test_3d_spatial_and_surface_exposure_edge_cases,
        test_denovo_and_commercial_delta_motif,
        test_sqlite_wal_cache_concurrency_and_ttl,
        test_acmg_tags_signature_and_levels,
        test_vcf_detection,
        test_live_mavedb_and_cbioportal,
        test_wt_vs_mut_biophysics,
        test_fastapi_endpoints_and_commercial_isolation,
    ]
    for fn in tests:
        print(f"Running {fn.__name__}...", end=" ", flush=True)
        fn()
        print("PASS")
    print(f"\nALL {len(tests)} COMPREHENSIVE v2.2 UNIT, COMPLIANCE, BIOPHYSICS, 20K-EXPLORER, 3D, AF3/BOLTZ, SURVIVAL, MULTI-PTM, PDBe-KB, BAYESIAN-V2 & PDF API TESTS PASSED!")
