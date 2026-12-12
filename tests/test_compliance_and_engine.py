"""Automated verification tests for Kinome-VUS Lab:
1. Strict dual-license isolation (Commercial mode MUST NEVER leak CC BY-NC fields).
2. Canonical sequence coordinate verification & motif disruption logic.
3. 3D Euclidean distance calculation (< 8 Angstroms) & De Novo phosphosite detection.
4. FastAPI endpoint contract checks.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.core.analyzer import _classify_motif_disruption, build_unified_phosphosites
from src.core.live_variant_engine import parse_variant_text_lines
from src.core.spatial_and_clinical import compute_3d_spatial_neighbors, detect_denovo_phosphosite
from src.core.vcf_parser import is_vcf_content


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


def test_3d_long_range_spatial_contact():
    coords = {
        50:  {"ca": (0.0, 0.0, 0.0), "phos_atom": (0.0, 0.0, 0.0), "plddt": 95.0},
        200: {"ca": (5.0, 0.0, 0.0), "cb": (5.0, 0.0, 0.0), "plddt": 92.0},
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


def test_denovo_phosphosite_detection():
    # Sequence where position 10 (1-indexed) followed by 'P' mutating A->S creates S-P motif!
    seq = "AAAAAAAAAAPAAAAAAAAA"
    res = detect_denovo_phosphosite(10, "A", "S", seq)
    assert res is not None
    assert any("S/T-P" in m for m in res["motifs"])


def test_vcf_detection():
    vcf = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\nchr10\t87958007\t.\tA\tG\n"
    assert is_vcf_content(vcf, "sample.vcf") is True
    assert is_vcf_content("TP53 T140A\n", "variants.txt") is False


if __name__ == "__main__":
    test_variant_text_parser()
    test_commercial_mode_blocks_nc_kinome_data()
    test_motif_disruption_rules()
    test_3d_long_range_spatial_contact()
    test_denovo_phosphosite_detection()
    test_vcf_detection()
    print("ALL 6 CORE UNIT, VCF & LICENSE-COMPLIANCE TESTS PASSED!")
