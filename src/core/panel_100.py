"""100-Gene Precision Oncology & Kinome Driver Panel.

Combines our 25 core genes with 75 additional clinically actionable cancer driver,
kinase, DNA-repair, cell-cycle, and hereditary cancer syndrome genes (COSMIC / ACMG SF).
Every gene symbol is dynamically resolved and verified against reviewed human Swiss-Prot
UniProtKB entries (taxon 9606) on first run and cached locally.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

from src.core.gene_panel import ONCOLOGY_PANEL
from src.core.spatial_and_clinical import resolve_gene_to_uniprot

EXTRA_75_GENES: list[tuple[str, str, str]] = [
    # DNA Repair / Genome Integrity
    ("CHEK1",   "DNA Damage Checkpoint",    "Checkpoint kinase"),
    ("ATR",     "DNA Damage Checkpoint",    "Master checkpoint kinase"),
    ("RAD51C",  "DNA Repair (HR)",          "Tumor suppressor"),
    ("RAD51D",  "DNA Repair (HR)",          "Tumor suppressor"),
    ("BRIP1",   "DNA Repair (HR)",          "Tumor suppressor"),
    ("BARD1",   "DNA Repair (HR)",          "Tumor suppressor"),
    ("MSH6",    "DNA Mismatch Repair",      "Tumor suppressor"),
    ("PMS2",    "DNA Mismatch Repair",      "Tumor suppressor"),
    ("MUTYH",   "Base Excision Repair",     "Tumor suppressor"),
    ("POLE",    "DNA Proofreading",         "Polymerase"),
    ("POLD1",   "DNA Proofreading",         "Polymerase"),
    ("FANCA",   "Fanconi Anemia / Repair",  "DNA repair"),
    ("FANCC",   "Fanconi Anemia / Repair",  "DNA repair"),
    ("NBN",     "DNA Double-Strand Repair", "MRN complex"),
    ("BAP1",    "Chromatin / DNA Repair",   "Tumor suppressor"),
    # Receptor Tyrosine Kinases & Growth Signaling
    ("MET",     "RTK Signaling",            "Receptor tyrosine kinase"),
    ("RET",     "RTK Signaling",            "Receptor tyrosine kinase"),
    ("KIT",     "RTK Signaling",            "Receptor tyrosine kinase"),
    ("PDGFRA",  "RTK Signaling",            "Receptor tyrosine kinase"),
    ("FGFR1",   "RTK Signaling",            "Receptor tyrosine kinase"),
    ("FGFR2",   "RTK Signaling",            "Receptor tyrosine kinase"),
    ("FGFR3",   "RTK Signaling",            "Receptor tyrosine kinase"),
    ("ROS1",    "RTK Signaling",            "Receptor tyrosine kinase"),
    ("NTRK1",   "RTK Signaling",            "Receptor tyrosine kinase"),
    ("NTRK3",   "RTK Signaling",            "Receptor tyrosine kinase"),
    ("ERBB3",   "RTK / MAPK",               "Receptor tyrosine kinase"),
    ("FLT3",    "RTK Signaling",            "Receptor tyrosine kinase"),
    ("KDR",     "RTK / Angiogenesis",       "VEGFR2 tyrosine kinase"),
    # RAS / RAF / MAPK / JAK-STAT
    ("NRAS",    "RAS / RAF / MAPK",         "GTPase oncogene"),
    ("HRAS",    "RAS / RAF / MAPK",         "GTPase oncogene"),
    ("MAP2K1",  "RAS / RAF / MAPK",         "MEK1 kinase"),
    ("MAP2K2",  "RAS / RAF / MAPK",         "MEK2 kinase"),
    ("RAF1",    "RAS / RAF / MAPK",         "Ser/Thr kinase"),
    ("PTPN11",  "RAS / MAPK Phosphatase",   "SHP2 phosphatase"),
    ("CBL",     "RTK Ubiquitination",       "E3 ubiquitin ligase"),
    ("JAK2",    "JAK / STAT Signaling",     "Tyrosine kinase"),
    ("JAK1",    "JAK / STAT Signaling",     "Tyrosine kinase"),
    ("STAT3",   "JAK / STAT Signaling",     "Transcription factor"),
    ("ABL1",    "Tyrosine Kinase",          "Non-receptor tyrosine kinase"),
    ("SRC",     "Tyrosine Kinase",          "Non-receptor tyrosine kinase"),
    ("BTK",     "B-Cell Receptor Kinase",   "Tyrosine kinase"),
    # PI3K / AKT / mTOR / Metabolism
    ("PIK3R1",  "PI3K / AKT / mTOR",        "PI3K regulatory subunit"),
    ("AKT2",    "PI3K / AKT / mTOR",        "Ser/Thr kinase"),
    ("TSC1",    "PI3K / AKT / mTOR",        "Tumor suppressor"),
    ("TSC2",    "PI3K / AKT / mTOR",        "Tumor suppressor"),
    ("IDH1",    "Metabolism / Epigenetics", "Metabolic enzyme"),
    ("IDH2",    "Metabolism / Epigenetics", "Metabolic enzyme"),
    ("FH",      "Metabolism / TCA Cycle",   "Tumor suppressor"),
    ("SDHB",    "Metabolism / ETC",         "Tumor suppressor"),
    ("SDHD",    "Metabolism / ETC",         "Tumor suppressor"),
    # Cell Cycle / Apoptosis / Mitotic Kinases
    ("CDK4",    "Cell Cycle (CDK4/6)",      "Cyclin-dependent kinase"),
    ("CDK6",    "Cell Cycle (CDK4/6)",      "Cyclin-dependent kinase"),
    ("CCND1",   "Cell Cycle (CDK4/6)",      "Cyclin D1"),
    ("CDKN1B",  "Cell Cycle",               "p27 Kip1 inhibitor"),
    ("MDM2",    "p53 Regulation",           "E3 ubiquitin ligase"),
    ("AURKA",   "Mitotic Kinase",           "Ser/Thr mitotic kinase"),
    ("AURKB",   "Mitotic Kinase",           "Ser/Thr mitotic kinase"),
    ("PLK1",    "Mitotic Kinase",           "Polo-like kinase 1"),
    ("BCL2",    "Apoptosis",                "Anti-apoptotic regulator"),
    # Wnt / Hippo / Notch / Developmental & Adhesion
    ("AXIN1",   "Wnt / Beta-Catenin",       "Scaffold tumor suppressor"),
    ("GSK3B",   "Wnt / Kinase Hub",         "Ser/Thr kinase"),
    ("CDH1",    "Cell Adhesion / Wnt",      "E-cadherin tumor suppressor"),
    ("NF2",     "Hippo Pathway",            "Merlin tumor suppressor"),
    ("LATS1",   "Hippo Pathway",            "Ser/Thr kinase"),
    ("PTCH1",   "Hedgehog Pathway",         "Tumor suppressor"),
    ("SMO",     "Hedgehog Pathway",         "GPCR oncogene"),
    ("NOTCH1",  "Notch Signaling",          "Transmembrane receptor"),
    ("FBXW7",   "Ubiquitination / Degron",  "Phosphodegron E3 ligase"),
    # Epigenetics / Transcription / Endocrine
    ("SMARCB1", "SWI/SNF Chromatin",        "Tumor suppressor"),
    ("ARID1A",  "SWI/SNF Chromatin",        "Tumor suppressor"),
    ("EZH2",    "Polycomb Epigenetics",     "Methyltransferase"),
    ("DNMT3A",  "DNA Methylation",          "Methyltransferase"),
    ("MEN1",    "Endocrine Tumor Supp.",    "Tumor suppressor"),
    ("WT1",     "Transcription Factor",     "Tumor suppressor"),
    ("ESR1",    "Nuclear Hormone Receptor", "Estrogen receptor alpha"),
]


def load_panel_100(cache_dir: Path) -> list[dict[str, str]]:
    """Return all 100 verified human canonical oncology genes (resolving & caching UniProt IDs)."""
    cache_file = cache_dir / "oncology_panel_100_resolved.json"
    if cache_file.exists():
        return json.loads(cache_file.read_text(encoding="utf-8"))

    panel = list(ONCOLOGY_PANEL)
    existing = {p["gene"].upper() for p in panel}

    for gene, pathway, role in EXTRA_75_GENES:
        if gene.upper() in existing:
            continue
        resolved = resolve_gene_to_uniprot(gene, cache_dir)
        if resolved:
            panel.append({
                "gene": gene.upper(),
                "uniprot": resolved["uniprot"],
                "pathway": pathway,
                "role": role,
            })
            existing.add(gene.upper())

    cache_file.parent.mkdir(parents=True, exist_ok=True)
    cache_file.write_text(json.dumps(panel, indent=2), encoding="utf-8")
    return panel
