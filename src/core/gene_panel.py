"""Precision Oncology 25-Gene Pilot Panel for Kinome-VUS Blindspot Analysis.

All accessions are reviewed human canonical Swiss-Prot UniProtKB entries (taxon 9606).
"""

ONCOLOGY_PANEL = [
    {"gene": "TP53",   "uniprot": "P04637", "pathway": "DNA Damage / Cell Cycle",   "role": "Tumor suppressor"},
    {"gene": "BRCA1",  "uniprot": "P38398", "pathway": "DNA Repair (HR)",           "role": "Tumor suppressor"},
    {"gene": "BRCA2",  "uniprot": "P51587", "pathway": "DNA Repair (HR)",           "role": "Tumor suppressor"},
    {"gene": "PTEN",   "uniprot": "P60484", "pathway": "PI3K / AKT / mTOR",         "role": "Tumor suppressor"},
    {"gene": "PIK3CA", "uniprot": "P42336", "pathway": "PI3K / AKT / mTOR",         "role": "Oncogene"},
    {"gene": "AKT1",   "uniprot": "P31749", "pathway": "PI3K / AKT / mTOR",         "role": "Kinase oncogene"},
    {"gene": "MTOR",   "uniprot": "P42345", "pathway": "PI3K / AKT / mTOR",         "role": "Master growth kinase"},
    {"gene": "EGFR",   "uniprot": "P00533", "pathway": "RTK / MAPK",                "role": "Receptor tyrosine kinase"},
    {"gene": "ERBB2",  "uniprot": "P04626", "pathway": "RTK / MAPK",                "role": "Receptor tyrosine kinase"},
    {"gene": "BRAF",   "uniprot": "P15056", "pathway": "RAS / RAF / MAPK",          "role": "Ser/Thr kinase oncogene"},
    {"gene": "KRAS",   "uniprot": "P01116", "pathway": "RAS / RAF / MAPK",          "role": "GTPase oncogene"},
    {"gene": "RB1",    "uniprot": "P06400", "pathway": "Cell Cycle (CDK4/6)",       "role": "Tumor suppressor"},
    {"gene": "APC",    "uniprot": "P25054", "pathway": "Wnt / Beta-Catenin",        "role": "Tumor suppressor"},
    {"gene": "CTNNB1", "uniprot": "P35222", "pathway": "Wnt / Beta-Catenin",        "role": "Oncogene (degron switch)"},
    {"gene": "ATM",    "uniprot": "Q13315", "pathway": "DNA Damage Checkpoint",     "role": "Master checkpoint kinase"},
    {"gene": "CHEK2",  "uniprot": "O96017", "pathway": "DNA Damage Checkpoint",     "role": "Checkpoint kinase"},
    {"gene": "CDKN2A", "uniprot": "P42771", "pathway": "Cell Cycle",                "role": "Tumor suppressor"},
    {"gene": "VHL",    "uniprot": "P40337", "pathway": "Hypoxia / Ubiquitination",  "role": "Tumor suppressor"},
    {"gene": "STK11",  "uniprot": "Q15831", "pathway": "Energy / AMPK Signaling",   "role": "Tumor suppressor kinase"},
    {"gene": "NF1",    "uniprot": "P21359", "pathway": "RAS / MAPK Regulation",     "role": "Tumor suppressor"},
    {"gene": "MLH1",   "uniprot": "P40692", "pathway": "DNA Mismatch Repair",       "role": "Tumor suppressor"},
    {"gene": "MSH2",   "uniprot": "P43246", "pathway": "DNA Mismatch Repair",       "role": "Tumor suppressor"},
    {"gene": "PALB2",  "uniprot": "Q86YC2", "pathway": "DNA Repair (HR)",           "role": "Tumor suppressor"},
    {"gene": "SMAD4",  "uniprot": "Q13485", "pathway": "TGF-Beta Signaling",        "role": "Tumor suppressor"},
    {"gene": "ALK",    "uniprot": "Q9UM73", "pathway": "RTK Signaling",             "role": "Receptor tyrosine kinase"},
]
