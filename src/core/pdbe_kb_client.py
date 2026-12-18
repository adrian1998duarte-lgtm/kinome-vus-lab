"""Commercial-Safe (CC0 1.0) EMBL-EBI PDBe-KB 3D Functional Interface & Drug-Pocket Client.

Fetches experimental Cryo-EM / X-Ray residue-level annotations from the official PDBe-KB Graph API:
1. Protein-Protein Interaction (PPI) interface residues (`uniprot/interface_residues/{acc}`),
   strictly separating biological macromolecular protein partners (UniProt accessions) from
   engineered antibodies / Fab fragments / nanobodies.
2. Small-molecule Drug / Inhibitor & Nucleotide-Cofactor binding pocket residues
   (`uniprot/ligand_sites/{acc}`), strictly filtering out crystallization salts, buffers, and solvents
   (SO4, PO4, GOL, EDO, PEG, DMS, CL, NA, etc.).

100% Commercial-Safe (`CC0 1.0` / PDBe-KB public domain), backed by thread-safe SQLite WAL cache.
"""

from __future__ import annotations

import re
from pathlib import Path
from typing import Any

import requests

from src.core.cache_db import cache_get, cache_set

HEADERS = {"User-Agent": "KinomeVUSLab-PDBeKB/2.0", "Accept": "application/json"}

UNIPROT_ACC_RE = re.compile(r"^(?:[OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9](?:[A-Z][A-Z0-9]{2}[0-9]){1,2})$")

# Non-biological crystallization buffers, cryoprotectants, detergents, and common counter-ions
CRYSTAL_ARTIFACTS = {
    "HOH", "DOD", "SO4", "PO4", "GOL", "EDO", "PEG", "PGE", "PG4", "1PE", "2PE", "P6G", "P33",
    "MPD", "BME", "DTT", "TRS", "MES", "EPE", "HEP", "CIT", "FMT", "ACT", "ACY", "DMS", "DMSO",
    "CL", "NA", "K", "BR", "IOD", "F", "NO3", "NH4", "SCN", "AZI", "UNX", "UNL", "IPA", "EOH",
    "MOH", "BCT", "CAC", "CAD", "SUL", "MLI", "TLA", "TAR", "CS", "SR", "BA", "CD", "HG", "PB", "PT",
    "NI", "CO", "CU", "CA", "FE", "FE2", "MN", "ZN", "MG", "ACE", "NH2", "NME", "MSE", "TPO",
    "SEP", "PTR", "CSO", "CME", "OCY", "MLY", "M3L", "ALY", "KCX", "CSS", "BOG", "LDA", "LMT",
    "NAG", "BMA", "MAN", "FUC", "GAL", "SIA", "NDG", "GLC", "BGC", "SUC", "TRE", "PYR", "OXL",
    "FLC", "SIN", "IMD", "BU1", "PG0", "PE4", "PE8", "C8E", "CXE", "7PE", "NHE", "POP", "PI",
}

NUCLEOTIDE_COFACTORS = {
    "ATP", "ADP", "AMP", "ANP", "ACP", "AGS", "GTP", "GDP", "GNP", "GCP", "GSP", "GMP",
    "NAD", "NAP", "NDP", "NAI", "FAD", "FMN", "SAM", "SAH", "COA", "ACO", "HEM", "HEC",
    "PLP", "TTP", "CTP", "UTP", "MG", "ZN",
}

ANTIBODY_KEYWORDS = (
    "antibody", "immunoglobulin", "fab ", " fab", "scfv", "nanobody", "vhh",
    "heavy chain", "light chain", "ig-", "igg", "ig heavy", "ig light", "monobody", "darpin",
)


def _is_antibody_partner(accession: str, name: str) -> bool:
    acc_l = (accession or "").lower()
    nm_l = (name or "").lower()
    if acc_l.startswith("ig-"):
        return True
    return any(k in nm_l for k in ANTIBODY_KEYWORDS)


def fetch_pdbe_kb_3d_sites(uniprot_acc: str, db_path: Path | None = None) -> dict[str, Any]:
    """Fetch and cache residue-level experimental 3D PPI & drug/cofactor binding sites from PDBe-KB."""
    acc = uniprot_acc.strip().upper()
    if db_path is not None:
        cached = cache_get(db_path, "pdbe_kb_v1", acc, max_age_seconds=14 * 86400)
        if cached is not None:
            return cached

    ppi_bio: dict[int, list[dict[str, str]]] = {}
    ppi_other: dict[int, list[str]] = {}
    drug_pockets: dict[int, list[dict[str, str]]] = {}
    cofactor_pockets: dict[int, list[dict[str, str]]] = {}
    pdb_entries_seen: set[str] = set()
    has_data = False
    if_ok = False
    lig_ok = False

    # 1. Experimental 3D Protein-Protein Interfaces
    try:
        r_if = requests.get(
            f"https://www.ebi.ac.uk/pdbe/graph-api/uniprot/interface_residues/{acc}",
            headers=HEADERS,
            timeout=15,
        )
        if r_if.status_code in (200, 404):
            if_ok = True
        if r_if.status_code == 200:
            payload = r_if.json().get(acc, {})
            for partner in payload.get("data", []):
                p_acc = str(partner.get("accession") or "").strip()
                p_name = str(partner.get("name") or "").strip()
                is_ab = _is_antibody_partner(p_acc, p_name)
                is_bio_prot = bool(UNIPROT_ACC_RE.match(p_acc)) and not is_ab
                for res in partner.get("residues", []):
                    if res.get("indexType") not in (None, "UNIPROT"):
                        continue
                    s_idx = res.get("startIndex")
                    e_idx = res.get("endIndex", s_idx)
                    if not isinstance(s_idx, int) or not isinstance(e_idx, int):
                        continue
                    has_data = True
                    pdbs = [e.get("pdbId", "") for e in (res.get("interactingPDBEntries") or []) if e.get("pdbId")]
                    for pid in pdbs[:2]:
                        pdb_entries_seen.add(pid.upper())
                    for pos in range(s_idx, e_idx + 1):
                        if is_bio_prot:
                            lst = ppi_bio.setdefault(pos, [])
                            if not any(x["partner_acc"] == p_acc for x in lst):
                                lst.append({
                                    "partner_acc": p_acc,
                                    "partner_name": p_name[:60],
                                    "self_dimer": p_acc == acc,
                                    "pdb_id": pdbs[0].upper() if pdbs else "",
                                })
                        else:
                            lst_o = ppi_other.setdefault(pos, [])
                            tag = p_name[:40] or p_acc
                            if tag and tag not in lst_o and len(lst_o) < 4:
                                lst_o.append(tag)
    except Exception:
        pass

    # 2. Experimental 3D Small-Molecule Drug / Cofactor Binding Pockets
    try:
        r_lig = requests.get(
            f"https://www.ebi.ac.uk/pdbe/graph-api/uniprot/ligand_sites/{acc}",
            headers=HEADERS,
            timeout=15,
        )
        if r_lig.status_code in (200, 404):
            lig_ok = True
        if r_lig.status_code == 200:
            payload = r_lig.json().get(acc, {})
            for lig in payload.get("data", []):
                l_code = str(lig.get("accession") or "").strip().upper()
                l_name = str(lig.get("name") or "").strip()
                if not l_code:
                    continue
                is_cofactor = l_code in NUCLEOTIDE_COFACTORS
                if l_code in CRYSTAL_ARTIFACTS and not is_cofactor:
                    continue
                # Skip short inorganic/trivial 1-2 char chemical codes unless known cofactor
                if not is_cofactor and len(l_code) < 3:
                    continue
                for res in lig.get("residues", []):
                    if res.get("indexType") not in (None, "UNIPROT"):
                        continue
                    s_idx = res.get("startIndex")
                    e_idx = res.get("endIndex", s_idx)
                    if not isinstance(s_idx, int) or not isinstance(e_idx, int):
                        continue
                    has_data = True
                    pdbs = [e.get("pdbId", "") for e in (res.get("interactingPDBEntries") or []) if e.get("pdbId")]
                    for pid in pdbs[:2]:
                        pdb_entries_seen.add(pid.upper())
                    target_map = cofactor_pockets if is_cofactor else drug_pockets
                    for pos in range(s_idx, e_idx + 1):
                        lst = target_map.setdefault(pos, [])
                        if not any(x["code"] == l_code for x in lst) and len(lst) < 8:
                            lst.append({
                                "code": l_code,
                                "name": l_name[:55],
                                "pdb_id": pdbs[0].upper() if pdbs else "",
                            })
    except Exception:
        pass

    result = {
        "uniprot": acc,
        "source": "EMBL-EBI PDBe-KB Graph API (Experimental Cryo-EM / X-Ray)",
        "license": "CC0 1.0 (Commercial-Safe)",
        "has_experimental_pdbe_data": has_data,
        "pdb_structure_count": len(pdb_entries_seen),
        "ppi_bio_positions": {str(k): v[:6] for k, v in ppi_bio.items()},
        "ppi_other_positions": {str(k): v for k, v in ppi_other.items()},
        "drug_pocket_positions": {str(k): v[:6] for k, v in drug_pockets.items()},
        "cofactor_pocket_positions": {str(k): v[:6] for k, v in cofactor_pockets.items()},
    }
    if db_path is not None and if_ok and lig_ok:
        cache_set(db_path, "pdbe_kb_v1", acc, result)
    return result


def lookup_pdbe_kb_residue_context(uniprot_acc: str, pos: int, db_path: Path | None = None) -> dict[str, Any]:
    """Return compact per-residue experimental 3D PPI & Drug/Cofactor pocket annotations."""
    data = fetch_pdbe_kb_3d_sites(uniprot_acc, db_path)
    p_key = str(pos)
    bio_partners = data["ppi_bio_positions"].get(p_key, [])
    other_if = data["ppi_other_positions"].get(p_key, [])
    drugs = data["drug_pocket_positions"].get(p_key, [])
    cofactors = data["cofactor_pocket_positions"].get(p_key, [])

    return {
        "has_experimental_pdbe_data": data["has_experimental_pdbe_data"],
        "is_ppi_interface": len(bio_partners) > 0,
        "ppi_partner_count": len(bio_partners),
        "ppi_partners": bio_partners[:4],
        "is_homodimer_interface": any(p.get("self_dimer") for p in bio_partners),
        "is_antibody_or_peptide_interface": len(other_if) > 0,
        "is_drug_ligand_pocket": len(drugs) > 0,
        "drug_ligand_count": len(drugs),
        "drug_ligands": drugs[:4],
        "is_cofactor_atp_pocket": len(cofactors) > 0,
        "cofactor_ligands": cofactors[:4],
        "source": data["source"],
        "license": data["license"],
    }
