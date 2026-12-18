"""3D Spatial Phosphosite Engine, Surface Exposure Physics & Commercial-Safe Clinical Clients (v2.2).

100% Commercial-Safe data sources:
- UniProtKB REST API (CC BY 4.0): canonical gene resolution & Ser/Thr/Tyr (pY) sites
- AlphaFold DB v6 PDB structures (CC BY 4.0): true 3D Euclidean distances + Durham Surface Exposure (NV)
- PDBe / RCSB PDB experimental Cryo-EM & X-Ray fallback (CC0 1.0): 3D coverage for >2,700 aa giant proteins (ATM, NF1, BRCA2, APC)
- CIViC GraphQL API v2 (CC0 / MIT): expert-curated clinical oncology variant evidence
- Open Targets GraphQL API v4 (CC0 1.0 / Apache 2.0): FDA/clinical drugs per kinase/target
- MyVariant.info hg38 (Public Domain ClinVar + gnomAD summary AF)
"""

from __future__ import annotations

import json
import math
import os
import threading
from pathlib import Path
from typing import Any

import numpy as np
import requests
from scipy.spatial import cKDTree

from src.core.cache_db import cache_get, cache_set

HEADERS = {"User-Agent": "KinomeVUSWeb/1.1 (3D Structural Proteogenomics)"}

AA1_TO_AA3 = {
    "A": "Ala", "R": "Arg", "N": "Asn", "D": "Asp", "C": "Cys",
    "Q": "Gln", "E": "Glu", "G": "Gly", "H": "His", "I": "Ile",
    "L": "Leu", "K": "Lys", "M": "Met", "F": "Phe", "P": "Pro",
    "S": "Ser", "T": "Thr", "W": "Trp", "Y": "Tyr", "V": "Val",
}
AA3_TO_AA1 = {v: k for k, v in AA1_TO_AA3.items()}


def _db_path(cache_dir: Path) -> Path:
    return cache_dir.parent / "cache" / "kinome_cache.sqlite"


def resolve_gene_to_uniprot(gene_symbol: str, cache_dir: Path) -> dict[str, Any] | None:
    """Resolve any human gene symbol to its canonical reviewed Swiss-Prot UniProt accession."""
    gene = gene_symbol.strip().upper()
    db = _db_path(cache_dir)
    cached = cache_get(db, "gene_map", gene)
    if cached is not None:
        return cached if cached.get("uniprot") else None

    legacy_path = cache_dir / f"gene_map_{gene}.json"
    if legacy_path.exists():
        data = json.loads(legacy_path.read_text(encoding="utf-8"))
        cache_set(db, "gene_map", gene, data)
        return data

    url = (
        f"https://rest.uniprot.org/uniprotkb/search"
        f"?query=gene_exact:{gene}%20AND%20organism_id:9606%20AND%20reviewed:true"
        f"&format=json&size=1&fields=accession,gene_names,protein_name"
    )
    resp = requests.get(url, headers=HEADERS, timeout=20)
    resp.raise_for_status()
    results = resp.json().get("results", [])
    if not results:
        cache_set(db, "gene_map", gene, {"gene": gene, "uniprot": None})
        return None

    r0 = results[0]
    pname = (
        r0.get("proteinDescription", {})
        .get("recommendedName", {})
        .get("fullName", {})
        .get("value", gene)
    )
    out = {"gene": gene, "uniprot": r0["primaryAccession"], "protein_name": pname}
    cache_set(db, "gene_map", gene, out)
    return out


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_name(f"{path.name}.tmp.{os.getpid()}.{threading.get_ident()}")
    tmp.write_text(text, encoding="utf-8")
    os.replace(tmp, path)


def fetch_alphafold_pdb(uniprot: str, cache_dir: Path) -> str | None:
    """Fetch and cache AlphaFold DB v6 3D PDB structure (CC BY 4.0)."""
    pdb_path = cache_dir / f"AF-{uniprot}-F1-model_v6.pdb"
    if pdb_path.exists():
        return pdb_path.read_text(encoding="utf-8")

    db = _db_path(cache_dir)
    if cache_get(db, "afdb_missing", uniprot):
        return None

    pred_url = f"https://alphafold.ebi.ac.uk/api/prediction/{uniprot}"
    pr = requests.get(pred_url, headers=HEADERS, timeout=20)
    if pr.status_code == 404:
        cache_set(db, "afdb_missing", uniprot, True)
        return None
    pr.raise_for_status()
    plist = pr.json()
    if not plist or not plist[0].get("pdbUrl"):
        cache_set(db, "afdb_missing", uniprot, True)
        return None

    pdb_url = plist[0]["pdbUrl"]
    r = requests.get(pdb_url, headers=HEADERS, timeout=30)
    if r.status_code == 404:
        return None
    r.raise_for_status()
    _atomic_write_text(pdb_path, r.text)
    return r.text


def _fetch_pdbe_best_structures(uniprot: str, cache_dir: Path) -> list[dict[str, Any]]:
    """Query PDBe best_structures (CC0) for experimental Cryo-EM / X-Ray coverage."""
    db = _db_path(cache_dir)
    cached = cache_get(db, "pdbe_best", uniprot)
    if cached is not None:
        return cached
    try:
        r = requests.get(f"https://www.ebi.ac.uk/pdbe/api/mappings/best_structures/{uniprot}", headers=HEADERS, timeout=15)
        if r.status_code == 404:
            cache_set(db, "pdbe_best", uniprot, [])
            return []
        if r.status_code != 200:
            return []
        rows = r.json().get(uniprot, [])[:25]
        cache_set(db, "pdbe_best", uniprot, rows)
        return rows
    except Exception:
        return []


def _score_seq_alignment(raw_atoms: list[tuple[int, str, str, float, float, float, str]], offset: int, canonical_seq: str | None, unp_start: int, unp_end: int) -> tuple[float, int]:
    """Score candidate residue-number offset by exact CA amino acid match against canonical UniProt sequence."""
    ca_seen: dict[int, str] = {}
    for seq_num, atom_name, resname, _x, _y, _z, _elem in raw_atoms:
        if atom_name != "CA":
            continue
        u = seq_num + offset
        if unp_start <= u <= unp_end:
            ca_seen[u] = resname
    total = len(ca_seen)
    if total == 0:
        return 0.0, 0
    if not canonical_seq:
        return 1.0, total
    seq_len = len(canonical_seq)
    matches = 0
    for u, r3 in ca_seen.items():
        aa1 = AA3_TO_AA1.get(r3.strip().capitalize(), "?")
        if 1 <= u <= seq_len and canonical_seq[u - 1] == aa1:
            matches += 1
    return matches / total, total


def _extract_chain_pdb_remapped(
    text: str,
    fmt: str,
    chain_id: str,
    unp_start: int,
    unp_end: int,
    pdb_start: int,
    canonical_seq: str | None = None,
) -> tuple[str, dict[int, dict[str, Any]], float]:
    """Extract target chain from PDB or mmCIF and remap residue numbers to canonical UniProt with sequence verification."""
    # Collect raw atoms keyed by both auth_seq_id and (for mmCIF) label_seq_id
    auth_atoms: list[tuple[int, str, str, float, float, float, str]] = []
    label_atoms: list[tuple[int, str, str, float, float, float, str]] = []
    keep_atoms_cif = {"N", "CA", "C", "O", "CB", "OG", "OG1", "OH", "CG", "CD", "CE", "NZ"}

    if fmt == "pdb":
        for line in text.splitlines():
            if not line.startswith("ATOM  "):
                continue
            if line[21:22].strip() != chain_id:
                continue
            alt_loc = line[16:17].strip()
            if alt_loc not in ("", "A", "1"):
                continue
            try:
                raw_seq = int(line[22:26].strip())
                x = float(line[30:38].strip())
                y = float(line[38:46].strip())
                z = float(line[46:54].strip())
            except ValueError:
                continue
            atom_name = line[12:16].strip()
            resname = line[17:20].strip()
            elem = line[76:78].strip() or (atom_name[0] if atom_name else "C")
            auth_atoms.append((raw_seq, atom_name, resname, x, y, z, elem))
    else:
        col_idx: dict[str, int] = {}
        in_atom_loop = False
        col_counter = 0
        for raw_line in text.splitlines():
            line = raw_line.strip()
            if line.startswith("_atom_site."):
                in_atom_loop = True
                col_idx[line.split(".")[1]] = col_counter
                col_counter += 1
                continue
            if in_atom_loop:
                if line.startswith("#") or line.startswith("loop_") or line.startswith("_"):
                    if col_idx:
                        break
                    continue
                if not line.startswith("ATOM"):
                    continue
                parts = line.split()
                try:
                    ch_col = col_idx.get("auth_asym_id", col_idx.get("label_asym_id"))
                    if ch_col is None or parts[ch_col] != chain_id:
                        continue
                    alt_col = col_idx.get("label_alt_id")
                    if alt_col is not None and parts[alt_col] not in (".", "?", "A", "1"):
                        continue
                    atom_name = parts[col_idx["label_atom_id"]].strip('"')
                    if atom_name not in keep_atoms_cif:
                        continue
                    resname = parts[col_idx["label_comp_id"]][:3]
                    x = float(parts[col_idx["Cartn_x"]])
                    y = float(parts[col_idx["Cartn_y"]])
                    z = float(parts[col_idx["Cartn_z"]])
                    elem = parts[col_idx.get("type_symbol", col_idx["label_atom_id"])][:2]
                    if "auth_seq_id" in col_idx:
                        a_str = parts[col_idx["auth_seq_id"]]
                        if a_str.lstrip("-").isdigit():
                            auth_atoms.append((int(a_str), atom_name, resname, x, y, z, elem))
                    if "label_seq_id" in col_idx:
                        l_str = parts[col_idx["label_seq_id"]]
                        if l_str.lstrip("-").isdigit():
                            label_atoms.append((int(l_str), atom_name, resname, x, y, z, elem))
                except (KeyError, IndexError, ValueError):
                    continue

    # Evaluate candidate mappings and strictly pick the sequence-verified alignment!
    # In PDBe best_structures, `start` is mmCIF label_seq_id (1-based entity index), while auth_seq_id is often already UniProt numbering!
    candidates: list[tuple[list[tuple[int, str, str, float, float, float, str]], int]] = []
    if label_atoms:
        candidates.append((label_atoms, unp_start - pdb_start))
    if auth_atoms:
        candidates.append((auth_atoms, 0))
        candidates.append((auth_atoms, unp_start - pdb_start))

    best_atoms: list[tuple[int, str, str, float, float, float, str]] = []
    best_offset = 0
    best_identity = 0.0
    best_count = 0

    for atom_list, off in candidates:
        ident, cnt = _score_seq_alignment(atom_list, off, canonical_seq, unp_start, unp_end)
        if (ident, cnt) > (best_identity, best_count):
            best_identity = ident
            best_count = cnt
            best_atoms = atom_list
            best_offset = off

    # Require >= 80% exact canonical UniProt amino acid identity when sequence is known (prevents shifted coordinates!)
    if canonical_seq and (best_count == 0 or best_identity < 0.80):
        return "", {}, best_identity

    coords: dict[int, dict[str, Any]] = {}
    out_lines: list[str] = []
    atom_serial = 1

    for seq_num, atom_name, resname, x, y, z, elem in best_atoms:
        unp_res = seq_num + best_offset
        if not (unp_start <= unp_res <= unp_end):
            continue
        if unp_res > 9999:
            continue
        out_lines.append(
            f"ATOM  {atom_serial:5d} {atom_name:^4s} {resname:>3s} A{unp_res:4d}    "
            f"{x:8.3f}{y:8.3f}{z:8.3f}  1.00 92.00          {elem:>2s}"
        )
        atom_serial = (atom_serial % 99999) + 1

        if atom_name in ("CA", "CB", "OG", "OG1", "OH"):
            entry = coords.setdefault(unp_res, {"plddt": 92.0})
            if atom_name == "CA":
                entry["ca"] = (x, y, z)
            elif atom_name in ("OG", "OG1", "OH"):
                entry["phos_atom"] = (x, y, z)
            elif atom_name == "CB":
                entry["cb"] = (x, y, z)

    out_lines.append("END")
    return "\n".join(out_lines), coords, round(best_identity, 4)


def fetch_best_3d_structure(
    uniprot: str,
    cache_dir: Path,
    target_pos: int | None = None,
    canonical_seq: str | None = None,
) -> dict[str, Any]:
    """Return best sequence-verified 3D structure (AlphaFold DB v6 primary; PDBe/RCSB Cryo-EM/X-Ray fallback for giant or partial proteins)."""
    af_fallback: dict[str, Any] | None = None
    af_pdb = fetch_alphafold_pdb(uniprot, cache_dir)
    if af_pdb:
        af_coords = parse_pdb_residue_coords(af_pdb)
        af_obj = {
            "has_3d": len(af_coords) > 0,
            "source": "AlphaFold DB v6",
            "license": "CC BY 4.0 (AlphaFold DB v6)",
            "pdb_id": f"AF-{uniprot}-F1",
            "chain": "A",
            "resolution": None,
            "pdb_text": af_pdb,
            "coords": af_coords,
            "target_pos_resolved": (target_pos in af_coords) if target_pos is not None else True,
            "covered_range": [min(af_coords), max(af_coords)] if af_coords else None,
        }
        # Only return AFDB immediately if it covers target_pos (avoids partial AFDB fragments like NF1 1..593!)
        if target_pos is None or target_pos in af_coords:
            return af_obj
        af_fallback = af_obj

    # Experimental RCSB PDB / PDBe fallback for giant proteins (ATM, NF1, BRCA2, APC) or partial AFDB coverage
    candidates = _fetch_pdbe_best_structures(uniprot, cache_dir)
    if not candidates:
        if af_fallback:
            return af_fallback
        return {
            "has_3d": False, "source": "None", "license": "", "pdb_id": None, "chain": None,
            "resolution": None, "pdb_text": None, "coords": {}, "target_pos_resolved": False, "covered_range": None,
        }

    ordered: list[dict[str, Any]] = []
    if target_pos is not None:
        covering = [c for c in candidates if int(c.get("unp_start", 0)) <= target_pos <= int(c.get("unp_end", 0))]
        covering.sort(key=lambda c: (-(int(c["unp_end"]) - int(c["unp_start"])), float(c.get("resolution") or 9.9)))
        ordered.extend(covering[:3])
    if not ordered:
        rest = sorted(candidates, key=lambda c: (-(int(c.get("unp_end", 0)) - int(c.get("unp_start", 0))), float(c.get("resolution") or 9.9)))
        ordered.extend(rest[:2])

    best_partial: dict[str, Any] | None = None

    for chosen in ordered:
        pdb_id = str(chosen["pdb_id"]).lower()
        chain_id = str(chosen["chain_id"])
        unp_start = int(chosen["unp_start"])
        unp_end = int(chosen["unp_end"])
        pdb_start = int(chosen["start"])

        remapped_path = cache_dir / f"PDBE_v2_{uniprot}_{pdb_id}_{chain_id}_{unp_start}_{unp_end}.pdb"
        pdb_text = None
        coords: dict[int, dict[str, Any]] = {}

        if remapped_path.exists():
            pdb_text = remapped_path.read_text(encoding="utf-8")
            coords = parse_pdb_residue_coords(pdb_text)
        else:
            raw_text = None
            fmt = "cif"
            try:
                # Prefer mmCIF when entity length > 999 or PDB unavailable; .pdb first only for compact structures
                if (unp_end - unp_start) <= 1200:
                    r_pdb = requests.get(f"https://files.rcsb.org/download/{pdb_id.upper()}.pdb", headers=HEADERS, timeout=25)
                    if r_pdb.status_code == 200 and "ATOM  " in r_pdb.text:
                        raw_text = r_pdb.text
                        fmt = "pdb"
                if raw_text is None:
                    r_cif = requests.get(f"https://files.rcsb.org/download/{pdb_id.upper()}.cif", headers=HEADERS, timeout=35)
                    if r_cif.status_code == 200:
                        raw_text = r_cif.text
                        fmt = "cif"
            except Exception:
                raw_text = None

            if not raw_text:
                continue

            pdb_text, coords, _ident = _extract_chain_pdb_remapped(
                raw_text, fmt, chain_id, unp_start, unp_end, pdb_start, canonical_seq=canonical_seq
            )
            if coords:
                _atomic_write_text(remapped_path, pdb_text)

        if not coords:
            continue

        resolved = (target_pos in coords) if target_pos is not None else True
        result_obj = {
            "has_3d": True,
            "source": f"Experimental PDB ({chosen.get('experimental_method', 'RCSB')})",
            "license": "CC0 1.0 Public Domain (RCSB PDB / PDBe)",
            "pdb_id": pdb_id.upper(),
            "chain": chain_id,
            "resolution": chosen.get("resolution"),
            "pdb_text": pdb_text,
            "coords": coords,
            "target_pos_resolved": resolved,
            "covered_range": [min(coords), max(coords)],
        }
        if resolved:
            return result_obj
        if best_partial is None or len(coords) > len(best_partial["coords"]):
            best_partial = result_obj

    if best_partial is not None:
        return best_partial
    if af_fallback is not None:
        return af_fallback
    return {
        "has_3d": False, "source": "None", "license": "", "pdb_id": None, "chain": None,
        "resolution": None, "pdb_text": None, "coords": {}, "target_pos_resolved": False, "covered_range": None,
    }


def parse_pdb_residue_coords(pdb_text: str | None) -> dict[int, dict[str, Any]]:
    """Extract per-residue CA and functional sidechain (CB/OH/OG/CA) 3D coordinates + pLDDT."""
    if not pdb_text:
        return {}
    coords: dict[int, dict[str, Any]] = {}
    for line in pdb_text.splitlines():
        if not line.startswith("ATOM  "):
            continue
        atom_name = line[12:16].strip()
        if atom_name not in ("CA", "CB", "OG", "OG1", "OH"):
            continue
        try:
            resseq = int(line[22:26].strip())
            x = float(line[30:38].strip())
            y = float(line[38:46].strip())
            z = float(line[46:54].strip())
            bfac = float(line[60:66].strip())
        except ValueError:
            continue
        entry = coords.setdefault(resseq, {"plddt": bfac})
        if atom_name == "CA":
            entry["ca"] = (x, y, z)
            entry["plddt"] = bfac
        elif atom_name in ("OG", "OG1", "OH"):
            entry["phos_atom"] = (x, y, z)
        elif atom_name == "CB":
            entry["cb"] = (x, y, z)
    return coords


def compute_surface_exposure_3d(coords: dict[int, dict[str, Any]]) -> dict[int, tuple[float, int]]:
    """Compute Durham Neighbor Vector (NV in [0,1], higher = exposed surface) and 10A packing density (CN_10A)."""
    if not coords:
        return {}
    res_ids = [
        r for r in sorted(coords.keys())
        if (coords[r].get("cb") or coords[r].get("ca") or coords[r].get("phos_atom")) is not None
    ]
    if not res_ids:
        return {}
    pts = np.array(
        [coords[r].get("cb") or coords[r].get("ca") or coords[r].get("phos_atom") for r in res_ids],
        dtype=float,
    )
    if len(pts) < 2:
        return {res_ids[0]: (1.0, 0)}

    tree = cKDTree(pts)
    nbr_lists = tree.query_ball_point(pts, r=11.1)
    out: dict[int, tuple[float, int]] = {}
    low, high = 3.3, 11.1

    for i, r_id in enumerate(res_ids):
        nbrs = [j for j in nbr_lists[i] if j != i]
        if not nbrs:
            out[r_id] = (1.0, 0)
            continue
        diffs = pts[nbrs] - pts[i]
        dists = np.linalg.norm(diffs, axis=1)
        valid = dists > 1e-6
        diffs, dists = diffs[valid], dists[valid]
        if len(dists) == 0:
            out[r_id] = (1.0, 0)
            continue
        cn_10 = int(np.sum(dists <= 10.0))
        w = np.where(dists <= low, 1.0, 0.5 * (np.cos(np.pi * (dists - low) / (high - low)) + 1.0))
        unit_vecs = diffs / dists[:, None]
        nv = float(np.linalg.norm(np.sum(unit_vecs * w[:, None], axis=0)) / (np.sum(w) + 1e-9))
        out[r_id] = (round(nv, 4), cn_10)
    return out


def classify_surface_zone(plddt: float | None, nv: float | None, cn_10a: int | None) -> str:
    if plddt is None:
        return "UNKNOWN"
    if plddt < 70.0:
        return "DISORDERED_IDR"
    if nv is None or cn_10a is None:
        return "STRUCTURED_DOMAIN"
    if cn_10a > 14:
        return "BURIED_CORE"
    if nv >= 0.45:
        return "EXPOSED_SURFACE"
    return "INTERMEDIATE_SURFACE"


def _euclidean(a: tuple[float, float, float], b: tuple[float, float, float]) -> float:
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2 + (a[2] - b[2]) ** 2)


def compute_3d_spatial_neighbors(
    mut_pos: int,
    unified_sites: dict[int, dict[str, Any]],
    coords: dict[int, dict[str, Any]],
    max_angstroms: float = 8.0,
) -> list[dict[str, Any]]:
    """Find all high-confidence phosphosites (S/T/Y) within `max_angstroms` in 3D folded space."""
    if mut_pos not in coords:
        return []
    m_rec = coords[mut_pos]
    m_pt = m_rec.get("cb") or m_rec.get("ca")
    if not m_pt:
        return []

    neighbors = []
    for sp, site in unified_sites.items():
        if not site.get("is_high_confidence"):
            continue
        if sp not in coords:
            continue
        s_rec = coords[sp]
        s_pt = s_rec.get("phos_atom") or s_rec.get("cb") or s_rec.get("ca")
        if not s_pt:
            continue
        dist = 0.0 if mut_pos == sp else _euclidean(m_pt, s_pt)
        if dist <= max_angstroms:
            lin_dist = abs(mut_pos - sp)
            neighbors.append({
                "site_pos": sp,
                "site_aa": site["aa"],
                "distance_angstroms": round(dist, 2),
                "linear_distance": lin_dist,
                "is_long_range_3d": lin_dist > 7,
                "confidence_class": site["confidence_class"],
                "site_confidence": site["site_confidence"],
                "top_kinase": site.get("top_kinase_name") or ("Tyrosine Kinase (UniProt pY)" if site["aa"] == "Y" else ""),
                "is_tyrosine": site["aa"] == "Y",
                "is_novel_kinome": site.get("is_novel_kinome", False),
                "site_plddt": round(s_rec.get("plddt", 0.0), 1),
            })

    neighbors.sort(key=lambda x: x["distance_angstroms"])
    return neighbors


def detect_denovo_phosphosite(pos: int, ref: str, alt: str, sequence: str) -> dict[str, Any] | None:
    """Detect whether a mutation introduces a brand-new S/T/Y residue inside a canonical kinase motif."""
    if ref in ("S", "T", "Y") or alt not in ("S", "T", "Y"):
        return None
    idx = pos - 1
    n = len(sequence)
    if not (0 <= idx < n):
        return None

    prev3 = sequence[idx - 3] if idx >= 3 else ""
    prev2 = sequence[idx - 2] if idx >= 2 else ""
    prev1 = sequence[idx - 1] if idx >= 1 else ""
    next1 = sequence[idx + 1] if idx + 1 < n else ""
    next2 = sequence[idx + 2] if idx + 2 < n else ""
    next3 = sequence[idx + 3] if idx + 3 < n else ""

    motifs = []
    if alt in ("S", "T"):
        if next1 == "P":
            motifs.append("De novo S/T-P motif (CDK / MAPK / GSK3)")
        if next1 == "Q":
            motifs.append("De novo S/T-Q motif (ATM / ATR DNA damage)")
        if prev3 in ("R", "K"):
            motifs.append("De novo R/K-X-X-S/T basophilic motif (AKT / PKA / CHEK / CAMK)")
        if next3 in ("D", "E") and (next1 in ("D", "E") or next2 in ("D", "E")):
            motifs.append("De novo S/T-X-X-D/E acidophilic motif (CK2)")
    elif alt == "Y":
        if prev1 in ("D", "E") or prev2 in ("D", "E") or prev3 in ("D", "E"):
            motifs.append("De novo acidic Tyrosine motif (SRC / RTK kinase substrate)")
        if next3 in ("M", "I", "L", "V"):
            motifs.append("De novo Y-X-X-Φ motif (SH2 / PI3K / RTK docking)")

    if not motifs:
        return None

    w_start = max(0, idx - 7)
    w_end = min(n, idx + 8)
    mut_window = sequence[w_start:idx] + f"[{alt}]" + sequence[idx + 1:w_end]
    return {"created_residue": alt, "motifs": motifs, "mutated_window": mut_window}


def fetch_gnomad_and_clinvar_variant(
    gene: str,
    ref1: str,
    pos: int,
    alt1: str,
    cache_dir: Path,
) -> dict[str, Any]:
    """Query MyVariant.info (hg38) with SQLite cache for ClinVar status + gnomAD Exome/Genome AF."""
    key = f"{gene}_{ref1}{pos}{alt1}"
    db = _db_path(cache_dir)
    cached = cache_get(db, "myvar_hg38", key)
    if cached is not None:
        return cached

    ref3 = AA1_TO_AA3.get(ref1, "")
    alt3 = AA1_TO_AA3.get(alt1, "")
    hgvs_frag = f"p.{ref3}{pos}{alt3}"

    result: dict[str, Any] = {
        "clinvar_id": None,
        "clinvar_significance": "Not in ClinVar",
        "conditions": [],
        "gnomad_exome_af": None,
        "gnomad_genome_af": None,
        "max_gnomad_af": None,
        "pm2_rare": True,
        "bs1_common": False,
        "source_license": "Public Domain (ClinVar) + MIT/Open Summary (gnomAD via MyVariant)",
    }

    try:
        url = (
            f"https://myvariant.info/v1/query"
            f"?q=clinvar.gene.symbol:{gene}%20AND%20clinvar.hgvs.protein:*{hgvs_frag}*"
            f"&assembly=hg38"
            f"&fields=clinvar.variant_id,clinvar.rcv.clinical_significance,"
            f"clinvar.rcv.conditions.name,gnomad_exome.af.af,gnomad_genome.af.af"
            f"&size=3"
        )
        r = requests.get(url, headers=HEADERS, timeout=15)
        r.raise_for_status()
        hits = r.json().get("hits", [])
        if hits:
            h = hits[0]
            cv = h.get("clinvar", {})
            result["clinvar_id"] = cv.get("variant_id")
            rcv = cv.get("rcv", [])
            if isinstance(rcv, dict):
                rcv = [rcv]
            sigs, conds = [], []
            for item in rcv:
                if isinstance(item, dict):
                    cs = item.get("clinical_significance")
                    if isinstance(cs, str):
                        sigs.append(cs)
                    c = item.get("conditions")
                    if isinstance(c, dict) and c.get("name"):
                        conds.append(c["name"])
                    elif isinstance(c, list):
                        for ci in c:
                            if isinstance(ci, dict) and ci.get("name"):
                                conds.append(ci["name"])
            if sigs:
                result["clinvar_significance"] = "; ".join(sorted(set(sigs)))
            result["conditions"] = sorted({c for c in conds if c.lower() not in ("not provided", "not specified")})[:4]

            ge = h.get("gnomad_exome", {}).get("af", {}).get("af") if isinstance(h.get("gnomad_exome"), dict) else None
            gg = h.get("gnomad_genome", {}).get("af", {}).get("af") if isinstance(h.get("gnomad_genome"), dict) else None
            if isinstance(ge, (int, float)):
                result["gnomad_exome_af"] = float(ge)
            if isinstance(gg, (int, float)):
                result["gnomad_genome_af"] = float(gg)

            afs = [x for x in (result["gnomad_exome_af"], result["gnomad_genome_af"]) if x is not None]
            if afs:
                mx = max(afs)
                result["max_gnomad_af"] = mx
                result["pm2_rare"] = mx < 1e-4
                result["bs1_common"] = mx >= 1e-2
    except Exception:
        return result

    cache_set(db, "myvar_hg38", key, result)
    return result


def fetch_civic_evidence(gene: str, variant_label: str, cache_dir: Path) -> dict[str, Any]:
    """Query live CIViC GraphQL v2 API (CC0/MIT) with SQLite cache."""
    key = f"{gene}_{variant_label}"
    db = _db_path(cache_dir)
    cached = cache_get(db, "civic_v2", key)
    if cached is not None:
        return cached

    q = """
    query($g: String!, $v: String) {
      exact: browseVariants(featureName: $g, variantName: $v, first: 3) {
        nodes { id name featureName evidenceItemCount link diseases { name } therapies { name } }
      }
      gene_top: browseVariants(featureName: $g, first: 5) {
        totalCount
        nodes { id name evidenceItemCount diseases { name } therapies { name } }
      }
    }
    """
    out: dict[str, Any] = {
        "exact_match": None,
        "gene_total_variants": 0,
        "gene_diseases": [],
        "gene_therapies": [],
        "license": "CC0 / MIT (CIViC v2 API)",
    }
    try:
        r = requests.post(
            "https://civicdb.org/api/graphql",
            json={"query": q, "variables": {"g": gene, "v": variant_label}},
            headers=HEADERS,
            timeout=15,
        )
        r.raise_for_status()
        data = r.json().get("data", {})
        for n in data.get("exact", {}).get("nodes", []):
            if str(n.get("name", "")).upper() == variant_label.upper():
                out["exact_match"] = {
                    "id": n["id"],
                    "name": n["name"],
                    "evidence_count": n.get("evidenceItemCount", 0),
                    "url": f"https://civicdb.org{n.get('link', '')}",
                    "diseases": [d["name"] for d in n.get("diseases", [])[:5]],
                    "therapies": [t["name"] for t in n.get("therapies", [])[:5]],
                }
                break

        gtop = data.get("gene_top", {})
        out["gene_total_variants"] = gtop.get("totalCount", 0)
        ds, th = set(), set()
        for n in gtop.get("nodes", []):
            for d in n.get("diseases", []):
                ds.add(d["name"])
            for t in n.get("therapies", []):
                th.add(t["name"])
        out["gene_diseases"] = sorted(ds)[:6]
        out["gene_therapies"] = sorted(th)[:6]
    except Exception:
        return out

    cache_set(db, "civic_v2", key, out)
    return out


def fetch_opentargets_drugs(target_symbol: str, cache_dir: Path) -> dict[str, Any]:
    """Query live Open Targets GraphQL v4 API (CC0 1.0) with SQLite cache."""
    sym = target_symbol.strip().upper()
    if not sym:
        return {"target": "", "drug_count": 0, "drugs": [], "license": "CC0 1.0 (Open Targets)"}

    db = _db_path(cache_dir)
    cached = cache_get(db, "opentargets_v4", sym)
    if cached is not None:
        return cached

    q = """
    query($q: String!) {
      search(queryString: $q, entityNames: ["target"], page: {index: 0, size: 1}) {
        hits {
          id
          name
          object {
            ... on Target {
              approvedSymbol
              drugAndClinicalCandidates {
                count
                rows {
                  maxClinicalStage
                  drug { id name }
                  diseases { disease { name } }
                }
              }
            }
          }
        }
      }
    }
    """
    out: dict[str, Any] = {
        "target": sym,
        "ensembl_id": None,
        "drug_count": 0,
        "drugs": [],
        "license": "CC0 1.0 / Apache 2.0 (Open Targets Platform v4)",
    }
    try:
        r = requests.post(
            "https://api.platform.opentargets.org/api/v4/graphql",
            json={"query": q, "variables": {"q": sym}},
            headers=HEADERS,
            timeout=15,
        )
        r.raise_for_status()
        hits = r.json().get("data", {}).get("search", {}).get("hits", [])
        if hits:
            obj = hits[0].get("object", {})
            if obj.get("approvedSymbol", "").upper() == sym:
                out["ensembl_id"] = hits[0].get("id")
                dc = obj.get("drugAndClinicalCandidates", {})
                out["drug_count"] = dc.get("count", 0)
                seen = set()
                drugs = []
                for row in dc.get("rows", []):
                    d = row.get("drug") or {}
                    name = d.get("name")
                    if not name or name in seen:
                        continue
                    seen.add(name)
                    dis = [x["disease"]["name"] for x in (row.get("diseases") or []) if x.get("disease")][:2]
                    drugs.append({
                        "name": name,
                        "chembl_id": d.get("id"),
                        "stage": row.get("maxClinicalStage") or "Clinical",
                        "indications": dis,
                    })
                    if len(drugs) >= 8:
                        break
                out["drugs"] = drugs
    except Exception:
        return out

    cache_set(db, "opentargets_v4", sym, out)
    return out


def compute_acmg_research_tags(
    is_structured: bool,
    surface_zone: str,
    impact_type: str,
    spatial_3d_hits: list[dict[str, Any]],
    denovo_hit: dict[str, Any] | None,
    gnomad_info: dict[str, Any],
    am_score: float | None,
    mavedb_info: dict[str, Any] | None = None,
    somatic_info: dict[str, Any] | None = None,
    delta_motif: dict[str, Any] | None = None,
    pdbe_info: dict[str, Any] | None = None,
    calibrated_v2: dict[str, Any] | None = None,
) -> list[dict[str, str]]:
    """Produce transparent, research-only ACMG/AMP-aligned evidence hints (NOT a clinical diagnosis)."""
    tags = []

    if calibrated_v2 and calibrated_v2.get("acmg_bayesian_tier") not in (None, "Indeterminate"):
        tier = calibrated_v2["acmg_bayesian_tier"]
        lvl = "moderate" if tier in ("PP3_Strong", "PP3_Moderate") else ("benign" if tier.startswith("BP4_") else "supporting")
        ci = calibrated_v2.get("lr_ci95") or [1.0, 1.0]
        tags.append({
            "code": f"{tier} (Kinome-VUS v2.0 Bayesian OddsPath)",
            "level": lvl,
            "reason": (
                f"Calibrated P(Path)={calibrated_v2['p_pathogenic']:.3f} | "
                f"LR+={calibrated_v2['lr_plus']:.2f} [95% CI {ci[0]:.2f}-{ci[1]:.2f}] "
                f"({calibrated_v2['bayesian_points']:+d} Bayesian pts; ClinGen/Pejaver 2022 thresholds)."
            ),
        })

    if mavedb_info and mavedb_info.get("has_wetlab_data"):
        if mavedb_info.get("any_damaging"):
            m0 = next((m for m in mavedb_info["measurements"] if m["damaging"]), mavedb_info["measurements"][0])
            tags.append({
                "code": "PS3 (Wet-Lab Experimental LOF — MaveDB)",
                "level": "moderate",
                "reason": f"{m0['assay_name']}: score={m0['score']} (cutoff {m0['cutoff']}; PathMed={m0['path_median']}, BenMed={m0['ben_median']}).",
            })
        else:
            m0 = mavedb_info["measurements"][0]
            tags.append({
                "code": "BS3 (Wet-Lab Neutral in Assay — MaveDB)",
                "level": "benign",
                "reason": f"{m0['assay_name']}: score={m0['score']} (normal/neutral range in this assay; verify cell/kinase context).",
            })

    if pdbe_info and (pdbe_info.get("is_drug_ligand_pocket") or pdbe_info.get("is_cofactor_atp_pocket")):
        ligs = [d["code"] for d in (pdbe_info.get("drug_ligands") or [])] + [c["code"] for c in (pdbe_info.get("cofactor_ligands") or [])]
        tags.append({
            "code": "PM1_DRUG_POCKET (PDBe-KB 3D Ligand/ATP Pocket)",
            "level": "moderate",
            "reason": f"Experimental Cryo-EM/X-Ray binding pocket ({', '.join(ligs[:4])}; OR=17.2x-25.4x across 150 genes, CC0 commercial-safe).",
        })
    elif pdbe_info and pdbe_info.get("is_ppi_interface"):
        partners = [f"{p['partner_name']} ({p['partner_acc']})" for p in (pdbe_info.get("ppi_partners") or [])[:2]]
        tags.append({
            "code": "PM1_PPI_INTERFACE (PDBe-KB 3D Protein Interface)",
            "level": "supporting",
            "reason": f"Experimental 3D biological PPI interface with {', '.join(partners)} (exposed-surface OR=3.75x, CC0 commercial-safe).",
        })

    if is_structured and (
        impact_type in ("DIRECT_PHOSPHO_ABOLITION", "DIRECT_PHOSPHOMIMETIC", "MOTIF_KEY_POSITION", "SPATIAL_3D_PROXIMAL")
        or any(h["distance_angstroms"] <= 6.0 for h in spatial_3d_hits)
    ):
        zone_note = (
            "EXPOSED SURFACE pure signaling switch (OR=4.55–10.93)"
            if surface_zone == "EXPOSED_SURFACE"
            else "Structured 3D domain (pLDDT>=70, OR=6.81–7.57; Adj. OR=2.06–3.56)"
        )
        tags.append({"code": "PM1 (3D Phosphosite / Motif Pocket)", "level": "moderate", "reason": zone_note})

    if gnomad_info.get("bs1_common"):
        tags.append({
            "code": "BS1 (Common Population Variant)",
            "level": "benign",
            "reason": f"High gnomAD allele frequency ({gnomad_info['max_gnomad_af']:.4g}); likely benign polymorphism.",
        })
    elif gnomad_info.get("pm2_rare"):
        af = gnomad_info.get("max_gnomad_af")
        af_txt = "absent in gnomAD" if af is None else f"gnomAD AF={af:.2e} (<1e-4)"
        tags.append({
            "code": "PM2_Supporting",
            "level": "supporting",
            "reason": f"Ultra-rare or absent in population databases ({af_txt}).",
        })

    if somatic_info and (somatic_info.get("exact_variant_tumors", 0) >= 1 or somatic_info.get("is_somatic_hotspot")):
        tags.append({
            "code": "SOMATIC_TUMOR_RECURRENCE (cBioPortal)",
            "level": "warning" if somatic_info.get("exact_variant_tumors", 0) >= 2 else "info",
            "reason": f"Observed in {somatic_info['exact_variant_tumors']} exact tumors ({somatic_info['same_codon_tumors']} at same codon) in MSK-IMPACT (10,945 tumors).",
        })

    if am_score is not None and am_score >= 0.564:
        tags.append({
            "code": "PP3 (AlphaMissense Concordant)",
            "level": "supporting",
            "reason": f"AlphaMissense pathogenicity score = {am_score:.3f} (>=0.564).",
        })
    elif (am_score is not None and am_score < 0.564) and is_structured and impact_type in (
        "DIRECT_PHOSPHO_ABOLITION", "DIRECT_PHOSPHOMIMETIC", "MOTIF_KEY_POSITION", "SPATIAL_3D_PROXIMAL"
    ):
        tags.append({
            "code": "SIGNALLING_BLINDSPOT_ALERT",
            "level": "warning",
            "reason": f"AlphaMissense scored {am_score:.3f} (<0.564), yet variant hits a structured 3D kinase switch (validated OR=3.47–4.55 among AM<0.564).",
        })

    if delta_motif and delta_motif.get("effect") in ("SEVERE_MOTIF_LOSS", "DE_NOVO_MOTIF_GAIN"):
        tags.append({
            "code": f"DELTA_MOTIF ({delta_motif['effect']})",
            "level": "info",
            "reason": f"{delta_motif['best_family']}: WT={delta_motif['wt_score']} -> Mut={delta_motif['mut_score']} (Δ={delta_motif['delta']:+.2f}, MIT commercial-safe).",
        })

    if denovo_hit:
        tags.append({
            "code": "DE_NOVO_PHOSPHO_MOTIF",
            "level": "info",
            "reason": "; ".join(denovo_hit["motifs"]),
        })

    return tags
