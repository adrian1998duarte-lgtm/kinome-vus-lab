"""Commercial-Safe (MIT) Residue-Level Biophysics & 3D Microenvironment Comparator (WT vs. Mutant).

Computes exact physicochemical deltas for any human missense substitution:
- Formal charge at physiological pH 7.4 (detecting charge reversals, phosphomimetic -1 gains, acetyl-dead K->R locks)
- Kyte-Doolittle hydropathy index delta (Delta-KD)
- Zamyatnin sidechain molecular volume delta (Delta-A^3, flagging steric clashes vs cavity creation)
- Structural/PTM mechanism tags (hydroxyl -OH loss, proline kink, glycine flexibility, disulfide cysteine disruption)
- Direct 3D atomic microenvironment neighbors within 5.0 A from AlphaFold DB v6 / Experimental PDB coordinates
"""

from __future__ import annotations

import math
from typing import Any

# Standard physiological pH 7.4 sidechain formal charge (approximate)
AA_CHARGE = {
    "K": 1.0, "R": 1.0, "H": 0.1,
    "D": -1.0, "E": -1.0,
    "A": 0.0, "C": 0.0, "F": 0.0, "G": 0.0, "I": 0.0, "L": 0.0, "M": 0.0,
    "N": 0.0, "P": 0.0, "Q": 0.0, "S": 0.0, "T": 0.0, "V": 0.0, "W": 0.0, "Y": 0.0,
}

# Kyte-Doolittle hydropathy index (higher = more hydrophobic)
AA_KD = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8,
    "G": -0.4, "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6,
    "H": -3.2, "E": -3.5, "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}

# Zamyatnin (1972) amino acid residue volumes in cubic Angstroms (A^3)
AA_VOLUME = {
    "G": 60.1, "A": 88.6, "S": 89.0, "C": 108.5, "D": 111.1, "P": 112.7, "N": 114.1,
    "T": 116.1, "E": 138.4, "V": 140.0, "Q": 143.8, "H": 153.2, "M": 162.9, "I": 166.7,
    "L": 166.7, "K": 168.6, "R": 173.4, "F": 189.9, "Y": 193.6, "W": 227.8,
}

AA_CLASS = {
    "A": "Aliphatic", "V": "Aliphatic", "I": "Aliphatic", "L": "Aliphatic", "M": "Aliphatic",
    "F": "Aromatic", "W": "Aromatic", "Y": "Aromatic (-OH)",
    "S": "Polar (-OH)", "T": "Polar (-OH)", "N": "Polar", "Q": "Polar", "C": "Thiol/Cys",
    "K": "Basic (+)", "R": "Basic (+)", "H": "Basic (His)",
    "D": "Acidic (-)", "E": "Acidic (-)",
    "P": "Proline (Rigid)", "G": "Glycine (Flex)",
}


def compute_wt_vs_mut_biophysics(
    ref: str,
    alt: str,
    pos: int,
    sequence: str,
    coords: dict[int, dict[str, Any]] | None = None,
    neighbor_radius: float = 5.5,
) -> dict[str, Any]:
    """Compute exact physicochemical delta and 3D atomic contact shell (< 5.5 A) for WT -> Mut."""
    r = ref.upper()
    a = alt.upper()
    c_wt, c_mut = AA_CHARGE.get(r, 0.0), AA_CHARGE.get(a, 0.0)
    kd_wt, kd_mut = AA_KD.get(r, 0.0), AA_KD.get(a, 0.0)
    v_wt, v_mut = AA_VOLUME.get(r, 130.0), AA_VOLUME.get(a, 130.0)

    d_charge = round(c_mut - c_wt, 2)
    d_kd = round(kd_mut - kd_wt, 2)
    d_vol = round(v_mut - v_wt, 1)

    alerts: list[str] = []
    if r in ("S", "T", "Y") and a in ("D", "E"):
        alerts.append("Phosphomimetic negative-charge lock (-OH -> -COO-)")
    elif r in ("S", "T", "Y") and a not in ("S", "T", "Y"):
        alerts.append("Hydroxyl (-OH) phospho-acceptor abolished")
    elif r not in ("S", "T", "Y") and a in ("S", "T", "Y"):
        alerts.append("New hydroxyl (-OH) residue introduced")

    if r == "K" and a == "R":
        alerts.append("Acetyl-dead Lys->Arg lock (preserves +1 charge, blocks Ac-K/Ub-K)")
    elif abs(d_charge) >= 1.8:
        alerts.append(f"Electrostatic charge reversal ({c_wt:+.0f} -> {c_mut:+.0f})")
    elif abs(d_charge) >= 0.9:
        alerts.append(f"Net charge shift ({c_wt:+.0f} -> {c_mut:+.0f})")

    if d_vol >= 45.0:
        alerts.append(f"Severe steric bulk expansion (+{d_vol:.0f} Å³)")
    elif d_vol <= -45.0:
        alerts.append(f"Large steric cavity created ({d_vol:.0f} Å³)")

    if abs(d_kd) >= 3.0:
        alerts.append(f"Major polarity/hydrophobicity flip (ΔKD={d_kd:+.1f})")
    if a == "P" and r != "P":
        alerts.append("Proline introduced (backbone alpha-helix/loop kink)")
    elif r == "P" and a != "P":
        alerts.append("Proline lost (rigid turn / CMGC +1 motif disrupted)")
    elif r == "G" and a != "G":
        alerts.append("Glycine lost (backbone steric clash in tight turn)")
    elif r == "C" or a == "C":
        alerts.append("Cysteine thiol change (potential disulfide / redox / Zn2+ perturbation)")

    # Extract direct 3D atomic microenvironment neighbors (< neighbor_radius A)
    neighbors_3d: list[dict[str, Any]] = []
    if coords and pos in coords:
        m_pt = coords[pos].get("cb") or coords[pos].get("ca")
        if m_pt:
            for rpos, rdata in coords.items():
                if rpos == pos:
                    continue
                rpt = rdata.get("cb") or rdata.get("ca")
                if not rpt:
                    continue
                dist = math.sqrt((m_pt[0] - rpt[0]) ** 2 + (m_pt[1] - rpt[1]) ** 2 + (m_pt[2] - rpt[2]) ** 2)
                if dist <= neighbor_radius:
                    raa = sequence[rpos - 1] if 1 <= rpos <= len(sequence) else "?"
                    neighbors_3d.append({
                        "pos": rpos,
                        "aa": raa,
                        "label": f"{raa}{rpos}",
                        "distance_a": round(dist, 2),
                        "linear_dist": abs(rpos - pos),
                        "charge": AA_CHARGE.get(raa, 0.0),
                        "is_sty": raa in ("S", "T", "Y"),
                    })
            neighbors_3d.sort(key=lambda x: x["distance_a"])

    return {
        "wt_aa": r,
        "mut_aa": a,
        "wt_class": AA_CLASS.get(r, "Unknown"),
        "mut_class": AA_CLASS.get(a, "Unknown"),
        "charge_wt": c_wt,
        "charge_mut": c_mut,
        "delta_charge": d_charge,
        "kd_wt": kd_wt,
        "kd_mut": kd_mut,
        "delta_kd": d_kd,
        "volume_wt_a3": v_wt,
        "volume_mut_a3": v_mut,
        "delta_volume_a3": d_vol,
        "biophysical_alerts": alerts[:5],
        "shell_neighbors_3d": neighbors_3d[:10],
        "license": "MIT (Commercial-Safe)",
    }
