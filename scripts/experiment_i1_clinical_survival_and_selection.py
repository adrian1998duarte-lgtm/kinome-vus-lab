"""Experiment I-1: Real-World Clinical Survival & Somatic Clonal Selection Across >21,000 Cancer Patients.

Integrates ALL somatic missense mutations and clinical Overall Survival (OS_MONTHS, OS_STATUS,
CANCER_TYPE, TMB_NONSYNONYMOUS) across:
- MSK-IMPACT 2017 (10,945 metastatic cancer tumors)
- ALL 32 TCGA Pan-Cancer Atlas 2018 cohorts (~10,967 primary cancer tumors)

Analyses (strictly canonical-sequence verified across our 100 oncology genes):
1. In Vivo Human Tumor Positive Selection & Somatic Recurrence (>=2 and >=5 independent patients):
   tests whether 3D structural gating (pLDDT >= 70), pure exposed-surface phosphosites (NV >= 0.45, CN <= 14),
   and PDBe-KB 3D PPI/Drug-Pocket synergy drive clonal hotspot selection in real human tumors, and identifies
   AlphaMissense-blindspot ClinVar VUS recurrently mutated across MSK-IMPACT + TCGA patients.
2. Cancer-Type-Stratified Overall Survival (Kaplan-Meier + Mantel-Haenszel Log-Rank + exact Breslow
   Stratified Cox Proportional Hazards adjusting for CANCER_TYPE strata and log1p(TMB)), tested
   independently in MSK-IMPACT (metastatic) and TCGA Pan-Cancer Atlas (primary).
"""

from __future__ import annotations

import gzip
import json
import math
import re
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Any

import numpy as np
import requests
from scipy.optimize import minimize
from scipy.stats import chi2, fisher_exact, norm

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.academic_plugins.alphafold_kinome import fetch_alphafold_kinome, fetch_alphamissense_scores
from src.core.analyzer import build_unified_phosphosites
from src.core.clients_commercial import fetch_alphafold_plddt, fetch_uniprot_protein
from src.core.panel_100 import load_panel_100
from src.core.pdbe_kb_client import fetch_pdbe_kb_3d_sites
from src.core.spatial_and_clinical import (
    compute_3d_spatial_neighbors,
    compute_surface_exposure_3d,
    fetch_alphafold_pdb,
    parse_pdb_residue_coords,
)

HEADERS = {"User-Agent": "KinomeVUSLab-ClinicalSurvival/2.1", "Accept": "application/json", "Content-Type": "application/json"}
MISSENSE_RE = re.compile(r"^([ACDEFGHIKLMNPQRSTVWY])(\d+)([ACDEFGHIKLMNPQRSTVWY])$")


def _fetch_tcga_study_ids(raw_dir: Path) -> list[str]:
    cache = raw_dir / "clinical_i1_tcga_studies.json"
    if cache.exists():
        return json.loads(cache.read_text(encoding="utf-8"))
    r = requests.get("https://www.cbioportal.org/api/studies?keyword=pan_can_atlas_2018", headers=HEADERS, timeout=20)
    r.raise_for_status()
    ids = sorted(s["studyId"] for s in r.json() if s["studyId"].endswith("_tcga_pan_can_atlas_2018"))
    cache.write_text(json.dumps(ids, indent=2), encoding="utf-8")
    return ids


def _fetch_study_bundle(study_id: str, entrez_ids: list[int], raw_dir: Path) -> dict[str, Any]:
    """Fetch & cache patient OS, sample CANCER_TYPE/TMB, and 100-gene somatic mutations for one cBioPortal study."""
    cache = raw_dir / f"clinical_i1_bundle_{study_id}.json.gz"
    if cache.exists():
        with gzip.open(cache, "rt", encoding="utf-8") as gz:
            return json.load(gz)

    # 1. Patient-level Overall Survival
    patients: dict[str, dict[str, Any]] = {}
    r_p = requests.post(
        f"https://www.cbioportal.org/api/studies/{study_id}/clinical-data/fetch?clinicalDataType=PATIENT",
        json={"attributeIds": ["OS_MONTHS", "OS_STATUS"]},
        headers=HEADERS,
        timeout=45,
    )
    if r_p.status_code == 200:
        for row in r_p.json():
            pid = row.get("patientId")
            attr = row.get("clinicalAttributeId")
            val = row.get("value")
            if not pid or not attr or val in (None, "", "NA", "[Not Available]"):
                continue
            p = patients.setdefault(pid, {})
            if attr == "OS_MONTHS":
                try:
                    fv = float(val)
                    if math.isfinite(fv) and fv >= 0:
                        p["os_months"] = fv
                except ValueError:
                    pass
            elif attr == "OS_STATUS":
                p["os_event"] = 1 if str(val).startswith("1") or "DECEASED" in str(val).upper() else 0

    # 2. Sample-level CANCER_TYPE & TMB
    samples: dict[str, dict[str, Any]] = {}
    r_s = requests.post(
        f"https://www.cbioportal.org/api/studies/{study_id}/clinical-data/fetch?clinicalDataType=SAMPLE",
        json={"attributeIds": ["CANCER_TYPE", "TMB_NONSYNONYMOUS"]},
        headers=HEADERS,
        timeout=45,
    )
    if r_s.status_code == 200:
        for row in r_s.json():
            sid = row.get("sampleId")
            pid = row.get("patientId")
            attr = row.get("clinicalAttributeId")
            val = row.get("value")
            if not sid or not attr:
                continue
            s = samples.setdefault(sid, {"patientId": pid})
            if attr == "CANCER_TYPE":
                s["cancer_type"] = str(val)
            elif attr == "TMB_NONSYNONYMOUS":
                try:
                    fv = float(val)
                    if math.isfinite(fv) and fv >= 0:
                        s["tmb"] = fv
                except ValueError:
                    pass

    # Map sample-level attributes back to patientId (first tumor sample per patient)
    for sid, sinfo in samples.items():
        pid = sinfo.get("patientId")
        if pid and pid in patients:
            if "cancer_type" not in patients[pid] and sinfo.get("cancer_type"):
                patients[pid]["cancer_type"] = sinfo["cancer_type"]
            if "tmb" not in patients[pid] and sinfo.get("tmb") is not None:
                patients[pid]["tmb"] = sinfo["tmb"]
    # Fallback cancer type = TCGA study prefix
    default_ct = study_id.split("_")[0].upper()
    for p in patients.values():
        p.setdefault("cancer_type", default_ct)

    # 3. Somatic mutations across our 100 oncology genes
    muts_slim: list[tuple[str, int, str, str]] = []  # (patientId, entrezId, proteinChange, mutType)
    r_m = requests.post(
        f"https://www.cbioportal.org/api/molecular-profiles/{study_id}_mutations/mutations/fetch",
        json={"entrezGeneIds": entrez_ids, "sampleListId": f"{study_id}_all"},
        headers=HEADERS,
        timeout=90,
    )
    if r_m.status_code == 200:
        for m in r_m.json():
            pid = m.get("patientId")
            eid = m.get("entrezGeneId")
            pchg = m.get("proteinChange")
            mtyp = m.get("mutationType")
            if pid and eid and pchg:
                muts_slim.append((pid, int(eid), str(pchg), str(mtyp or "")))

    bundle = {"study_id": study_id, "patients": patients, "mutations": muts_slim}
    with gzip.open(cache, "wt", encoding="utf-8") as gz:
        json.dump(bundle, gz)
    return bundle


def _kaplan_meier_and_logrank(t1: np.ndarray, e1: np.ndarray, t0: np.ndarray, e0: np.ndarray) -> dict[str, Any]:
    """Exact Kaplan-Meier survival curves + Mantel-Haenszel Log-Rank test."""
    def _km_curve(times: np.ndarray, events: np.ndarray) -> tuple[float | None, list[dict[str, float]]]:
        if len(times) == 0:
            return None, []
        uniq = np.sort(np.unique(times[events == 1]))
        s = 1.0
        med = None
        grid_t = [0, 6, 12, 18, 24, 36, 48, 60]
        pts = [{"month": 0.0, "surv": 1.0}]
        g_idx = 1
        for tu in uniq:
            while g_idx < len(grid_t) and grid_t[g_idx] < tu:
                pts.append({"month": float(grid_t[g_idx]), "surv": round(s, 4)})
                g_idx += 1
            n_at_risk = float(np.sum(times >= tu))
            d_ev = float(np.sum((times == tu) & (events == 1)))
            if n_at_risk > 0:
                s *= (1.0 - d_ev / n_at_risk)
            if med is None and s <= 0.5:
                med = round(float(tu), 2)
        while g_idx < len(grid_t):
            if np.max(times) >= grid_t[g_idx]:
                pts.append({"month": float(grid_t[g_idx]), "surv": round(s, 4)})
            g_idx += 1
        return med, pts

    med1, km1 = _km_curve(t1, e1)
    med0, km0 = _km_curve(t0, e0)

    # Mantel-Haenszel Log-Rank
    all_t = np.concatenate([t1, t0])
    all_e = np.concatenate([e1, e0])
    ev_times = np.sort(np.unique(all_t[all_e == 1]))
    O1 = 0.0
    E1 = 0.0
    V1 = 0.0
    for tu in ev_times:
        n1 = float(np.sum(t1 >= tu))
        n0 = float(np.sum(t0 >= tu))
        n = n1 + n0
        if n <= 1:
            continue
        d1 = float(np.sum((t1 == tu) & (e1 == 1)))
        d0 = float(np.sum((t0 == tu) & (e0 == 1)))
        d = d1 + d0
        O1 += d1
        E1 += d * (n1 / n)
        V1 += (n1 * n0 * d * (n - d)) / (n * n * (n - 1.0))

    stat = ((O1 - E1) ** 2) / V1 if V1 > 1e-12 else 0.0
    pval = float(chi2.sf(stat, df=1))
    return {
        "n_case": int(len(t1)),
        "events_case": int(np.sum(e1)),
        "median_os_case_mo": med1,
        "km_case": km1,
        "n_ctrl": int(len(t0)),
        "events_ctrl": int(np.sum(e0)),
        "median_os_ctrl_mo": med0,
        "km_ctrl": km0,
        "logrank_chi2": round(float(stat), 3),
        "logrank_p": float(f"{pval:.4e}"),
    }


def _stratified_cox_ph(
    times: np.ndarray,
    events: np.ndarray,
    strata: list[str],
    X: np.ndarray,
) -> dict[str, Any]:
    """Exact Breslow Stratified Cox Proportional Hazards regression (adjusting for CANCER_TYPE strata + TMB)."""
    if len(times) < 40 or int(np.sum(events)) < 15:
        return {"insufficient": True}

    # Group indices by stratum (require >= 2 events in stratum to contribute information)
    st_groups: list[tuple[np.ndarray, np.ndarray, np.ndarray]] = []
    by_st: dict[str, list[int]] = {}
    for i, s in enumerate(strata):
        by_st.setdefault(s, []).append(i)
    for idxs in by_st.values():
        arr = np.array(idxs, dtype=int)
        if int(np.sum(events[arr])) < 2:
            continue
        # Sort descending by time so cumulative sum gives exact risk set!
        order = np.argsort(-times[arr], kind="mergesort")
        arr = arr[order]
        st_groups.append((times[arr], events[arr], X[arr]))

    if not st_groups:
        return {"insufficient": True}

    d = X.shape[1]

    def neg_log_lik_and_grad(beta: np.ndarray) -> tuple[float, np.ndarray]:
        nll = 0.0
        grad = np.zeros(d, dtype=float)
        for t_s, e_s, X_s in st_groups:
            eta = np.clip(X_s @ beta, -20.0, 20.0)
            exp_eta = np.exp(eta)
            # Cumulative sums over descending time (handle tied event times via Breslow approximation)
            cum_w = np.cumsum(exp_eta)
            cum_wx = np.cumsum(exp_eta[:, None] * X_s, axis=0)
            # For tied times, all observations at same time share the last index of that time block
            n_s = len(t_s)
            i = 0
            while i < n_s:
                j = i
                while j + 1 < n_s and t_s[j + 1] == t_s[i]:
                    j += 1
                ev_mask = e_s[i : j + 1] == 1
                m = int(np.sum(ev_mask))
                if m > 0:
                    denom = cum_w[j]
                    nll -= float(np.sum(eta[i : j + 1][ev_mask])) - m * math.log(denom + 1e-15)
                    grad -= np.sum(X_s[i : j + 1][ev_mask], axis=0) - m * (cum_wx[j] / (denom + 1e-15))
                i = j + 1
        # Tiny ridge for numerical stability
        nll += 1e-4 * float(np.sum(beta ** 2))
        grad += 2e-4 * beta
        return nll, grad

    res = minimize(neg_log_lik_and_grad, np.zeros(d, dtype=float), jac=True, method="BFGS")
    b = res.x
    # Exact observed Fisher Information Hessian at optimum
    H = np.zeros((d, d), dtype=float)
    for t_s, e_s, X_s in st_groups:
        eta = np.clip(X_s @ b, -20.0, 20.0)
        exp_eta = np.exp(eta)
        cum_w = np.cumsum(exp_eta)
        cum_wx = np.cumsum(exp_eta[:, None] * X_s, axis=0)
        cum_wxx = np.cumsum(exp_eta[:, None, None] * (X_s[:, :, None] * X_s[:, None, :]), axis=0)
        n_s = len(t_s)
        i = 0
        while i < n_s:
            j = i
            while j + 1 < n_s and t_s[j + 1] == t_s[i]:
                j += 1
            m = int(np.sum(e_s[i : j + 1] == 1))
            if m > 0:
                denom = cum_w[j] + 1e-15
                mean_x = cum_wx[j] / denom
                H += m * ((cum_wxx[j] / denom) - np.outer(mean_x, mean_x))
            i = j + 1
    H += np.eye(d) * 2e-4
    cov = np.linalg.inv(H)
    se0 = math.sqrt(max(float(cov[0, 0]), 1e-12))
    z0 = float(b[0]) / se0
    p0 = float(2.0 * (1.0 - norm.cdf(abs(z0))))
    return {
        "n_patients": int(sum(len(g[0]) for g in st_groups)),
        "n_events": int(sum(int(np.sum(g[1])) for g in st_groups)),
        "n_cancer_strata": len(st_groups),
        "hr": round(math.exp(float(b[0])), 3),
        "ci_95": [round(math.exp(float(b[0]) - 1.96 * se0), 3), round(math.exp(float(b[0]) + 1.96 * se0), 3)],
        "cox_p": float(f"{p0:.4e}"),
        "sig": bool(p0 < 0.05),
    }


def _fisher_sel(a: int, n_case: int, c: int, n_ctrl: int, label: str) -> dict[str, Any]:
    b = n_case - a
    d = n_ctrl - c
    orv, pv = fisher_exact([[a, b], [c, d]], alternative="two-sided")
    aa, bb, cc, dd = a + 0.5, b + 0.5, c + 0.5, d + 0.5
    se = math.sqrt(1 / aa + 1 / bb + 1 / cc + 1 / dd)
    lor = math.log((aa * dd) / (bb * cc))
    return {
        "label": label,
        "case_hits": a, "case_n": n_case, "case_pct": round(100.0 * a / max(1, n_case), 2),
        "ctrl_hits": c, "ctrl_n": n_ctrl, "ctrl_pct": round(100.0 * c / max(1, n_ctrl), 2),
        "or": round(float(orv), 3) if math.isfinite(orv) else "inf",
        "ci_95": [round(math.exp(lor - 1.96 * se), 3), round(math.exp(lor + 1.96 * se), 3)],
        "p_value": float(f"{pv:.4e}"),
        "sig": bool(pv < 0.05),
    }


def main() -> None:
    raw_dir = ROOT / "data" / "raw"
    proc_dir = ROOT / "data" / "processed"
    db_path = ROOT / "data" / "cache" / "kinome_cache.sqlite"

    panel_100 = load_panel_100(raw_dir)
    entrez_map = json.loads((raw_dir / "cbioportal_entrez_150.json").read_text(encoding="utf-8"))
    gene_info = {g["gene"].upper(): g for g in panel_100}
    entrez_100 = {entrez_map[g]: g for g in gene_info if g in entrez_map}
    entrez_ids = sorted(entrez_100.keys())
    print(f"Preparing Experiment I-1 across {len(entrez_ids)} oncology genes...")

    # Preload canonical sequences, 3D structures, phosphosites, PDBe-KB, and ClinVar lookup for 100 genes
    with gzip.open(proc_dir / "ml_features_150genes_v2.json.gz", "rt", encoding="utf-8") as gz:
        ml_rows = json.load(gz)
    clinvar_by_gv = {(r["gene"], r["variant"]): r for r in ml_rows if r["cohort"] == "discovery_100"}

    gene_res: dict[str, dict[str, Any]] = {}
    for g_sym, g_item in gene_info.items():
        acc = g_item["uniprot"]
        up = fetch_uniprot_protein(acc, raw_dir)
        plddt = fetch_alphafold_plddt(acc, raw_dir)
        pdb_t = fetch_alphafold_pdb(acc, raw_dir)
        coords = parse_pdb_residue_coords(pdb_t) if pdb_t else {}
        surf = compute_surface_exposure_3d(coords) if coords else {}
        kinome = fetch_alphafold_kinome(acc, raw_dir)
        am = fetch_alphamissense_scores(acc, raw_dir)
        u_com = build_unified_phosphosites(up, None, "commercial")
        u_aca = build_unified_phosphosites(up, kinome, "academic")
        pdbe = fetch_pdbe_kb_3d_sites(acc, db_path)
        gene_res[g_sym] = {
            "uniprot": acc,
            "seq": up["sequence"],
            "plddt": plddt,
            "coords": coords,
            "surf": surf,
            "am": am,
            "u_com": u_com,
            "u_aca": u_aca,
            "hc_com": sorted(p for p, s in u_com.items() if s["is_high_confidence"]),
            "hc_aca": sorted(p for p, s in u_aca.items() if s["is_high_confidence"]),
            "ppi": set(int(k) for k in pdbe["ppi_bio_positions"].keys()),
            "drug_atp": set(int(k) for k in pdbe["drug_pocket_positions"].keys()) | set(int(k) for k in pdbe["cofactor_pocket_positions"].keys()),
        }

    # Fetch MSK-IMPACT 2017 + ALL 32 TCGA Pan-Cancer Atlas 2018 studies concurrently!
    tcga_studies = _fetch_tcga_study_ids(raw_dir)
    all_studies = ["msk_impact_2017"] + tcga_studies
    print(f"Fetching/loading {len(all_studies)} clinical cohorts (MSK-IMPACT + 32 TCGA Pan-Cancer Atlas)...")

    bundles: dict[str, dict[str, Any]] = {}
    with ThreadPoolExecutor(max_workers=8) as pool:
        for sid, b in zip(all_studies, pool.map(lambda s: _fetch_study_bundle(s, entrez_ids, raw_dir), all_studies)):
            bundles[sid] = b

    # Memoize per-(gene, pos) structural classification so 35,000+ tumor mutations classify in <0.5s!
    pos_cache: dict[tuple[str, int], dict[str, Any]] = {}

    def _classify_pos(gene: str, pos: int) -> dict[str, Any]:
        key = (gene, pos)
        if key in pos_cache:
            return pos_cache[key]
        gr = gene_res[gene]
        pl = gr["plddt"].get(pos)
        nv, cn = gr["surf"].get(pos, (None, None))
        is_struct = pl is not None and pl >= 70.0
        is_exposed = bool(is_struct and nv is not None and nv >= 0.45 and cn is not None and cn <= 14)

        def _phos_hit(hc_list: list[int], unified: dict[int, Any]) -> bool:
            if any(abs(pos - sp) <= 7 for sp in hc_list):
                return True
            if gr["coords"] and pos in gr["coords"]:
                if compute_3d_spatial_neighbors(pos, unified, gr["coords"], max_angstroms=8.0):
                    return True
            return False

        com_p = _phos_hit(gr["hc_com"], gr["u_com"])
        aca_p = True if com_p else _phos_hit(gr["hc_aca"], gr["u_aca"])
        is_ppi = pos in gr["ppi"]
        is_drug = pos in gr["drug_atp"]

        out = {
            "plddt": pl,
            "is_struct": is_struct,
            "is_disordered": (pl is not None and pl < 70.0),
            "is_exposed": is_exposed,
            "com_phos_any": com_p,
            "aca_phos_any": aca_p,
            "com_phos_struct": bool(is_struct and com_p),
            "aca_phos_struct": bool(is_struct and aca_p),
            "aca_phos_disord": bool((pl is not None and pl < 70.0) and aca_p),
            "is_ppi": is_ppi,
            "is_drug_atp": is_drug,
            "synergy_aca": bool(is_struct and aca_p and (is_ppi or is_drug)),
            "synergy_com": bool(is_struct and com_p and (is_ppi or is_drug)),
        }
        pos_cache[key] = out
        return out

    def _analyze_supercohort(study_list: list[str], cohort_name: str) -> dict[str, Any]:
        total_patients_with_os = 0
        # Track unique exact missense variants -> patient count (for clonal selection / recurrence)
        var_counts: dict[tuple[str, str, int], set[str]] = {}
        # Track per-patient mutation flags (for stratified Cox survival)
        pat_records: dict[str, dict[str, Any]] = {}

        for sid in study_list:
            b = bundles[sid]
            pts = b["patients"]
            for pid, pinfo in pts.items():
                if pinfo.get("os_months") is not None and pinfo.get("os_event") is not None:
                    total_patients_with_os += 1
                    ukey = f"{sid}:{pid}"
                    pat_records[ukey] = {
                        "os_months": float(pinfo["os_months"]),
                        "os_event": int(pinfo["os_event"]),
                        "cancer_type": str(pinfo.get("cancer_type") or sid),
                        "tmb": float(pinfo["tmb"]) if pinfo.get("tmb") is not None else 0.0,
                        "n_missense_100g": 0,
                        "has_pathogenic_clinvar": False,
                        "has_struct_phos_aca": False,
                        "has_struct_phos_com": False,
                        "has_disord_phos_aca": False,
                        "has_synergy_aca": False,
                        "has_ppi_or_drug": False,
                        "has_struct_nonphos": False,
                        "has_disord_any": False,
                        "has_vus_struct_3d_or_pdbe": False,
                        "has_vus_disord_or_bg": False,
                    }

            for pid, eid, pchg, mtyp in b["mutations"]:
                if mtyp != "Missense_Mutation":
                    continue
                gene = entrez_100.get(eid)
                if not gene:
                    continue
                mm = MISSENSE_RE.match(pchg.strip())
                if not mm:
                    continue
                ref, pos_i, alt = mm.group(1), int(mm.group(2)), mm.group(3)
                seq = gene_res[gene]["seq"]
                if not (1 <= pos_i <= len(seq) and seq[pos_i - 1] == ref and ref != alt):
                    continue

                ukey = f"{sid}:{pid}"
                var_counts.setdefault((gene, pchg.strip(), pos_i), set()).add(ukey)

                pr = pat_records.get(ukey)
                if pr is None:
                    continue
                pr["n_missense_100g"] += 1
                cl = _classify_pos(gene, pos_i)
                cv = clinvar_by_gv.get((gene, pchg.strip()))
                clinsig = cv["clinsig"] if cv else "Unreported"
                if clinsig == "Pathogenic":
                    pr["has_pathogenic_clinvar"] = True

                if cl["aca_phos_struct"]:
                    pr["has_struct_phos_aca"] = True
                if cl["com_phos_struct"]:
                    pr["has_struct_phos_com"] = True
                if cl["aca_phos_disord"]:
                    pr["has_disord_phos_aca"] = True
                if cl["synergy_aca"]:
                    pr["has_synergy_aca"] = True
                if cl["is_ppi"] or cl["is_drug_atp"]:
                    pr["has_ppi_or_drug"] = True
                if cl["is_struct"] and not cl["aca_phos_any"]:
                    pr["has_struct_nonphos"] = True
                if cl["is_disordered"]:
                    pr["has_disord_any"] = True

                if clinsig == "VUS":
                    if cl["aca_phos_struct"] or (cl["is_struct"] and (cl["is_ppi"] or cl["is_drug_atp"])):
                        pr["has_vus_struct_3d_or_pdbe"] = True
                    else:
                        pr["has_vus_disord_or_bg"] = True

        # --- PART 1: Somatic Clonal Recurrence (In Vivo Positive Selection!) ---
        u_vars = []
        for (gene, var_s, pos_i), pset in var_counts.items():
            cl = _classify_pos(gene, pos_i)
            cv = clinvar_by_gv.get((gene, var_s))
            am_pair = gene_res[gene]["am"].get(var_s) if gene_res[gene]["am"] else None
            u_vars.append({
                "gene": gene,
                "variant": var_s,
                "pos": pos_i,
                "n_tumors": len(pset),
                "clinsig": cv["clinsig"] if cv else "Unreported",
                "am_score": am_pair[0] if am_pair else None,
                **cl,
            })

        def _rec_test(case_pred, ctrl_pred, thr: int, label: str) -> dict[str, Any]:
            c_list = [v for v in u_vars if case_pred(v)]
            b_list = [v for v in u_vars if ctrl_pred(v)]
            return _fisher_sel(
                sum(1 for v in c_list if v["n_tumors"] >= thr), len(c_list),
                sum(1 for v in b_list if v["n_tumors"] >= thr), len(b_list),
                label,
            )

        selection_tests = [
            _rec_test(lambda v: v["aca_phos_struct"], lambda v: v["aca_phos_disord"], 2, "Recurrence >=2 Tumors: 3D Structured Phospho (pLDDT>=70) vs Disordered Phospho (<70)"),
            _rec_test(lambda v: v["aca_phos_struct"], lambda v: v["is_struct"] and not v["aca_phos_any"], 2, "Recurrence >=2 Tumors: Structured Phospho vs Structured Non-Phospho Background"),
            _rec_test(lambda v: v["aca_phos_struct"], lambda v: v["is_struct"] and not v["aca_phos_any"], 5, "Hotspot >=5 Tumors: Structured Phospho vs Structured Non-Phospho Background"),
            _rec_test(lambda v: v["com_phos_struct"], lambda v: v["is_struct"] and not v["com_phos_any"], 2, "Recurrence >=2 Tumors (Commercial CC BY 4.0): Structured Curated Phospho vs Background"),
            _rec_test(lambda v: v["is_exposed"] and v["aca_phos_any"], lambda v: v["is_exposed"] and not v["aca_phos_any"], 2, "Recurrence >=2 Tumors (EXPOSED SURFACE ONLY): Phosphosite vs Non-Phospho"),
            _rec_test(lambda v: v["synergy_aca"], lambda v: v["is_struct"] and not v["aca_phos_any"] and not v["is_ppi"] and not v["is_drug_atp"], 2, "Recurrence >=2 Tumors: Synergy (3D Phospho ∩ PDBe-KB PPI/Drug) vs Structured Bg"),
            _rec_test(lambda v: v["synergy_aca"], lambda v: v["is_struct"] and not v["aca_phos_any"] and not v["is_ppi"] and not v["is_drug_atp"], 5, "Hotspot >=5 Tumors: Synergy (3D Phospho ∩ PDBe-KB PPI/Drug) vs Structured Bg"),
        ]

        # --- PART 2: Cancer-Type-Stratified Overall Survival ---
        mutated_pts = [p for p in pat_records.values() if p["n_missense_100g"] > 0 and p["os_months"] > 0]

        def _surv_contrast(case_fn, ctrl_fn, label: str) -> dict[str, Any]:
            cases = [p for p in mutated_pts if case_fn(p)]
            ctrls = [p for p in mutated_pts if ctrl_fn(p)]
            if len(cases) < 20 or len(ctrls) < 20:
                return {"label": label, "insufficient": True, "n_case": len(cases), "n_ctrl": len(ctrls)}
            t1 = np.array([p["os_months"] for p in cases], dtype=float)
            e1 = np.array([p["os_event"] for p in cases], dtype=int)
            t0 = np.array([p["os_months"] for p in ctrls], dtype=float)
            e0 = np.array([p["os_event"] for p in ctrls], dtype=int)
            km_lr = _kaplan_meier_and_logrank(t1, e1, t0, e0)

            all_sub = cases + ctrls
            times_a = np.array([p["os_months"] for p in all_sub], dtype=float)
            events_a = np.array([p["os_event"] for p in all_sub], dtype=int)
            strata_a = [p["cancer_type"] for p in all_sub]
            x_grp = np.array([1.0] * len(cases) + [0.0] * len(ctrls), dtype=float)
            x_tmb = np.array([math.log1p(max(0.0, p["tmb"])) for p in all_sub], dtype=float)
            # Standardize TMB covariate
            x_tmb = (x_tmb - np.mean(x_tmb)) / max(float(np.std(x_tmb)), 1e-6)
            X_mat = np.column_stack([x_grp, x_tmb]) if float(np.std([p["tmb"] for p in all_sub])) > 1e-4 else x_grp[:, None]
            cox = _stratified_cox_ph(times_a, events_a, strata_a, X_mat)
            return {"label": label, "km_and_logrank": km_lr, "stratified_cox_adj_cancer_tmb": cox}

        survival_tests = [
            _surv_contrast(
                lambda p: p["has_struct_phos_aca"],
                lambda p: (not p["has_struct_phos_aca"]) and p["has_disord_any"] and (not p["has_ppi_or_drug"]),
                "S1: 3D Structured Phosphosite Mutation vs Disordered-Only Mutation (Mutated 100-Gene Cohort)",
            ),
            _surv_contrast(
                lambda p: p["has_synergy_aca"],
                lambda p: (not p["has_synergy_aca"]) and (not p["has_struct_phos_aca"]),
                "S2: Synergy (3D Phosphosite ∩ PDBe-KB PPI/Drug) vs Non-Phospho 100-Gene Mutated Patients",
            ),
            _surv_contrast(
                lambda p: (not p["has_pathogenic_clinvar"]) and p["has_vus_struct_3d_or_pdbe"],
                lambda p: (not p["has_pathogenic_clinvar"]) and (not p["has_vus_struct_3d_or_pdbe"]) and p["has_vus_disord_or_bg"],
                "S3 (VUS-Only Patients, Zero Pathogenic Drivers): 3D Phospho/PPI/Drug VUS vs Background VUS",
            ),
            _surv_contrast(
                lambda p: p["has_ppi_or_drug"],
                lambda p: (not p["has_ppi_or_drug"]) and p["has_disord_any"],
                "S4 (Commercial-Safe CC0): PDBe-KB 3D PPI / Drug-Pocket Mutation vs Disordered-Only Mutation",
            ),
        ]

        # Top recurrent AlphaMissense-blindspot ClinVar VUS in real cancer patients!
        recurrent_blindspot_vus = sorted(
            [
                v for v in u_vars
                if v["clinsig"] == "VUS"
                and v["aca_phos_struct"]
                and v["am_score"] is not None
                and v["am_score"] < 0.564
                and v["n_tumors"] >= 2
            ],
            key=lambda x: (x["n_tumors"], x["synergy_aca"], x["is_exposed"], -x["am_score"]),
            reverse=True,
        )

        return {
            "cohort": cohort_name,
            "n_studies": len(study_list),
            "patients_with_os": total_patients_with_os,
            "mutated_100g_patients_with_os": len(mutated_pts),
            "unique_verified_missense_variants": len(u_vars),
            "total_verified_missense_observations": sum(v["n_tumors"] for v in u_vars),
            "somatic_selection_tests": selection_tests,
            "survival_tests": survival_tests,
            "recurrent_blindspot_vus_count": len(recurrent_blindspot_vus),
            "top_recurrent_blindspot_vus": recurrent_blindspot_vus[:25],
        }

    res_msk = _analyze_supercohort(["msk_impact_2017"], "MSK-IMPACT 2017 (Metastatic Pan-Cancer)")
    res_tcga = _analyze_supercohort(tcga_studies, "TCGA Pan-Cancer Atlas 2018 (32 Primary Cancers)")
    res_pool = _analyze_supercohort(all_studies, "Pooled MSK-IMPACT + TCGA Pan-Cancer (33 Cohorts)")

    for rep in (res_msk, res_tcga, res_pool):
        print(f"\n=== {rep['cohort']} (OS patients={rep['patients_with_os']:,} | 100g-mutated={rep['mutated_100g_patients_with_os']:,} | mut obs={rep['total_verified_missense_observations']:,}) ===")
        print("  [SOMATIC CLONAL SELECTION / RECURRENCE]")
        for t in rep["somatic_selection_tests"]:
            print(f"    {t['label']:88s} | {t['case_pct']:5.2f}% vs {t['ctrl_pct']:5.2f}% | OR={str(t['or']):>6s} p={t['p_value']:.2e}")
        print("  [CANCER-TYPE-STRATIFIED COX OVERALL SURVIVAL (ADJ. CANCER_TYPE + TMB)]")
        for s in rep["survival_tests"]:
            if s.get("insufficient"):
                print(f"    {s['label']}: insufficient")
                continue
            km = s["km_and_logrank"]
            cx = s["stratified_cox_adj_cancer_tmb"]
            print(
                f"    {s['label'][:72]:72s} | n={km['n_case']:,} vs {km['n_ctrl']:,} | medOS={km['median_os_case_mo']} vs {km['median_os_ctrl_mo']}m | "
                f"LR p={km['logrank_p']:.2e} | StratCox HR={cx.get('hr')} {cx.get('ci_95')} p={cx.get('cox_p')}"
            )

    print(f"\nTop Recurrent AlphaMissense-Blindspot ClinVar VUS in Pooled 21,900+ Real Cancer Patients ({res_pool['recurrent_blindspot_vus_count']} total):")
    for v in res_pool["top_recurrent_blindspot_vus"][:15]:
        print(f"  {v['gene']:8s} {v['variant']:7s} | tumors={v['n_tumors']:3d} | AM={v['am_score']:.3f} | exp={v['is_exposed']} PPI={v['is_ppi']} Drug={v['is_drug_atp']}")

    out = {
        "experiment": "Experiment I-1: Real-World Clinical Survival & Somatic Clonal Selection (>21,000 Cancer Patients)",
        "msk_impact_2017": res_msk,
        "tcga_pancancer_2018": res_tcga,
        "pooled_msk_tcga": res_pool,
    }
    out_path = proc_dir / "experiment_i1_clinical_survival_and_selection.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"\nSaved Experiment I-1 -> {out_path}")


if __name__ == "__main__":
    main()
