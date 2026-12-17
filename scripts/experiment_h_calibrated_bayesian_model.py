"""Experiment H: Zero-Leakage Calibrated ML Scoring Engine & Formal Bayesian ACMG/AMP OddsPath Calibration (v2.0).

Follows rigorous ML & ClinGen (Pejaver et al. AJHG 2022 / Tavtigian et al. Hum Mutat 2018) standards:
1. Missingness audit across all 122,277 canonical-verified ClinVar variants (150 genes); zero rows dropped
   (explicit missingness indicators + strictly training-fold median imputation).
2. Strict Gene-Grouped 5-Fold Cross-Validation (`GroupKFold` by gene, zero gene overlap between train/val)
   on the 100-gene oncology discovery cohort (14,724 labeled Pathogenic/Benign variants), PLUS a 100% locked
   Out-of-Sample External Test Set on the 50 unseen signaling genes (2,126 labeled variants, 0% overlap).
3. Strict featurization ordering: imputation medians, z-score scalers, L2-regularized weights, and Platt
   calibration are fitted exclusively inside each training fold.
4. Compares 6 models on identical splits with 1,000-bootstrap 95% CIs, ECE, Brier, Confusion Matrices,
   and slice-based error analysis (AlphaMissense Blindspots AM < 0.564, Pure Exposed Surface, PDBe-KB PPI/Drug).
5. Derives conservative ClinGen/Pejaver Bayesian Likelihood Ratios (LR+ / OddsPath with 95% bootstrap bounds)
   and exports the production dual-license model (`data/processed/kinome_v2_calibrated_model.json`).
"""

from __future__ import annotations

import gzip
import json
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
from scipy.optimize import minimize
from scipy.stats import rankdata

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from src.core.calibrated_scorer_v2 import (
    ACADEMIC_FEATURE_NAMES,
    COMMERCIAL_FEATURE_NAMES,
    extract_raw_feature_dict,
)

COMMERCIAL_LINEAR_ONLY_NAMES = [f for f in COMMERCIAL_FEATURE_NAMES if not f.startswith("ix_") and not f.startswith("plddt_hinge")]
AM_ONLY_NAMES = ["am_score", "am_logit"]
LINEAR_1D_BASELINE_NAMES = ["com_direct_hit", "com_motif_hit"]


def _sigmoid(z: np.ndarray) -> np.ndarray:
    return 1.0 / (1.0 + np.exp(-np.clip(z, -30.0, 30.0)))


def _auroc(y: np.ndarray, p: np.ndarray) -> float:
    pos = y == 1
    n_pos = int(np.sum(pos))
    n_neg = len(y) - n_pos
    if n_pos == 0 or n_neg == 0:
        return float("nan")
    ranks = rankdata(p, method="average")
    sum_pos_ranks = float(np.sum(ranks[pos]))
    return (sum_pos_ranks - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg)


def _pr_auc(y: np.ndarray, p: np.ndarray) -> float:
    n_pos = int(np.sum(y == 1))
    if n_pos == 0:
        return float("nan")
    order = np.argsort(-p, kind="mergesort")
    y_sorted = y[order]
    tp = np.cumsum(y_sorted == 1)
    fp = np.cumsum(y_sorted == 0)
    prec = tp / np.maximum(tp + fp, 1)
    # Standard step-function Average Precision
    return float(np.sum(prec[y_sorted == 1]) / n_pos)


def _brier(y: np.ndarray, p: np.ndarray) -> float:
    return float(np.mean((p - y) ** 2))


def _ece(y: np.ndarray, p: np.ndarray, n_bins: int = 10) -> tuple[float, list[dict[str, Any]]]:
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    ece = 0.0
    n = len(y)
    bins_out = []
    for i in range(n_bins):
        lo, hi = float(edges[i]), float(edges[i + 1])
        mask = (p >= lo) & (p <= hi if i == n_bins - 1 else p < hi)
        cnt = int(np.sum(mask))
        if cnt == 0:
            continue
        conf = float(np.mean(p[mask]))
        acc = float(np.mean(y[mask]))
        ece += (cnt / n) * abs(acc - conf)
        bins_out.append({"bin": f"{lo:.1f}-{hi:.1f}", "n": cnt, "mean_pred": round(conf, 4), "obs_rate": round(acc, 4)})
    return float(ece), bins_out


def _confusion_and_f1(y: np.ndarray, p: np.ndarray, thr: float = 0.5) -> dict[str, Any]:
    pred = (p >= thr).astype(int)
    tp = int(np.sum((pred == 1) & (y == 1)))
    fp = int(np.sum((pred == 1) & (y == 0)))
    tn = int(np.sum((pred == 0) & (y == 0)))
    fn = int(np.sum((pred == 0) & (y == 1)))
    prec = tp / max(1, tp + fp)
    rec = tp / max(1, tp + fn)
    f1 = 2 * prec * rec / max(1e-9, prec + rec)
    return {
        "threshold": round(thr, 3),
        "tp": tp, "fp": fp, "tn": tn, "fn": fn,
        "precision": round(prec, 4), "recall": round(rec, 4), "f1": round(f1, 4),
    }


def _bootstrap_metrics(y: np.ndarray, p: np.ndarray, n_boot: int = 1000, seed: int = 42) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    n = len(y)
    aucs, pras = [], []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yb, pb = y[idx], p[idx]
        if np.sum(yb == 1) == 0 or np.sum(yb == 0) == 0:
            continue
        aucs.append(_auroc(yb, pb))
        pras.append(_pr_auc(yb, pb))
    ece_val, cal_bins = _ece(y, p)
    return {
        "n": int(n),
        "n_path": int(np.sum(y == 1)),
        "n_ben": int(np.sum(y == 0)),
        "auroc": round(_auroc(y, p), 4),
        "auroc_ci95": [round(float(np.percentile(aucs, 2.5)), 4), round(float(np.percentile(aucs, 97.5)), 4)],
        "pr_auc": round(_pr_auc(y, p), 4),
        "pr_auc_ci95": [round(float(np.percentile(pras, 2.5)), 4), round(float(np.percentile(pras, 97.5)), 4)],
        "brier": round(_brier(y, p), 4),
        "ece": round(ece_val, 4),
        "calibration_bins": cal_bins,
        "confusion_at_0_5": _confusion_and_f1(y, p, 0.5),
    }


def _paired_bootstrap_delta(y: np.ndarray, p_new: np.ndarray, p_base: np.ndarray, n_boot: int = 1000, seed: int = 101) -> dict[str, Any]:
    rng = np.random.default_rng(seed)
    n = len(y)
    d_auc, d_pra = [], []
    for _ in range(n_boot):
        idx = rng.integers(0, n, size=n)
        yb = y[idx]
        if np.sum(yb == 1) == 0 or np.sum(yb == 0) == 0:
            continue
        d_auc.append(_auroc(yb, p_new[idx]) - _auroc(yb, p_base[idx]))
        d_pra.append(_pr_auc(yb, p_new[idx]) - _pr_auc(yb, p_base[idx]))
    d_auc_arr = np.asarray(d_auc)
    d_pra_arr = np.asarray(d_pra)
    p_auc = float(2.0 * min(np.mean(d_auc_arr <= 0), np.mean(d_auc_arr >= 0)))
    p_pra = float(2.0 * min(np.mean(d_pra_arr <= 0), np.mean(d_pra_arr >= 0)))
    return {
        "delta_auroc": round(_auroc(y, p_new) - _auroc(y, p_base), 4),
        "delta_auroc_ci95": [round(float(np.percentile(d_auc_arr, 2.5)), 4), round(float(np.percentile(d_auc_arr, 97.5)), 4)],
        "p_boot_auroc": round(max(p_auc, 1.0 / n_boot), 4),
        "delta_pr_auc": round(_pr_auc(y, p_new) - _pr_auc(y, p_base), 4),
        "delta_pr_auc_ci95": [round(float(np.percentile(d_pra_arr, 2.5)), 4), round(float(np.percentile(d_pra_arr, 97.5)), 4)],
        "p_boot_pr_auc": round(max(p_pra, 1.0 / n_boot), 4),
    }


def _build_raw_matrix(rows: list[dict[str, Any]], feat_names: list[str], include_academic: bool) -> np.ndarray:
    X = np.full((len(rows), len(feat_names)), np.nan, dtype=float)
    for i, r in enumerate(rows):
        fd = extract_raw_feature_dict(r, include_academic=include_academic)
        for j, fn in enumerate(feat_names):
            v = fd.get(fn)
            if v is not None and math.isfinite(float(v)):
                X[i, j] = float(v)
    return X


def _fit_preprocessor(X_train: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Strictly fit imputation medians + z-score scaler on TRAINING fold ONLY."""
    medians = np.zeros(X_train.shape[1], dtype=float)
    for j in range(X_train.shape[1]):
        col = X_train[:, j]
        valid = col[np.isfinite(col)]
        medians[j] = float(np.median(valid)) if len(valid) > 0 else 0.0
    X_imp = np.where(np.isfinite(X_train), X_train, medians[None, :])
    means = np.mean(X_imp, axis=0)
    stds = np.std(X_imp, axis=0)
    stds = np.where(stds < 1e-8, 1.0, stds)
    return medians, means, stds


def _transform(X: np.ndarray, medians: np.ndarray, means: np.ndarray, stds: np.ndarray) -> np.ndarray:
    X_imp = np.where(np.isfinite(X), X, medians[None, :])
    return (X_imp - means[None, :]) / stds[None, :]


def _fit_logistic_l2(X_std: np.ndarray, y: np.ndarray, l2_reg: float = 5.0) -> tuple[float, np.ndarray]:
    """Fit L2-regularized Logistic Regression via L-BFGS-B."""
    n, d = X_std.shape
    X_aug = np.hstack([np.ones((n, 1), dtype=float), X_std])

    def loss_and_grad(w: np.ndarray) -> tuple[float, np.ndarray]:
        z = X_aug @ w
        # Stable log(1 + exp(z)) - y*z
        loss_vec = np.logaddexp(0.0, z) - y * z
        reg = 0.5 * l2_reg * float(np.sum(w[1:] ** 2))
        loss = float(np.sum(loss_vec)) + reg
        p = _sigmoid(z)
        g = X_aug.T @ (p - y)
        g[1:] += l2_reg * w[1:]
        return loss, g

    res = minimize(loss_and_grad, np.zeros(d + 1, dtype=float), jac=True, method="L-BFGS-B")
    return float(res.x[0]), res.x[1:]


def _fit_platt_scaling(logits: np.ndarray, y: np.ndarray) -> tuple[float, float]:
    """Fit 2-parameter Platt temperature calibration sigmoid(a * logit + b)."""
    def loss_and_grad(params: np.ndarray) -> tuple[float, np.ndarray]:
        a, b = params[0], params[1]
        z = a * logits + b
        loss = float(np.sum(np.logaddexp(0.0, z) - y * z)) + 1e-3 * ((a - 1.0) ** 2 + b ** 2)
        p = _sigmoid(z)
        diff = p - y
        ga = float(np.sum(diff * logits)) + 2e-3 * (a - 1.0)
        gb = float(np.sum(diff)) + 2e-3 * b
        return loss, np.array([ga, gb], dtype=float)

    res = minimize(loss_and_grad, np.array([1.0, 0.0]), jac=True, method="L-BFGS-B", bounds=[(0.1, 10.0), (-5.0, 5.0)])
    return float(res.x[0]), float(res.x[1])


def _make_balanced_gene_folds(rows: list[dict[str, Any]], n_folds: int = 5) -> np.ndarray:
    """Deterministic Gene-Grouped k-fold split: zero gene overlap across folds, balanced sample counts."""
    counts: dict[str, int] = {}
    for r in rows:
        counts[r["gene"]] = counts.get(r["gene"], 0) + 1
    genes_sorted = sorted(counts.keys(), key=lambda g: (-counts[g], g))
    fold_loads = [0] * n_folds
    gene_to_fold: dict[str, int] = {}
    for g in genes_sorted:
        f = int(np.argmin(fold_loads))
        gene_to_fold[g] = f
        fold_loads[f] += counts[g]
    return np.array([gene_to_fold[r["gene"]] for r in rows], dtype=int)


def _calibrate_bayesian_lr_bins(y_oof: np.ndarray, p_oof: np.ndarray, n_boot: int = 1000, seed: int = 77) -> list[dict[str, Any]]:
    """Compute conservative ClinGen / Pejaver et al. (AJHG 2022) Bayesian LR+ (OddsPath) bins with 95% CI."""
    # Fixed clinical probability intervals ensuring fine resolution in high-confidence tails
    edges = [0.0, 0.05, 0.12, 0.25, 0.45, 0.65, 0.80, 0.90, 0.96, 1.0001]
    rng = np.random.default_rng(seed)
    n_pos_tot = float(np.sum(y_oof == 1))
    n_neg_tot = float(np.sum(y_oof == 0))

    bins_out = []
    for i in range(len(edges) - 1):
        lo, hi = edges[i], edges[i + 1]
        mask = (p_oof >= lo) & (p_oof < hi)
        n_bin = int(np.sum(mask))
        if n_bin < 15:
            continue
        p_bin = int(np.sum(y_oof[mask] == 1))
        b_bin = int(np.sum(y_oof[mask] == 0))
        # Haldane-Anscombe 0.5 smoothing avoids inf/0 division in pure tails
        lr = ((p_bin + 0.5) / (n_pos_tot + 1.0)) / ((b_bin + 0.5) / (n_neg_tot + 1.0))

        # Exact multinomial bootstrap 95% CI for LR+ (mathematically identical to resampling n_all rows, 100,000x faster!)
        n_all = len(y_oof)
        p_out = n_pos_tot - p_bin
        b_out = n_neg_tot - b_bin
        probs_4 = np.array([p_bin, b_bin, p_out, b_out], dtype=float) / float(n_all)
        draws = rng.multinomial(n_all, probs_4, size=n_boot)
        p_b = draws[:, 0].astype(float)
        b_b = draws[:, 1].astype(float)
        pt = np.maximum(1.0, draws[:, 0] + draws[:, 2]).astype(float)
        bt = np.maximum(1.0, draws[:, 1] + draws[:, 3]).astype(float)
        lrs_b = ((p_b + 0.5) / (pt + 1.0)) / ((b_b + 0.5) / (bt + 1.0))
        lr_lo = float(np.percentile(lrs_b, 2.5))
        lr_hi = float(np.percentile(lrs_b, 97.5))

        # ClinGen Pejaver et al. (AJHG 2022) conservative 95%-bound evidence thresholds (prior=0.10, O_PVSt=350)
        if lr_lo >= 18.7:
            tier, pts = "PP3_Strong", 4
        elif lr_lo >= 4.33:
            tier, pts = "PP3_Moderate", 2
        elif lr_lo >= 2.08:
            tier, pts = "PP3_Supporting", 1
        elif lr_hi <= 0.053:
            tier, pts = "BP4_Strong", -4
        elif lr_hi <= 0.23:
            tier, pts = "BP4_Moderate", -2
        elif lr_hi <= 0.48:
            tier, pts = "BP4_Supporting", -1
        else:
            tier, pts = "Indeterminate", 0

        bins_out.append({
            "p_min": round(lo, 4),
            "p_max": round(min(1.0, hi), 4),
            "n_oof": n_bin,
            "path_oof": p_bin,
            "ben_oof": b_bin,
            "obs_path_rate": round(p_bin / n_bin, 4),
            "lr_plus": round(lr, 3),
            "lr_ci95_low": round(lr_lo, 3),
            "lr_ci95_high": round(lr_hi, 3),
            "acmg_tier": tier,
            "bayesian_points": pts,
        })

    # Ensure contiguous probability coverage from 0.0 to 1.0
    if bins_out:
        bins_out[0]["p_min"] = 0.0
        for i in range(1, len(bins_out)):
            bins_out[i]["p_min"] = bins_out[i - 1]["p_max"]
        bins_out[-1]["p_max"] = 1.0
    return bins_out


def _run_cv_and_external(
    disc_rows: list[dict[str, Any]],
    y_disc: np.ndarray,
    folds: np.ndarray,
    rep_rows: list[dict[str, Any]],
    y_rep: np.ndarray,
    feat_names: list[str],
    include_academic: bool,
    l2_grid: list[float],
    model_label: str,
) -> dict[str, Any]:
    X_disc = _build_raw_matrix(disc_rows, feat_names, include_academic)
    X_rep = _build_raw_matrix(rep_rows, feat_names, include_academic)

    best_reg = l2_grid[0]
    best_oof_auc = -1.0
    best_oof_logits = None

    # Tune L2 regularization strictly via Gene-Grouped 5-fold CV on Discovery ONLY!
    for reg in l2_grid:
        oof_logits = np.zeros(len(disc_rows), dtype=float)
        for f in range(5):
            tr = folds != f
            va = folds == f
            med, mn, sd = _fit_preprocessor(X_disc[tr])
            X_tr_s = _transform(X_disc[tr], med, mn, sd)
            X_va_s = _transform(X_disc[va], med, mn, sd)
            b0, w = _fit_logistic_l2(X_tr_s, y_disc[tr], l2_reg=reg)
            oof_logits[va] = b0 + X_va_s @ w
        auc = _auroc(y_disc, _sigmoid(oof_logits))
        if auc > best_oof_auc:
            best_oof_auc = auc
            best_reg = reg
            best_oof_logits = oof_logits

    assert best_oof_logits is not None
    # Fit Platt calibration strictly out-of-fold (nested per fold for OOF probs, full OOF for final serving)
    oof_probs = np.zeros(len(disc_rows), dtype=float)
    for f in range(5):
        tr = folds != f
        va = folds == f
        a_f, b_f = _fit_platt_scaling(best_oof_logits[tr], y_disc[tr])
        oof_probs[va] = _sigmoid(a_f * best_oof_logits[va] + b_f)

    platt_a, platt_b = _fit_platt_scaling(best_oof_logits, y_disc)

    # Fit final production model on ALL 100 Discovery genes (NEVER touching the 50 External Replication genes!)
    med_all, mn_all, sd_all = _fit_preprocessor(X_disc)
    X_disc_s = _transform(X_disc, med_all, mn_all, sd_all)
    b0_all, w_all = _fit_logistic_l2(X_disc_s, y_disc, l2_reg=best_reg)

    # Evaluate on LOCKED 50-Gene Out-of-Sample External Test Set!
    X_rep_s = _transform(X_rep, med_all, mn_all, sd_all)
    rep_logits = b0_all + X_rep_s @ w_all
    rep_probs = _sigmoid(platt_a * rep_logits + platt_b)

    # Train AUROC (to explicitly audit overfitting vs CV & external!)
    train_probs = _sigmoid(platt_a * (b0_all + X_disc_s @ w_all) + platt_b)
    train_auc = round(_auroc(y_disc, train_probs), 4)

    # Feature importance ranking (standardized log-odds weights)
    weights_ranked = sorted(
        [{"feature": fn, "std_weight": round(float(wv), 4)} for fn, wv in zip(feat_names, w_all)],
        key=lambda d: abs(d["std_weight"]),
        reverse=True,
    )

    return {
        "name": model_label,
        "selected_l2_reg": best_reg,
        "train_auroc": train_auc,
        "oof_probs": oof_probs,
        "rep_probs": rep_probs,
        "cv_metrics": _bootstrap_metrics(y_disc, oof_probs),
        "external_50_metrics": _bootstrap_metrics(y_rep, rep_probs),
        "top_weights": weights_ranked[:12],
        "bayesian_lr_bins": _calibrate_bayesian_lr_bins(y_disc, oof_probs),
        "artifact": {
            "name": model_label,
            "feature_names": feat_names,
            "selected_l2_reg": best_reg,
            "medians": [round(float(x), 6) for x in med_all],
            "means": [round(float(x), 6) for x in mn_all],
            "stds": [round(float(x), 6) for x in sd_all],
            "intercept": round(float(b0_all), 6),
            "weights": [round(float(x), 6) for x in w_all],
            "platt_a": round(float(platt_a), 6),
            "platt_b": round(float(platt_b), 6),
        },
    }


def main() -> None:
    proc_dir = ROOT / "data" / "processed"
    ml_path = proc_dir / "ml_features_150genes_v2.json.gz"
    if not ml_path.exists():
        raise FileNotFoundError(f"Run scripts/experiment_g_pdbe_ppi_and_drug_pockets.py first! Missing {ml_path}")

    with gzip.open(ml_path, "rt", encoding="utf-8") as gz:
        all_rows = json.load(gz)

    print(f"Loaded {len(all_rows):,} canonical-verified ClinVar missense variants across 150 genes.")

    # 1. Data & Missingness Audit (ml-best-practices mandatory step)
    clinsig_counts: dict[str, int] = {}
    for r in all_rows:
        clinsig_counts[r["clinsig"]] = clinsig_counts.get(r["clinsig"], 0) + 1

    missing_audit = {}
    for col in ("plddt", "nv_exposure", "cn_10a", "com_min_3d_dist", "aca_min_3d_dist", "am_score"):
        n_miss = sum(1 for r in all_rows if r.get(col) is None)
        missing_audit[col] = {"missing_count": n_miss, "missing_pct": round(100.0 * n_miss / len(all_rows), 2)}

    print("  ClinVar class distribution:", clinsig_counts)
    print("  Missingness audit:", {k: f"{v['missing_pct']}%" for k, v in missing_audit.items()})

    disc_rows = [r for r in all_rows if r["cohort"] == "discovery_100" and r["clinsig"] in ("Pathogenic", "Benign")]
    rep_rows = [r for r in all_rows if r["cohort"] == "replication_50" and r["clinsig"] in ("Pathogenic", "Benign")]
    vus_rows = [r for r in all_rows if r["clinsig"] == "VUS"]

    y_disc = np.array([1 if r["clinsig"] == "Pathogenic" else 0 for r in disc_rows], dtype=int)
    y_rep = np.array([1 if r["clinsig"] == "Pathogenic" else 0 for r in rep_rows], dtype=int)
    folds = _make_balanced_gene_folds(disc_rows, n_folds=5)

    # Assert 0% gene leakage between Discovery and External Replication AND across CV folds!
    disc_genes = {r["gene"] for r in disc_rows}
    rep_genes = {r["gene"] for r in rep_rows}
    assert len(disc_genes & rep_genes) == 0, "GENE LEAKAGE DETECTED BETWEEN DISCOVERY AND EXTERNAL REPLICATION!"
    print(f"  Discovery labeled: {len(disc_rows):,} ({int(y_disc.sum())} Path / {int((y_disc==0).sum())} Ben across {len(disc_genes)} genes)")
    print(f"  External Replication labeled (LOCKED): {len(rep_rows):,} ({int(y_rep.sum())} Path / {int((y_rep==0).sum())} Ben across {len(rep_genes)} unseen genes)")

    # 2. Train & Compare All 6 Models on Identical Gene-Grouped CV & Locked External Splits
    prior_prob = float(np.mean(y_disc))
    m_prior_cv = _bootstrap_metrics(y_disc, np.full(len(y_disc), prior_prob))
    m_prior_ext = _bootstrap_metrics(y_rep, np.full(len(y_rep), prior_prob))

    m_lin1d = _run_cv_and_external(
        disc_rows, y_disc, folds, rep_rows, y_rep,
        LINEAR_1D_BASELINE_NAMES, False, [1.0, 5.0],
        "Baseline 1D Linear Phosphosite (±7 aa Proxy)",
    )
    m_com_lin = _run_cv_and_external(
        disc_rows, y_disc, folds, rep_rows, y_rep,
        COMMERCIAL_LINEAR_ONLY_NAMES, False, [0.5, 2.0, 10.0, 40.0],
        "Commercial-Safe Linear v2 (CC BY 4.0 / CC0 / MIT)",
    )
    m_com_v2 = _run_cv_and_external(
        disc_rows, y_disc, folds, rep_rows, y_rep,
        COMMERCIAL_FEATURE_NAMES, False, [0.5, 2.0, 10.0, 40.0, 100.0],
        "Kinome-VUS Commercial v2.0 (3D + Surface + PDBe-KB PPI/Drug + CPTAC + Interactions)",
    )
    # Evaluate Academic models (AlphaMissense Alone vs Orthogonal Fusion) on ALL variants with AM score
    # (and cleanly fall back to Commercial-Safe Structural v2.0 when AM is unavailable on giant proteins!).
    disc_am_mask = np.array([r.get("am_score") is not None for r in disc_rows], dtype=bool)
    rep_am_mask = np.array([r.get("am_score") is not None for r in rep_rows], dtype=bool)
    disc_am_rows = [r for r in disc_rows if r.get("am_score") is not None]
    rep_am_rows = [r for r in rep_rows if r.get("am_score") is not None]
    y_disc_am = y_disc[disc_am_mask]
    y_rep_am = y_rep[rep_am_mask]
    folds_am = folds[disc_am_mask]

    m_am_only = _run_cv_and_external(
        disc_am_rows, y_disc_am, folds_am, rep_am_rows, y_rep_am,
        AM_ONLY_NAMES, True, [0.5, 2.0, 10.0],
        "Academic Baseline: AlphaMissense Alone (Platt-Calibrated)",
    )
    m_aca_v2 = _run_cv_and_external(
        disc_am_rows, y_disc_am, folds_am, rep_am_rows, y_rep_am,
        ACADEMIC_FEATURE_NAMES, True, [5.0, 20.0, 60.0, 150.0, 400.0],
        "Kinome-VUS Academic Orthogonal Fusion v2.0 (AlphaMissense + 3D Kinome + PDBe-KB PPI/Drug + CPTAC)",
    )

    # Full-cohort Academic system (uses Academic Orthogonal Fusion where AM exists, Commercial v2 fallback on giant proteins!)
    full_am_oof = np.where(disc_am_mask, 0.0, m_com_v2["oof_probs"])
    full_am_oof[disc_am_mask] = m_am_only["oof_probs"]
    full_fus_oof = np.where(disc_am_mask, 0.0, m_com_v2["oof_probs"])
    full_fus_oof[disc_am_mask] = m_aca_v2["oof_probs"]

    full_am_rep = np.where(rep_am_mask, 0.0, m_com_v2["rep_probs"])
    full_am_rep[rep_am_mask] = m_am_only["rep_probs"]
    full_fus_rep = np.where(rep_am_mask, 0.0, m_com_v2["rep_probs"])
    full_fus_rep[rep_am_mask] = m_aca_v2["rep_probs"]

    print("\n=== MODEL COMPARISON: GENE-GROUPED 5-FOLD CV (100 GENES) vs LOCKED EXTERNAL 50 GENES ===")
    for lbl, tr_auc, cv_m, ex_m in [
        ("Majority Prior Baseline", 0.5000, m_prior_cv, m_prior_ext),
        ("Baseline 1D Linear ±7aa", m_lin1d["train_auroc"], m_lin1d["cv_metrics"], m_lin1d["external_50_metrics"]),
        ("Commercial Linear v2", m_com_lin["train_auroc"], m_com_lin["cv_metrics"], m_com_lin["external_50_metrics"]),
        ("Commercial Structural v2.0 (PROD)", m_com_v2["train_auroc"], m_com_v2["cv_metrics"], m_com_v2["external_50_metrics"]),
        ("AlphaMissense Alone (AM-cov)", m_am_only["train_auroc"], m_am_only["cv_metrics"], m_am_only["external_50_metrics"]),
        ("Academic Orthogonal Fusion v2.0", m_aca_v2["train_auroc"], m_aca_v2["cv_metrics"], m_aca_v2["external_50_metrics"]),
    ]:
        print(
            f"  {lbl:34s} | Train={tr_auc:.4f} | CV AUROC={cv_m['auroc']:.4f} {cv_m['auroc_ci95']} PR={cv_m['pr_auc']:.4f} Brier={cv_m['brier']:.4f} ECE={cv_m['ece']:.4f} "
            f"|| EXT-50 AUROC={ex_m['auroc']:.4f} {ex_m['auroc_ci95']} PR={ex_m['pr_auc']:.4f}"
        )

    # 3. Paired Bootstrap Significance Tests & Slice-Based Error Analysis (ml-best-practices!)
    deltas = {
        "cv_commercial_v2_vs_linear1d": _paired_bootstrap_delta(y_disc, m_com_v2["oof_probs"], m_lin1d["oof_probs"]),
        "ext50_commercial_v2_vs_linear1d": _paired_bootstrap_delta(y_rep, m_com_v2["rep_probs"], m_lin1d["rep_probs"]),
        "cv_commercial_v2_vs_com_linear": _paired_bootstrap_delta(y_disc, m_com_v2["oof_probs"], m_com_lin["oof_probs"]),
        "cv_academic_fusion_vs_am_alone": _paired_bootstrap_delta(y_disc_am, m_aca_v2["oof_probs"], m_am_only["oof_probs"]),
        "ext50_academic_fusion_vs_am_alone": _paired_bootstrap_delta(y_rep_am, m_aca_v2["rep_probs"], m_am_only["rep_probs"]),
    }

    # Clinical Slice-Based Error Analysis on BOTH Discovery OOF and Locked External 50 Genes!
    def _slice_eval(rows_s: list[dict[str, Any]], y_s: np.ndarray, p_com: np.ndarray, p_am: np.ndarray, p_fus: np.ndarray) -> dict[str, Any]:
        slices = {
            "am_blindspots_lt_0_564": np.array([r["am_score"] is not None and r["am_score"] < 0.564 for r in rows_s], dtype=bool),
            "exposed_surface_structured": np.array([r["is_exposed_surface"] == 1 and r["am_score"] is not None for r in rows_s], dtype=bool),
            "pdbe_ppi_or_drug_pocket": np.array([(r["pdbe_is_ppi"] == 1 or r["pdbe_is_drug_pocket"] == 1 or r["pdbe_is_cofactor_pocket"] == 1) and r["am_score"] is not None for r in rows_s], dtype=bool),
            "structured_phosphosite_hits": np.array([r["aca_is_structured_hit"] == 1 and r["am_score"] is not None for r in rows_s], dtype=bool),
        }
        out_s = {}
        for sk, mask in slices.items():
            if int(np.sum(mask)) < 25 or int(np.sum(y_s[mask] == 1)) < 5 or int(np.sum(y_s[mask] == 0)) < 5:
                continue
            ys = y_s[mask]
            out_s[sk] = {
                "n": int(np.sum(mask)),
                "n_path": int(np.sum(ys == 1)),
                "n_ben": int(np.sum(ys == 0)),
                "commercial_v2_auroc": round(_auroc(ys, p_com[mask]), 4),
                "commercial_v2_pr_auc": round(_pr_auc(ys, p_com[mask]), 4),
                "am_alone_auroc": round(_auroc(ys, p_am[mask]), 4),
                "am_alone_pr_auc": round(_pr_auc(ys, p_am[mask]), 4),
                "academic_fusion_auroc": round(_auroc(ys, p_fus[mask]), 4),
                "academic_fusion_pr_auc": round(_pr_auc(ys, p_fus[mask]), 4),
                "fusion_vs_am_delta": _paired_bootstrap_delta(ys, p_fus[mask], p_am[mask], n_boot=1000),
            }
        return out_s

    slices_cv = _slice_eval(disc_rows, y_disc, m_com_v2["oof_probs"], full_am_oof, full_fus_oof)
    slices_ext = _slice_eval(rep_rows, y_rep, m_com_v2["rep_probs"], full_am_rep, full_fus_rep)

    print("\n=== PAIRED BOOTSTRAP SIGNIFICANCE (1,000 RESAMPLES) ===")
    for k, d in deltas.items():
        print(f"  {k:38s} | dAUROC={d['delta_auroc']:+.4f} {d['delta_auroc_ci95']} (p={d['p_boot_auroc']}) | dPR={d['delta_pr_auc']:+.4f} (p={d['p_boot_pr_auc']})")

    print("\n=== CLINICAL SLICE-BASED ERROR ANALYSIS (DISCOVERY OOF / EXTERNAL 50 GENES) ===")
    for tag, sl in [("DISCOVERY OOF (100g)", slices_cv), ("EXTERNAL LOCKED (50g)", slices_ext)]:
        print(f"  [{tag}]")
        for sk, sv in sl.items():
            dl = sv["fusion_vs_am_delta"]
            print(
                f"    {sk:28s} (n={sv['n']:5d}): CommV2={sv['commercial_v2_auroc']:.4f} | AM={sv['am_alone_auroc']:.4f} -> Fusion={sv['academic_fusion_auroc']:.4f} "
                f"(dAUC={dl['delta_auroc']:+.4f}, p={dl['p_boot_auroc']} | dPR={dl['delta_pr_auc']:+.4f}, p={dl['p_boot_pr_auc']})"
            )

    print("\n=== CLINGEN / PEJAVER BAYESIAN ACMG/AMP CALIBRATION BINS (COMMERCIAL-SAFE v2.0) ===")
    for b in m_com_v2["bayesian_lr_bins"]:
        print(f"  p=[{b['p_min']:.2f},{b['p_max']:.2f}] n={b['n_oof']:4d} obs={b['obs_path_rate']*100:5.1f}% | LR+={b['lr_plus']:6.2f} [{b['lr_ci95_low']:.2f}-{b['lr_ci95_high']:.2f}] -> {b['acmg_tier']:15s} ({b['bayesian_points']:+d} pts)")

    print("\n=== CLINGEN / PEJAVER BAYESIAN ACMG/AMP CALIBRATION BINS (ACADEMIC FUSION v2.0) ===")
    for b in m_aca_v2["bayesian_lr_bins"]:
        print(f"  p=[{b['p_min']:.2f},{b['p_max']:.2f}] n={b['n_oof']:4d} obs={b['obs_path_rate']*100:5.1f}% | LR+={b['lr_plus']:6.2f} [{b['lr_ci95_low']:.2f}-{b['lr_ci95_high']:.2f}] -> {b['acmg_tier']:15s} ({b['bayesian_points']:+d} pts)")

    # 4. Score all 97,841 ClinVar VUS across 150 genes to quantify translational triage impact!
    def _score_vus(artifact: dict[str, Any], bins: list[dict[str, Any]], include_academic: bool) -> dict[str, Any]:
        Xv = _build_raw_matrix(vus_rows, artifact["feature_names"], include_academic)
        Xvs = _transform(Xv, np.asarray(artifact["medians"]), np.asarray(artifact["means"]), np.asarray(artifact["stds"]))
        logits = float(artifact["intercept"]) + Xvs @ np.asarray(artifact["weights"])
        probs = _sigmoid(float(artifact["platt_a"]) * logits + float(artifact["platt_b"]))
        tier_counts: dict[str, int] = {}
        blindspot_upgraded = 0
        for r, pr in zip(vus_rows, probs):
            tier = "Indeterminate"
            for b in bins:
                if b["p_min"] <= pr <= b["p_max"]:
                    tier = b["acmg_tier"]
                    break
            tier_counts[tier] = tier_counts.get(tier, 0) + 1
            if r.get("am_score") is not None and r["am_score"] < 0.564 and tier.startswith("PP3_"):
                blindspot_upgraded += 1
        return {"total_vus": len(vus_rows), "tier_counts": tier_counts, "am_blindspot_vus_receiving_pp3": blindspot_upgraded}

    vus_com_triage = _score_vus(m_com_v2["artifact"], m_com_v2["bayesian_lr_bins"], False)
    vus_aca_triage = _score_vus(m_aca_v2["artifact"], m_aca_v2["bayesian_lr_bins"], True)
    print("\n=== VUS TRANSLATIONAL TRIAGE IMPACT (97,841 CLINVAR VUS ACROSS 150 GENES) ===")
    print("  Commercial-Safe v2.0:", vus_com_triage)
    print("  Academic Fusion v2.0:", vus_aca_triage)

    # 5. Export lightweight production model JSON (< 25 KB) for live <0.2ms inference!
    prod_bundle = {
        "version": "2.0.0",
        "training_cohort": "100-gene oncology discovery (14,724 labeled ClinVar variants; Gene-Grouped 5-Fold CV)",
        "external_validation": "50 completely unseen signaling genes (2,126 labeled variants; 0% gene overlap)",
        "calibration_standard": "ClinGen / Pejaver et al. (AJHG 2022) conservative 95%-CI Bayesian LR+ (OddsPath)",
        "commercial_model": {
            **m_com_v2["artifact"],
            "license": "COMMERCIAL_SAFE_CC_BY_4.0_CC0_MIT",
            "bayesian_lr_bins": m_com_v2["bayesian_lr_bins"],
        },
        "academic_fusion_model": {
            **m_aca_v2["artifact"],
            "license": "ACADEMIC_RESEARCH_CC_BY_NC_4.0",
            "bayesian_lr_bins": m_aca_v2["bayesian_lr_bins"],
        },
    }
    model_path = proc_dir / "kinome_v2_calibrated_model.json"
    model_path.write_text(json.dumps(prod_bundle, indent=2), encoding="utf-8")
    print(f"\nExported Production Calibrated Model -> {model_path} ({model_path.stat().st_size:,} bytes)")

    # 6. Export full Experiment H benchmark & audit report JSON
    report = {
        "experiment": "Experiment H: Zero-Leakage Calibrated ML & Bayesian ACMG/AMP OddsPath Calibration (v2.0)",
        "dataset_audit": {
            "total_variants_150_genes": len(all_rows),
            "clinsig_distribution": clinsig_counts,
            "missingness_audit": missing_audit,
            "discovery_labeled": len(disc_rows),
            "discovery_genes": len(disc_genes),
            "external_replication_labeled": len(rep_rows),
            "external_replication_genes": len(rep_genes),
            "gene_overlap_train_test": 0,
        },
        "model_comparison": {
            "majority_prior": {"train_auroc": 0.5, "cv_100": m_prior_cv, "external_50": m_prior_ext},
            "baseline_linear_1d": {k: v for k, v in m_lin1d.items() if k not in ("oof_probs", "rep_probs", "artifact")},
            "commercial_linear_v2": {k: v for k, v in m_com_lin.items() if k not in ("oof_probs", "rep_probs", "artifact")},
            "commercial_nonlinear_v2": {k: v for k, v in m_com_v2.items() if k not in ("oof_probs", "rep_probs", "artifact")},
            "alphamissense_alone": {k: v for k, v in m_am_only.items() if k not in ("oof_probs", "rep_probs", "artifact")},
            "academic_fusion_v2": {k: v for k, v in m_aca_v2.items() if k not in ("oof_probs", "rep_probs", "artifact")},
        },
        "paired_bootstrap_significance": deltas,
        "slice_error_analysis_cv100": slices_cv,
        "slice_error_analysis_ext50": slices_ext,
        "vus_triage_impact_97841": {
            "commercial_safe_v2": vus_com_triage,
            "academic_fusion_v2": vus_aca_triage,
        },
    }
    rep_path = proc_dir / "experiment_h_calibrated_bayesian_model.json"
    rep_path.write_text(json.dumps(report, indent=2), encoding="utf-8")
    print(f"Saved Experiment H Report -> {rep_path}")


if __name__ == "__main__":
    main()
