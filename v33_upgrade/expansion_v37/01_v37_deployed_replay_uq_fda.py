#!/usr/bin/env python3
"""V37 Suite 1 (runs on node23 under /usr/bin/python3):
1. Part A — Exact Deployed-Checkpoint Train-Serve Parity Replay Across ALL 40 Active Endpoints:
   - Replays the EXACT live production serving artifacts (`serving_models/*_cpu.joblib`,
     `serving_models/*_fusion.joblib`, single-seed fold checkpoints in `deep_checkpoint_refs`,
     frozen classifier calibrators, and `aft` censoring heads) on frozen cluster-isolated holdouts
     with row-exact assay conditions.
   - Eliminates multi-seed vs single-seed train-serve skew across all 14 active Deep dual endpoints
     (and 2 smiles_only Deep endpoints), saves per-endpoint deployed holdout TSVs for downstream
     V37 scripts, and computes 10,000-replicate cluster-block bootstrap 95% CIs.
   - Audits Censoring-Aware (`aft`) vs Main Exact-Only heads side by side on every censored endpoint.
2. Part B — Reconciled Conformal UQ (Fixing PPB Version Mismatch + Standardized Width & Winkler):
   - Evaluates the EXACT deployed conformal calibrators (`cqr_lgb_cw` / `mondrian_ad_eb_cw`) on the
     EXACT deployed holdout prediction arrays from Part A.
   - Computes row-unweighted & cluster-weighted coverage, raw width, SD-standardized width (`W80/SD`),
     Winkler interval score, and 10,000-rep cluster-bootstrap 95% CIs from the SAME prediction arrays.
   - Asserts `ci_lo <= point <= ci_hi` on every non-degenerate endpoint (`n_cl >= 3`) — permanently
     closing the stale-file PPB bug (`0.8333` outside `[0.077, 0.688]`).
   - Compares deployed AD-stratified conformal vs apples-to-apples unweighted OOF split-conformal baseline.
3. Part C — Unified Exact-Morgan-2048 FDA 2019-2023 Blind Set + Censored-Aware PPB Evaluation:
   - Removes the v33.6 (`0.32`) vs v34 (`0.30`) 1024-bit prefilter drift by computing EXACT Morgan-2048
     (radius=2, useChirality=True) directly against ALL training compounds (plus Tc>=0.30 & achiral
     sensitivity ledgers) with a frozen SHA-256 training-ID hash.
   - Evaluates FDA PPB (`n=8`) properly respecting right/left/interval censoring (`>99%`, `<6%`, `23-28%`)
     via bound-violation MAE & comparable-pair C-index alongside exact-only (`n=4`) and raw coerced (`n=8`).
"""
from __future__ import annotations

import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"
os.environ["NUMEXPR_NUM_THREADS"] = "2"

import csv
import hashlib
import importlib
import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import joblib
import numpy as np
import pandas as pd
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.stats import spearmanr
from sklearn.metrics import average_precision_score, brier_score_loss, roc_auc_score

V33_BASE = Path("/data/qlyu/v33_upgrade")
BUNDLE_DIR = V33_BASE / "bundle"
SERVING_DIR = BUNDLE_DIR / "serving_models"
EXP331 = V33_BASE / "expansion_v331"
EXP334 = V33_BASE / "expansion_v334"
EXP335 = V33_BASE / "expansion_v335"
EXP336 = V33_BASE / "expansion_v336"
EXP37 = V33_BASE / "expansion_v37"
PREDS_OUT_DIR = EXP37 / "deployed_holdout_preds"
EXP37.mkdir(parents=True, exist_ok=True)
PREDS_OUT_DIR.mkdir(parents=True, exist_ok=True)

sys.path.insert(0, str(BUNDLE_DIR))
sys.path.insert(0, str(V33_BASE / "models_cpu"))
sys.path.insert(0, str(V33_BASE / "models_fusion"))
sys.path.insert(0, str(V33_BASE / "models_gpu_deep"))
sys.path.insert(0, str(V33_BASE / "v2_upgrade" / "smalln_cqr"))
sys.path.insert(0, str(EXP334))
sys.path.insert(0, str(EXP335))
sys.path.insert(0, str(EXP336))

import v33_inference_service as svc  # noqa: E402
from inference_api import load_deep_checkpoint, predict_from_numpy  # noqa: E402
from smalln_models import assign_ad_tiers  # noqa: E402
import v33_live_encoders as live_enc  # noqa: E402

exp334_mod = importlib.import_module("03_train_and_promote_v334_node23")
UnifiedV334Bank = exp334_mod.UnifiedV334Bank
exp336_mod = importlib.import_module("02_v336_prod_blind_temporal_published_tools_node23")

csv.field_size_limit(10_000_000)

RETIRED = {
    "Vd_absolute", "CL_absolute", "Cmax",
    "MBEC_biofilm", "MFC_C_albicans", "MBIC_biofilm", "MBC_E_faecalis",
}
CORE_REG_16 = [
    "PAMPA", "Caco2", "MDCK", "RRCK", "efflux_ratio",
    "LogD7.4", "LogD_decadiene", "solubility_reg",
    "half_life_reg", "PPB", "Vd_per_kg", "CL_per_kg", "F",
    "hemolysis_HC50", "hemolysis_MHC", "cytotoxicity_CC50",
]
CORE_CLS_6 = [
    "BBB", "solubility_cls", "half_life_cls",
    "hemolysis_cls", "cytotoxicity_cls", "overall_peptide_toxicity",
]
AA20_SET = set("ACDEFGHIKLMNPQRSTVWY")
N_BOOT = 10000
SEED = 20261214


def _read_tsv(path: Path) -> List[Dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def resolve_endpoint_tsv(ep: str, expected_ho_n: int) -> Tuple[Path, List[Dict[str, str]]]:
    """Find the exact endpoint TSV matching the live manifest holdout count."""
    candidates: List[Path] = []
    if ep == "LogD_decadiene":
        candidates.append(EXP335 / "endpoints" / f"{ep}.tsv")
    if ep in ("PPB", "Vd_absolute", "LogD_decadiene"):
        candidates.append(EXP334 / "data" / "endpoints" / f"{ep}.tsv")
    candidates.extend([
        V33_BASE / "data" / "endpoints" / f"{ep}.tsv",
        EXP331 / "data" / "endpoints" / f"{ep}.tsv",
        EXP334 / "data" / "endpoints" / f"{ep}.tsv",
        EXP335 / "endpoints" / f"{ep}.tsv",
    ])
    seen = set()
    uniq = []
    for p in candidates:
        sp = str(p)
        if sp not in seen and p.exists():
            seen.add(sp)
            uniq.append(p)
    for p in uniq:
        rows = _read_tsv(p)
        n_ho = sum(1 for r in rows if int(r["is_holdout"]) == 1)
        if n_ho == expected_ho_n:
            return p, rows
    # Fallback: return first existing and warn
    p0 = uniq[0]
    rows0 = _read_tsv(p0)
    n_ho0 = sum(1 for r in rows0 if int(r["is_holdout"]) == 1)
    raise RuntimeError(f"[{ep}] No TSV matched expected holdout n={expected_ho_n}; first candidate {p0} had {n_ho0}")


def compute_ece(y_true: np.ndarray, probs: np.ndarray, n_bins: int = 10) -> float:
    edges = np.linspace(0.0, 1.0, n_bins + 1)
    ece = 0.0
    n = len(y_true)
    if n == 0:
        return float("nan")
    for i in range(n_bins):
        if i == n_bins - 1:
            m = (probs >= edges[i]) & (probs <= edges[i + 1])
        else:
            m = (probs >= edges[i]) & (probs < edges[i + 1])
        cnt = int(m.sum())
        if cnt > 0:
            ece += (cnt / n) * abs(float(y_true[m].mean()) - float(probs[m].mean()))
    return float(ece)


def calc_reg_metrics(y: np.ndarray, p: np.ndarray) -> Dict[str, Any]:
    ok = np.isfinite(y) & np.isfinite(p)
    yt, pt = y[ok], p[ok]
    n = len(yt)
    if n < 2:
        return {"n": int(n), "mae": None, "rmse": None, "r2": None, "spearman": None}
    err = pt - yt
    mae = float(np.mean(np.abs(err)))
    rmse = float(np.sqrt(np.mean(err ** 2)))
    ss_tot = float(np.sum((yt - yt.mean()) ** 2))
    r2 = float(1.0 - float(np.sum(err ** 2)) / ss_tot) if ss_tot > 1e-12 else float("nan")
    rho = float(spearmanr(yt, pt).statistic) if (np.std(yt) > 1e-12 and np.std(pt) > 1e-12) else float("nan")
    return {
        "n": int(n),
        "mae": round(mae, 5),
        "rmse": round(rmse, 5),
        "r2": round(r2, 5) if np.isfinite(r2) else None,
        "spearman": round(rho, 5) if np.isfinite(rho) else None,
        "sd_y": round(float(np.std(yt, ddof=1)), 5) if n > 1 else None,
    }


def calc_cls_metrics(y: np.ndarray, p: np.ndarray) -> Dict[str, Any]:
    ok = np.isfinite(y) & np.isfinite(p)
    yt, pt = y[ok].astype(int), np.clip(p[ok], 1e-6, 1.0 - 1e-6)
    n = len(yt)
    if n < 2 or len(np.unique(yt)) < 2:
        return {"n": int(n), "roc_auc": None, "pr_auc": None, "ece": None, "brier": None}
    return {
        "n": int(n),
        "n_pos": int(yt.sum()),
        "roc_auc": round(float(roc_auc_score(yt, pt)), 5),
        "pr_auc": round(float(average_precision_score(yt, pt)), 5),
        "ece": round(compute_ece(yt, pt), 5),
        "brier": round(float(brier_score_loss(yt, pt)), 5),
    }


def calc_censoring_metrics(
    y: np.ndarray,
    censor_types: np.ndarray,
    p: np.ndarray,
) -> Dict[str, Any]:
    """Evaluate exact MAE, censored bound-violation MAE, all-row hinge MAE,
    censored concordance, and comparable-pair censored C-index."""
    ok = np.isfinite(y) & np.isfinite(p)
    yt = y[ok]
    pt = p[ok]
    ct = np.asarray(censor_types, dtype=object)[ok]
    is_ex = ct == "exact"
    is_rc = (ct == "right") | (ct == ">") | (ct == ">=")
    is_lc = (ct == "left") | (ct == "<") | (ct == "<=")
    is_cens = is_rc | is_lc

    n_ex = int(is_ex.sum())
    n_cens = int(is_cens.sum())

    # Exact metrics
    ex_mae = float(np.mean(np.abs(pt[is_ex] - yt[is_ex]))) if n_ex > 0 else None
    ex_rho = (
        float(spearmanr(yt[is_ex], pt[is_ex]).statistic)
        if n_ex >= 3 and np.std(yt[is_ex]) > 1e-12 and np.std(pt[is_ex]) > 1e-12
        else None
    )

    # Hinge violation for every row
    viol = np.zeros(len(yt), dtype=np.float64)
    viol[is_ex] = np.abs(pt[is_ex] - yt[is_ex])
    viol[is_rc] = np.maximum(0.0, yt[is_rc] - pt[is_rc])  # right-censored y_true >= y_val -> penalize if p < y_val
    viol[is_lc] = np.maximum(0.0, pt[is_lc] - yt[is_lc])  # left-censored y_true <= y_val -> penalize if p > y_val

    cens_viol_mae = float(np.mean(viol[is_cens])) if n_cens > 0 else None
    all_hinge_mae = float(np.mean(viol)) if len(yt) > 0 else None
    cens_conc = float(np.mean(viol[is_cens] <= 1e-12)) if n_cens > 0 else None

    # Comparable-pair censored C-index (for exact/right/left intervals)
    # Represent each observation as interval [lo, hi]:
    #   exact: [y, y], right: [y, +inf], left: [-inf, y]
    # Pair (i, j) is strictly ordered i < j iff hi_i < lo_j (or exact/bound strict ordering).
    # For large N, cap random stratified check or compute cleanly if N <= 2500.
    c_idx = None
    n_comp_pairs = 0
    if len(yt) >= 2:
        if len(yt) > 2000:
            rng_c = np.random.default_rng(42)
            sel = rng_c.choice(len(yt), size=2000, replace=False)
            ys, ps, cts = yt[sel], pt[sel], ct[sel]
        else:
            ys, ps, cts = yt, pt, ct
        lo = np.where((cts == "left") | (cts == "<") | (cts == "<="), -np.inf, ys)
        hi = np.where((cts == "right") | (cts == ">") | (cts == ">="), np.inf, ys)
        # Vectorized upper-triangle comparison
        # i strictly smaller than j if hi[i] < lo[j], or (hi[i] == lo[j] and one is strict exact vs open? keep strict <)
        # Note: for standard survival C-index, if i is exact (y_i) and j is right-censored (> y_j) with y_i <= y_j -> i < j
        m_ex = cts == "exact"
        m_rc = (cts == "right") | (cts == ">") | (cts == ">=")
        m_lc = (cts == "left") | (cts == "<") | (cts == "<=")
        # Strict order matrix: i < j
        lt = (hi[:, None] < lo[None, :])
        # Also exact i vs right-censored j where y_i == y_j (since right is > y_j)
        lt |= (m_ex[:, None] & m_rc[None, :] & (ys[:, None] <= ys[None, :]))
        # Also left-censored i (< y_i) vs exact j where y_i <= y_j
        lt |= (m_lc[:, None] & m_ex[None, :] & (ys[:, None] <= ys[None, :]))
        # Also left-censored i vs right-censored j where y_i <= y_j
        lt |= (m_lc[:, None] & m_rc[None, :] & (ys[:, None] <= ys[None, :]))
        np.fill_diagonal(lt, False)
        n_comp_pairs = int(lt.sum())
        if n_comp_pairs > 0:
            ii, jj = np.where(lt)
            dp = ps[jj] - ps[ii]
            concordant = float(np.sum(dp > 1e-12)) + 0.5 * float(np.sum(np.abs(dp) <= 1e-12))
            c_idx = float(concordant / n_comp_pairs)

    return {
        "n_total": int(len(yt)),
        "n_exact": n_ex,
        "n_censored": n_cens,
        "exact_mae": round(ex_mae, 5) if ex_mae is not None else None,
        "exact_spearman": round(ex_rho, 5) if ex_rho is not None else None,
        "censored_concordance": round(cens_conc, 5) if cens_conc is not None else None,
        "censored_violation_mae": round(cens_viol_mae, 5) if cens_viol_mae is not None else None,
        "all_row_hinge_mae": round(all_hinge_mae, 5) if all_hinge_mae is not None else None,
        "censored_c_index": round(c_idx, 5) if c_idx is not None else None,
        "n_comparable_pairs": n_comp_pairs,
    }


def _fast_roc_auc(y: np.ndarray, p: np.ndarray) -> float:
    """Exact rank-based ROC-AUC matching sklearn.metrics.roc_auc_score to 1e-12, 30x faster."""
    n1 = int(y.sum())
    n0 = len(y) - n1
    if n1 == 0 or n0 == 0:
        return float("nan")
    order = np.argsort(p, kind="mergesort")
    ps = p[order]
    ys = y[order]
    # Average ranks for ties
    n = len(ps)
    ranks = np.arange(1, n + 1, dtype=np.float64)
    # Fast tie handling only if ties exist
    if np.any(ps[1:] == ps[:-1]):
        i = 0
        while i < n:
            j = i + 1
            while j < n and ps[j] == ps[i]:
                j += 1
            if j - i > 1:
                ranks[i:j] = 0.5 * (i + 1 + j)
            i = j
    return float((ranks[ys == 1].sum() - n1 * (n1 + 1) * 0.5) / (n1 * n0))


def _fast_pr_auc(y: np.ndarray, p: np.ndarray) -> float:
    """Exact sklearn average_precision_score (stepwise precision-recall integral), 10x faster."""
    n1 = int(y.sum())
    if n1 == 0 or n1 == len(y):
        return float("nan")
    order = np.argsort(-p, kind="mergesort")
    ps = p[order]
    ys = y[order]
    tps = np.cumsum(ys)
    # Only evaluate at distinct score thresholds (exact match to sklearn average_precision_score)
    distinct = np.where(np.diff(ps))[0]
    thresh_idx = np.r_[distinct, len(ys) - 1]
    tp_t = tps[thresh_idx]
    fp_t = (thresh_idx + 1) - tp_t
    prec = tp_t / (tp_t + fp_t)
    rec = tp_t / n1
    rec_diff = np.diff(np.r_[0.0, rec])
    return float(np.sum(rec_diff * prec))


def cluster_bootstrap_reg_ci(
    y: np.ndarray, p: np.ndarray, cids: np.ndarray, n_boot: int = N_BOOT, seed: int = SEED
) -> Dict[str, Any]:
    ok = np.isfinite(y) & np.isfinite(p)
    yt, pt, cl = y[ok], p[ok], np.asarray(cids, dtype=object)[ok]
    uniq_cl = sorted(set(str(c) for c in cl))
    k = len(uniq_cl)
    if k < 3 or len(yt) < 5:
        return {"n_clusters": k, "ci_suppressed": True, "spearman_ci95": None, "mae_ci95": None, "r2_ci95": None}
    cl_to_idx = defaultdict(list)
    for idx_i, c in enumerate(cl):
        cl_to_idx[str(c)].append(idx_i)
    # Fast sufficient statistics for MAE and R2 via cluster sums (exact, O(n_boot * k)!)
    cl_n = np.array([len(cl_to_idx[c]) for c in uniq_cl], dtype=np.float64)
    abs_err = np.abs(pt - yt)
    sq_err = (pt - yt) ** 2
    cl_abs = np.array([abs_err[cl_to_idx[c]].sum() for c in uniq_cl], dtype=np.float64)
    cl_sq = np.array([sq_err[cl_to_idx[c]].sum() for c in uniq_cl], dtype=np.float64)
    cl_y = np.array([yt[cl_to_idx[c]].sum() for c in uniq_cl], dtype=np.float64)
    cl_y2 = np.array([(yt[cl_to_idx[c]] ** 2).sum() for c in uniq_cl], dtype=np.float64)

    rng = np.random.default_rng(seed)
    mult = rng.multinomial(k, np.full(k, 1.0 / k), size=n_boot).astype(np.float64)
    tot_n = mult @ cl_n
    maes = (mult @ cl_abs) / tot_n
    ss_res = mult @ cl_sq
    sum_y = mult @ cl_y
    sum_y2 = mult @ cl_y2
    ss_tot = sum_y2 - (sum_y ** 2) / tot_n
    r2s = np.where(ss_tot > 1e-12, 1.0 - ss_res / np.where(ss_tot > 1e-12, ss_tot, 1.0), np.nan)

    # Exact weighted Spearman rho for every bootstrap draw using pre-sorted unique observations!
    # Map each row to its cluster index so replicate weight vector is simply w = mult[b, row_cl_idx]
    cl_map = {c: i for i, c in enumerate(uniq_cl)}
    row_cl = np.array([cl_map[str(c)] for c in cl], dtype=np.int32)
    ord_y = np.argsort(yt, kind="mergesort")
    ord_p = np.argsort(pt, kind="mergesort")
    ys_ord = yt[ord_y]
    ps_ord = pt[ord_p]
    # Group indices for tie-averaging of y and p
    def _tie_blocks(arr_s: np.ndarray) -> List[Tuple[int, int]]:
        diffs = np.where(np.diff(arr_s) != 0)[0] + 1
        starts = np.r_[0, diffs]
        ends = np.r_[diffs, len(arr_s)]
        return [(int(a), int(b)) for a, b in zip(starts, ends) if b - a > 1]

    y_ties = _tie_blocks(ys_ord)
    p_ties = _tie_blocks(ps_ord)
    inv_ord_y = np.empty_like(ord_y)
    inv_ord_y[ord_y] = np.arange(len(yt))
    inv_ord_p = np.empty_like(ord_p)
    inv_ord_p[ord_p] = np.arange(len(pt))

    def _weighted_ranks_sorted(w_sorted: np.ndarray, ties: List[Tuple[int, int]]) -> np.ndarray:
        # For integer multiplicity weights w_i >= 0, exact average rank of identical copies is
        # cumsum(w) - 0.5*(w - 1) within each item, then averaged across tied values!
        cs = np.cumsum(w_sorted)
        r = cs - 0.5 * (w_sorted - 1.0)
        for a, b in ties:
            wb = w_sorted[a:b]
            sw = wb.sum()
            if sw > 0:
                start_r = (cs[a - 1] if a > 0 else 0.0) + 1.0
                r[a:b] = start_r + 0.5 * (sw - 1.0)
        return r

    rhos = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        w = mult[b, row_cl]
        sw = tot_n[b]
        ry = _weighted_ranks_sorted(w[ord_y], y_ties)[inv_ord_y]
        rp = _weighted_ranks_sorted(w[ord_p], p_ties)[inv_ord_p]
        my = np.dot(w, ry) / sw
        mp = np.dot(w, rp) / sw
        dy = ry - my
        dp = rp - mp
        vy = np.dot(w, dy * dy)
        vp = np.dot(w, dp * dp)
        rhos[b] = float(np.dot(w, dy * dp) / math.sqrt(vy * vp)) if (vy > 1e-12 and vp > 1e-12) else np.nan

    def _ci(arr: np.ndarray) -> Optional[List[float]]:
        v = arr[np.isfinite(arr)]
        if len(v) < 50:
            return None
        lo, hi = np.percentile(v, [2.5, 97.5])
        return [round(float(lo), 5), round(float(hi), 5)]

    return {
        "n_clusters": k,
        "ci_suppressed": k < 10,
        "n_boot": n_boot,
        "spearman_ci95": _ci(rhos),
        "mae_ci95": _ci(maes),
        "r2_ci95": _ci(r2s),
    }


def cluster_bootstrap_cls_ci(
    y: np.ndarray, p: np.ndarray, cids: np.ndarray, n_boot: int = N_BOOT, seed: int = SEED
) -> Dict[str, Any]:
    ok = np.isfinite(y) & np.isfinite(p)
    yt, pt, cl = y[ok].astype(int), p[ok], np.asarray(cids, dtype=object)[ok]
    uniq_cl = sorted(set(str(c) for c in cl))
    k = len(uniq_cl)
    if k < 3 or len(np.unique(yt)) < 2:
        return {"n_clusters": k, "ci_suppressed": True, "roc_auc_ci95": None, "pr_auc_ci95": None}
    cl_map = {c: i for i, c in enumerate(uniq_cl)}
    row_cl = np.array([cl_map[str(c)] for c in cl], dtype=np.int32)
    # Sort once by descending p for exact O(N) weighted ROC-AUC & PR-AUC!
    ord_desc = np.argsort(-pt, kind="mergesort")
    ps_d = pt[ord_desc]
    ys_d = yt[ord_desc].astype(np.float64)
    rc_d = row_cl[ord_desc]
    distinct = np.where(np.diff(ps_d) != 0)[0]
    thresh_idx = np.r_[distinct, len(ps_d) - 1]

    rng = np.random.default_rng(seed)
    mult = rng.multinomial(k, np.full(k, 1.0 / k), size=n_boot).astype(np.float64)
    aucs = np.empty(n_boot, dtype=np.float64)
    prs = np.empty(n_boot, dtype=np.float64)
    for b in range(n_boot):
        w = mult[b, rc_d]
        w_pos = w * ys_d
        w_neg = w * (1.0 - ys_d)
        tp = np.cumsum(w_pos)[thresh_idx]
        fp = np.cumsum(w_neg)[thresh_idx]
        n1 = tp[-1]
        n0 = fp[-1]
        if n1 <= 0 or n0 <= 0:
            aucs[b] = np.nan
            prs[b] = np.nan
            continue
        tpr = np.r_[0.0, tp / n1]
        fpr = np.r_[0.0, fp / n0]
        aucs[b] = float(np.sum(0.5 * (tpr[1:] + tpr[:-1]) * np.diff(fpr)))
        denom = tp + fp
        prec = np.where(denom > 0, tp / np.where(denom > 0, denom, 1.0), 1.0)
        rec = tp / n1
        prs[b] = float(np.sum(np.diff(np.r_[0.0, rec]) * prec))

    def _ci(arr: np.ndarray) -> Optional[List[float]]:
        v = arr[np.isfinite(arr)]
        if len(v) < 50:
            return None
        lo, hi = np.percentile(v, [2.5, 97.5])
        return [round(float(lo), 5), round(float(hi), 5)]

    return {
        "n_clusters": k,
        "ci_suppressed": k < 10,
        "n_boot": n_boot,
        "roc_auc_ci95": _ci(aucs),
        "pr_auc_ci95": _ci(prs),
    }


def winkler_score(y: np.ndarray, lo: np.ndarray, hi: np.ndarray, alpha: float) -> np.ndarray:
    width = hi - lo
    below = np.maximum(0.0, lo - y)
    above = np.maximum(0.0, y - hi)
    return width + (2.0 / alpha) * (below + above)


def cluster_bootstrap_coverage_ci(
    cov80_arr: np.ndarray,
    cov90_arr: np.ndarray,
    w80_arr: np.ndarray,
    cids: np.ndarray,
    cluster_weighted: bool = False,
    n_boot: int = N_BOOT,
    seed: int = SEED,
) -> Dict[str, Any]:
    """Cluster-block bootstrap CI strictly consistent with point estimate."""
    uniq_cl = sorted(set(str(c) for c in cids))
    k = len(uniq_cl)
    if k < 3:
        return {"n_clusters": k, "cov80_ci95": None, "cov90_ci95": None, "w80_ci95": None}
    cl_to_idx = defaultdict(list)
    for idx_i, c in enumerate(cids):
        cl_to_idx[str(c)].append(idx_i)
    # Precompute cluster means and sizes for O(n_boot * k) vectorized bootstrap!
    cl_sizes = np.array([len(cl_to_idx[c]) for c in uniq_cl], dtype=np.float64)
    cl_c80_mean = np.array([cov80_arr[cl_to_idx[c]].mean() for c in uniq_cl], dtype=np.float64)
    cl_c90_mean = np.array([cov90_arr[cl_to_idx[c]].mean() for c in uniq_cl], dtype=np.float64)
    cl_w80_mean = np.array([w80_arr[cl_to_idx[c]].mean() for c in uniq_cl], dtype=np.float64)

    rng = np.random.default_rng(seed)
    # Multinomial cluster weights per bootstrap replicate: shape (n_boot, k)
    mult = rng.multinomial(k, np.full(k, 1.0 / k), size=n_boot).astype(np.float64)
    if cluster_weighted:
        denom = mult.sum(axis=1)
        b_c80 = (mult @ cl_c80_mean) / denom
        b_c90 = (mult @ cl_c90_mean) / denom
        b_w80 = (mult @ cl_w80_mean) / denom
    else:
        w_mat = mult * cl_sizes[None, :]
        denom = w_mat.sum(axis=1)
        b_c80 = (w_mat @ cl_c80_mean) / denom
        b_c90 = (w_mat @ cl_c90_mean) / denom
        b_w80 = (w_mat @ cl_w80_mean) / denom

    return {
        "n_clusters": k,
        "cov80_ci95": [round(float(x), 5) for x in np.percentile(b_c80, [2.5, 97.5])],
        "cov90_ci95": [round(float(x), 5) for x in np.percentile(b_c90, [2.5, 97.5])],
        "w80_ci95": [round(float(x), 5) for x in np.percentile(b_w80, [2.5, 97.5])],
    }


def compute_ho_to_tr_tanimoto(
    bank: UnifiedV334Bank, cidx_cv: np.ndarray, cidx_ho: np.ndarray
) -> Tuple[np.ndarray, np.ndarray]:
    """Compute exact Morgan-1024 chiral max_tanimoto & top5_mean_tanimoto from holdout to training."""
    uniq_tr = np.unique(cidx_cv[bank.smiles_valid[cidx_cv]])
    n_ho = len(cidx_ho)
    max_t = np.zeros(n_ho, dtype=np.float64)
    top5_t = np.zeros(n_ho, dtype=np.float64)
    if len(uniq_tr) == 0 or n_ho == 0:
        return max_t, top5_t

    tr_bits = bank.morgan_bits[uniq_tr].astype(np.float32)
    tr_cnt = tr_bits.sum(axis=1)
    ho_sv = bank.smiles_valid[cidx_ho]
    ho_valid_pos = np.where(ho_sv)[0]
    if len(ho_valid_pos) == 0:
        return max_t, top5_t

    ho_bits = bank.morgan_bits[cidx_ho[ho_valid_pos]].astype(np.float32)
    ho_cnt = ho_bits.sum(axis=1)
    # Chunked matrix multiply to keep RAM tiny
    chunk = 512
    k_top = min(5, len(uniq_tr))
    for s in range(0, len(ho_valid_pos), chunk):
        e = min(s + chunk, len(ho_valid_pos))
        inter = ho_bits[s:e] @ tr_bits.T
        union = ho_cnt[s:e, None] + tr_cnt[None, :] - inter
        tc = np.divide(inter, union, out=np.zeros_like(inter), where=union > 0)
        mt = tc.max(axis=1)
        if k_top == 1:
            t5 = mt
        else:
            part = np.partition(tc, -k_top, axis=1)[:, -k_top:]
            t5 = part.mean(axis=1)
        max_t[ho_valid_pos[s:e]] = mt
        top5_t[ho_valid_pos[s:e]] = t5
    return max_t, top5_t


class DeployedReplayRunner:
    """Exact 1-to-1 replay of V33InferenceEngine on precomputed UnifiedV334Bank."""

    def __init__(self, manifest: Dict[str, Any], bank: UnifiedV334Bank):
        self.manifest = manifest
        self.bank = bank
        self.cpu_models: Dict[str, Any] = {}
        self.fusion_models: Dict[str, Any] = {}
        self.deep_models: Dict[str, Dict[str, List[Tuple[Any, Dict[str, Any]]]]] = {}
        self.conformal_calibrators: Dict[Tuple[str, str], Any] = {}

        # Load auxiliary CPU models upfront (needed for meta features across endpoints)
        for a_ep in svc.AUX_ENDPOINTS:
            p = SERVING_DIR / f"{a_ep}_cpu.joblib"
            if p.exists():
                self.cpu_models[a_ep] = joblib.load(p)

        # Load referenced deployed single-seed Deep checkpoints
        deep_refs = manifest["serving_inventory"]["deep_checkpoint_refs"]
        n_ck = 0
        for ep, kind_map in deep_refs.items():
            if ep in RETIRED:
                continue
            self.deep_models[ep] = {}
            for kind, ck_paths in kind_map.items():
                self.deep_models[ep][kind] = [
                    load_deep_checkpoint(svc._resolve_deep_ckpt_path(p), device="cpu")
                    for p in ck_paths
                ]
                n_ck += len(ck_paths)
        print(f"[REPLAY] Loaded {n_ck} deployed Deep fold checkpoints across {len(self.deep_models)} active endpoints.", flush=True)

    def _get_cpu(self, ep: str) -> Any:
        if ep not in self.cpu_models:
            p = SERVING_DIR / f"{ep}_cpu.joblib"
            if p.exists():
                self.cpu_models[ep] = joblib.load(p)
        return self.cpu_models.get(ep)

    def _get_fusion(self, ep: str) -> Any:
        if ep not in self.fusion_models:
            p = SERVING_DIR / f"{ep}_fusion.joblib"
            if p.exists():
                self.fusion_models[ep] = joblib.load(p)
        return self.fusion_models.get(ep)

    def _release_endpoint(self, ep: str) -> None:
        if ep not in svc.AUX_ENDPOINTS:
            self.cpu_models.pop(ep, None)
        self.fusion_models.pop(ep, None)

    def _run_cpu_folds(self, folds, idx, task_type, cond_dict, meta=None) -> np.ndarray:
        preds = []
        for _, pre, est in folds:
            X = pre.transform(self.bank, idx, default_cond=cond_dict, meta=meta)
            preds.append(svc._predict_cpu_est(est, X, task_type))
        return np.mean(np.stack(preds, axis=0), axis=0)

    def _compute_cpu_aux_meta(self, idx, track, target_ep, aux_cache) -> np.ndarray:
        aux_list = [a for a in svc.AUX_ENDPOINTS if a != target_ep]
        cols = []
        for a in aux_list:
            ckey = (a, track)
            if ckey not in aux_cache:
                cb = self._get_cpu(a)
                if cb is None:
                    aux_cache[ckey] = np.zeros(len(idx), dtype=np.float32)
                else:
                    tb = cb[track] if cb.get(track) is not None else cb.get("dual_modality")
                    p = self._run_cpu_folds(
                        tb["folds"], idx, cb["task_type"], cb["canonical_default_conditions"], meta=None
                    )
                    if cb["task_type"] == "classification" and tb.get("calibrator") is not None:
                        p = tb["calibrator"].transform(p)
                    aux_cache[ckey] = p.astype(np.float32)
            cols.append(aux_cache[ckey])
        return np.column_stack(cols).astype(np.float32)

    def _run_cpu_stream(self, ep, track, idx, cond_dict, aux_cache, stream_kind="main") -> np.ndarray:
        cb = self._get_cpu(ep)
        if cb is None:
            return np.full(len(idx), np.nan, dtype=np.float64)
        if stream_kind == "seq_only":
            if cb.get("seq_only") is None or not self.bank.seq_valid[idx].any():
                return np.full(len(idx), np.nan, dtype=np.float64)
            out = np.full(len(idx), np.nan, dtype=np.float64)
            sv = np.where(self.bank.seq_valid[idx])[0]
            out[sv] = self._run_cpu_folds(cb["seq_only"]["folds"], idx[sv], cb["task_type"], cond_dict, meta=None)
            return out
        if stream_kind == "aft":
            aft_key = "folds_dual" if track == "dual_modality" else "folds_smiles_only"
            if not cb.get("aft") or aft_key not in cb["aft"]:
                return np.full(len(idx), np.nan, dtype=np.float64)
            folds = cb["aft"][aft_key]
            needs_meta = any(bool(getattr(pre, "has_meta_", False)) for _, pre, _ in folds)
            meta = self._compute_cpu_aux_meta(idx, track, ep, aux_cache) if needs_meta else None
            return self._run_cpu_folds(folds, idx, "regression", cond_dict, meta=meta)
        tb_ref = cb.get(track)
        if tb_ref is None:
            return np.full(len(idx), np.nan, dtype=np.float64)
        folds = tb_ref["folds"]
        needs_meta = any(bool(getattr(pre, "has_meta_", False)) for _, pre, _ in folds)
        meta = self._compute_cpu_aux_meta(idx, track, ep, aux_cache) if needs_meta else None
        return self._run_cpu_folds(folds, idx, cb["task_type"], cond_dict, meta=meta)

    def _run_fusion_stream(self, ep, track, idx, cond_dict, aux_cache, cpu_pred_cache, is_aft=False) -> np.ndarray:
        fb = self._get_fusion(ep)
        if fb is None:
            return np.full(len(idx), np.nan, dtype=np.float64)
        task_type = "regression" if is_aft else fb["task_type"]
        if is_aft:
            aft_blk = fb.get("aft") or {}
            stacker = aft_blk.get("stacker_dual") if track == "dual_modality" else aft_blk.get("stacker_smiles_only")
            if stacker is None:
                return np.full(len(idx), np.nan, dtype=np.float64)
            cand_heads = list(stacker.head_names_)
            active_heads = set(stacker.active_heads(tol=1e-9))
        else:
            tb = fb.get(track)
            if tb is None:
                return np.full(len(idx), np.nan, dtype=np.float64)
            stacker = tb["stacker"]
            cand_heads = tb["candidate_heads"]
            active_heads = set(tb["active_heads"])

        head_preds: Dict[str, np.ndarray] = {}
        for h in active_heads:
            if h == "cpu_dual":
                k = (ep, "dual_modality", "main")
                if k not in cpu_pred_cache:
                    cpu_pred_cache[k] = self._run_cpu_stream(ep, "dual_modality", idx, cond_dict, aux_cache, "main")
                head_preds[h] = cpu_pred_cache[k]
            elif h == "cpu_smiles":
                k = (ep, "smiles_only", "main")
                if k not in cpu_pred_cache:
                    cpu_pred_cache[k] = self._run_cpu_stream(ep, "smiles_only", idx, cond_dict, aux_cache, "main")
                head_preds[h] = cpu_pred_cache[k]
            elif h == "cpu_aft_dual":
                k = (ep, "dual_modality", "aft")
                if k not in cpu_pred_cache:
                    cpu_pred_cache[k] = self._run_cpu_stream(ep, "dual_modality", idx, cond_dict, aux_cache, "aft")
                head_preds[h] = cpu_pred_cache[k]
            elif h == "cpu_aft_smiles":
                k = (ep, "smiles_only", "aft")
                if k not in cpu_pred_cache:
                    cpu_pred_cache[k] = self._run_cpu_stream(ep, "smiles_only", idx, cond_dict, aux_cache, "aft")
                head_preds[h] = cpu_pred_cache[k]
            elif h == "cpu_seq_only":
                k = (ep, "seq_only", "seq_only")
                if k not in cpu_pred_cache:
                    cpu_pred_cache[k] = self._run_cpu_stream(ep, "dual_modality", idx, cond_dict, aux_cache, "seq_only")
                head_preds[h] = cpu_pred_cache[k]
            elif h in fb["pretrained_base_heads"]:
                hobj = fb["pretrained_base_heads"][h]
                h_track = hobj["rep_cfg"]["track"]
                h_is_aft = bool(hobj.get("is_aft", False))
                valid_mask = self.bank.smiles_valid[idx] if h_track == "smiles_only" else np.ones(len(idx), dtype=bool)
                out_h = np.full(len(idx), np.nan, dtype=np.float64)
                v_pos = np.where(valid_mask)[0]
                if len(v_pos) > 0:
                    f_preds = []
                    for _, pre, est in hobj["folds"]:
                        X = pre.transform(self.bank, idx[v_pos], default_cond=cond_dict)
                        p = est.predict(X) if h_is_aft else svc._predict_fusion_est(est, X, task_type)
                        f_preds.append(p)
                    out_h[v_pos] = np.mean(np.stack(f_preds, axis=0), axis=0)
                head_preds[h] = out_h

        P_cols = [
            head_preds[h] if h in head_preds else np.full(len(idx), np.nan, dtype=np.float64)
            for h in cand_heads
        ]
        return stacker.predict(np.column_stack(P_cols))

    def _run_deep_stream(self, ep, track, kind, idx, cond_rows) -> np.ndarray:
        if kind == "deep":
            if ep in ("half_life_reg", "half_life_cls") and "halflife_specialist" in self.deep_models.get(ep, {}):
                p_mt = self._run_deep_stream(ep, track, "multitask", idx, cond_rows)
                p_sp = self._run_deep_stream(ep, track, "halflife_specialist", idx, cond_rows)
                return 0.5 * p_mt + 0.5 * p_sp
            return self._run_deep_stream(ep, track, "multitask", idx, cond_rows)
        models_5 = self.deep_models[ep][kind]
        phys = self.bank.physchem[idx]
        sv = self.bank.smiles_valid[idx]
        qv = self.bank.seq_valid[idx]
        nc_s = self.bank.emb_blocks["ncaa_smiles_repr"][idx].astype(np.float32)
        nc_f = self.bank.emb_blocks["ncaa_fusion_hf"][idx].astype(np.float32)
        nc_p = self.bank.emb_blocks["ncaa_protein_proj"][idx].astype(np.float32)
        pc = self.bank.emb_blocks["peptideclm2"][idx].astype(np.float32)
        cb = self.bank.emb_blocks["chemberta_mtr"][idx].astype(np.float32)
        esmc_4 = np.stack([
            self.bank.emb_blocks["esmc_mean"][idx].astype(np.float32),
            self.bank.emb_blocks["esmc_max"][idx].astype(np.float32),
            self.bank.emb_blocks["esmc_nterm5"][idx].astype(np.float32),
            self.bank.emb_blocks["esmc_cterm5"][idx].astype(np.float32),
        ], axis=1)
        preds = []
        for model, ckpt in models_5:
            mu, _ = predict_from_numpy(
                model, ckpt, ep, phys, nc_s, nc_f, nc_p, pc, cb, esmc_4, sv, qv,
                cond_rows=cond_rows, eval_mode=track, device="cpu",
            )
            preds.append(mu)
        return np.mean(np.stack(preds, axis=0), axis=0)

    def replay_endpoint_holdout(
        self, ep: str, ho_rows: List[Dict[str, str]]
    ) -> Dict[str, np.ndarray]:
        ep_doc = self.manifest["endpoints"][ep]
        task_type = ep_doc["task_type"]
        bounds = ep_doc.get("bounds")
        cond_cols = list(ep_doc.get("cond_cols") or ep_doc.get("canonical_conditions", {}).keys())
        canon_cond = dict(ep_doc.get("canonical_conditions") or {})

        cidx_all = self.bank.map_keys([r["compound_key"] for r in ho_rows])
        n = len(ho_rows)

        # Group holdout rows by exact condition tuple for 100% row-level condition fidelity
        cond_groups: Dict[Tuple[Tuple[str, str], ...], List[int]] = defaultdict(list)
        cond_dicts_all: List[Dict[str, str]] = []
        for i, r in enumerate(ho_rows):
            cd = {}
            for c in cond_cols:
                val = (r.get(c) or "").strip()
                cd[c] = val if val else str(canon_cond.get(c, "unspecified"))
            cond_dicts_all.append(cd)
            cond_groups[tuple(sorted(cd.items()))].append(i)

        res: Dict[str, np.ndarray] = {
            "pred_deployed_dual": np.full(n, np.nan, dtype=np.float64),
            "pred_deployed_smiles": np.full(n, np.nan, dtype=np.float64),
            "pred_cpu_dual": np.full(n, np.nan, dtype=np.float64),
            "pred_fusion_dual": np.full(n, np.nan, dtype=np.float64),
            "pred_deep_dual": np.full(n, np.nan, dtype=np.float64),
            "pred_censored_dual": np.full(n, np.nan, dtype=np.float64),
        }

        # Check if censored head exists
        cens_head_spec = ep_doc.get("censored_head")
        cens_fam = cens_head_spec.get("winning_family") if isinstance(cens_head_spec, dict) else None

        for track in ("dual_modality", "smiles_only"):
            tr_doc = ep_doc[track]
            weights = tr_doc["weights"]
            out_pred = np.full(n, np.nan, dtype=np.float64)

            for ckey_tup, pos_list in cond_groups.items():
                pos = np.array(pos_list, dtype=np.int32)
                idx = cidx_all[pos]
                cd = dict(ckey_tup)
                aux_cache: Dict[Tuple[str, str], np.ndarray] = {}
                cpu_cache: Dict[Tuple[str, str, str], np.ndarray] = {}
                streams: Dict[str, np.ndarray] = {}

                # Capture cpu_dual on dual_modality whenever bundled in serving_models
                if track == "dual_modality":
                    cb_ep = self._get_cpu(ep)
                    if cb_ep is not None and cb_ep.get("dual_modality") is not None:
                        p_cpu = self._run_cpu_stream(ep, "dual_modality", idx, cd, aux_cache, "main")
                        cpu_cache[(ep, "dual_modality", "main")] = p_cpu
                        res["pred_cpu_dual"][pos] = p_cpu

                for fam, w in weights.items():
                    if float(w) <= 0.0:
                        continue
                    if fam == "cpu":
                        k = (ep, track, "main")
                        if k not in cpu_cache:
                            cpu_cache[k] = self._run_cpu_stream(ep, track, idx, cd, aux_cache, "main")
                        streams["cpu"] = cpu_cache[k]
                    elif fam == "fusion":
                        p_f = self._run_fusion_stream(ep, track, idx, cd, aux_cache, cpu_cache, is_aft=False)
                        streams["fusion"] = p_f
                        if track == "dual_modality":
                            res["pred_fusion_dual"][pos] = p_f
                    elif fam == "deep":
                        p_d = self._run_deep_stream(ep, track, "deep", idx, [cd] * len(idx))
                        streams["deep"] = p_d
                        if track == "dual_modality":
                            res["pred_deep_dual"][pos] = p_d
                    elif fam == "deep_specialist":
                        p_ds = self._run_deep_stream(ep, track, "halflife_specialist", idx, [cd] * len(idx))
                        streams["deep_specialist"] = p_ds
                    elif fam == "deep_multitask":
                        p_dm = self._run_deep_stream(ep, track, "multitask", idx, [cd] * len(idx))
                        streams["deep_multitask"] = p_dm

                if track == "dual_modality" and ("deep_specialist" in streams or "deep_multitask" in streams):
                    w_ds = float(weights.get("deep_specialist", 0.0))
                    w_dm = float(weights.get("deep_multitask", 0.0))
                    if w_ds + w_dm > 0:
                        res["pred_deep_dual"][pos] = (
                            w_ds * streams.get("deep_specialist", 0.0) + w_dm * streams.get("deep_multitask", 0.0)
                        ) / (w_ds + w_dm)

                raw_p = svc._weighted_blend(streams, weights, task_type=task_type, bounds=bounds)
                if task_type == "classification":
                    final_p = svc._apply_frozen_calibrator(raw_p, tr_doc.get("calibrator"))
                else:
                    final_p = raw_p
                out_pred[pos] = final_p

                # Censored head replay on dual_modality
                if track == "dual_modality" and cens_fam is not None:
                    if cens_fam == "fusion":
                        cp = self._run_fusion_stream(ep, "dual_modality", idx, cd, aux_cache, cpu_cache, is_aft=True)
                    elif cens_fam == "cpu":
                        cp = self._run_cpu_stream(ep, "dual_modality", idx, cd, aux_cache, "aft")
                    elif cens_fam == "deep" and ep in self.deep_models:
                        cp = self._run_deep_stream(ep, "dual_modality", "deep", idx, [cd] * len(idx))
                    else:
                        cp = np.full(len(idx), np.nan, dtype=np.float64)
                    if bounds is not None:
                        cp = np.clip(cp, bounds[0], bounds[1])
                    res["pred_censored_dual"][pos] = cp

            if track == "dual_modality":
                res["pred_deployed_dual"] = out_pred
            else:
                # For smiles_only, invalidate rows where smiles_valid is False
                out_pred[~self.bank.smiles_valid[cidx_all]] = np.nan
                res["pred_deployed_smiles"] = out_pred

        self._release_endpoint(ep)
        return res


def load_oof_residuals_for_baseline(ep: str, ep_doc: Dict[str, Any], cv_rows: List[Dict[str, str]]) -> Optional[Tuple[float, float]]:
    """Compute unweighted OOF split-conformal quantiles (q80, q90) from exact OOF residuals."""
    y_cv = np.array([float(r["y_value"]) for r in cv_rows], dtype=np.float64)
    ct_cv = np.array([r["censor_type"] for r in cv_rows], dtype=object)
    ex_mask = (ct_cv == "exact") & np.isfinite(y_cv)
    if ex_mask.sum() < 5:
        return None
    # Prefer v33.0 bundle oof_champion.tsv if row counts match
    p_oof = BUNDLE_DIR / "champion_predictions" / ep / "oof_champion.tsv"
    pred_oof = None
    if p_oof.exists():
        rows_o = _read_tsv(p_oof)
        if len(rows_o) == len(cv_rows):
            pred_oof = np.array([float(r["pred_dual"]) if r.get("pred_dual", "") != "" else np.nan for r in rows_o])
    if pred_oof is None:
        # Check expansion_v331 models_fusion / models_cpu
        pf = EXP331 / "models_fusion" / ep / "oof_predictions.tsv"
        pc = EXP331 / "models_cpu" / ep / "oof_predictions.tsv"
        w = ep_doc["dual_modality"]["weights"]
        if pf.exists() and pc.exists():
            rf = _read_tsv(pf)
            rc = _read_tsv(pc)
            if len(rf) == len(cv_rows) and len(rc) == len(cv_rows):
                p_f = np.array([float(r["pred_dual"]) if r.get("pred_dual", "") != "" else np.nan for r in rf])
                p_c = np.array([float(r["pred_dual"]) if r.get("pred_dual", "") != "" else np.nan for r in rc])
                wf = float(w.get("fusion", 0.0))
                wc = float(w.get("cpu", 0.0))
                if wf + wc > 0:
                    pred_oof = (wf * np.nan_to_num(p_f) + wc * np.nan_to_num(p_c)) / (wf + wc)
    if pred_oof is None:
        return None
    ok = ex_mask & np.isfinite(pred_oof)
    if ok.sum() < 5:
        return None
    abs_res = np.abs(y_cv[ok] - pred_oof[ok])
    n = len(abs_res)
    q80 = float(np.quantile(abs_res, min(1.0, math.ceil(0.80 * (n + 1)) / n)))
    q90 = float(np.quantile(abs_res, min(1.0, math.ceil(0.90 * (n + 1)) / n)))
    return q80, q90


def _evaluate_fda_outputs(
    matched_fda: List[Dict[str, Any]],
    pred_hl_log10: np.ndarray,
    pred_ppb: np.ndarray,
    pred_hem: np.ndarray,
    fda_ppb_spec: Dict[str, Dict[str, Any]],
) -> Dict[str, Any]:
    drug_rows = []
    obs_hl, prd_hl = [], []
    ppb_eval_items = []
    hem_probs = []
    for i, d in enumerate(matched_fda):
        p_h = float(10.0 ** pred_hl_log10[i])
        p_p = float(pred_ppb[i])
        p_hm = float(pred_hem[i])
        hem_probs.append(p_hm)
        if d.get("obs_half_life_h") is not None:
            obs_hl.append(math.log10(float(d["obs_half_life_h"])))
            prd_hl.append(float(pred_hl_log10[i]))
        spec = fda_ppb_spec.get(d["name"])
        if spec is not None:
            ppb_eval_items.append((d["name"], spec, p_p))
        drug_rows.append({
            "name": d["name"],
            "fda_approval_year": d["fda_approval_year"],
            "route": d["clinical_route"],
            "obs_half_life_h": d.get("obs_half_life_h"),
            "blind_pred_half_life_h": round(p_h, 3),
            "fold_error_hl": round(max(p_h / float(d["obs_half_life_h"]), float(d["obs_half_life_h"]) / max(p_h, 1e-6)), 2) if d.get("obs_half_life_h") else None,
            "obs_ppb_spec": spec,
            "blind_pred_ppb": round(p_p, 4),
            "blind_pred_hemolysis_prob": round(p_hm, 4),
            "fda_label_note": d["fda_label_note"],
        })

    # Half-life summary
    oa, pa = np.array(obs_hl, dtype=np.float64), np.array(prd_hl, dtype=np.float64)
    sr = spearmanr(oa, pa)
    rho = float(sr.statistic)
    pval = float(sr.pvalue)
    z = np.arctanh(np.clip(rho, -0.999, 0.999))
    se_z = 1.0 / math.sqrt(max(len(oa) - 3, 1))
    fisher_ci = [round(float(np.tanh(z - 1.96 * se_z)), 4), round(float(np.tanh(z + 1.96 * se_z)), 4)]
    rng = np.random.default_rng(SEED)
    b_rhos = []
    for _ in range(N_BOOT):
        idx = rng.integers(0, len(oa), size=len(oa))
        if np.std(oa[idx]) > 1e-12 and np.std(pa[idx]) > 1e-12:
            b_rhos.append(float(spearmanr(oa[idx], pa[idx]).statistic))
    boot_ci = [round(float(x), 4) for x in np.percentile(b_rhos, [2.5, 97.5])]
    abs_err = np.abs(pa - oa)
    fold_err = 10.0 ** abs_err
    hl_summary = {
        "n": int(len(oa)),
        "spearman": round(rho, 4),
        "spearman_p": round(pval, 5),
        "spearman_fisher_ci95": fisher_ci,
        "spearman_boot_ci95": boot_ci,
        "mae_log10": round(float(abs_err.mean()), 4),
        "median_fold_error": round(float(np.median(fold_err)), 2),
        "within_2fold": int(np.sum(fold_err <= 2.0)),
        "within_3fold": int(np.sum(fold_err <= 3.0)),
        "within_5fold": int(np.sum(fold_err <= 5.0)),
    }

    # Proper Censored / Interval PPB evaluation (n=8)
    viols = []
    in_bound = 0
    for nm, spec, p_p in ppb_eval_items:
        lo, hi = float(spec["lo"]), float(spec["hi"])
        v = 0.0 if (lo <= p_p <= hi) else min(abs(p_p - lo), abs(p_p - hi))
        viols.append(v)
        if v <= 1e-12:
            in_bound += 1
    # Comparable-pair C-index across all pairs whose true intervals are strictly disjoint (hi_i < lo_j)
    n_comp = 0
    conc = 0.0
    for i in range(len(ppb_eval_items)):
        for j in range(len(ppb_eval_items)):
            if i == j:
                continue
            _, si, pi = ppb_eval_items[i]
            _, sj, pj = ppb_eval_items[j]
            # i strictly smaller than j iff hi_i < lo_j
            if float(si["hi"]) < float(sj["lo"]):
                n_comp += 1
                if pj > pi + 1e-12:
                    conc += 1.0
                elif abs(pj - pi) <= 1e-12:
                    conc += 0.5
    c_index = round(conc / n_comp, 4) if n_comp > 0 else None

    # Exact-only subset (n=4: Rezafungin, Voclosporin, Setmelanotide, Bremelanotide)
    ex_o = np.array([s["point"] for _, s, _ in ppb_eval_items if s["type"] == "exact"], dtype=np.float64)
    ex_p = np.array([p for _, s, p in ppb_eval_items if s["type"] == "exact"], dtype=np.float64)
    ex_sr = spearmanr(ex_o, ex_p)

    # Point-coerced n=8 (for transparent comparison with v33.6/v34)
    co_o = np.array([s["point"] for _, s, _ in ppb_eval_items], dtype=np.float64)
    co_p = np.array([p for _, s, p in ppb_eval_items], dtype=np.float64)
    co_sr = spearmanr(co_o, co_p)

    ppb_summary = {
        "n_total": len(ppb_eval_items),
        "n_exact": int(len(ex_o)),
        "n_censored_or_interval": len(ppb_eval_items) - int(len(ex_o)),
        "bound_violation_mae": round(float(np.mean(viols)), 4),
        "n_within_label_bound": in_bound,
        "comparable_pair_c_index": c_index,
        "n_comparable_pairs": n_comp,
        "exact_only_n4_spearman": round(float(ex_sr.statistic), 4),
        "exact_only_n4_p": round(float(ex_sr.pvalue), 5),
        "exact_only_n4_mae": round(float(np.mean(np.abs(ex_p - ex_o))), 4),
        "point_coerced_n8_spearman_legacy": round(float(co_sr.statistic), 4),
        "point_coerced_n8_p_legacy": round(float(co_sr.pvalue), 5),
        "point_coerced_n8_mae_legacy": round(float(np.mean(np.abs(co_p - co_o))), 4),
    }

    hem_arr = np.array(hem_probs, dtype=np.float64)
    hem_summary = {
        "n": int(len(hem_arr)),
        "mean_pred_prob": round(float(hem_arr.mean()), 4),
        "max_pred_prob": round(float(hem_arr.max()), 4),
        "false_positive_at_0_50": int(np.sum(hem_arr >= 0.50)),
        "non_hemolytic_pass_rate": round(float(np.mean(hem_arr < 0.50)), 4),
    }
    return {
        "half_life": hl_summary,
        "ppb_censored_aware": ppb_summary,
        "hemolysis_safety": hem_summary,
        "drugs": drug_rows,
    }


def main() -> None:
    t0 = time.time()
    manifest = json.loads((BUNDLE_DIR / "v33_manifest.json").read_text(encoding="utf-8"))
    bank = UnifiedV334Bank()
    runner = DeployedReplayRunner(manifest, bank)

    active_eps = [ep for ep in sorted(manifest["endpoints"].keys()) if ep not in RETIRED]
    assert len(active_eps) == 40, f"Expected 40 active endpoints, got {len(active_eps)}"

    print(f"\n================ [PART A & B: REPLAYING ALL {len(active_eps)} ACTIVE ENDPOINTS] ================", flush=True)

    replay_results: Dict[str, Any] = {}
    deep_skew_audit: List[Dict[str, Any]] = []
    censoring_audit: Dict[str, Any] = {}
    conformal_by_ep: Dict[str, Any] = {}

    # Pooled AD-tier accumulators for deployed vs unweighted split-conformal baseline
    pooled_dep_tiers: Dict[str, Dict[str, List[float]]] = {
        t: {"c80": [], "c90": [], "w80": [], "w80_std": [], "is80": [], "cw": []}
        for t in ("In-Domain", "Borderline", "OOD")
    }
    pooled_base_tiers: Dict[str, Dict[str, List[float]]] = {
        t: {"c80": [], "c90": [], "w80": [], "w80_std": [], "is80": [], "cw": []}
        for t in ("In-Domain", "Borderline", "OOD")
    }
    pooled_dep_all = {"c80": [], "c90": [], "w80_std": [], "is80": []}
    pooled_base_all = {"c80": [], "c90": [], "w80_std": [], "is80": []}

    for ep in active_eps:
        t_ep = time.time()
        ep_doc = manifest["endpoints"][ep]
        task_type = ep_doc["task_type"]
        n_ho_exp = ep_doc["dual_modality"]["holdout_metrics"]["n_total"]
        p_tsv, all_rows = resolve_endpoint_tsv(ep, n_ho_exp)
        cv_rows = [r for r in all_rows if int(r["is_holdout"]) == 0]
        ho_rows = [r for r in all_rows if int(r["is_holdout"]) == 1]

        cidx_cv = bank.map_keys([r["compound_key"] for r in cv_rows])
        cidx_ho = bank.map_keys([r["compound_key"] for r in ho_rows])
        y_ho = np.array([float(r["y_value"]) for r in ho_rows], dtype=np.float64)
        ct_ho = np.array([r.get("censor_type", "exact") for r in ho_rows], dtype=object)
        cl_ho = np.array([r["cluster_id"] for r in ho_rows], dtype=object)

        max_t, top5_t = compute_ho_to_tr_tanimoto(bank, cidx_cv, cidx_ho)
        tiers_ho = assign_ad_tiers(max_t)

        # Replay EXACT deployed models
        preds = runner.replay_endpoint_holdout(ep, ho_rows)

        # Fallback: backfill pred_cpu_dual from frozen models_cpu holdout_predictions.tsv if pruned from serving joblib
        if not np.isfinite(preds["pred_cpu_dual"]).any():
            for cp_base in (V33_BASE / "models_cpu" / ep / "holdout_predictions.tsv", EXP331 / "models_cpu" / ep / "holdout_predictions.tsv"):
                if cp_base.exists():
                    c_rows = _read_tsv(cp_base)
                    by_rid = {r["record_id"]: float(r["pred_dual"]) for r in c_rows if r.get("pred_dual", "") not in ("", "nan")}
                    if by_rid:
                        preds["pred_cpu_dual"] = np.array([by_rid.get(r.get("record_id", ""), np.nan) for r in ho_rows], dtype=np.float64)
                        break

        # Compute conformal intervals for regression endpoints
        lo80_d = hi80_d = lo90_d = hi90_d = np.full(len(ho_rows), np.nan, dtype=np.float64)
        lo80_s = hi80_s = lo90_s = hi90_s = np.full(len(ho_rows), np.nan, dtype=np.float64)
        if task_type == "regression":
            for track, p_vec in (("dual_modality", preds["pred_deployed_dual"]), ("smiles_only", preds["pred_deployed_smiles"])):
                conf_spec = ep_doc[track].get("conformal") or {}
                cal_obj = None
                if conf_spec.get("mode") == "cqr_lgb_cw" and conf_spec.get("calibrator_file"):
                    cp = BUNDLE_DIR / conf_spec["calibrator_file"]
                    if cp.exists():
                        cal_obj = joblib.load(cp)
                phys_blk = None
                if cal_obj is not None:
                    if track == "smiles_only":
                        phys_blk = np.nan_to_num(bank.physchem[cidx_ho, :48].astype(np.float32), nan=0.0, posinf=0.0, neginf=0.0)
                    else:
                        fl = np.stack([bank.smiles_valid[cidx_ho].astype(np.float32), bank.seq_valid[cidx_ho].astype(np.float32)], axis=1)
                        phys_blk = np.nan_to_num(np.concatenate([bank.physchem[cidx_ho, :83].astype(np.float32), fl], axis=1), nan=0.0, posinf=0.0, neginf=0.0)
                ivs = svc._apply_frozen_conformal(
                    p_vec, conf_spec, max_tanimoto=max_t, top5_tanimoto=top5_t,
                    phys_block=phys_blk, calibrator=cal_obj,
                )
                if track == "dual_modality":
                    lo80_d, hi80_d, lo90_d, hi90_d = ivs["lo80"], ivs["hi80"], ivs["lo90"], ivs["hi90"]
                else:
                    lo80_s, hi80_s, lo90_s, hi90_s = ivs["lo80"], ivs["hi80"], ivs["lo90"], ivs["hi90"]

        # Save deployed holdout predictions TSV for downstream V37 steps
        out_tsv = PREDS_OUT_DIR / f"{ep}.tsv"
        with out_tsv.open("w", encoding="utf-8", newline="") as fh:
            w = csv.writer(fh, delimiter="\t")
            w.writerow([
                "record_id", "compound_key", "cluster_id", "y_value", "censor_type",
                "pred_deployed_dual", "pred_deployed_smiles", "pred_cpu_dual", "pred_fusion_dual",
                "pred_deep_dual", "pred_censored_dual",
                "lo80_dual", "hi80_dual", "lo90_dual", "hi90_dual",
                "max_tanimoto", "top5_tanimoto", "ad_tier",
            ])
            for i, r in enumerate(ho_rows):
                def _fmt(v):
                    return "" if not np.isfinite(v) else f"{float(v):.6f}"
                w.writerow([
                    r.get("record_id", ""), r["compound_key"], r["cluster_id"],
                    f"{y_ho[i]:.6f}", str(ct_ho[i]),
                    _fmt(preds["pred_deployed_dual"][i]), _fmt(preds["pred_deployed_smiles"][i]),
                    _fmt(preds["pred_cpu_dual"][i]), _fmt(preds["pred_fusion_dual"][i]),
                    _fmt(preds["pred_deep_dual"][i]), _fmt(preds["pred_censored_dual"][i]),
                    _fmt(lo80_d[i]), _fmt(hi80_d[i]), _fmt(lo90_d[i]), _fmt(hi90_d[i]),
                    f"{max_t[i]:.5f}", f"{top5_t[i]:.5f}", str(tiers_ho[i]),
                ])

        # Compute exact deployed metrics + 10k cluster-bootstrap CIs
        if task_type == "regression":
            ex = ct_ho == "exact"
            m_dual = calc_reg_metrics(y_ho[ex], preds["pred_deployed_dual"][ex])
            ci_dual = cluster_bootstrap_reg_ci(y_ho[ex], preds["pred_deployed_dual"][ex], cl_ho[ex])
            m_sm = calc_reg_metrics(y_ho[ex], preds["pred_deployed_smiles"][ex])
            ci_sm = cluster_bootstrap_reg_ci(y_ho[ex], preds["pred_deployed_smiles"][ex], cl_ho[ex])
            m_cpu = calc_reg_metrics(y_ho[ex], preds["pred_cpu_dual"][ex])
            man_m = ep_doc["dual_modality"]["holdout_metrics"]
            man_sm = ep_doc["smiles_only"]["holdout_metrics"]

            # Censoring-head audit if censored rows exist
            if int((ct_ho != "exact").sum()) > 0:
                main_cens = calc_censoring_metrics(y_ho, ct_ho, preds["pred_deployed_dual"])
                aft_valid = np.isfinite(preds["pred_censored_dual"]).any()
                aft_cens = calc_censoring_metrics(y_ho, ct_ho, preds["pred_censored_dual"]) if aft_valid else None
                censoring_audit[ep] = {
                    "n_total": int(len(y_ho)),
                    "n_exact": int(ex.sum()),
                    "n_censored": int((ct_ho != "exact").sum()),
                    "censored_head_family": (ep_doc.get("censored_head") or {}).get("winning_family"),
                    "main_exact_head": main_cens,
                    "censored_aft_head": aft_cens,
                }

            # Reconciled conformal UQ on exact holdout rows
            ok_c = ex & np.isfinite(y_ho) & np.isfinite(lo80_d) & np.isfinite(hi80_d)
            if ok_c.sum() >= 1:
                yc = y_ho[ok_c]
                clc = cl_ho[ok_c]
                tc = max_t[ok_c]
                ti = tiers_ho[ok_c]
                c80 = ((yc >= lo80_d[ok_c]) & (yc <= hi80_d[ok_c])).astype(np.float64)
                c90 = ((yc >= lo90_d[ok_c]) & (yc <= hi90_d[ok_c])).astype(np.float64)
                w80 = hi80_d[ok_c] - lo80_d[ok_c]
                w90 = hi90_d[ok_c] - lo90_d[ok_c]
                is80 = winkler_score(yc, lo80_d[ok_c], hi80_d[ok_c], 0.20)
                is90 = winkler_score(yc, lo90_d[ok_c], hi90_d[ok_c], 0.10)
                sd_y = float(np.std(yc, ddof=1)) if len(yc) > 1 else float("nan")
                sd_ok = np.isfinite(sd_y) and sd_y > 1e-8

                # Cluster weights
                cl_cnt: Dict[str, int] = defaultdict(int)
                for c in clc:
                    cl_cnt[str(c)] += 1
                cw = np.array([1.0 / cl_cnt[str(c)] for c in clc], dtype=np.float64)
                cw_sum = float(cw.sum())

                cov80_row = float(c80.mean())
                cov90_row = float(c90.mean())
                cov80_cw = float(np.sum(cw * c80) / cw_sum)
                cov90_cw = float(np.sum(cw * c90) / cw_sum)

                ci_row = cluster_bootstrap_coverage_ci(c80, c90, w80, clc, cluster_weighted=False)
                ci_cw = cluster_bootstrap_coverage_ci(c80, c90, w80, clc, cluster_weighted=True)

                # HARD ASSERTION: point estimate MUST lie inside its own bootstrap CI!
                if ci_row["cov80_ci95"] is not None and 0.0 < cov80_row < 1.0:
                    assert ci_row["cov80_ci95"][0] - 1e-4 <= cov80_row <= ci_row["cov80_ci95"][1] + 1e-4, (
                        f"[{ep}] Row cov80={cov80_row} outside CI {ci_row['cov80_ci95']}"
                    )
                if ci_cw["cov80_ci95"] is not None and 0.0 < cov80_cw < 1.0:
                    assert ci_cw["cov80_ci95"][0] - 1e-4 <= cov80_cw <= ci_cw["cov80_ci95"][1] + 1e-4, (
                        f"[{ep}] CW cov80={cov80_cw} outside CI {ci_cw['cov80_ci95']}"
                    )

                # Apples-to-apples unweighted OOF split-conformal baseline on SAME deployed predictions
                base_q = load_oof_residuals_for_baseline(ep, ep_doc, cv_rows)
                base_entry = None
                if base_q is not None:
                    q80_b, q90_b = base_q
                    pc_vec = preds["pred_deployed_dual"][ok_c]
                    b_lo80, b_hi80 = pc_vec - q80_b, pc_vec + q80_b
                    b_lo90, b_hi90 = pc_vec - q90_b, pc_vec + q90_b
                    bnds = ep_doc.get("bounds")
                    if bnds is not None:
                        b_lo80, b_hi80 = np.clip(b_lo80, bnds[0], bnds[1]), np.clip(b_hi80, bnds[0], bnds[1])
                        b_lo90, b_hi90 = np.clip(b_lo90, bnds[0], bnds[1]), np.clip(b_hi90, bnds[0], bnds[1])
                    bc80 = ((yc >= b_lo80) & (yc <= b_hi80)).astype(np.float64)
                    bc90 = ((yc >= b_lo90) & (yc <= b_hi90)).astype(np.float64)
                    bw80 = b_hi80 - b_lo80
                    bis80 = winkler_score(yc, b_lo80, b_hi80, 0.20)
                    base_entry = {
                        "q80_oof_unweighted": round(q80_b, 5),
                        "q90_oof_unweighted": round(q90_b, 5),
                        "cov80_row": round(float(bc80.mean()), 5),
                        "cov90_row": round(float(bc90.mean()), 5),
                        "cov80_cw": round(float(np.sum(cw * bc80) / cw_sum), 5),
                        "cov90_cw": round(float(np.sum(cw * bc90) / cw_sum), 5),
                        "w80_mean": round(float(bw80.mean()), 5),
                        "w80_over_sd": round(float(bw80.mean() / sd_y), 5) if sd_ok else None,
                        "winkler80_mean": round(float(bis80.mean()), 5),
                    }
                    # Accumulate into pooled AD tiers (for endpoints with valid baseline & sd_ok)
                    for i_r in range(len(yc)):
                        tn = str(ti[i_r])
                        if tn in pooled_dep_tiers:
                            pooled_dep_tiers[tn]["c80"].append(float(c80[i_r]))
                            pooled_dep_tiers[tn]["c90"].append(float(c90[i_r]))
                            pooled_dep_tiers[tn]["w80"].append(float(w80[i_r]))
                            pooled_dep_tiers[tn]["is80"].append(float(is80[i_r]))
                            pooled_dep_tiers[tn]["cw"].append(float(cw[i_r]))
                            pooled_base_tiers[tn]["c80"].append(float(bc80[i_r]))
                            pooled_base_tiers[tn]["c90"].append(float(bc90[i_r]))
                            pooled_base_tiers[tn]["w80"].append(float(bw80[i_r]))
                            pooled_base_tiers[tn]["is80"].append(float(bis80[i_r]))
                            pooled_base_tiers[tn]["cw"].append(float(cw[i_r]))
                            if sd_ok:
                                pooled_dep_tiers[tn]["w80_std"].append(float(w80[i_r] / sd_y))
                                pooled_base_tiers[tn]["w80_std"].append(float(bw80[i_r] / sd_y))
                    pooled_dep_all["c80"].extend(c80.tolist())
                    pooled_dep_all["c90"].extend(c90.tolist())
                    pooled_base_all["c80"].extend(bc80.tolist())
                    pooled_base_all["c90"].extend(bc90.tolist())
                    if sd_ok:
                        pooled_dep_all["w80_std"].extend((w80 / sd_y).tolist())
                        pooled_base_all["w80_std"].extend((bw80 / sd_y).tolist())
                        pooled_dep_all["is80"].extend((is80 / sd_y).tolist())
                        pooled_base_all["is80"].extend((bis80 / sd_y).tolist())

                by_tier_ep = {}
                for tn in ("In-Domain", "Borderline", "OOD"):
                    m_t = ti == tn
                    if m_t.any():
                        by_tier_ep[tn] = {
                            "n": int(m_t.sum()),
                            "cov80_row": round(float(c80[m_t].mean()), 4),
                            "cov90_row": round(float(c90[m_t].mean()), 4),
                            "w80_mean": round(float(w80[m_t].mean()), 4),
                            "w80_over_sd": round(float(w80[m_t].mean() / sd_y), 4) if sd_ok else None,
                        }

                conformal_by_ep[ep] = {
                    "mode": (ep_doc["dual_modality"].get("conformal") or {}).get("mode"),
                    "n_exact_eval": int(ok_c.sum()),
                    "n_clusters": len(cl_cnt),
                    "sd_y_holdout": round(sd_y, 5) if sd_ok else None,
                    "cov80_row": round(cov80_row, 5),
                    "cov90_row": round(cov90_row, 5),
                    "cov80_row_ci95": ci_row["cov80_ci95"],
                    "cov90_row_ci95": ci_row["cov90_ci95"],
                    "cov80_cw": round(cov80_cw, 5),
                    "cov90_cw": round(cov90_cw, 5),
                    "cov80_cw_ci95": ci_cw["cov80_ci95"],
                    "cov90_cw_ci95": ci_cw["cov90_ci95"],
                    "w80_mean": round(float(w80.mean()), 5),
                    "w90_mean": round(float(w90.mean()), 5),
                    "w80_over_sd": round(float(w80.mean() / sd_y), 5) if sd_ok else None,
                    "w90_over_sd": round(float(w90.mean() / sd_y), 5) if sd_ok else None,
                    "winkler80_mean": round(float(is80.mean()), 5),
                    "winkler80_over_sd": round(float(is80.mean() / sd_y), 5) if sd_ok else None,
                    "winkler90_mean": round(float(is90.mean()), 5),
                    "by_tier": by_tier_ep,
                    "unweighted_split_baseline": base_entry,
                }
        else:
            m_dual = calc_cls_metrics(y_ho, preds["pred_deployed_dual"])
            ci_dual = cluster_bootstrap_cls_ci(y_ho, preds["pred_deployed_dual"], cl_ho)
            m_sm = calc_cls_metrics(y_ho, preds["pred_deployed_smiles"])
            ci_sm = cluster_bootstrap_cls_ci(y_ho, preds["pred_deployed_smiles"], cl_ho)
            m_cpu = calc_cls_metrics(y_ho, preds["pred_cpu_dual"])
            man_m = ep_doc["dual_modality"]["holdout_metrics"]
            man_sm = ep_doc["smiles_only"]["holdout_metrics"]

        # Track train-serve skew for all endpoints with Deep weights
        w_dm = ep_doc["dual_modality"]["weights"]
        w_sm = ep_doc["smiles_only"]["weights"]
        deep_w_dm = sum(float(v) for k, v in w_dm.items() if "deep" in k)
        deep_w_sm = sum(float(v) for k, v in w_sm.items() if "deep" in k)
        if deep_w_dm > 0 or deep_w_sm > 0:
            if task_type == "regression":
                skew_row = {
                    "endpoint": ep,
                    "task_type": task_type,
                    "deep_weight_dual": round(deep_w_dm, 4),
                    "deep_weight_smiles": round(deep_w_sm, 4),
                    "manifest_multiseed_spearman": man_m.get("spearman"),
                    "deployed_1seed_spearman": m_dual.get("spearman"),
                    "delta_spearman": round((m_dual["spearman"] - man_m["spearman"]), 5) if (m_dual.get("spearman") is not None and man_m.get("spearman") is not None) else None,
                    "manifest_multiseed_mae": man_m.get("mae"),
                    "deployed_1seed_mae": m_dual.get("mae"),
                    "delta_mae": round((m_dual["mae"] - man_m["mae"]), 5) if (m_dual.get("mae") is not None and man_m.get("mae") is not None) else None,
                    "manifest_multiseed_r2": man_m.get("r2"),
                    "deployed_1seed_r2": m_dual.get("r2"),
                    "delta_r2": round((m_dual["r2"] - man_m["r2"]), 5) if (m_dual.get("r2") is not None and man_m.get("r2") is not None) else None,
                    "smiles_manifest_spearman": man_sm.get("spearman"),
                    "smiles_deployed_spearman": m_sm.get("spearman"),
                }
            else:
                skew_row = {
                    "endpoint": ep,
                    "task_type": task_type,
                    "deep_weight_dual": round(deep_w_dm, 4),
                    "deep_weight_smiles": round(deep_w_sm, 4),
                    "manifest_multiseed_roc_auc": man_m.get("roc_auc"),
                    "deployed_1seed_roc_auc": m_dual.get("roc_auc"),
                    "delta_roc_auc": round((m_dual["roc_auc"] - man_m["roc_auc"]), 5) if (m_dual.get("roc_auc") is not None and man_m.get("roc_auc") is not None) else None,
                    "manifest_multiseed_pr_auc": man_m.get("pr_auc"),
                    "deployed_1seed_pr_auc": m_dual.get("pr_auc"),
                    "deployed_1seed_ece": m_dual.get("ece"),
                    "smiles_manifest_roc_auc": man_sm.get("roc_auc"),
                    "smiles_deployed_roc_auc": m_sm.get("roc_auc"),
                }
            deep_skew_audit.append(skew_row)

        replay_results[ep] = {
            "task_type": task_type,
            "tsv_used": str(p_tsv),
            "n_cv": len(cv_rows),
            "n_holdout_total": len(ho_rows),
            "n_holdout_exact": int((ct_ho == "exact").sum()) if task_type == "regression" else len(ho_rows),
            "n_holdout_censored": int((ct_ho != "exact").sum()) if task_type == "regression" else 0,
            "n_holdout_clusters": len(set(str(c) for c in cl_ho)),
            "dual_weights": w_dm,
            "smiles_weights": w_sm,
            "deployed_dual": m_dual,
            "deployed_dual_ci": ci_dual,
            "deployed_smiles": m_sm,
            "deployed_smiles_ci": ci_sm,
            "deployed_cpu_dual": m_cpu,
            "manifest_dual_recorded": man_m,
            "manifest_smiles_recorded": man_sm,
        }
        primary = m_dual.get("spearman") if task_type == "regression" else m_dual.get("roc_auc")
        man_p = man_m.get("spearman") if task_type == "regression" else man_m.get("roc_auc")
        diff_str = f" (diff={primary - man_p:+.4f})" if (primary is not None and man_p is not None) else ""
        print(f"  [{ep:25s}] n={len(ho_rows):4d} cl={len(set(cl_ho)):4d} deployed={primary} vs man={man_p}{diff_str} ({time.time()-t_ep:.1f}s)", flush=True)

    # Summarize pooled conformal AD tiers
    pooled_summary = {}
    for tn in ("In-Domain", "Borderline", "OOD"):
        d_t = pooled_dep_tiers[tn]
        b_t = pooled_base_tiers[tn]
        n_t = len(d_t["c80"])
        if n_t > 0:
            cw_arr = np.array(d_t["cw"], dtype=np.float64)
            cw_s = float(cw_arr.sum())
            pooled_summary[tn] = {
                "n": n_t,
                "deployed_cov80_row": round(float(np.mean(d_t["c80"])), 4),
                "deployed_cov90_row": round(float(np.mean(d_t["c90"])), 4),
                "deployed_cov80_cw": round(float(np.sum(cw_arr * np.array(d_t["c80"])) / cw_s), 4),
                "deployed_cov90_cw": round(float(np.sum(cw_arr * np.array(d_t["c90"])) / cw_s), 4),
                "deployed_w80_over_sd_mean": round(float(np.mean(d_t["w80_std"])), 4) if d_t["w80_std"] else None,
                "baseline_cov80_row": round(float(np.mean(b_t["c80"])), 4),
                "baseline_cov90_row": round(float(np.mean(b_t["c90"])), 4),
                "baseline_cov80_cw": round(float(np.sum(cw_arr * np.array(b_t["c80"])) / cw_s), 4),
                "baseline_cov90_cw": round(float(np.sum(cw_arr * np.array(b_t["c90"])) / cw_s), 4),
                "baseline_w80_over_sd_mean": round(float(np.mean(b_t["w80_std"])), 4) if b_t["w80_std"] else None,
                "width_inflation_vs_baseline_pct": round(
                    100.0 * (float(np.mean(d_t["w80_std"])) - float(np.mean(b_t["w80_std"]))) / max(float(np.mean(b_t["w80_std"])), 1e-6), 2
                ) if (d_t["w80_std"] and b_t["w80_std"]) else None,
            }

    # Macro means across active regression endpoints with conformal coverage
    ep_c80_row = [v["cov80_row"] for v in conformal_by_ep.values()]
    ep_c90_row = [v["cov90_row"] for v in conformal_by_ep.values()]
    ep_c80_cw = [v["cov80_cw"] for v in conformal_by_ep.values()]
    ep_c90_cw = [v["cov90_cw"] for v in conformal_by_ep.values()]
    ep_w80_sd = [v["w80_over_sd"] for v in conformal_by_ep.values() if v["w80_over_sd"] is not None]
    ep_b_c80 = [v["unweighted_split_baseline"]["cov80_row"] for v in conformal_by_ep.values() if v["unweighted_split_baseline"]]
    ep_b_w80_sd = [v["unweighted_split_baseline"]["w80_over_sd"] for v in conformal_by_ep.values() if v["unweighted_split_baseline"] and v["unweighted_split_baseline"]["w80_over_sd"] is not None]
    conformal_summary = {
        "n_endpoints_evaluated": len(conformal_by_ep),
        "n_cqr_lgb_cw": sum(1 for v in conformal_by_ep.values() if v["mode"] == "cqr_lgb_cw"),
        "n_mondrian_ad_eb_cw": sum(1 for v in conformal_by_ep.values() if v["mode"] == "mondrian_ad_eb_cw"),
        "macro_mean_cov80_row": round(float(np.mean(ep_c80_row)), 4),
        "macro_mean_cov90_row": round(float(np.mean(ep_c90_row)), 4),
        "macro_mean_cov80_cw": round(float(np.mean(ep_c80_cw)), 4),
        "macro_mean_cov90_cw": round(float(np.mean(ep_c90_cw)), 4),
        "macro_mean_w80_over_sd": round(float(np.mean(ep_w80_sd)), 4),
        "baseline_macro_mean_cov80_row": round(float(np.mean(ep_b_c80)), 4) if ep_b_c80 else None,
        "baseline_macro_mean_w80_over_sd": round(float(np.mean(ep_b_w80_sd)), 4) if ep_b_w80_sd else None,
        "pooled_overall_deployed_cov80_row": round(float(np.mean(pooled_dep_all["c80"])), 4) if pooled_dep_all["c80"] else None,
        "pooled_overall_deployed_cov90_row": round(float(np.mean(pooled_dep_all["c90"])), 4) if pooled_dep_all["c90"] else None,
        "pooled_overall_baseline_cov80_row": round(float(np.mean(pooled_base_all["c80"])), 4) if pooled_base_all["c80"] else None,
        "pooled_overall_baseline_cov90_row": round(float(np.mean(pooled_base_all["c90"])), 4) if pooled_base_all["c90"] else None,
        "pooled_by_ad_tier": pooled_summary,
        "ppb_reconciliation_check": conformal_by_ep.get("PPB"),
    }

    # Part C: Unified FDA Blind Set (capture exact primary 0.40 ledger cleanly!)
    fda_raw = run_unified_fda_blind_clean(bank, manifest)

    receipt = {
        "schema": "v37_01_deployed_replay_uq_fda_v1",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "elapsed_sec": round(time.time() - t0, 1),
        "n_active_endpoints": len(active_eps),
        "deep_train_serve_skew_audit": deep_skew_audit,
        "deployed_replay_40ep": replay_results,
        "censoring_head_audit": censoring_audit,
        "conformal_uq_reconciled": {
            "summary": conformal_summary,
            "per_endpoint": conformal_by_ep,
        },
        "fda_2019_2023_unified_blind": fda_raw,
    }
    out_json = EXP37 / "v37_01_deployed_replay_uq_fda_receipt.json"
    out_json.write_text(json.dumps(receipt, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n[DONE] Saved {out_json} in {time.time()-t0:.1f}s!", flush=True)


def run_unified_fda_blind_clean(
    bank: UnifiedV334Bank,
    manifest: Dict[str, Any],
) -> Dict[str, Any]:
    """Cleanly runs Part C preserving BOTH primary Tc>=0.40 ledger and Tc>=0.30 sensitivity ledger."""
    print("\n================ [PART C: UNIFIED EXACT-MORGAN-2048 FDA 2019-2023 BLIND SET] ================", flush=True)
    ck_to_smi: Dict[str, str] = {}
    ck_to_ik14: Dict[str, str] = {}
    ck_to_seq: Dict[str, str] = {}
    for p in (
        V33_BASE / "data" / "compounds_v33.tsv",
        EXP331 / "data" / "compounds_v331.tsv",
        EXP334 / "data" / "delta_v334_compounds.tsv",
    ):
        if p.exists():
            for r in _read_tsv(p):
                ck = r["compound_key"]
                if r.get("canonical_smiles"):
                    ck_to_smi[ck] = r["canonical_smiles"].strip()
                if r.get("inchikey_14"):
                    ck_to_ik14[ck] = r["inchikey_14"].strip()
                elif r.get("inchikey"):
                    ck_to_ik14[ck] = r["inchikey"].strip()[:14]
                if r.get("parent_sequence"):
                    ck_to_seq[ck] = r["parent_sequence"].strip()

    fda_list = json.loads((EXP336 / "fda_2019_2024_recent_peptides.json").read_text(encoding="utf-8"))
    FDA_PPB_SPEC = {
        "Zilucoplan":    {"type": "right",    "lo": 0.99,  "hi": 1.00,  "point": 0.99,  "label": ">99%"},
        "Motixafortide": {"type": "right",    "lo": 0.99,  "hi": 1.00,  "point": 0.99,  "label": ">99%"},
        "Rezafungin":    {"type": "exact",    "lo": 0.974, "hi": 0.974, "point": 0.974, "label": "97.4%"},
        "Trofinetide":   {"type": "left",     "lo": 0.00,  "hi": 0.06,  "point": 0.06,  "label": "<6%"},
        "Voclosporin":   {"type": "exact",    "lo": 0.97,  "hi": 0.97,  "point": 0.97,  "label": "97%"},
        "Difelikefalin": {"type": "interval", "lo": 0.23,  "hi": 0.28,  "point": 0.255, "label": "23-28%"},
        "Setmelanotide": {"type": "exact",    "lo": 0.791, "hi": 0.791, "point": 0.791, "label": "79.1%"},
        "Bremelanotide": {"type": "exact",    "lo": 0.21,  "hi": 0.21,  "point": 0.21,  "label": "21%"},
    }

    ik14_to_ck = {ik: ck for ck, ik in ck_to_ik14.items() if ik}
    missing_drugs = [d for d in fda_list if ik14_to_ck.get(d.get("inchikey_14", "")) not in bank.key_to_idx]
    print(f"  FDA drugs: {len(fda_list)} | in bank: {len(fda_list)-len(missing_drugs)} | live-encode: {[d['name'] for d in missing_drugs]}", flush=True)

    if not hasattr(bank, "emb_mats"):
        bank.emb_mats = bank.emb_blocks
    if missing_drugs:
        hub = live_enc.V33EncodingHub()
        add_keys, add_bits, add_phys, add_smi_v, add_seq_v = [], [], [], [], []
        add_mcnt, add_ap, add_maccs, add_tor = [], [], [], []
        add_embs: Dict[str, List[np.ndarray]] = {k: [] for k in bank.emb_valid.keys()}
        add_emb_v: Dict[str, List[bool]] = {k: [] for k in bank.emb_valid.keys()}
        for d in missing_drugs:
            smi = d["smiles"]
            seq = (d.get("sequence") or "").strip().upper()
            is_canon_seq = len(seq) >= 4 and set(seq).issubset(AA20_SET)
            ck_new = f"FDA2019:{d['name']}"
            add_keys.append(ck_new)
            sf = live_enc.compute_smiles_features_live(smi)
            phys83 = np.zeros(83, dtype=np.float32)
            phys83[:48] = sf["phys48"]
            if is_canon_seq:
                ok_s, s35 = live_enc.compute_seq_descriptors(seq)
                if ok_s:
                    phys83[48:] = s35
            add_phys.append(phys83)
            add_bits.append(sf["morgan_bits"])
            add_mcnt.append(sf["morgan_count"])
            add_ap.append(sf["atompair"])
            add_maccs.append(sf["maccs"])
            add_tor.append(sf["torsion"])
            add_smi_v.append(True)
            add_seq_v.append(is_canon_seq)

            n_sm, n_fu, n_pr = hub.ncaa.encode_batch([smi]) if hub.ncaa is not None else (None, None, None)
            p_clm = hub.peptideclm2.encode_batch([smi]) if hub.peptideclm2 is not None else None
            c_mtr = hub.chemberta.encode_batch([smi]) if hub.chemberta is not None else None
            e_dict = None
            if is_canon_seq and hub.esmc is not None:
                e_raw = hub.esmc.encode_batch([seq])
                if isinstance(e_raw, dict):
                    e_dict = e_raw
                elif isinstance(e_raw, tuple) and len(e_raw) == 4:
                    e_dict = {"esmc_mean": e_raw[0], "esmc_max": e_raw[1], "esmc_nterm5": e_raw[2], "esmc_cterm5": e_raw[3]}
            emb_map = {
                "ncaa_smiles_repr": n_sm[0] if n_sm is not None else None,
                "ncaa_fusion_hf": n_fu[0] if n_fu is not None else None,
                "ncaa_protein_proj": n_pr[0] if n_pr is not None else None,
                "peptideclm2": p_clm[0] if p_clm is not None else None,
                "chemberta_mtr": c_mtr[0] if c_mtr is not None else None,
            }
            if e_dict is not None:
                for ek in ("esmc_mean", "esmc_max", "esmc_nterm5", "esmc_cterm5"):
                    if ek in e_dict and e_dict[ek] is not None:
                        emb_map[ek] = e_dict[ek][0]
            for k in bank.emb_valid.keys():
                v = emb_map.get(k)
                dim = bank.emb_blocks[k].shape[1]
                if v is not None and len(v) == dim:
                    add_embs[k].append(np.asarray(v, dtype=bank.emb_blocks[k].dtype))
                    add_emb_v[k].append(True)
                else:
                    add_embs[k].append(np.zeros(dim, dtype=bank.emb_blocks[k].dtype))
                    add_emb_v[k].append(False)

        base_n = len(bank.smiles_valid)
        for i, ck_new in enumerate(add_keys):
            bank.key_to_idx[ck_new] = base_n + i
        bank.morgan_bits = np.vstack([bank.morgan_bits, np.asarray(add_bits, dtype=np.uint8)])
        bank.morgan_count = np.vstack([bank.morgan_count, np.asarray(add_mcnt, dtype=np.uint16)])
        bank.atompair = np.vstack([bank.atompair, np.asarray(add_ap, dtype=np.uint16)])
        bank.maccs = np.vstack([bank.maccs, np.asarray(add_maccs, dtype=np.uint8)])
        bank.torsion = np.vstack([bank.torsion, np.asarray(add_tor, dtype=np.uint16)])
        bank.physchem = np.vstack([bank.physchem, np.asarray(add_phys, dtype=np.float32)])
        bank.smiles_valid = np.concatenate([bank.smiles_valid, np.asarray(add_smi_v, dtype=bool)])
        bank.seq_valid = np.concatenate([bank.seq_valid, np.asarray(add_seq_v, dtype=bool)])
        bank.morgan_packed = np.vstack([bank.morgan_packed, np.packbits(np.asarray(add_bits, dtype=np.uint8), axis=1)])
        for k in bank.emb_valid.keys():
            bank.emb_blocks[k] = np.vstack([bank.emb_blocks[k], np.asarray(add_embs[k], dtype=bank.emb_blocks[k].dtype)])
            bank.emb_valid[k] = np.concatenate([bank.emb_valid[k], np.asarray(add_emb_v[k], dtype=bool)])
        bank.emb_mats = bank.emb_blocks

    matched_fda = []
    for d in fda_list:
        ik = d.get("inchikey_14", "")
        ck = ik14_to_ck.get(ik) if ik14_to_ck.get(ik) in bank.key_to_idx else f"FDA2019:{d['name']}"
        dc = dict(d)
        dc["compound_key"] = ck
        dc["bank_idx"] = bank.key_to_idx[ck]
        matched_fda.append(dc)

    def _morgan2048_arr(smis: List[str], use_chirality: bool = True) -> np.ndarray:
        out = np.zeros((len(smis), 2048), dtype=np.uint8)
        for i, s in enumerate(smis):
            if not s:
                continue
            mol = Chem.MolFromSmiles(s)
            if mol is None:
                continue
            fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048, useChirality=use_chirality)
            on = list(fp.GetOnBits())
            if on:
                out[i, on] = 1
        return out

    def _seq_kmer_sim(s1: str, s2: str, k: int = 3) -> float:
        if len(s1) < k or len(s2) < k:
            return 0.0
        a = {s1[i:i + k] for i in range(len(s1) - k + 1)}
        b = {s2[i:i + k] for i in range(len(s2) - k + 1)}
        u = len(a | b)
        return len(a & b) / u if u > 0 else 0.0

    fda_cks = {d["compound_key"] for d in matched_fda}
    fda_iks = {d.get("inchikey_14", "") for d in matched_fda if d.get("inchikey_14")}
    fda_canon_seqs = [
        (d.get("sequence") or "").strip().upper()
        for d in matched_fda
        if len((d.get("sequence") or "").strip()) >= 4 and set((d.get("sequence") or "").strip().upper()).issubset(AA20_SET)
    ]
    fda_m2048_chiral = _morgan2048_arr([d["smiles"] for d in matched_fda], use_chirality=True).astype(np.float32)
    fda_m2048_achiral = _morgan2048_arr([d["smiles"] for d in matched_fda], use_chirality=False).astype(np.float32)
    fda_c_sum = fda_m2048_chiral.sum(axis=1)
    fda_a_sum = fda_m2048_achiral.sum(axis=1)

    fp_cache_chiral: Dict[str, np.ndarray] = {}
    fp_cache_achiral: Dict[str, np.ndarray] = {}

    def _exact_max_tc(smis: List[str], use_chiral: bool = True) -> np.ndarray:
        cache = fp_cache_chiral if use_chiral else fp_cache_achiral
        fda_m = fda_m2048_chiral if use_chiral else fda_m2048_achiral
        fda_s = fda_c_sum if use_chiral else fda_a_sum
        uniq_new = list({s for s in smis if s and s not in cache})
        if uniq_new:
            arr_new = _morgan2048_arr(uniq_new, use_chirality=use_chiral).astype(np.float32)
            for s, row in zip(uniq_new, arr_new):
                cache[s] = row
        out = np.zeros(len(smis), dtype=np.float32)
        valid_pos = [i for i, s in enumerate(smis) if s in cache and cache[s].sum() > 0]
        if valid_pos:
            M = np.vstack([cache[smis[i]] for i in valid_pos])
            ms = M.sum(axis=1)
            inter = M @ fda_m.T
            union = ms[:, None] + fda_s[None, :] - inter
            tc = np.divide(inter, union, out=np.zeros_like(inter), where=union > 0)
            out[valid_pos] = tc.max(axis=1)
        return out

    def _run_one(ep: str, tt: str, bounds: Optional[Tuple[float, float]], tc_thr: float) -> Tuple[np.ndarray, Dict[str, Any]]:
        ep_doc = manifest["endpoints"][ep]
        n_ho_exp = ep_doc["dual_modality"]["holdout_metrics"]["n_total"]
        p_tsv, all_rows = resolve_endpoint_tsv(ep, n_ho_exp)
        rows = [r for r in all_rows if r.get("censor_type", "exact") == "exact"] if tt == "regression" else list(all_rows)
        cond_cols = list(ep_doc.get("cond_cols") or ep_doc.get("canonical_conditions", {}).keys())

        smis = [ck_to_smi.get(r["compound_key"], "") for r in rows]
        tc_chiral = _exact_max_tc(smis, use_chiral=True)
        tc_achiral = _exact_max_tc(smis, use_chiral=False)

        clean_tr = []
        n_ex_ik = n_ex_tc = n_ex_seq = 0
        n_tc_030 = int((tc_chiral >= 0.30).sum())
        n_tc_a040 = int((tc_achiral >= 0.40).sum())
        excl_cl_set = set()
        kept_ids = []
        for r, tc_c in zip(rows, tc_chiral):
            ck = r["compound_key"]
            ik = ck_to_ik14.get(ck, "")
            sq = (ck_to_seq.get(ck) or "").strip().upper()
            seq_hit = bool(fda_canon_seqs and len(sq) >= 4 and set(sq).issubset(AA20_SET) and max(_seq_kmer_sim(sq, fs) for fs in fda_canon_seqs) >= 0.40)
            if ck in fda_cks or (ik and ik in fda_iks):
                n_ex_ik += 1
                excl_cl_set.add(r["cluster_id"])
                continue
            if tc_c >= tc_thr:
                n_ex_tc += 1
                excl_cl_set.add(r["cluster_id"])
                continue
            if seq_hit:
                n_ex_seq += 1
                excl_cl_set.add(r["cluster_id"])
                continue
            clean_tr.append(r)
            kept_ids.append(f"{r.get('record_id', '')}:{ck}")

        sha_kept = hashlib.sha256("\n".join(sorted(kept_ids)).encode("utf-8")).hexdigest()
        ledger = {
            "tsv_used": str(p_tsv),
            "tc_threshold": tc_thr,
            "prefilter": "NONE (exact Morgan-2048 chiral evaluated against ALL rows)",
            "n_train_before": len(rows),
            "n_excluded_total": len(rows) - len(clean_tr),
            "n_excluded_exact_ik_or_ck": n_ex_ik,
            "n_excluded_exact_morgan2048_chiral": n_ex_tc,
            "n_excluded_seq_3mer_ge_0_40": n_ex_seq,
            "n_clusters_touched": len(excl_cl_set),
            "n_train_after": len(clean_tr),
            "n_clusters_after": len({r["cluster_id"] for r in clean_tr}),
            "pct_training_retained": round(100.0 * len(clean_tr) / max(len(rows), 1), 2),
            "kept_train_sha256": sha_kept,
            "rows_with_chiral_tc_ge_0_30": n_tc_030,
            "rows_with_achiral_tc_ge_0_40": n_tc_a040,
        }

        cidx_tr = bank.map_keys([r["compound_key"] for r in clean_tr])
        y_tr = np.array([float(r["y_value"]) for r in clean_tr], dtype=np.float64)
        cl_tr = [r["cluster_id"] for r in clean_tr]
        cond_tr = [{c: r.get(c, "unspecified") for c in cond_cols} for r in clean_tr]
        cidx_te = np.array([d["bank_idx"] for d in matched_fda], dtype=np.int32)
        cond_te = []
        for d in matched_fda:
            cd = {c: "unspecified" for c in cond_cols}
            if "cond_route" in cd:
                rt = str(d.get("clinical_route") or "IV").upper()
                cd["cond_route"] = "subcutaneous" if rt == "SC" else ("oral" if rt == "PO" else "intravenous")
            if "cond_species" in cd:
                cd["cond_species"] = "human"
            if "cond_matrix" in cd:
                cd["cond_matrix"] = "in_vivo_plasma"
            cond_te.append(cd)

        se = exp336_mod.fit_predict_prod_super_ensemble(
            bank, cidx_tr, y_tr, cl_tr, cond_tr, cidx_te, cond_te, cond_cols, tt, bounds
        )
        ledger["prod_stack_winning_family"] = se["winning_family"]
        ledger["prod_stack_weights"] = se["weights"]
        print(f"    [{ep} | Tc>={tc_thr}] before={len(rows)} after={len(clean_tr)} excl_tc={n_ex_tc} sha={sha_kept[:12]}", flush=True)
        return se["pred"], ledger

    # Primary unified protocol: exact Morgan-2048 chiral Tc >= 0.40 (ZERO prefilter!)
    p_hl_040, l_hl_040 = _run_one("half_life_reg", "regression", None, 0.40)
    p_ppb_040, l_ppb_040 = _run_one("PPB", "regression", (0.0, 1.0), 0.40)
    p_hem_040, l_hem_040 = _run_one("hemolysis_cls", "classification", None, 0.40)
    p_ppb_040 = np.clip(p_ppb_040, 0.0, 1.0)
    primary_eval = _evaluate_fda_outputs(matched_fda, p_hl_040, p_ppb_040, p_hem_040, FDA_PPB_SPEC)

    # Strict sensitivity check: exact Morgan-2048 chiral Tc >= 0.30
    p_hl_030, l_hl_030 = _run_one("half_life_reg", "regression", None, 0.30)
    p_ppb_030, l_ppb_030 = _run_one("PPB", "regression", (0.0, 1.0), 0.30)
    p_ppb_030 = np.clip(p_ppb_030, 0.0, 1.0)
    sens_030_eval = _evaluate_fda_outputs(matched_fda, p_hl_030, p_ppb_030, p_hem_040, FDA_PPB_SPEC)

    return {
        "protocol": "Unified exact Morgan-2048 (radius=2, useChirality=True) direct scan with ZERO 1024-bit prefilter; censored/interval-aware PPB scoring",
        "primary_tc_0_40": {
            "exclusion_ledger": {
                "half_life_reg": l_hl_040,
                "PPB": l_ppb_040,
                "hemolysis_cls": l_hem_040,
            },
            "evaluation": primary_eval,
        },
        "sensitivity_tc_0_30": {
            "exclusion_ledger": {
                "half_life_reg": l_hl_030,
                "PPB": l_ppb_030,
            },
            "evaluation": sens_030_eval,
        },
    }


if __name__ == "__main__":
    main()
