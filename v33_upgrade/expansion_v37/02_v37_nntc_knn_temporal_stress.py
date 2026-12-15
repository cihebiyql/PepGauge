#!/usr/bin/env python3
"""V37 Suite 2 (runs on node23 under /usr/bin/python3, after Suite 1):
1. Part A — NN-Tc Similarity-Stratified Stress Test & Trivial 1-NN / 5-NN Baselines:
   - Reads exact deployed holdout predictions from Suite 1 (`deployed_holdout_preds/{ep}.tsv`)
     for all 16 core reg + 6 core cls + 4 key antimicrobial endpoints (plus full 40-ep NN-Tc ledger).
   - Computes exact Morgan-1024 chiral NN-Tc (production AD metric) AND Morgan-2048 chiral NN-Tc
     strictly against same-endpoint CV training sets.
   - Benchmarks Deployed PepGauge vs 1-NN Direct Transfer vs Tanimoto-Weighted 5-NN vs CPU-Only QSAR
     overall and inside 5 NN-Tc regimes (<0.40, 0.40-0.55, 0.55-0.70, 0.70-0.85, >=0.85) and 3 AD tiers.
2. Part B — Applicability-Domain (AD) Risk-Coverage Curves:
   - Sweeps NN-Tc threshold tau from 0.00 to 0.80 on holdout sets to quantify selective NMAE,
     Spearman rho, R2, and ROC-AUC vs fraction of accepted queries (plus AURC vs random baseline).
3. Part C — PAMPA 2024-2026, Hemolysis, and LogD7.4 Release-Cohort Temporal Stress Test:
   - Re-evaluates temporal release-cohort splits with Production Super-Ensemble, CPU-Only QSAR,
     1-NN, and Tanimoto-Weighted 5-NN, stratified by exact temporal NN-Tc to historical training set.
   - Quantifies how AD gating (rejecting OOD < 0.40 or < 0.65) behaves under real temporal scaffold shift.
"""
from __future__ import annotations

import os
os.environ["OMP_NUM_THREADS"] = "2"
os.environ["OPENBLAS_NUM_THREADS"] = "2"
os.environ["MKL_NUM_THREADS"] = "2"

import csv
import importlib
import json
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

V33_BASE = Path("/data/qlyu/v33_upgrade")
BUNDLE_DIR = V33_BASE / "bundle"
EXP331 = V33_BASE / "expansion_v331"
EXP334 = V33_BASE / "expansion_v334"
EXP335 = V33_BASE / "expansion_v335"
EXP336 = V33_BASE / "expansion_v336"
EXP37 = V33_BASE / "expansion_v37"
PREDS_DIR = EXP37 / "deployed_holdout_preds"

sys.path.insert(0, str(BUNDLE_DIR))
sys.path.insert(0, str(V33_BASE / "models_cpu"))
sys.path.insert(0, str(V33_BASE / "models_fusion"))
sys.path.insert(0, str(EXP334))
sys.path.insert(0, str(EXP335))
sys.path.insert(0, str(EXP336))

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
NN_BINS = [
    ("<0.40", 0.0, 0.40),
    ("0.40-0.55", 0.40, 0.55),
    ("0.55-0.70", 0.55, 0.70),
    ("0.70-0.85", 0.70, 0.85),
    (">=0.85", 0.85, 1.0001),
]
AD_TIERS_DEF = [
    ("OOD", 0.0, 0.40),
    ("Borderline", 0.40, 0.65),
    ("In-Domain", 0.65, 1.0001),
]
RC_THRESHOLDS = [0.0, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80]


def _read_tsv(path: Path) -> List[Dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def _reg_metrics(y: np.ndarray, p: np.ndarray, sd_global: Optional[float] = None) -> Dict[str, Any]:
    ok = np.isfinite(y) & np.isfinite(p)
    yt, pt = y[ok], p[ok]
    n = len(yt)
    if n < 2:
        return {"n": int(n), "mae": None, "nmae": None, "rmse": None, "r2": None, "spearman": None}
    err = pt - yt
    mae = float(np.mean(np.abs(err)))
    rmse = float(np.sqrt(np.mean(err ** 2)))
    ss_tot = float(np.sum((yt - yt.mean()) ** 2))
    r2 = float(1.0 - float(np.sum(err ** 2)) / ss_tot) if ss_tot > 1e-12 else float("nan")
    rho = float(spearmanr(yt, pt).statistic) if (np.std(yt) > 1e-12 and np.std(pt) > 1e-12) else float("nan")
    nmae = (mae / sd_global) if (sd_global is not None and sd_global > 1e-8) else None
    return {
        "n": int(n),
        "mae": round(mae, 5),
        "nmae": round(nmae, 5) if nmae is not None else None,
        "rmse": round(rmse, 5),
        "r2": round(r2, 5) if np.isfinite(r2) else None,
        "spearman": round(rho, 5) if np.isfinite(rho) else None,
    }


def _cls_metrics(y: np.ndarray, p: np.ndarray) -> Dict[str, Any]:
    ok = np.isfinite(y) & np.isfinite(p)
    yt, pt = y[ok].astype(int), p[ok]
    n = len(yt)
    if n < 2 or len(np.unique(yt)) < 2:
        return {"n": int(n), "n_pos": int(yt.sum()) if n > 0 else 0, "roc_auc": None, "brier": None}
    return {
        "n": int(n),
        "n_pos": int(yt.sum()),
        "roc_auc": round(float(roc_auc_score(yt, pt)), 5),
        "brier": round(float(np.mean((yt - pt) ** 2)), 5),
    }


def compute_knn_and_nntc(
    bank: UnifiedV334Bank,
    cidx_tr: np.ndarray,
    y_tr: np.ndarray,
    cidx_te: np.ndarray,
    k: int = 5,
    power: float = 2.0,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Compute exact Morgan-1024 chiral NN-Tc, 1-NN prediction, and Tanimoto-weighted k-NN prediction.
    Aggregates duplicate training compounds by median y_tr before lookup so 1-NN is clean & deterministic.
    """
    # Aggregate training y by unique smiles-valid compound index
    sv_tr = bank.smiles_valid[cidx_tr] & np.isfinite(y_tr)
    by_cidx: Dict[int, List[float]] = defaultdict(list)
    for ci, yi in zip(cidx_tr[sv_tr], y_tr[sv_tr]):
        by_cidx[int(ci)].append(float(yi))
    uniq_tr = np.array(sorted(by_cidx.keys()), dtype=np.int32)
    uniq_y = np.array([float(np.median(by_cidx[int(ci)])) for ci in uniq_tr], dtype=np.float64)
    y_global_mean = float(np.mean(y_tr[np.isfinite(y_tr)])) if np.isfinite(y_tr).any() else 0.0

    n_te = len(cidx_te)
    max_tc = np.zeros(n_te, dtype=np.float64)
    pred_1nn = np.full(n_te, y_global_mean, dtype=np.float64)
    pred_knn = np.full(n_te, y_global_mean, dtype=np.float64)
    if len(uniq_tr) == 0 or n_te == 0:
        return max_tc, pred_1nn, pred_knn

    tr_bits = bank.morgan_bits[uniq_tr].astype(np.float32)
    tr_cnt = tr_bits.sum(axis=1)
    te_sv = bank.smiles_valid[cidx_te]
    te_pos = np.where(te_sv)[0]
    if len(te_pos) == 0:
        return max_tc, pred_1nn, pred_knn

    te_bits = bank.morgan_bits[cidx_te[te_pos]].astype(np.float32)
    te_cnt = te_bits.sum(axis=1)
    k_eff = min(k, len(uniq_tr))

    chunk = 512
    for s in range(0, len(te_pos), chunk):
        e = min(s + chunk, len(te_pos))
        inter = te_bits[s:e] @ tr_bits.T
        union = te_cnt[s:e, None] + tr_cnt[None, :] - inter
        tc = np.divide(inter, union, out=np.zeros_like(inter), where=union > 0)

        # 1-NN (average over exact max-Tc ties within 1e-6)
        mt = tc.max(axis=1)
        p1 = np.empty(e - s, dtype=np.float64)
        pk = np.empty(e - s, dtype=np.float64)
        if k_eff < len(uniq_tr):
            top_idx = np.argpartition(tc, -k_eff, axis=1)[:, -k_eff:]
        else:
            top_idx = np.broadcast_to(np.arange(len(uniq_tr)), (e - s, len(uniq_tr)))

        for r_i in range(e - s):
            if mt[r_i] <= 1e-8:
                p1[r_i] = y_global_mean
                pk[r_i] = y_global_mean
                continue
            ties = np.where(tc[r_i] >= mt[r_i] - 1e-6)[0]
            p1[r_i] = float(np.mean(uniq_y[ties]))
            ti = top_idx[r_i]
            tw = np.maximum(tc[r_i, ti], 0.0) ** power
            ws = float(tw.sum())
            pk[r_i] = float(np.sum(tw * uniq_y[ti]) / ws) if ws > 1e-12 else y_global_mean

        max_tc[te_pos[s:e]] = mt
        pred_1nn[te_pos[s:e]] = p1
        pred_knn[te_pos[s:e]] = pk

    return max_tc, pred_1nn, pred_knn


def compute_morgan2048_nntc(
    ck_to_smi: Dict[str, str],
    fp_cache: Dict[str, Optional[np.ndarray]],
    tr_cks: List[str],
    te_cks: List[str],
) -> np.ndarray:
    """Compute exact Morgan-2048 chiral NN-Tc from test compounds to unique training compounds."""
    def _get_fp(ck: str) -> Optional[np.ndarray]:
        if ck in fp_cache:
            return fp_cache[ck]
        smi = ck_to_smi.get(ck, "")
        if not smi:
            fp_cache[ck] = None
            return None
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            fp_cache[ck] = None
            return None
        fp = AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048, useChirality=True)
        arr = np.zeros(2048, dtype=np.float32)
        on = list(fp.GetOnBits())
        if on:
            arr[on] = 1.0
        fp_cache[ck] = arr
        return arr

    uniq_tr = list(dict.fromkeys(tr_cks))
    tr_fps = [_get_fp(ck) for ck in uniq_tr]
    tr_fps = [a for a in tr_fps if a is not None and a.sum() > 0]
    out = np.zeros(len(te_cks), dtype=np.float64)
    if not tr_fps:
        return out
    tr_mat = np.vstack(tr_fps)
    tr_cnt = tr_mat.sum(axis=1)

    te_valid_pos = []
    te_valid_fps = []
    for i, ck in enumerate(te_cks):
        fp = _get_fp(ck)
        if fp is not None and fp.sum() > 0:
            te_valid_pos.append(i)
            te_valid_fps.append(fp)
    if not te_valid_pos:
        return out
    te_mat = np.vstack(te_valid_fps)
    te_cnt = te_mat.sum(axis=1)
    chunk = 512
    for s in range(0, len(te_valid_pos), chunk):
        e = min(s + chunk, len(te_valid_pos))
        inter = te_mat[s:e] @ tr_mat.T
        union = te_cnt[s:e, None] + tr_cnt[None, :] - inter
        tc = np.divide(inter, union, out=np.zeros_like(inter), where=union > 0)
        out[te_valid_pos[s:e]] = tc.max(axis=1)
    return out


def eval_bins(
    task_type: str,
    y: np.ndarray,
    tc: np.ndarray,
    cids: np.ndarray,
    preds_map: Dict[str, np.ndarray],
    bin_defs: List[Tuple[str, float, float]],
    sd_global: Optional[float],
) -> Dict[str, Any]:
    out = {}
    for bname, lo, hi in bin_defs:
        m = (tc >= lo) & (tc < hi)
        n = int(m.sum())
        n_cl = len(set(str(c) for c in cids[m])) if n > 0 else 0
        entry: Dict[str, Any] = {
            "n": n,
            "frac_pct": round(100.0 * n / max(len(y), 1), 2),
            "n_clusters": n_cl,
            "median_tc": round(float(np.median(tc[m])), 4) if n > 0 else None,
        }
        for mname, pvec in preds_map.items():
            if task_type == "regression":
                entry[mname] = _reg_metrics(y[m], pvec[m], sd_global=sd_global)
            else:
                entry[mname] = _cls_metrics(y[m], pvec[m])
        out[bname] = entry
    return out


def compute_risk_coverage(
    task_type: str,
    y: np.ndarray,
    p: np.ndarray,
    tc: np.ndarray,
    sd_global: Optional[float],
) -> Dict[str, Any]:
    """Sweep AD acceptance threshold tau: keep queries with tc >= tau."""
    n_tot = len(y)
    points = []
    for tau in RC_THRESHOLDS:
        m = tc >= tau
        n_acc = int(m.sum())
        cov = n_acc / max(n_tot, 1)
        if task_type == "regression":
            met = _reg_metrics(y[m], p[m], sd_global=sd_global) if n_acc >= 3 else {"n": n_acc, "mae": None, "nmae": None, "r2": None, "spearman": None}
        else:
            met = _cls_metrics(y[m], p[m]) if n_acc >= 5 else {"n": n_acc, "roc_auc": None, "brier": None}
        points.append({"tau": tau, "n_accepted": n_acc, "coverage_frac": round(cov, 4), **met})

    # Compute continuous AURC (sort queries by descending tc, compute cumulative risk vs coverage)
    aurc = None
    rand_aurc = None
    if task_type == "regression" and n_tot >= 10:
        abs_err = np.abs(p - y)
        order = np.argsort(-tc)  # highest Tc first
        cum_mae = np.cumsum(abs_err[order]) / np.arange(1, n_tot + 1)
        aurc_raw = float(np.mean(cum_mae))
        rand_raw = float(np.mean(abs_err))
        if sd_global and sd_global > 1e-8:
            aurc = round(aurc_raw / sd_global, 5)
            rand_aurc = round(rand_raw / sd_global, 5)
        else:
            aurc = round(aurc_raw, 5)
            rand_aurc = round(rand_raw, 5)
    return {
        "curve": points,
        "aurc_nmae": aurc,
        "random_abstention_aurc_nmae": rand_aurc,
        "aurc_reduction_pct": round(100.0 * (rand_aurc - aurc) / max(rand_aurc, 1e-8), 2) if (aurc is not None and rand_aurc is not None) else None,
    }


def main() -> None:
    t0 = time.time()
    rec1 = json.loads((EXP37 / "v37_01_deployed_replay_uq_fda_receipt.json").read_text(encoding="utf-8"))
    manifest = json.loads((BUNDLE_DIR / "v33_manifest.json").read_text(encoding="utf-8"))
    bank = UnifiedV334Bank()
    if not hasattr(bank, "emb_mats"):
        bank.emb_mats = bank.emb_blocks

    # Build ck -> smi map for Morgan-2048 verification
    ck_to_smi: Dict[str, str] = {}
    for p in (
        V33_BASE / "data" / "compounds_v33.tsv",
        EXP331 / "data" / "compounds_v331.tsv",
        EXP334 / "data" / "delta_v334_compounds.tsv",
    ):
        if p.exists():
            for r in _read_tsv(p):
                if r.get("canonical_smiles"):
                    ck_to_smi[r["compound_key"]] = r["canonical_smiles"].strip()
    fp2048_cache: Dict[str, Optional[np.ndarray]] = {}

    active_eps = [ep for ep in sorted(manifest["endpoints"].keys()) if ep not in RETIRED]
    core_set = set(CORE_REG_16) | set(CORE_CLS_6) | {"MIC_E_coli", "MIC_S_aureus", "MIC_P_aeruginosa", "MIC_C_albicans"}

    print("\n================ [PART A & B: NN-Tc STRATIFIED STRESS TEST, 1-NN/5-NN BASELINES & RISK-COVERAGE] ================", flush=True)

    nn_audit_all: Dict[str, Any] = {}
    nn_stratified_core: Dict[str, Any] = {}
    risk_cov_core: Dict[str, Any] = {}

    # Pooled core regression bins across all 16 core reg endpoints (normalized residuals |p-y|/SD(y))
    pooled_core_reg_bins = {b: {"pep": [], "cpu": [], "knn5": [], "nn1": []} for b, _, _ in NN_BINS}

    for ep in active_eps:
        ep_info = rec1["deployed_replay_40ep"][ep]
        tt = ep_info["task_type"]
        tsv_path = Path(ep_info["tsv_used"])
        all_rows = _read_tsv(tsv_path)
        cv_rows = [r for r in all_rows if int(r["is_holdout"]) == 0]
        ho_pred_rows = _read_tsv(PREDS_DIR / f"{ep}.tsv")

        # Training rows for NN lookup (exact only for regression!)
        tr_use = [r for r in cv_rows if r.get("censor_type", "exact") == "exact"] if tt == "regression" else cv_rows
        cidx_tr = bank.map_keys([r["compound_key"] for r in tr_use])
        y_tr = np.array([float(r["y_value"]) for r in tr_use], dtype=np.float64)

        # Holdout rows (exact only for regression!)
        ho_use = [r for r in ho_pred_rows if r.get("censor_type", "exact") == "exact"] if tt == "regression" else ho_pred_rows
        cidx_ho = bank.map_keys([r["compound_key"] for r in ho_use])
        y_ho = np.array([float(r["y_value"]) for r in ho_use], dtype=np.float64)
        cl_ho = np.array([r["cluster_id"] for r in ho_use], dtype=object)
        p_pep = np.array([float(r["pred_deployed_dual"]) if r["pred_deployed_dual"] != "" else np.nan for r in ho_use])
        p_cpu = np.array([float(r["pred_cpu_dual"]) if r["pred_cpu_dual"] != "" else np.nan for r in ho_use])

        tc1024, p_1nn, p_5nn = compute_knn_and_nntc(bank, cidx_tr, y_tr, cidx_ho, k=5, power=2.0)
        sd_y = float(np.std(y_ho, ddof=1)) if (tt == "regression" and len(y_ho) > 1) else None

        # Near-neighbor distribution ledger (ALL 40 endpoints)
        nn_summary = {
            "task_type": tt,
            "n_eval": int(len(y_ho)),
            "n_clusters": len(set(str(c) for c in cl_ho)),
            "morgan1024_median_nntc": round(float(np.median(tc1024)), 4) if len(tc1024) else None,
            "morgan1024_mean_nntc": round(float(np.mean(tc1024)), 4) if len(tc1024) else None,
            "pct_ge_0_70": round(100.0 * float(np.mean(tc1024 >= 0.70)), 2) if len(tc1024) else None,
            "n_ge_0_70": int(np.sum(tc1024 >= 0.70)),
            "pct_ge_0_90": round(100.0 * float(np.mean(tc1024 >= 0.90)), 2) if len(tc1024) else None,
            "n_ge_0_90": int(np.sum(tc1024 >= 0.90)),
            "pct_ood_lt_0_40": round(100.0 * float(np.mean(tc1024 < 0.40)), 2) if len(tc1024) else None,
            "overall_deployed": _reg_metrics(y_ho, p_pep, sd_y) if tt == "regression" else _cls_metrics(y_ho, p_pep),
            "overall_cpu": _reg_metrics(y_ho, p_cpu, sd_y) if tt == "regression" else _cls_metrics(y_ho, p_cpu),
            "overall_5nn": _reg_metrics(y_ho, p_5nn, sd_y) if tt == "regression" else _cls_metrics(y_ho, p_5nn),
            "overall_1nn": _reg_metrics(y_ho, p_1nn, sd_y) if tt == "regression" else _cls_metrics(y_ho, p_1nn),
        }
        nn_audit_all[ep] = nn_summary

        if ep in core_set:
            tc2048 = compute_morgan2048_nntc(
                ck_to_smi, fp2048_cache,
                [r["compound_key"] for r in tr_use],
                [r["compound_key"] for r in ho_use],
            )
            preds_map = {"deployed_pepgauge": p_pep, "cpu_qsar": p_cpu, "tanimoto_5nn": p_5nn, "direct_1nn": p_1nn}
            bins_1024 = eval_bins(tt, y_ho, tc1024, cl_ho, preds_map, NN_BINS, sd_y)
            tiers_1024 = eval_bins(tt, y_ho, tc1024, cl_ho, preds_map, AD_TIERS_DEF, sd_y)
            bins_2048 = eval_bins(tt, y_ho, tc2048, cl_ho, preds_map, NN_BINS, sd_y)

            nn_stratified_core[ep] = {
                "task_type": tt,
                "n_eval": int(len(y_ho)),
                "sd_y": round(sd_y, 5) if sd_y is not None else None,
                "morgan1024_pct_ge_0_70": nn_summary["pct_ge_0_70"],
                "morgan1024_pct_ge_0_90": nn_summary["pct_ge_0_90"],
                "morgan2048_pct_ge_0_70": round(100.0 * float(np.mean(tc2048 >= 0.70)), 2) if len(tc2048) else None,
                "morgan2048_pct_ge_0_90": round(100.0 * float(np.mean(tc2048 >= 0.90)), 2) if len(tc2048) else None,
                "overall": {
                    "deployed_pepgauge": nn_summary["overall_deployed"],
                    "cpu_qsar": nn_summary["overall_cpu"],
                    "tanimoto_5nn": nn_summary["overall_5nn"],
                    "direct_1nn": nn_summary["overall_1nn"],
                },
                "by_nntc_5bins_morgan1024": bins_1024,
                "by_ad_3tiers_morgan1024": tiers_1024,
                "by_nntc_5bins_morgan2048": bins_2048,
            }
            risk_cov_core[ep] = compute_risk_coverage(tt, y_ho, p_pep, tc1024, sd_y)

            # Pool normalized errors across 15 core reg (exclude n=5 LogD_decadiene from pooled macro average or keep check)
            if ep in CORE_REG_16 and ep != "LogD_decadiene" and sd_y is not None and sd_y > 1e-8:
                for bname, lo, hi in NN_BINS:
                    m = (tc1024 >= lo) & (tc1024 < hi) & np.isfinite(p_pep) & np.isfinite(p_cpu)
                    if m.any():
                        pooled_core_reg_bins[bname]["pep"].extend((np.abs(p_pep[m] - y_ho[m]) / sd_y).tolist())
                        pooled_core_reg_bins[bname]["cpu"].extend((np.abs(p_cpu[m] - y_ho[m]) / sd_y).tolist())
                        pooled_core_reg_bins[bname]["knn5"].extend((np.abs(p_5nn[m] - y_ho[m]) / sd_y).tolist())
                        pooled_core_reg_bins[bname]["nn1"].extend((np.abs(p_1nn[m] - y_ho[m]) / sd_y).tolist())

            if tt == "regression":
                print(
                    f"  [{ep:20s}] n={len(y_ho):4d} >=0.70={nn_summary['pct_ge_0_70']:5.1f}% (M2048={nn_stratified_core[ep]['morgan2048_pct_ge_0_70']:5.1f}%) | "
                    f"MAE: Pep={nn_summary['overall_deployed']['mae']:.4f} vs CPU={nn_summary['overall_cpu']['mae']:.4f} vs 5NN={nn_summary['overall_5nn']['mae']:.4f} vs 1NN={nn_summary['overall_1nn']['mae']:.4f}",
                    flush=True,
                )
            else:
                print(
                    f"  [{ep:20s}] n={len(y_ho):4d} >=0.70={nn_summary['pct_ge_0_70']:5.1f}% | "
                    f"AUC: Pep={nn_summary['overall_deployed']['roc_auc']:.4f} vs CPU={nn_summary['overall_cpu']['roc_auc']:.4f} vs 5NN={nn_summary['overall_5nn']['roc_auc']:.4f} vs 1NN={nn_summary['overall_1nn']['roc_auc']:.4f}",
                    flush=True,
                )

    pooled_core_reg_summary = {}
    for bname, _, _ in NN_BINS:
        d = pooled_core_reg_bins[bname]
        n = len(d["pep"])
        pooled_core_reg_summary[bname] = {
            "n_pooled_core15": n,
            "deployed_pepgauge_nmae": round(float(np.mean(d["pep"])), 4) if n else None,
            "cpu_qsar_nmae": round(float(np.mean(d["cpu"])), 4) if n else None,
            "tanimoto_5nn_nmae": round(float(np.mean(d["knn5"])), 4) if n else None,
            "direct_1nn_nmae": round(float(np.mean(d["nn1"])), 4) if n else None,
        }

    # Part C: Release-Cohort Temporal Stress Test with 1-NN, 5-NN, CPU, ProdSE + NN-Tc stratification!
    print("\n================ [PART C: TEMPORAL RELEASE-COHORT STRESS TEST + NN-Tc STRATIFICATION] ================", flush=True)
    temporal_specs = [
        (
            "PAMPA", "regression", None,
            "Historical non-SweMacrocycleDB -> 2024-2026 SweMacrocycleDB + JMC/ACSMCL",
            lambda sc: any(w in sc.lower() for w in ("swemacrocycle", "2026", "5c00037", "5c02090")),
        ),
        (
            "hemolysis_cls", "classification", None,
            "Historical DBAASP/ENDL/HLPpredFuse -> HemoPI2 2025 + Hemolytik2 2026 release cohorts",
            lambda sc: any(w in sc.lower() for w in ("hemopi2_2025", "hemolytik2_2026")),
        ),
        (
            "LogD7.4", "regression", None,
            "Historical Naylor/PEGASUS/ChEMBL -> 2025-2026 Chloroalkene/JMC",
            lambda sc: any(w in sc.lower() for w in ("2026", "5c02090")),
        ),
    ]
    temporal_results: Dict[str, Any] = {}
    for ep, tt, bounds, desc, is_future_fn in temporal_specs:
        t_ep = time.time()
        tsv_path = Path(rec1["deployed_replay_40ep"][ep]["tsv_used"])
        rows = [r for r in _read_tsv(tsv_path) if r.get("censor_type", "exact") == "exact"] if tt == "regression" else _read_tsv(tsv_path)
        cond_cols = [c for c in rows[0].keys() if c.startswith("cond_")]
        tr_r = [r for r in rows if not is_future_fn(r.get("source_code", ""))]
        tr_cks = {r["compound_key"] for r in tr_r}
        te_r = [r for r in rows if is_future_fn(r.get("source_code", "")) and r["compound_key"] not in tr_cks]

        cidx_tr = bank.map_keys([r["compound_key"] for r in tr_r])
        y_tr = np.array([float(r["y_value"]) for r in tr_r], dtype=np.float64)
        cl_tr = [r["cluster_id"] for r in tr_r]
        cond_tr = [{c: r.get(c, "unspecified") for c in cond_cols} for r in tr_r]

        cidx_te = bank.map_keys([r["compound_key"] for r in te_r])
        y_te = np.array([float(r["y_value"]) for r in te_r], dtype=np.float64)
        cl_te = np.array([r["cluster_id"] for r in te_r], dtype=object)
        cond_te = [{c: r.get(c, "unspecified") for c in cond_cols} for r in te_r]

        res_se = exp336_mod.fit_predict_prod_super_ensemble(bank, cidx_tr, y_tr, cl_tr, cond_tr, cidx_te, cond_te, cond_cols, tt, bounds)
        p_se, p_cpu = res_se["pred"], res_se["cpu_pred"]
        tc_te, p_1nn, p_5nn = compute_knn_and_nntc(bank, cidx_tr, y_tr, cidx_te, k=5, power=2.0)
        sd_te = float(np.std(y_te, ddof=1)) if (tt == "regression" and len(y_te) > 1) else None

        preds_map = {"prod_super_ensemble": p_se, "cpu_qsar": p_cpu, "tanimoto_5nn": p_5nn, "direct_1nn": p_1nn}
        overall = {
            k: (_reg_metrics(y_te, v, sd_te) if tt == "regression" else _cls_metrics(y_te, v))
            for k, v in preds_map.items()
        }
        bins_te = eval_bins(tt, y_te, tc_te, cl_te, preds_map, NN_BINS, sd_te)
        tiers_te = eval_bins(tt, y_te, tc_te, cl_te, preds_map, AD_TIERS_DEF, sd_te)
        rc_te = compute_risk_coverage(tt, y_te, p_se, tc_te, sd_te)

        temporal_results[ep] = {
            "description": desc,
            "task_type": tt,
            "n_train": int(len(tr_r)),
            "n_test": int(len(te_r)),
            "median_nntc_to_hist_train": round(float(np.median(tc_te)), 4),
            "mean_nntc_to_hist_train": round(float(np.mean(tc_te)), 4),
            "pct_ood_lt_0_40": round(100.0 * float(np.mean(tc_te < 0.40)), 2),
            "pct_in_domain_ge_0_65": round(100.0 * float(np.mean(tc_te >= 0.65)), 2),
            "overall": overall,
            "by_nntc_5bins": bins_te,
            "by_ad_3tiers": tiers_te,
            "risk_coverage": rc_te,
        }
        print(
            f"  [TEMPORAL {ep:15s}] n_te={len(te_r):4d} medTc={np.median(tc_te):.3f} OOD={100*np.mean(tc_te<0.40):.1f}% | "
            f"ProdSE={overall['prod_super_ensemble']} | 5NN={overall['tanimoto_5nn']} ({time.time()-t_ep:.1f}s)",
            flush=True,
        )

    receipt = {
        "schema": "v37_02_nntc_knn_temporal_stress_v1",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "elapsed_sec": round(time.time() - t0, 1),
        "nn_audit_all_40ep": nn_audit_all,
        "nn_stratified_core_and_key_mic": nn_stratified_core,
        "pooled_core15_reg_nmae_by_nntc": pooled_core_reg_summary,
        "ad_risk_coverage_core": risk_cov_core,
        "temporal_stress_test": temporal_results,
    }
    out_json = EXP37 / "v37_02_nntc_knn_temporal_stress_receipt.json"
    out_json.write_text(json.dumps(receipt, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n[DONE] Saved {out_json} in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
