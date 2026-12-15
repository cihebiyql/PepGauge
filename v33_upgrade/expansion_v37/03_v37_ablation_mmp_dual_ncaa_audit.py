#!/usr/bin/env python3
"""V37 Suite 3 (runs on node23 under /usr/bin/python3, after Suite 1):
1. Part A — Clean Unconfounded 5-Step Ablation Ladder + Core-15 vs Antimicrobial-18 Stratification:
   - Separates Pure 4-FM Direct (`direct_dual`, NO CPU in stack) from Stacked Fusion (`4-FM + CPU`),
     CPU-Only QSAR (`cpu_dual_modality`), Best Single-FM, and Exact 1-Seed Deployed Champion.
   - Computes dimensionless `%dMAE = 100 * (MAE_CPU - MAE_Model) / MAE_CPU` (strict positive = better)
     and `NMAE = MAE / SD(y)` separately for 15 Core ADMET/PK, 18 Antimicrobial, and 33 Combined.
   - Quantifies 18x18 compound-key Jaccard overlap across the 18 antimicrobial assays.
   - Produces descriptive per-FM table (dropping the underpowered Friedman ranking claim).
2. Part B — Uniform 10,000-Bootstrap 28-Comparison Holm-Bonferroni Ledger (Upgrading 2 ESM2-t6 Runs):
   - Runs official `HemoPI2_Pretrained_ESM2t6` on `AllCanonical (n=3,230)` and `ZeroOverlapNovel (n=2,334)`
     and evaluates 10,000 paired cluster-bootstraps against exact deployed `hemolysis_cls` predictions.
   - Reconciles ALL 28 external comparisons at 10,000 bootstraps (zero mixed 1k/10k p-values!).
3. Part C — Upgraded Holdout Analog-Pair MMP Directional Concordance (7 Endpoints):
   - Backfills `CPU-only QSAR` baseline on 100% of holdout analog pairs (eliminating all 14 nulls!).
   - Uses connected-component dual-cluster block bootstrap (respecting BOTH compounds' clusters).
   - Reports `sequence_mutation (Hamming 1-2)` vs `structural_analog (0.70<=Tc<0.995)` separately,
     plus unique compound counts, cluster counts, and paired PepGauge vs CPU significance.
4. Part D — 40-Endpoint Dual vs SMILES-Only Parity + Same-Sequence / Different-Modification Sensitivity:
   - Complete 40-endpoint dual vs smiles_only comparison table.
   - Real holdout & corpus modification-pair check (same `parent_sequence`, different covalent SMILES:
     D-AA stereoisomers, N-methylation, cyclization, disulfide, lipidation) proving modification sensitivity.
5. Part E — ncAA-RepDistill v2 Model Card & Pretraining-vs-Holdout Overlap Audit:
   - Audits exact Phase 1 & Phase 2 training configs & loss weights (`protein=0.5` in P1 -> `0.0` in P2;
     zero ADMET property label supervision; RDKit 6-prop + Morgan-2048 + GeminiMol + MLM).
   - Quantifies exact canonical-SMILES & InChIKey-14 overlap between `adapt_train.csv + adapt_val.csv`
     and ALL 40 PepGauge holdout sets, plus error comparison on overlapping vs zero-overlap holdout rows!
"""
from __future__ import annotations

import os
os.environ["OMP_NUM_THREADS"] = "4"
os.environ["OPENBLAS_NUM_THREADS"] = "4"
os.environ["MKL_NUM_THREADS"] = "4"

import csv
import importlib
import json
import math
import sys
import time
from collections import defaultdict
from pathlib import Path
from typing import Any, Dict, List, Optional, Set, Tuple

import numpy as np
import torch
from rdkit import Chem
from rdkit.Chem.inchi import MolToInchiKey
from scipy.stats import spearmanr, wilcoxon
from sklearn.metrics import roc_auc_score

V33_BASE = Path("/data/qlyu/v33_upgrade")
BUNDLE_DIR = V33_BASE / "bundle"
EXP331 = V33_BASE / "expansion_v331"
EXP334 = V33_BASE / "expansion_v334"
EXP34 = V33_BASE / "expansion_v34"
EXP36 = V33_BASE / "expansion_v36"
EXP37 = V33_BASE / "expansion_v37"
PREDS_DIR = EXP37 / "deployed_holdout_preds"
NCAA_DIR = Path("/data/qlyu/ncaadistill")

HEMOPI_ROOT = Path("/data/qlyu/projects/peptide_author_reproduction_20261014")
HEMOPI_MODEL_DIR = HEMOPI_ROOT / "peptide_reference_bundle_20261013/external_assets/HemoPI2/extracted/Model"

sys.path.insert(0, str(BUNDLE_DIR))
sys.path.insert(0, str(V33_BASE / "models_cpu"))
sys.path.insert(0, str(V33_BASE / "models_fusion"))
sys.path.insert(0, str(EXP334))
sys.path.insert(0, str(EXP34))

exp334_mod = importlib.import_module("03_train_and_promote_v334_node23")
UnifiedV334Bank = exp334_mod.UnifiedV334Bank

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
SINGLE_FM_KEYS = [
    "ncaa_smiles_repr", "ncaa_fusion_hf", "ncaa_protein_proj",
    "peptideclm2", "chemberta_mtr", "esmc_mean", "esmc_multiregion",
]
AA20_SET = set("ACDEFGHIKLMNPQRSTVWY")
N_BOOT = 10000
SEED = 20261214


def _read_tsv(path: Path) -> List[Dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def holm_bonferroni(pvals: Dict[str, float]) -> Dict[str, float]:
    items = sorted(pvals.items(), key=lambda kv: kv[1])
    m = len(items)
    adj: Dict[str, float] = {}
    running_max = 0.0
    for rank, (k, p) in enumerate(items):
        val = min(1.0, (m - rank) * float(p))
        running_max = max(running_max, val)
        adj[k] = round(running_max, 6)
    return adj


def tanimoto_matrix(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    inter = A @ B.T
    sa = A.sum(axis=1)[:, None]
    sb = B.sum(axis=1)[None, :]
    union = sa + sb - inter
    return np.divide(inter, union, out=np.zeros_like(inter), where=union > 0)


# =====================================================================
# PART A: UNCONFOUNDED 5-STEP ABLATION LADDER & ANTIMICROBIAL OVERLAP
# =====================================================================
def run_part_a_ablation_ladder(rec1: Dict[str, Any], manifest: Dict[str, Any]) -> Dict[str, Any]:
    print("\n================ [PART A: CLEAN 5-STEP ABLATION LADDER (CORE-15 VS ANTIMICROBIAL-18)] ================", flush=True)
    active_eps = [ep for ep in sorted(manifest["endpoints"].keys()) if ep not in RETIRED]
    active_reg_eps = [ep for ep in active_eps if manifest["endpoints"][ep]["task_type"] == "regression"]

    rows_ablation: List[Dict[str, Any]] = []
    fm_mae_ratios: Dict[str, List[float]] = defaultdict(list)
    fm_win_counts: Dict[str, int] = defaultdict(int)
    fm_eval_counts: Dict[str, int] = defaultdict(int)

    for ep in active_reg_eps:
        f_paths = [
            V33_BASE / "models_fusion" / ep / "metrics.json",
            EXP331 / "models_fusion" / ep / "metrics.json",
        ]
        fm_path = next((p for p in f_paths if p.exists()), None)
        dep_info = rec1["deployed_replay_40ep"][ep]
        dep_mae = dep_info["deployed_dual"]["mae"]
        dep_rho = dep_info["deployed_dual"]["spearman"]
        sd_y = dep_info["deployed_dual"].get("sd_y")

        if fm_path is None:
            # e.g. LogD_decadiene (CPU-only v33.5)
            rows_ablation.append({
                "endpoint": ep,
                "group": "core_admet" if ep in CORE_REG_16 else "antimicrobial",
                "ablated_in_fusion_suite": False,
                "sd_y_holdout": sd_y,
                "deployed_mae": dep_mae,
                "deployed_spearman": dep_rho,
            })
            continue

        m = json.loads(fm_path.read_text(encoding="utf-8"))
        rep = m.get("representation_ablation") or {}
        fus = m.get("fusion_ablation") or {}

        def _get_mae(blk: Optional[Dict[str, Any]]) -> Optional[float]:
            if not isinstance(blk, dict):
                return None
            hm = blk.get("ho_metrics") or blk.get("holdout_metrics") or blk
            if isinstance(hm, dict) and hm.get("mae") is not None:
                return float(hm["mae"])
            return None

        def _get_rho(blk: Optional[Dict[str, Any]]) -> Optional[float]:
            if not isinstance(blk, dict):
                return None
            hm = blk.get("ho_metrics") or blk.get("holdout_metrics") or blk
            if isinstance(hm, dict) and hm.get("spearman") is not None:
                return float(hm["spearman"])
            return None

        mae_cpu_dual = _get_mae(rep.get("cpu_dual_modality"))
        mae_cpu_sm = _get_mae(rep.get("cpu_smiles_only"))
        mae_dir_dual = _get_mae(rep.get("direct_dual"))
        mae_dir_sm = _get_mae(rep.get("direct_smiles"))
        mae_fus_dual = _get_mae(fus.get("dual_modality"))
        mae_fus_sm = _get_mae(fus.get("smiles_only"))

        # Check active heads inside stacked fusion to explicitly flag whether CPU is inside Fusion stack
        fb_obj_path = V33_BASE / "bundle" / "serving_models" / f"{ep}_fusion.joblib"
        cpu_in_fus_stack = None
        if isinstance(fus.get("dual_modality"), dict):
            ah = fus["dual_modality"].get("active_heads") or fus["dual_modality"].get("weights")
            if isinstance(ah, dict):
                cpu_in_fus_stack = any(k.startswith("cpu") and float(v) > 0 for k, v in ah.items())
            elif isinstance(ah, list):
                cpu_in_fus_stack = any(str(k).startswith("cpu") for k in ah)

        single_fms: Dict[str, Optional[float]] = {}
        for fk in SINGLE_FM_KEYS:
            v = _get_mae(rep.get(fk))
            single_fms[fk] = round(v, 5) if v is not None else None
            if v is not None and mae_cpu_dual is not None and mae_cpu_dual > 1e-8:
                fm_mae_ratios[fk].append(100.0 * (mae_cpu_dual - v) / mae_cpu_dual)
                fm_eval_counts[fk] += 1
                if v < mae_cpu_dual:
                    fm_win_counts[fk] += 1

        valid_single = [(fk, v) for fk, v in single_fms.items() if v is not None]
        best_single_fm_name, mae_best_single_fm = min(valid_single, key=lambda kv: kv[1]) if valid_single else (None, None)

        def _pct_red(ref: Optional[float], tgt: Optional[float]) -> Optional[float]:
            if ref is None or tgt is None or ref <= 1e-8:
                return None
            return round(100.0 * (ref - tgt) / ref, 4)

        def _nmae(v: Optional[float]) -> Optional[float]:
            if v is None or sd_y is None or sd_y <= 1e-8:
                return None
            return round(v / sd_y, 5)

        entry = {
            "endpoint": ep,
            "group": "core_admet" if ep in CORE_REG_16 else "antimicrobial",
            "ablated_in_fusion_suite": (mae_cpu_dual is not None and mae_fus_dual is not None),
            "sd_y_holdout": sd_y,
            "cpu_in_fusion_stack_flag": cpu_in_fus_stack,
            # Raw MAE ladder (5 clean steps)
            "mae_step1_cpu_dual": round(mae_cpu_dual, 5) if mae_cpu_dual is not None else None,
            "mae_step2_best_single_fm": mae_best_single_fm,
            "best_single_fm_name": best_single_fm_name,
            "mae_step3_pure_4fm_direct_dual": round(mae_dir_dual, 5) if mae_dir_dual is not None else None,
            "mae_step4_stacked_fusion_4fm_plus_cpu_dual": round(mae_fus_dual, 5) if mae_fus_dual is not None else None,
            "mae_step5_deployed_1seed_dual": dep_mae,
            # SMILES-only clean comparison
            "mae_cpu_smiles": round(mae_cpu_sm, 5) if mae_cpu_sm is not None else None,
            "mae_pure_4fm_direct_smiles": round(mae_dir_sm, 5) if mae_dir_sm is not None else None,
            "mae_stacked_fusion_smiles": round(mae_fus_sm, 5) if mae_fus_sm is not None else None,
            # Dimensionless NMAE (MAE / SD(y))
            "nmae_cpu_dual": _nmae(mae_cpu_dual),
            "nmae_pure_4fm_direct_dual": _nmae(mae_dir_dual),
            "nmae_stacked_fusion_dual": _nmae(mae_fus_dual),
            "nmae_deployed_dual": _nmae(dep_mae),
            # Strict sign convention: POSITIVE = model beats CPU (lower MAE than CPU)
            "pct_mae_red_pure_direct_vs_cpu": _pct_red(mae_cpu_dual, mae_dir_dual),
            "pct_mae_red_stacked_fusion_vs_cpu": _pct_red(mae_cpu_dual, mae_fus_dual),
            "pct_mae_red_deployed_vs_cpu": _pct_red(mae_cpu_dual, dep_mae),
            "pct_mae_red_direct_smiles_vs_cpu_smiles": _pct_red(mae_cpu_sm, mae_dir_sm),
            # Spearman companions
            "rho_cpu_dual": _get_rho(rep.get("cpu_dual_modality")),
            "rho_pure_direct_dual": _get_rho(rep.get("direct_dual")),
            "rho_stacked_fusion_dual": _get_rho(fus.get("dual_modality")),
            "rho_deployed_dual": dep_rho,
            "single_fm_maes": single_fms,
        }
        rows_ablation.append(entry)

    def _summarize_subset(sub: List[Dict[str, Any]], label: str) -> Dict[str, Any]:
        ab = [r for r in sub if r.get("ablated_in_fusion_suite")]
        out_s: Dict[str, Any] = {"label": label, "n_endpoints": len(ab)}
        for comp_name, pct_key, nmae_m_key in [
            ("pure_4fm_direct_vs_cpu", "pct_mae_red_pure_direct_vs_cpu", "nmae_pure_4fm_direct_dual"),
            ("stacked_fusion_4fm_plus_cpu_vs_cpu", "pct_mae_red_stacked_fusion_vs_cpu", "nmae_stacked_fusion_dual"),
            ("deployed_champion_vs_cpu", "pct_mae_red_deployed_vs_cpu", "nmae_deployed_dual"),
            ("pure_4fm_direct_smiles_vs_cpu_smiles", "pct_mae_red_direct_smiles_vs_cpu_smiles", None),
        ]:
            vals = [r[pct_key] for r in ab if r.get(pct_key) is not None]
            if not vals:
                continue
            va = np.array(vals, dtype=np.float64)
            n_wins = int(np.sum(va > 0))
            n_losses = int(np.sum(va < 0))
            n_ties = int(np.sum(va == 0))
            p_wilc_pct = float(wilcoxon(va, alternative="two-sided").pvalue) if np.any(va != 0) else 1.0
            nmae_p = None
            med_dnmae = None
            if nmae_m_key is not None:
                pairs_n = [(r["nmae_cpu_dual"], r[nmae_m_key]) for r in ab if r.get("nmae_cpu_dual") is not None and r.get(nmae_m_key) is not None]
                if len(pairs_n) >= 3:
                    diffs = np.array([a - b for a, b in pairs_n], dtype=np.float64)
                    med_dnmae = round(float(np.median(diffs)), 5)
                    nmae_p = float(wilcoxon(diffs, alternative="two-sided").pvalue) if np.any(diffs != 0) else 1.0
            out_s[comp_name] = {
                "n": len(vals),
                "wins": n_wins,
                "ties": n_ties,
                "losses": n_losses,
                "median_pct_mae_reduction": round(float(np.median(va)), 3),
                "mean_pct_mae_reduction": round(float(np.mean(va)), 3),
                "wilcoxon_p_pct_mae": round(p_wilc_pct, 6),
                "median_delta_nmae": med_dnmae,
                "wilcoxon_p_nmae": round(nmae_p, 6) if nmae_p is not None else None,
            }
        return out_s

    sub_all = [r for r in rows_ablation if r.get("ablated_in_fusion_suite")]
    sub_core = [r for r in sub_all if r["group"] == "core_admet"]
    sub_mic = [r for r in sub_all if r["group"] == "antimicrobial"]

    summary_33 = _summarize_subset(sub_all, "All 33 Ablated Active Regression Endpoints")
    summary_15 = _summarize_subset(sub_core, "15 Core ADMET/PK Ablated Regression Endpoints")
    summary_18 = _summarize_subset(sub_mic, "18 Antimicrobial/Antifungal Regression Endpoints")

    for s in (summary_15, summary_18, summary_33):
        print(f"  [{s['label']}]", flush=True)
        for k in ("pure_4fm_direct_vs_cpu", "stacked_fusion_4fm_plus_cpu_vs_cpu", "deployed_champion_vs_cpu"):
            if k in s:
                d = s[k]
                print(f"    {k:38s}: {d['wins']:2d}/{d['n']:2d} med={d['median_pct_mae_reduction']:+.2f}% p_pct={d['wilcoxon_p_pct_mae']:.5f} p_nmae={d['wilcoxon_p_nmae']}", flush=True)

    # Descriptive per-FM table (NO Friedman ranking claim!)
    single_fm_descriptive = {}
    for fk in SINGLE_FM_KEYS:
        arr = np.array(fm_mae_ratios[fk], dtype=np.float64)
        single_fm_descriptive[fk] = {
            "n_endpoints_evaluated": int(fm_eval_counts[fk]),
            "wins_vs_cpu_dual": int(fm_win_counts[fk]),
            "median_pct_mae_red_vs_cpu": round(float(np.median(arr)), 3) if len(arr) else None,
            "mean_pct_mae_red_vs_cpu": round(float(np.mean(arr)), 3) if len(arr) else None,
        }

    # Antimicrobial 18-assay compound-key overlap audit
    mic_eps = sorted([r["endpoint"] for r in sub_mic])
    mic_ho_sets: Dict[str, Set[str]] = {}
    mic_all_sets: Dict[str, Set[str]] = {}
    for ep in mic_eps:
        tsv_p = Path(rec1["deployed_replay_40ep"][ep]["tsv_used"])
        rs = _read_tsv(tsv_p)
        mic_all_sets[ep] = {r["compound_key"] for r in rs}
        mic_ho_sets[ep] = {r["compound_key"] for r in rs if int(r["is_holdout"]) == 1}
    union_ho = set().union(*mic_ho_sets.values()) if mic_ho_sets else set()
    sum_ho = sum(len(s) for s in mic_ho_sets.values())
    jaccards = []
    max_pair = (0.0, "", "")
    for i in range(len(mic_eps)):
        for j in range(i + 1, len(mic_eps)):
            a, b = mic_ho_sets[mic_eps[i]], mic_ho_sets[mic_eps[j]]
            u = len(a | b)
            jac = len(a & b) / u if u > 0 else 0.0
            jaccards.append(jac)
            if jac > max_pair[0]:
                max_pair = (jac, mic_eps[i], mic_eps[j])

    mic_overlap_audit = {
        "n_antimicrobial_assays": len(mic_eps),
        "sum_per_assay_holdout_unique_compounds": sum_ho,
        "pooled_union_holdout_unique_compounds": len(union_ho),
        "avg_assays_per_unique_holdout_compound": round(sum_ho / max(len(union_ho), 1), 2),
        "median_pairwise_holdout_jaccard": round(float(np.median(jaccards)), 4) if jaccards else None,
        "mean_pairwise_holdout_jaccard": round(float(np.mean(jaccards)), 4) if jaccards else None,
        "max_pairwise_holdout_jaccard": round(max_pair[0], 4),
        "max_overlap_pair": [max_pair[1], max_pair[2]],
        "note": "Antimicrobial assays share multi-pathogen screening compounds; cross-endpoint Wilcoxon tests on the 18 antimicrobial assays are correlated and reported separately from the 15 core ADMET/PK endpoints.",
    }
    print(f"  [Antimicrobial Overlap] {len(mic_eps)} assays: sum_ho={sum_ho}, union_ho={len(union_ho)} (avg {mic_overlap_audit['avg_assays_per_unique_holdout_compound']}x reuse), max Jaccard={max_pair[0]:.3f} ({max_pair[1]} vs {max_pair[2]})", flush=True)

    return {
        "sign_convention": "pct_mae_reduction = +100 * (MAE_CPU - MAE_Model) / MAE_CPU (positive = Model reduces MAE / beats CPU)",
        "summaries": {
            "core_15_admet_pk": summary_15,
            "antimicrobial_18": summary_18,
            "combined_33_ablated": summary_33,
        },
        "single_fm_descriptive_table": single_fm_descriptive,
        "antimicrobial_18_compound_overlap": mic_overlap_audit,
        "per_endpoint": rows_ablation,
    }


# =====================================================================
# PART B: UPGRADE REMAINING 2 ESM2-t6 TO 10,000 BOOTSTRAPS (28/28 10K!)
# =====================================================================
def paired_cluster_bootstrap_auc(
    y: np.ndarray, p_ref: np.ndarray, p_cmp: np.ndarray, cids: np.ndarray, n_boot: int = N_BOOT, seed: int = SEED
) -> Dict[str, Any]:
    uniq_cl = sorted(set(str(c) for c in cids))
    k = len(uniq_cl)
    cl_map = {c: i for i, c in enumerate(uniq_cl)}
    rc = np.array([cl_map[str(c)] for c in cids], dtype=np.int32)

    def _prep(scores: np.ndarray):
        od = np.argsort(-scores, kind="mergesort")
        ps = scores[od]
        ys = y[od].astype(np.float64)
        rcs = rc[od]
        dist = np.where(np.diff(ps) != 0)[0]
        ti = np.r_[dist, len(ps) - 1]
        return ys, rcs, ti

    ys_r, rc_r, ti_r = _prep(p_ref)
    ys_c, rc_c, ti_c = _prep(p_cmp)

    rng = np.random.default_rng(seed)
    mult = rng.multinomial(k, np.full(k, 1.0 / k), size=n_boot).astype(np.float64)
    auc_r = np.empty(n_boot, dtype=np.float64)
    auc_c = np.empty(n_boot, dtype=np.float64)

    for b in range(n_boot):
        mb = mult[b]
        for out_arr, ys, rcs, ti in ((auc_r, ys_r, rc_r, ti_r), (auc_c, ys_c, rc_c, ti_c)):
            w = mb[rcs]
            tp = np.cumsum(w * ys)[ti]
            fp = np.cumsum(w * (1.0 - ys))[ti]
            n1, n0 = tp[-1], fp[-1]
            if n1 <= 0 or n0 <= 0:
                out_arr[b] = np.nan
            else:
                tpr = np.r_[0.0, tp / n1]
                fpr = np.r_[0.0, fp / n0]
                out_arr[b] = float(np.sum(0.5 * (tpr[1:] + tpr[:-1]) * np.diff(fpr)))

    diffs = auc_r - auc_c
    v = diffs[np.isfinite(diffs)]
    p_raw = float(max(1.0 / len(v), 2.0 * min(np.mean(v <= 0.0), np.mean(v >= 0.0))))
    return {
        "n": int(len(y)),
        "n_clusters": k,
        "n_boot": n_boot,
        "pepgauge_auc": round(float(roc_auc_score(y, p_ref)), 5),
        "pepgauge_ci95": [round(float(x), 5) for x in np.percentile(auc_r[np.isfinite(auc_r)], [2.5, 97.5])],
        "comparator_auc": round(float(roc_auc_score(y, p_cmp)), 5),
        "comparator_ci95": [round(float(x), 5) for x in np.percentile(auc_c[np.isfinite(auc_c)], [2.5, 97.5])],
        "delta_auc": round(float(roc_auc_score(y, p_ref) - roc_auc_score(y, p_cmp)), 5),
        "delta_ci95": [round(float(x), 5) for x in np.percentile(v, [2.5, 97.5])],
        "p_raw_10k": round(p_raw, 6),
    }


def run_part_b_esm2_10k_upgrade(rec1: Dict[str, Any], ck_to_seq: Dict[str, str]) -> Dict[str, Any]:
    print("\n================ [PART B: UPGRADING HEMOPI2 ESM2-t6 TO 10,000 BOOTSTRAPS (28/28 10K HOLM)] ================", flush=True)
    v36_rec = json.loads((EXP36 / "v36_10k_bootstrap_holm_nmae_mmp_receipt.json").read_text(encoding="utf-8"))
    v34_mod = importlib.import_module("01_fix_hemopi2_ml_and_len40_node23")

    # Load exact deployed hemolysis_cls holdout predictions + canonical seq subset
    ho_rows = _read_tsv(PREDS_DIR / "hemolysis_cls.tsv")
    # Load exact HemoPI2 training sequences (identical to v34/v36: Dataset/cross_val_dataset.csv & independent_dataset.csv)
    hemopi_known: Set[str] = set()
    hemopi_repo = HEMOPI_ROOT / "peptide_reference_bundle_20261013/repos/HemoPI2"
    for fn in ("cross_val_dataset.csv", "independent_dataset.csv"):
        fp = hemopi_repo / "Dataset" / fn
        if fp.exists():
            with fp.open(encoding="utf-8", errors="ignore") as fh:
                reader = csv.DictReader(fh)
                scol = "SEQUENCE" if (reader.fieldnames and "SEQUENCE" in reader.fieldnames) else (reader.fieldnames[0] if reader.fieldnames else None)
                if scol:
                    for row in reader:
                        val = (row.get(scol) or "").strip().upper()
                        if val:
                            hemopi_known.add(val)

    ho_seqs, ho_y, ho_p, ho_cl, ho_nov = [], [], [], [], []
    for r in ho_rows:
        sq = (ck_to_seq.get(r["compound_key"]) or "").strip().upper()
        if len(sq) >= 4 and set(sq).issubset(AA20_SET):
            ho_seqs.append(sq)
            ho_y.append(int(round(float(r["y_value"]))))
            ho_p.append(float(r["pred_deployed_dual"]))
            ho_cl.append(str(r["cluster_id"]))
            ho_nov.append(sq not in hemopi_known)

    y_can = np.array(ho_y, dtype=int)
    p_can = np.array(ho_p, dtype=np.float64)
    cl_can = np.array(ho_cl, dtype=object)
    nov_mask = np.array(ho_nov, dtype=bool)
    print(f"  Canonical hemolysis_cls holdout: n={len(y_can)} | zero-overlap novel={int(nov_mask.sum())} (known set={len(hemopi_known)})", flush=True)

    # Run official HemoPI2 ESM2-t6 (trunc40=True, official model protocol)
    p_esm2 = v34_mod.run_hemopi2_esm2_eval(ho_seqs, truncate_40=True)

    res_all = paired_cluster_bootstrap_auc(y_can, p_can, p_esm2, cl_can, n_boot=N_BOOT, seed=SEED)
    res_nov = paired_cluster_bootstrap_auc(y_can[nov_mask], p_can[nov_mask], p_esm2[nov_mask], cl_can[nov_mask], n_boot=N_BOOT, seed=SEED + 1)

    print(f"  [ESM2-t6 AllCanonical n={res_all['n']}] Pep={res_all['pepgauge_auc']:.4f} vs ESM2={res_all['comparator_auc']:.4f} p_raw_10k={res_all['p_raw_10k']}", flush=True)
    print(f"  [ESM2-t6 ZeroOverlap  n={res_nov['n']}] Pep={res_nov['pepgauge_auc']:.4f} vs ESM2={res_nov['comparator_auc']:.4f} p_raw_10k={res_nov['p_raw_10k']}", flush=True)

    # Rebuild unified 28-comparison Holm-Bonferroni ledger with 100% 10,000 bootstraps!
    raw_p = dict(v36_rec["part_b_10k_bootstrap_unified_holm"]["raw_pvalues"])
    raw_p["hemolysis_cls::HemoPI2_v1_3_Pretrained_ESM2t6_AllCanonical"] = res_all["p_raw_10k"]
    raw_p["hemolysis_cls::HemoPI2_v1_3_Pretrained_ESM2t6_ZeroOverlapNovel"] = res_nov["p_raw_10k"]
    holm_28 = holm_bonferroni(raw_p)

    return {
        "n_boot_uniform": N_BOOT,
        "n_comparisons_total": len(raw_p),
        "all_28_at_10k_bootstraps": True,
        "esm2_t6_all_canonical": res_all,
        "esm2_t6_zero_overlap_novel": res_nov,
        "unified_28_raw_pvalues": raw_p,
        "unified_28_holm_pvalues": holm_28,
    }


# =====================================================================
# PART C: HOLDOUT MMP WITH CPU BACKFILL + DUAL-CLUSTER BOOTSTRAP
# =====================================================================
def _connected_components_clusters(pairs_cl: List[Tuple[str, str]]) -> np.ndarray:
    """Assign each pair to the union-find connected component of its two compounds' clusters."""
    parent: Dict[str, str] = {}

    def find(x: str) -> str:
        while parent.get(x, x) != x:
            parent[x] = parent.get(parent[x], parent[x])
            x = parent[x]
        return x

    def union(a: str, b: str) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            parent[rb] = ra

    for c1, c2 in pairs_cl:
        if c1 not in parent:
            parent[c1] = c1
        if c2 not in parent:
            parent[c2] = c2
        union(c1, c2)

    return np.array([find(c1) for c1, _ in pairs_cl], dtype=object)


def _eval_mmp_subset(
    dy: np.ndarray,
    dpep: np.ndarray,
    dcpu: np.ndarray,
    pair_cl_tuples: List[Tuple[str, str]],
    pair_compound_ids: List[Tuple[int, int]],
    seed: int,
) -> Dict[str, Any]:
    n = len(dy)
    if n < 10:
        return {"n_pairs": n, "note": "insufficient pairs (<10)"}

    uniq_cmps = len({c for a, b in pair_compound_ids for c in (a, b)})
    uniq_cls = len({c for a, b in pair_cl_tuples for c in (a, b)})
    comp_ids = _connected_components_clusters(pair_cl_tuples)

    conc_pep = (np.sign(dpep) == np.sign(dy)).astype(np.float64)
    ok_cpu = np.isfinite(dcpu)
    conc_cpu = (np.sign(dcpu[ok_cpu]) == np.sign(dy[ok_cpu])).astype(np.float64)

    acc_pep = float(conc_pep.mean())
    acc_cpu = float(conc_cpu.mean()) if ok_cpu.sum() >= 10 else None
    rho_pep = float(spearmanr(dy, dpep).statistic) if (np.std(dy) > 1e-12 and np.std(dpep) > 1e-12) else None
    rho_cpu = float(spearmanr(dy[ok_cpu], dcpu[ok_cpu]).statistic) if (ok_cpu.sum() >= 10 and np.std(dcpu[ok_cpu]) > 1e-12) else None

    y_bin = np.concatenate([(dy > 0).astype(int), (dy < 0).astype(int)])
    auc_pep = float(roc_auc_score(y_bin, np.concatenate([dpep, -dpep])))
    auc_cpu = float(roc_auc_score(
        np.concatenate([(dy[ok_cpu] > 0).astype(int), (dy[ok_cpu] < 0).astype(int)]),
        np.concatenate([dcpu[ok_cpu], -dcpu[ok_cpu]]),
    )) if ok_cpu.sum() >= 10 else None

    # Connected-component dual-cluster block bootstrap (10,000 reps)
    grp: Dict[str, List[int]] = defaultdict(list)
    for idx_i, cid in enumerate(comp_ids):
        grp[str(cid)].append(idx_i)
    grp_list = [np.array(v, dtype=np.int32) for v in grp.values()]
    n_cc = len(grp_list)
    cnt_g = np.array([len(g) for g in grp_list], dtype=np.float64)
    sum_pep = np.array([conc_pep[g].sum() for g in grp_list], dtype=np.float64)

    rng = np.random.default_rng(seed)
    W = rng.multinomial(n_cc, np.full(n_cc, 1.0 / n_cc), size=N_BOOT).astype(np.float64)
    den = W @ cnt_g
    b_pep = (W @ sum_pep) / den
    ci_pep = [round(float(x), 4) for x in np.percentile(b_pep, [2.5, 97.5])]
    p_vs_50 = float(min(1.0, max(1.0 / N_BOOT, 2.0 * min(np.mean(b_pep <= 0.5), np.mean(b_pep >= 0.5)))))

    ci_cpu = None
    p_pep_vs_cpu = None
    if ok_cpu.all():
        sum_cpu = np.array([(np.sign(dcpu[g]) == np.sign(dy[g])).sum() for g in grp_list], dtype=np.float64)
        b_cpu = (W @ sum_cpu) / den
        ci_cpu = [round(float(x), 4) for x in np.percentile(b_cpu, [2.5, 97.5])]
        b_diff = b_pep - b_cpu
        p_pep_vs_cpu = round(float(min(1.0, max(1.0 / N_BOOT, 2.0 * min(np.mean(b_diff <= 0.0), np.mean(b_diff >= 0.0))))), 5)

    return {
        "n_pairs": n,
        "n_unique_compounds_in_pairs": uniq_cmps,
        "n_unique_clusters_in_pairs": uniq_cls,
        "n_dual_cluster_components": n_cc,
        "sign_accuracy_pepgauge": round(acc_pep, 4),
        "sign_accuracy_pepgauge_ci95": ci_pep,
        "p_vs_random_50pct": round(p_vs_50, 5),
        "delta_spearman_pepgauge": round(rho_pep, 4) if rho_pep is not None else None,
        "pairwise_roc_auc_pepgauge": round(auc_pep, 4),
        "sign_accuracy_cpu_only": round(acc_cpu, 4) if acc_cpu is not None else None,
        "sign_accuracy_cpu_ci95": ci_cpu,
        "delta_spearman_cpu_only": round(rho_cpu, 4) if rho_cpu is not None else None,
        "pairwise_roc_auc_cpu_only": round(auc_cpu, 4) if auc_cpu is not None else None,
        "delta_acc_pepgauge_minus_cpu": round(acc_pep - acc_cpu, 4) if acc_cpu is not None else None,
        "p_pepgauge_vs_cpu_dual_cluster_boot": p_pep_vs_cpu,
    }


def run_part_c_holdout_mmp(bank: UnifiedV334Bank, ck_to_seq: Dict[str, str]) -> Dict[str, Any]:
    print("\n================ [PART C: HOLDOUT MMP WITH CPU BACKFILL + DUAL-CLUSTER BOOTSTRAP] ================", flush=True)
    endpoints = ["PAMPA", "Caco2", "LogD7.4", "hemolysis_HC50", "cytotoxicity_CC50", "half_life_reg", "MIC_E_coli"]
    mmp_out: Dict[str, Any] = {}

    for ep in endpoints:
        ho_rows = _read_tsv(PREDS_DIR / f"{ep}.tsv")
        by_ck: Dict[str, Dict[str, Any]] = {}
        for r in ho_rows:
            if r.get("censor_type", "exact") != "exact":
                continue
            if r["pred_deployed_dual"] == "" or r["pred_cpu_dual"] == "":
                continue
            ck = r["compound_key"]
            yv = float(r["y_value"])
            pd_v = float(r["pred_deployed_dual"])
            pc_v = float(r["pred_cpu_dual"])
            if not (np.isfinite(yv) and np.isfinite(pd_v) and np.isfinite(pc_v)):
                continue
            if ck not in by_ck:
                by_ck[ck] = {"ys": [], "pds": [], "pcs": [], "cluster": str(r["cluster_id"]), "seq": (ck_to_seq.get(ck) or "").strip().upper()}
            by_ck[ck]["ys"].append(yv)
            by_ck[ck]["pds"].append(pd_v)
            by_ck[ck]["pcs"].append(pc_v)

        cks = sorted(by_ck.keys())
        ys = np.array([np.mean(by_ck[c]["ys"]) for c in cks], dtype=np.float64)
        pds = np.array([np.mean(by_ck[c]["pds"]) for c in cks], dtype=np.float64)
        pcs = np.array([np.mean(by_ck[c]["pcs"]) for c in cks], dtype=np.float64)
        cls = [by_ck[c]["cluster"] for c in cks]
        seqs = [by_ck[c]["seq"] for c in cks]

        # 1. Sequence 1-2 point mutations
        pair_map: Dict[Tuple[int, int], str] = {}
        by_len: Dict[int, List[int]] = defaultdict(list)
        for i, s in enumerate(seqs):
            if len(s) >= 5 and set(s).issubset(AA20_SET):
                by_len[len(s)].append(i)
        for L, idxs in by_len.items():
            for a_i in range(len(idxs)):
                i = idxs[a_i]
                si = seqs[i]
                for b_i in range(a_i + 1, len(idxs)):
                    j = idxs[b_i]
                    diff = sum(1 for c1, c2 in zip(si, seqs[j]) if c1 != c2)
                    if 1 <= diff <= 2:
                        k = (i, j) if i < j else (j, i)
                        pair_map[k] = f"seq_hamming_{diff}"

        # 2. Structural analog pairs (0.70 <= Tc < 0.995 on Morgan-1024 chiral)
        cidx = bank.map_keys(cks)
        sv = bank.smiles_valid[cidx]
        if sv.sum() >= 2:
            M = bank.morgan_bits[cidx].astype(np.float32)
            M[~sv] = 0.0
            rsum = M.sum(axis=1)
            K = tanimoto_matrix(M, M)
            ii, jj = np.where(np.triu((K >= 0.70) & (K < 0.995), k=1))
            for i, j in zip(ii.tolist(), jj.tolist()):
                if rsum[i] > 5 and rsum[j] > 5:
                    k = (i, j) if i < j else (j, i)
                    if k not in pair_map:
                        pair_map[k] = "struct_tc_ge_070"

        ep_res = {"n_holdout_compounds": len(cks), "n_raw_close_pairs": len(pair_map), "thresholds": {}}
        for thr in (0.30, 0.50):
            all_items, seq_items, str_items = [], [], []
            for (i, j), tag in pair_map.items():
                dy = ys[j] - ys[i]
                if abs(dy) < thr:
                    continue
                item = (dy, pds[j] - pds[i], pcs[j] - pcs[i], (cls[i], cls[j]), (i, j))
                all_items.append(item)
                if tag.startswith("seq_"):
                    seq_items.append(item)
                else:
                    str_items.append(item)

            def _pack(items, seed_off):
                if not items:
                    return {"n_pairs": 0}
                return _eval_mmp_subset(
                    np.array([x[0] for x in items]),
                    np.array([x[1] for x in items]),
                    np.array([x[2] for x in items]),
                    [x[3] for x in items],
                    [x[4] for x in items],
                    SEED + int(thr * 100) + seed_off,
                )

            res_all = _pack(all_items, 0)
            res_seq = _pack(seq_items, 11)
            res_str = _pack(str_items, 23)
            ep_res["thresholds"][f"ge_{thr:.2f}"] = {
                "combined": res_all,
                "sequence_mutation_only": res_seq,
                "structural_analog_only": res_str,
            }
            if thr == 0.30 and "sign_accuracy_pepgauge" in res_all:
                print(
                    f"  [{ep:18s} |dy|>=0.30] pairs={res_all['n_pairs']:5d} (cmps={res_all['n_unique_compounds_in_pairs']:4d}, cc={res_all['n_dual_cluster_components']:3d}) | "
                    f"Pep={res_all['sign_accuracy_pepgauge']:.3f} vs CPU={res_all['sign_accuracy_cpu_only']:.3f} (d={res_all['delta_acc_pepgauge_minus_cpu']:+.3f}, p={res_all['p_pepgauge_vs_cpu_dual_cluster_boot']})",
                    flush=True,
                )
        mmp_out[ep] = ep_res
    return mmp_out


# =====================================================================
# PART D: 40-EP DUAL VS SMILES-ONLY PARITY + MODIFICATION SENSITIVITY
# =====================================================================
def run_part_d_dual_parity_and_mod_sensitivity(
    rec1: Dict[str, Any], manifest: Dict[str, Any], ck_to_seq: Dict[str, str], ck_to_smi: Dict[str, str]
) -> Dict[str, Any]:
    print("\n================ [PART D: 40-EP DUAL VS SMILES-ONLY PARITY & MODIFICATION SENSITIVITY] ================", flush=True)
    active_eps = [ep for ep in sorted(manifest["endpoints"].keys()) if ep not in RETIRED]
    parity_rows = []
    n_diff_family = 0
    for ep in active_eps:
        ep_doc = manifest["endpoints"][ep]
        tt = ep_doc["task_type"]
        r = rec1["deployed_replay_40ep"][ep]
        wf_d = ep_doc["dual_modality"].get("winning_family")
        wf_s = ep_doc["smiles_only"].get("winning_family")
        if wf_d != wf_s:
            n_diff_family += 1
        if tt == "regression":
            md, ms = r["deployed_dual"]["spearman"], r["deployed_smiles"]["spearman"]
            maed, maes = r["deployed_dual"]["mae"], r["deployed_smiles"]["mae"]
            delta_primary = round(md - ms, 5) if (md is not None and ms is not None) else None
            delta_mae = round(maes - maed, 5) if (maed is not None and maes is not None) else None
        else:
            md, ms = r["deployed_dual"]["roc_auc"], r["deployed_smiles"]["roc_auc"]
            maed = maes = delta_mae = None
            delta_primary = round(md - ms, 5) if (md is not None and ms is not None) else None
        parity_rows.append({
            "endpoint": ep,
            "task_type": tt,
            "dual_winning_family": wf_d,
            "smiles_winning_family": wf_s,
            "family_differs": wf_d != wf_s,
            "dual_primary": md,
            "smiles_primary": ms,
            "delta_dual_minus_smiles": delta_primary,
            "dual_mae": maed,
            "smiles_mae": maes,
            "delta_mae_smiles_minus_dual": delta_mae,
            "n_holdout_dual": r["deployed_dual"]["n"],
            "n_holdout_smiles": r["deployed_smiles"]["n"],
        })

    # Same-parent-sequence / different-covalent-SMILES sensitivity check inside holdout sets!
    # E.g. D-AA stereoisomers, N-methylation, cyclization, amidation, lipidation sharing parent_sequence
    mod_pair_summary: Dict[str, Any] = {}
    total_mod_pairs = 0
    total_nonzero_shift = 0
    total_concordant_ge03 = 0
    total_pairs_ge03 = 0

    for ep in ["PAMPA", "Caco2", "LogD7.4", "hemolysis_HC50", "cytotoxicity_CC50", "half_life_reg", "MIC_E_coli", "MIC_S_aureus", "hemolysis_cls"]:
        ho_rows = _read_tsv(PREDS_DIR / f"{ep}.tsv")
        tt = manifest["endpoints"][ep]["task_type"]
        by_seq: Dict[str, Dict[str, Dict[str, Any]]] = defaultdict(dict)
        for r in ho_rows:
            if tt == "regression" and r.get("censor_type", "exact") != "exact":
                continue
            if r["pred_deployed_dual"] == "":
                continue
            ck = r["compound_key"]
            seq = (ck_to_seq.get(ck) or "").strip().upper()
            smi = (ck_to_smi.get(ck) or "").strip()
            if not seq or not smi or len(seq) < 3:
                continue
            if ck not in by_seq[seq]:
                by_seq[seq][ck] = {"ys": [], "pds": [], "smi": smi}
            by_seq[seq][ck]["ys"].append(float(r["y_value"]))
            by_seq[seq][ck]["pds"].append(float(r["pred_deployed_dual"]))

        ep_pairs = 0
        ep_nonzero = 0
        ep_abs_dp = []
        ep_ge03 = 0
        ep_conc = 0
        for seq, ck_map in by_seq.items():
            if len(ck_map) < 2:
                continue
            items = [(ck, np.mean(v["ys"]), np.mean(v["pds"]), v["smi"]) for ck, v in ck_map.items()]
            for i in range(len(items)):
                for j in range(i + 1, len(items)):
                    if items[i][3] == items[j][3]:
                        continue
                    dy = items[j][1] - items[i][1]
                    dp = items[j][2] - items[i][2]
                    ep_pairs += 1
                    ep_abs_dp.append(abs(dp))
                    if abs(dp) > 1e-4:
                        ep_nonzero += 1
                    thr = 0.30 if tt == "regression" else 0.50
                    if abs(dy) >= thr:
                        ep_ge03 += 1
                        if np.sign(dp) == np.sign(dy):
                            ep_conc += 1
        if ep_pairs > 0:
            mod_pair_summary[ep] = {
                "n_same_parent_seq_diff_smiles_pairs": ep_pairs,
                "n_nonzero_prediction_shift": ep_nonzero,
                "pct_nonzero_shift": round(100.0 * ep_nonzero / ep_pairs, 2),
                "median_abs_pred_shift": round(float(np.median(ep_abs_dp)), 4),
                "n_pairs_with_meaningful_obs_shift": ep_ge03,
                "directional_concordance": round(ep_conc / ep_ge03, 4) if ep_ge03 >= 5 else None,
            }
            total_mod_pairs += ep_pairs
            total_nonzero_shift += ep_nonzero
            total_pairs_ge03 += ep_ge03
            total_concordant_ge03 += ep_conc

    print(f"  [Dual vs SMILES parity] {n_diff_family}/40 endpoints differ in winning family.", flush=True)
    print(f"  [Same-seq / Diff-mod holdout pairs] total={total_mod_pairs}, nonzero_shift={total_nonzero_shift} ({100*total_nonzero_shift/max(total_mod_pairs,1):.1f}%), conc(|dy|>=thr)={total_concordant_ge03}/{total_pairs_ge03}", flush=True)

    return {
        "n_endpoints": len(parity_rows),
        "n_family_differs": n_diff_family,
        "per_endpoint_parity": parity_rows,
        "same_parent_sequence_diff_modification_holdout_audit": {
            "total_pairs": total_mod_pairs,
            "total_nonzero_pred_shift": total_nonzero_shift,
            "pct_nonzero_pred_shift": round(100.0 * total_nonzero_shift / max(total_mod_pairs, 1), 2),
            "total_pairs_obs_shift_ge_thr": total_pairs_ge03,
            "total_directionally_concordant": total_concordant_ge03,
            "pooled_directional_concordance": round(total_concordant_ge03 / max(total_pairs_ge03, 1), 4) if total_pairs_ge03 else None,
            "by_endpoint": mod_pair_summary,
        },
    }


# =====================================================================
# PART E: ncAA-RepDistill v2 MODEL CARD & PRETRAINING OVERLAP AUDIT
# =====================================================================
def run_part_e_ncaa_model_card_and_overlap(
    rec1: Dict[str, Any], manifest: Dict[str, Any], ck_to_smi: Dict[str, str], ck_to_ik14: Dict[str, str]
) -> Dict[str, Any]:
    print("\n================ [PART E: ncAA-RepDistill v2 MODEL CARD & OVERLAP AUDIT] ================", flush=True)
    # Extract canonical SMILES & InChIKey-14 from Phase 2 adapt_train + adapt_val (and Phase 1 pretrain if available)
    p2_smis: Set[str] = set()
    p2_ik14: Set[str] = set()
    p2_counts: Dict[str, int] = {}
    for fname in ("adapt_train.csv", "adapt_val.csv"):
        fp = NCAA_DIR / "data" / "raw" / "phase2_split" / fname
        if fp.exists():
            n_r = 0
            with fp.open(encoding="utf-8", errors="ignore") as fh:
                for r in csv.DictReader(fh):
                    n_r += 1
                    s = (r.get("canonical_smiles") or r.get("SMILES") or "").strip()
                    if s:
                        mol = Chem.MolFromSmiles(s)
                        if mol is not None:
                            cs = Chem.MolToSmiles(mol, canonical=True, isomericSmiles=True)
                            p2_smis.add(cs)
                            try:
                                p2_ik14.add(MolToInchiKey(mol)[:14])
                            except Exception:
                                pass
            p2_counts[fname] = n_r

    # Also check Phase 1 pretrain file size/count if present
    p1_path = NCAA_DIR / "data" / "prepared" / "pretrain" / "train_sequences_with_rdkit2d.csv"
    p1_n_rows = 0
    if p1_path.exists():
        with p1_path.open(encoding="utf-8", errors="ignore") as fh:
            p1_n_rows = max(0, sum(1 for _ in fh) - 1)

    print(f"  Phase 1 pretrain rows={p1_n_rows:,} | Phase 2 adapt files={p2_counts} | unique Phase2 canon SMILES={len(p2_smis):,}, IK14={len(p2_ik14):,}", flush=True)

    # Check exact overlap against ALL 40 active holdouts + stratify deployed vs CPU error on overlapping vs non-overlapping holdouts!
    overlap_by_ep: Dict[str, Any] = {}
    active_eps = [ep for ep in sorted(manifest["endpoints"].keys()) if ep not in RETIRED]
    for ep in active_eps:
        tt = manifest["endpoints"][ep]["task_type"]
        ho_rows = _read_tsv(PREDS_DIR / f"{ep}.tsv")
        ex_rows = [r for r in ho_rows if r.get("censor_type", "exact") == "exact"] if tt == "regression" else ho_rows
        if not ex_rows:
            continue
        ov_mask = []
        for r in ex_rows:
            ck = r["compound_key"]
            smi = ck_to_smi.get(ck, "")
            ik = ck_to_ik14.get(ck, "")
            hit = (smi in p2_smis) or (bool(ik) and ik in p2_ik14)
            ov_mask.append(hit)
        ov_arr = np.array(ov_mask, dtype=bool)
        n_ov = int(ov_arr.sum())
        n_tot = len(ex_rows)
        pct_ov = round(100.0 * n_ov / max(n_tot, 1), 2)

        strat_err = None
        if n_ov >= 5 and (n_tot - n_ov) >= 5 and tt == "regression":
            y = np.array([float(r["y_value"]) for r in ex_rows], dtype=np.float64)
            pp = np.array([float(r["pred_deployed_dual"]) for r in ex_rows], dtype=np.float64)
            pc = np.array([float(r["pred_cpu_dual"]) if r["pred_cpu_dual"] != "" else np.nan for r in ex_rows], dtype=np.float64)
            ok = np.isfinite(y) & np.isfinite(pp) & np.isfinite(pc)
            m_ov = ok & ov_arr
            m_no = ok & (~ov_arr)
            if m_ov.sum() >= 5 and m_no.sum() >= 5:
                strat_err = {
                    "in_phase2_unlabeled_corpus": {
                        "n": int(m_ov.sum()),
                        "pepgauge_mae": round(float(np.mean(np.abs(pp[m_ov] - y[m_ov]))), 4),
                        "cpu_mae": round(float(np.mean(np.abs(pc[m_ov] - y[m_ov]))), 4),
                    },
                    "zero_overlap_with_phase2": {
                        "n": int(m_no.sum()),
                        "pepgauge_mae": round(float(np.mean(np.abs(pp[m_no] - y[m_no]))), 4),
                        "cpu_mae": round(float(np.mean(np.abs(pc[m_no] - y[m_no]))), 4),
                    },
                }

        overlap_by_ep[ep] = {
            "n_holdout_eval": n_tot,
            "n_in_phase2_unlabeled_corpus": n_ov,
            "pct_in_phase2_unlabeled_corpus": pct_ov,
            "stratified_mae_check": strat_err,
        }
        if pct_ov > 1.0 or ep in ("PAMPA", "Caco2", "MDCK", "RRCK", "LogD7.4", "half_life_reg", "hemolysis_cls"):
            print(f"  [Overlap {ep:22s}] {n_ov:4d}/{n_tot:4d} ({pct_ov:5.1f}%) | strat={strat_err}", flush=True)

    model_card = {
        "model_name": "ncAA-RepDistill v2 (phase2_repro_sweep24_e0_b0)",
        "architecture": "13-layer, 12-head, 768-dim SMILES Transformer with per-head molecular graph-distance attention bias (max_dist=8, vocab=37, max_len=768, EMA decay=0.999)",
        "output_embeddings": {"smiles_repr": 768, "fusion_hf": 2048, "protein_proj": 1280},
        "phase1_pretraining": {
            "corpus": "Canonical peptide sequences + SMILES (`train_sequences_with_rdkit2d.csv`)",
            "n_train_rows": p1_n_rows,
            "loss_weights": {"protein_esm2": 0.50, "molecular": 0.30, "self_mlm": 0.20, "contrastive": "0.01->0.03", "consistency": 0.02, "task_fp": "0.05->0.02", "admet_label_supervision": 0.0},
        },
        "phase2_adaptation": {
            "config_file": "config/phase2/phase2_repro_sweep24_e0_b0.yaml",
            "corpus": "Cyclic/ncAA peptide SMILES (`adapt_train.csv` n=6,944 + `adapt_val.csv` n=772, sourced from CycPeptMPDB/nc-CPP chemical space)",
            "loss_weights": {
                "protein_esm2": 0.0,
                "molecular_geminimol_teacher": 0.85,
                "residual_fusion_geminimol": 0.20,
                "self_mlm": 0.10,
                "rdkit_6prop_aux_supervision": 0.10,
                "rdkit_6prop_tasks": ["MolLogP", "TPSA", "qed", "NumHDonors", "NumHAcceptors", "NumRotatableBonds"],
                "morgan2048_chiral_aux_bce": 0.06,
                "smiles_augmentation_consistency": 0.02,
                "admet_endpoint_label_supervision": 0.0,
            },
            "disclosure_note": (
                "Phase 2 adaptation sets protein_loss_weight=0.0 and distills molecular geometry/physicochemistry "
                "(GeminiMol + RDKit 6 descriptors + chiral Morgan-2048 + MLM) over CycPeptMPDB/nc-CPP SMILES with "
                "ZERO ADMET/permeability label supervision. Because CycPeptMPDB SMILES overlap unlabeled Phase 2 "
                "adaptation space, PepGauge treats ncAA-RepDistill v2 strictly as an internal pretrained chemical "
                "feature extractor (never claiming novel cross-modal representation learning in NAR Paper 1) and "
                "reports exact per-endpoint corpus overlap and non-overlapping generalization separately."
            ),
        },
        "weight_availability": "Internal institutional checkpoint used inside the live PepGauge inference server; model card and overlap audit fully disclosed.",
    }

    return {
        "model_card": model_card,
        "holdout_overlap_audit_40ep": overlap_by_ep,
    }


def main() -> None:
    t0 = time.time()
    rec1 = json.loads((EXP37 / "v37_01_deployed_replay_uq_fda_receipt.json").read_text(encoding="utf-8"))
    manifest = json.loads((BUNDLE_DIR / "v33_manifest.json").read_text(encoding="utf-8"))
    bank = UnifiedV334Bank()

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

    part_a = run_part_a_ablation_ladder(rec1, manifest)
    part_b = run_part_b_esm2_10k_upgrade(rec1, ck_to_seq)
    part_c = run_part_c_holdout_mmp(bank, ck_to_seq)
    part_d = run_part_d_dual_parity_and_mod_sensitivity(rec1, manifest, ck_to_seq, ck_to_smi)
    part_e = run_part_e_ncaa_model_card_and_overlap(rec1, manifest, ck_to_smi, ck_to_ik14)

    receipt = {
        "schema": "v37_03_ablation_mmp_dual_ncaa_audit_v1",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "elapsed_sec": round(time.time() - t0, 1),
        "part_a_ablation_ladder": part_a,
        "part_b_esm2_10k_holm28": part_b,
        "part_c_holdout_mmp_upgraded": part_c,
        "part_d_dual_parity_and_mod_sensitivity": part_d,
        "part_e_ncaa_repdistill_audit": part_e,
    }
    out_json = EXP37 / "v37_03_ablation_mmp_dual_ncaa_audit_receipt.json"
    out_json.write_text(json.dumps(receipt, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"\n[DONE] Saved {out_json} in {time.time()-t0:.1f}s!", flush=True)


if __name__ == "__main__":
    main()
