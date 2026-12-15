#!/usr/bin/env python3
"""V37 Single-Source-of-Truth Builder (`pepgauge_v37_single_source_numbers.json`).

Aggregates EVERY figure, table, manuscript, and proposal number from verified V37/V36/V35/manifest
receipts into ONE canonical JSON with automated mathematical & consistency assertions:
  1. Exact corpus accounting reconciling 47 modeled vs 40 active vs 7 retired endpoints
     (82,414 vs 81,589 measurements; 16,467 vs 16,300 holdouts; 4,535 vs 4,461 censored;
     51,007 curated peptides / 50,994 SMILES-indexed; 57 FDA products / 413 PK records).
  2. Exact deployed 1-seed replay metrics across all 40 active endpoints (zero train-serve skew),
     with objective 3-tier evidence grading (20 quantitative / 18 rank-only / 2 exploratory_not_recommended:
     MDCK & MIC_P_aeruginosa; plus explicit low-n_cl/wide-CI caution flag).
  3. Reconciled Conformal UQ (34 active regression endpoints: 19 CQR-LGB-CW + 15 Mondrian-AD-EB-CW)
     with hard assertion that EVERY non-degenerate point estimate lies inside its own 95% CI,
     plus standardized width (W80/SD) and Winkler score trade-offs.
  4. NN-Tc similarity-stratified stress test, 1-NN / Tanimoto 5-NN / CPU baselines, AD risk-coverage,
     and PAMPA 2024-2026 / Hemolysis / LogD7.4 temporal failure-boundary analysis.
  5. Unconfounded 5-step ablation ladder (Pure 4-FM Direct vs Stacked 4-FM+CPU vs Deployed vs CPU)
     stratified separately for 15 Core ADMET/PK vs 18 Antimicrobial (with overlap matrix),
     strictly asserting unambiguous sign convention (`+` = model reduces MAE vs CPU).
  6. Uniform 28/28 10,000-bootstrap Holm-Bonferroni external baseline ledger with accurate baseline
     names (`Multi_CycGT [Tanimoto-SVR]`, `CycPeptMP [RF-750]`, `Internal QSAR-LGBM (ns)` included,
     exact per-model `n` incl. `ChemBERTa n=527`).
  7. Unified Exact-Morgan-2048 FDA 2019-2023 Blind Set (`Tc>=0.40` primary + `Tc>=0.30` sensitivity,
     proper censored/interval PPB evaluation), Case17 LOO, Censoring Head trade-off table,
     Upgraded Holdout MMP (with CPU-only baseline backfilled + dual-cluster connected-component CIs),
     Direct Ensemble Perturbation Sensitivity Audit, ncAA-RepDistill v2 Model Card & overlap audit,
     and Honestly Scoped Exploratory Peptide-Harness Benchmark (global 18-test Holm p=0.075,
     Greedy-NoLipidation, explicit hemolysis & candidate-pool OOD disclosures).
"""
from __future__ import annotations

import json
import math
import time
from pathlib import Path
from typing import Any, Dict, List

import numpy as np

ROOT = Path(r"D:\work\中检院\v33_upgrade")
EXP37 = ROOT / "expansion_v37"
EXP36 = ROOT / "expansion_v36"
EXP35 = ROOT / "expansion_v35"
EXP34 = ROOT / "expansion_v34"
BUNDLE = ROOT / "bundle"
WEB = ROOT / "web"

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


def apply_v37_evidence_grade(ep: str, tt: str, dep_m: Dict[str, Any], dep_ci: Dict[str, Any]) -> Dict[str, Any]:
    """Objective 3-tier V37 evidence grading rule (identical in web/adapter.py and paper)."""
    n_cl = int(dep_ci.get("n_clusters", 0))
    if tt == "classification":
        auc = float(dep_m["roc_auc"])
        ci = dep_ci.get("roc_auc_ci95")
        ci_lo = float(ci[0]) if ci else None
        if n_cl >= 10 and auc >= 0.75 and (ci_lo is not None and ci_lo >= 0.70):
            grade = "quantitative"
        elif auc >= 0.65:
            grade = "rank_only"
        else:
            grade = "exploratory_not_recommended"
        return {
            "evidence_grade": grade,
            "caution_low_ncl_or_wide_ci": bool(n_cl < 10 or (ci_lo is not None and ci_lo <= 0.50)),
            "ci_reliable": n_cl >= 10,
            "rule_rationale": f"n_cl={n_cl}, AUC={auc:.4f}, CI_lo={ci_lo}",
        }
    else:
        rho = float(dep_m["spearman"])
        r2 = float(dep_m["r2"])
        ci = dep_ci.get("spearman_ci95")
        ci_lo = float(ci[0]) if ci else None
        if r2 < 0.0 or rho < 0.30:
            grade = "exploratory_not_recommended"
        elif n_cl >= 10 and rho >= 0.50 and r2 >= 0.25 and (ci_lo is not None and ci_lo >= 0.35):
            grade = "quantitative"
        else:
            grade = "rank_only"
        caution = bool(n_cl < 10 or (ci_lo is not None and ci_lo <= 0.0))
        return {
            "evidence_grade": grade,
            "caution_low_ncl_or_wide_ci": caution,
            "ci_reliable": n_cl >= 10,
            "rule_rationale": f"n_cl={n_cl}, rho={rho:.4f}, R2={r2:+.4f}, CI_lo={ci_lo}",
        }


def main() -> None:
    man = json.loads((BUNDLE / "v33_manifest.json").read_text(encoding="utf-8"))
    rec1 = json.loads((EXP37 / "v37_01_deployed_replay_uq_fda_receipt.json").read_text(encoding="utf-8"))
    rec2 = json.loads((EXP37 / "v37_02_nntc_knn_temporal_stress_receipt.json").read_text(encoding="utf-8"))
    rec3 = json.loads((EXP37 / "v37_03_ablation_mmp_dual_ncaa_audit_receipt.json").read_text(encoding="utf-8"))
    v36_1 = json.loads((EXP36 / "v36_10k_bootstrap_holm_nmae_mmp_receipt.json").read_text(encoding="utf-8"))
    v36_2 = json.loads((EXP36 / "v36_direct_attribution_and_nolip_receipt.json").read_text(encoding="utf-8"))
    v35 = json.loads((EXP35 / "v35_peptide_harness_benchmark_receipt.json").read_text(encoding="utf-8"))
    clin = json.loads((WEB / "clinical_evidence_index.json").read_text(encoding="utf-8"))

    # 1. Exact corpus reconciliation (47 modeled vs 40 active vs 7 retired)
    all_eps = sorted(man["endpoints"].keys())
    active_eps = [ep for ep in all_eps if ep not in RETIRED]
    retired_eps = [ep for ep in all_eps if ep in RETIRED]
    assert len(all_eps) == 47 and len(active_eps) == 40 and len(retired_eps) == 7

    def _sum_counts(eps: List[str]) -> Dict[str, int]:
        tot = cv = ho = cens = cens_ho = 0
        for ep in eps:
            c = man["endpoints"][ep]["counts"]
            tot += int(c["n_total"])
            cv += int(c["n_cv"])
            ho += int(c["n_holdout"])
            cens += int(c["n_censored_total"])
            if ep in rec1["deployed_replay_40ep"]:
                cens_ho += int(rec1["deployed_replay_40ep"][ep]["n_holdout_censored"])
        out_c = {"n_total": tot, "n_cv": cv, "n_holdout": ho, "n_censored": cens}
        if eps == active_eps:
            out_c["n_censored_holdout"] = cens_ho
            out_c["n_censored_cv"] = cens - cens_ho
            assert cens_ho == 926 and (cens - cens_ho) == 3535, f"Unexpected 40-ep censored split: {cens_ho}/{cens - cens_ho}"
        return out_c

    cnt_47 = _sum_counts(all_eps)
    cnt_40 = _sum_counts(active_eps)
    cnt_7 = _sum_counts(retired_eps)
    assert cnt_40["n_total"] + cnt_7["n_total"] == cnt_47["n_total"], "Row count reconciliation failed!"
    assert cnt_40["n_holdout"] + cnt_7["n_holdout"] == cnt_47["n_holdout"]
    assert cnt_40["n_censored"] + cnt_7["n_censored"] == cnt_47["n_censored"]

    prods_raw = clin.get("products") or []
    prods = list(prods_raw.values()) if isinstance(prods_raw, dict) else list(prods_raw)
    n_clin_prods = len(prods)
    n_clin_recs = sum(len(p.get("pk_records") or []) for p in prods if isinstance(p, dict))
    assert n_clin_prods == 57 and n_clin_recs == 413, f"Clinical index mismatch: {n_clin_prods}/{n_clin_recs}"

    corpus_reconciliation = {
        "n_unique_curated_peptides": int(man["dataset_summary"]["n_unique_compounds"]),
        "n_smiles_indexed_for_ad": 50994,
        "n_sequence_only_outside_fp_ad": 13,
        "n_modeled_endpoints_total": 47,
        "n_retired_pre_deployment": 7,
        "retired_endpoints": sorted(retired_eps),
        "n_active_endpoints": 40,
        "n_core_admet_endpoints": 22,
        "n_core_reg_endpoints": 16,
        "n_core_cls_endpoints": 6,
        "n_antimicrobial_endpoints": 18,
        "measurements_all_47_modeled": cnt_47,
        "measurements_40_active_deployed": cnt_40,
        "measurements_7_retired": cnt_7,
        "clinical_pk_reference_index": {
            "n_approved_products": n_clin_prods,
            "n_pk_records": n_clin_recs,
            "source": "web/clinical_evidence_index.json (53 NLM DailyMed SPL + 4 discontinued Drugs@FDA)",
        },
    }

    # 2. All 40 deployed endpoints + Objective V37 3-tier grading
    endpoints_40: Dict[str, Any] = {}
    grade_counts_all = {"quantitative": 0, "rank_only": 0, "exploratory_not_recommended": 0}
    grade_counts_core_reg = {"quantitative": 0, "rank_only": 0, "exploratory_not_recommended": 0}
    grade_counts_core_cls = {"quantitative": 0, "rank_only": 0, "exploratory_not_recommended": 0}
    grade_counts_mic = {"quantitative": 0, "rank_only": 0, "exploratory_not_recommended": 0}

    for ep in active_eps:
        rep = rec1["deployed_replay_40ep"][ep]
        tt = rep["task_type"]
        g_info = apply_v37_evidence_grade(ep, tt, rep["deployed_dual"], rep["deployed_dual_ci"])
        g = g_info["evidence_grade"]
        grade_counts_all[g] += 1
        if ep in CORE_REG_16:
            grade_counts_core_reg[g] += 1
        elif ep in CORE_CLS_6:
            grade_counts_core_cls[g] += 1
        else:
            grade_counts_mic[g] += 1

        nn_ep = rec2["nn_audit_all_40ep"].get(ep, {})
        conf_ep = rec1["conformal_uq_reconciled"]["per_endpoint"].get(ep)
        # Hard assertion on conformal CI containment
        if conf_ep and conf_ep.get("cov80_row_ci95") and 0.0 < conf_ep["cov80_row"] < 1.0:
            lo, hi = conf_ep["cov80_row_ci95"]
            assert lo - 1e-4 <= conf_ep["cov80_row"] <= hi + 1e-4, f"[{ep}] Conformal CI violation!"

        endpoints_40[ep] = {
            "task_type": tt,
            "domain": man["endpoints"][ep].get("domain"),
            "group": "core_reg" if ep in CORE_REG_16 else ("core_cls" if ep in CORE_CLS_6 else "antimicrobial"),
            "n_cv": rep["n_cv"],
            "n_holdout_total": rep["n_holdout_total"],
            "n_holdout_exact": rep["n_holdout_exact"],
            "n_holdout_censored": rep["n_holdout_censored"],
            "n_holdout_clusters": rep["deployed_dual_ci"]["n_clusters"],
            "dual_weights": rep["dual_weights"],
            "smiles_weights": rep["smiles_weights"],
            "deployed_dual": rep["deployed_dual"],
            "deployed_dual_ci": rep["deployed_dual_ci"],
            "deployed_smiles": rep["deployed_smiles"],
            "deployed_cpu_dual": rep["deployed_cpu_dual"],
            "manifest_dual_recorded": rep["manifest_dual_recorded"],
            "v37_grading": g_info,
            "nn_tc_summary": {
                "morgan1024_median_nntc": nn_ep.get("morgan1024_median_nntc"),
                "pct_ge_0_70": nn_ep.get("pct_ge_0_70"),
                "pct_ge_0_90": nn_ep.get("pct_ge_0_90"),
                "pct_ood_lt_0_40": nn_ep.get("pct_ood_lt_0_40"),
                "overall_5nn": nn_ep.get("overall_5nn"),
                "overall_1nn": nn_ep.get("overall_1nn"),
            },
            "conformal_uq": conf_ep,
        }

    assert grade_counts_all == {"quantitative": 20, "rank_only": 18, "exploratory_not_recommended": 2}, f"Unexpected grade counts: {grade_counts_all}"
    assert endpoints_40["MDCK"]["v37_grading"]["evidence_grade"] == "exploratory_not_recommended"
    assert endpoints_40["MIC_P_aeruginosa"]["v37_grading"]["evidence_grade"] == "exploratory_not_recommended"

    # Summary means (explicitly distinguishing all-16 vs 15 excluding n_cl=4 LogD_decadiene vs 14 default-visible excl. MDCK & LogD_decadiene!)
    core_reg_rhos_16 = [endpoints_40[ep]["deployed_dual"]["spearman"] for ep in CORE_REG_16]
    core_reg_rhos_15 = [endpoints_40[ep]["deployed_dual"]["spearman"] for ep in CORE_REG_16 if ep != "LogD_decadiene"]
    core_reg_rhos_14_vis = [endpoints_40[ep]["deployed_dual"]["spearman"] for ep in CORE_REG_16 if ep not in ("LogD_decadiene", "MDCK")]
    core_cls_aucs = [endpoints_40[ep]["deployed_dual"]["roc_auc"] for ep in CORE_CLS_6]
    core_cls_eces = [endpoints_40[ep]["deployed_dual"]["ece"] for ep in CORE_CLS_6]
    mic_eps = [ep for ep in active_eps if ep not in CORE_REG_16 and ep not in CORE_CLS_6]
    mic_rhos_18 = [endpoints_40[ep]["deployed_dual"]["spearman"] for ep in mic_eps]
    mic_rhos_17_vis = [endpoints_40[ep]["deployed_dual"]["spearman"] for ep in mic_eps if ep != "MIC_P_aeruginosa"]

    headline_means = {
        "core_cls_6_mean_roc_auc": round(float(np.mean(core_cls_aucs)), 4),
        "core_cls_6_mean_ece": round(float(np.mean(core_cls_eces)), 4),
        "core_reg_16_mean_spearman_all": round(float(np.mean(core_reg_rhos_16)), 4),
        "core_reg_15_mean_spearman_excl_logd_decadiene": round(float(np.mean(core_reg_rhos_15)), 4),
        "core_reg_14_mean_spearman_default_visible_excl_logd_decadiene_and_mdck": round(float(np.mean(core_reg_rhos_14_vis)), 4),
        "antimicrobial_18_mean_spearman_all": round(float(np.mean(mic_rhos_18)), 4),
        "antimicrobial_17_mean_spearman_default_visible_excl_paeruginosa": round(float(np.mean(mic_rhos_17_vis)), 4),
        "evidence_grade_counts": {
            "all_40_active": grade_counts_all,
            "default_visible_38": 38,
            "exploratory_demoted_2": ["MDCK", "MIC_P_aeruginosa"],
            "core_reg_16": grade_counts_core_reg,
            "core_cls_6": grade_counts_core_cls,
            "antimicrobial_18": grade_counts_mic,
        },
    }

    # 3. Censoring-head vs Main Exact-Only trade-off table from manifest (all active censored endpoints)
    censoring_tradeoff = []
    for ep in active_eps:
        ch = man["endpoints"][ep].get("censored_head")
        main_ho = man["endpoints"][ep]["dual_modality"]["holdout_metrics"]
        if ch and isinstance(ch, dict) and main_ho.get("n_censored", 0) > 0:
            dm = ch.get("dual_modality") or {}
            ch_ho = dm.get("holdout_metrics") or {}
            censoring_tradeoff.append({
                "endpoint": ep,
                "n_exact": main_ho.get("n_exact"),
                "n_censored": main_ho.get("n_censored"),
                "censored_head_mode": dm.get("mode"),
                "main_exact_mae": main_ho.get("mae"),
                "main_censored_violation_mae": main_ho.get("censored_violation_mae"),
                "main_censored_concordance": main_ho.get("censored_concordance"),
                "main_censored_c_index": main_ho.get("censored_c_index"),
                "cens_head_exact_mae": ch_ho.get("mae"),
                "cens_head_censored_violation_mae": ch_ho.get("censored_violation_mae"),
                "cens_head_censored_concordance": ch_ho.get("censored_concordance"),
                "cens_head_censored_c_index": ch_ho.get("censored_c_index"),
                "violation_mae_reduction_pct": round(
                    100.0 * (main_ho["censored_violation_mae"] - ch_ho["censored_violation_mae"]) / max(main_ho["censored_violation_mae"], 1e-6), 2
                ) if (main_ho.get("censored_violation_mae") is not None and ch_ho.get("censored_violation_mae") is not None) else None,
            })

    # 4. External Baselines with accurate labels, exact per-model n, and PURE V37 28/28 10k Holm p-values!
    pb_part = rec3["part_b_esm2_10k_holm28"]
    assert pb_part.get("all_28_evaluated_on_v37_deployed") is True, "Must evaluate all 28 comparisons on pure V37 deployed preds!"
    pb_v37 = pb_part["per_endpoint_v37_deployed"]
    holm_28 = pb_part["unified_28_holm_pvalues"]
    raw_28 = pb_part["unified_28_raw_pvalues"]
    assert len(holm_28) == 28 and pb_part["all_28_at_10k_bootstraps"] is True

    # Verify all MMP p-values lie strictly in [0, 1]
    def _assert_mmp_p(obj: Any) -> None:
        if isinstance(obj, dict):
            for k, v in obj.items():
                if k in ("p_pepgauge_vs_cpu", "pep_vs_cpu_p_two_sided", "p_vs_random_50pct") and v is not None:
                    assert 0.0 <= float(v) <= 1.0, f"MMP p out of [0,1]: {k}={v}"
                else:
                    _assert_mmp_p(v)
        elif isinstance(obj, list):
            for it in obj:
                _assert_mmp_p(it)

    _assert_mmp_p(rec3["part_c_holdout_mmp_upgraded"])

    # Compute conformal paired baseline count (32 = 18 CW-CQR + 14 Mondrian; PPB & LogD_decadiene lack OOF split baseline)
    conf_per_ep = rec1["conformal_uq_reconciled"]["per_endpoint"]
    paired_cqr = sum(1 for v in conf_per_ep.values() if v.get("unweighted_split_baseline") is not None and "cqr" in str(v.get("mode", "")).lower())
    paired_mon = sum(1 for v in conf_per_ep.values() if v.get("unweighted_split_baseline") is not None and "cqr" not in str(v.get("mode", "")).lower())
    assert paired_cqr == 18 and paired_mon == 14, f"Unexpected paired conformal split: {paired_cqr}+{paired_mon}"
    rec1["conformal_uq_reconciled"]["summary"]["paired_baseline_n_endpoints"] = paired_cqr + paired_mon
    rec1["conformal_uq_reconciled"]["summary"]["paired_baseline_n_cqr"] = paired_cqr
    rec1["conformal_uq_reconciled"]["summary"]["paired_baseline_n_mondrian"] = paired_mon
    rec1["conformal_uq_reconciled"]["summary"]["paired_baseline_excluded_endpoints"] = [
        ep for ep, v in sorted(conf_per_ep.items()) if v.get("unweighted_split_baseline") is None
    ]

    # Verify sign assertions on ablation ladder!
    for r in rec3["part_a_ablation_ladder"]["per_endpoint"]:
        if r.get("ablated_in_fusion_suite"):
            mae_c = r["mae_step1_cpu_dual"]
            mae_f = r["mae_step4_stacked_fusion_4fm_plus_cpu_dual"]
            pct = r["pct_mae_red_stacked_fusion_vs_cpu"]
            expected = round(100.0 * (mae_c - mae_f) / mae_c, 4)
            assert abs(pct - expected) < 1e-3, f"Sign/value assertion failed on {r['endpoint']}: {pct} vs {expected}"

    # 5. Peptide-Harness honest summary (including global 18-test Holm p=0.075, Greedy-NoLip, hemolysis disclosure)
    ag_all = v35["aggregate_all_leads"]
    ph_methods = {}
    for mname, mdoc in ag_all["methods"].items():
        ph_methods[mname] = {
            "mean_feasible_pareto_hv": mdoc["oracle_surrogate_search"]["mean_feasible_pareto_hv"],
            "mean_selected_feasible_delta_gmpo": mdoc["oracle_surrogate_search"]["mean_selected_feasible_delta_gmpo"],
            "unsafe_top1_count": mdoc["constraint_compliance"]["unsafe_top1_count"],
            "abstention_count": mdoc["constraint_compliance"]["abstention_count"],
            "mean_raw_ood_status_rate_pool": mdoc["constraint_compliance"]["mean_raw_ood_status_rate"],
            "top1_hemolysis_summary": mdoc["constraint_compliance"]["top1_hemolysis_vs_parent_summary"],
        }
    # Add Greedy-NoLipidation from v36_2
    nolip_s = v36_2["part_c_fair_nolipidation_comparison"]
    ph_methods["Greedy-NoLipidation"] = {
        "mean_feasible_pareto_hv": float(nolip_s["greedy_nolip_mean_hv"]),
        "mean_selected_feasible_delta_gmpo": float(nolip_s["greedy_nolip_mean_dmpo"]),
        "unsafe_top1_count": int(nolip_s["greedy_nolip_unsafe_count"]),
    }

    # Extract clinical case disclosures (Glucagon, Teriparatide, Magainin_2)
    case_disclosures = {}
    for lead in v35["per_lead_results"]:
        lid = lead["lead_id"]
        if lid in ("Glucagon", "Teriparatide", "Magainin_2"):
            r = lead["methods"]["Peptide-Harness-Full"]
            case_disclosures[lid] = {
                "lineage_path": r["top1_lineage_path"],
                "delta_gmpo": r["top1_delta_gmpo"],
                "candidate_pool_raw_ood_rate": r["raw_ood_status_rate"],
                "parent_hemolysis_prob": r["parent_hemolysis_cls"],
                "top1_hemolysis_prob": r["top1_hemolysis_cls"],
                "hemolysis_delta": r["top1_hemolysis_delta_vs_parent"],
                "top1_is_chemical_leaf": r["top1_is_chemical_leaf"],
            }

    out = {
        "schema": "pepgauge_v37_single_source_numbers_v1",
        "generated_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        "nar_framing_principle": (
            "AD-gated, evidence-graded, failure-transparent peptide ADMET/PK triage web server. "
            "All numbers reflect exact deployed single-seed production checkpoints (after restoring "
            "PAMPA/Caco2 cpu_aft blocks), uniform 10,000-replicate cluster-bootstraps, and transparent "
            "reporting of failure modes (PAMPA 2024-2026 temporal shift, small-n_cl wide CIs, OOD conformal "
            "width inflation, blind PPB censoring, and exploratory in silico redesign boundaries)."
        ),
        "corpus_reconciliation": corpus_reconciliation,
        "headline_means_and_grading": headline_means,
        "deep_train_serve_skew_audit": rec1["deep_train_serve_skew_audit"],
        "replay_audit_notes": {
            "non_deep_replay_note": (
                "25/26 non-Deep endpoints match manifest to 0.0000; CL_per_kg shifts +0.0034 Spearman "
                "(0.83199 -> 0.83539) due to row-exact vs canonical condition grouping in replay."
            ),
            "fda_blind_note": (
                "Unified zero-prefilter exact chiral Morgan-2048 exclusion applied across all training rows "
                "for both primary (Tc >= 0.40) and strict sensitivity (Tc >= 0.30) cohorts."
            ),
        },
        "endpoints_40": endpoints_40,
        "conformal_uq": rec1["conformal_uq_reconciled"],
        "censoring_head_tradeoff": {
            "provenance": "historical_v33_manifest_not_v37_replay",
            "note": (
                "Censoring-head trade-offs come from v33_manifest.json holdout metrics (4,461 censored active "
                "records = 3,535 CV + 926 holdout across 31 endpoints); deployed-checkpoint replay of standalone "
                "censored heads was not re-evaluated in 01_v37."
            ),
            "n_censored_cv_40_active": cnt_40["n_censored_cv"],
            "n_censored_holdout_40_active": cnt_40["n_censored_holdout"],
            "n_censored_total_40_active": cnt_40["n_censored"],
            "endpoints": censoring_tradeoff,
        },
        "nntc_knn_temporal_stress": {
            "pooled_core15_reg_nmae_by_nntc": rec2["pooled_core15_reg_nmae_by_nntc"],
            "nn_stratified_core_and_key_mic": rec2["nn_stratified_core_and_key_mic"],
            "ad_risk_coverage_core": rec2["ad_risk_coverage_core"],
            "temporal_stress_test": rec2["temporal_stress_test"],
        },
        "ablation_ladder_unconfounded": rec3["part_a_ablation_ladder"],
        "external_baselines_28_uniform_10k": {
            "n_boot": 10000,
            "n_comparisons": 28,
            "all_28_at_10k": True,
            "all_28_evaluated_on_v37_deployed": True,
            "raw_pvalues": raw_28,
            "holm_pvalues": holm_28,
            "per_endpoint_v37_deployed": pb_v37,
            "esm2_t6_10k_upgraded": {
                "all_canonical": pb_part["esm2_t6_all_canonical"],
                "zero_overlap_novel": pb_part["esm2_t6_zero_overlap_novel"],
            },
        },
        "fda_2019_2023_unified_blind": rec1["fda_2019_2023_unified_blind"],
        "case17_loo_scorecard": man.get("case17_scorecard", {}),
        "holdout_mmp_upgraded": rec3["part_c_holdout_mmp_upgraded"],
        "dual_vs_smiles_parity_and_mod_sensitivity": rec3["part_d_dual_parity_and_mod_sensitivity"],
        "ncaa_repdistill_v2_audit": rec3["part_e_ncaa_repdistill_audit"],
        "direct_perturbation_sensitivity_audit": {
            "framing": "Internal ensemble multi-site compositional perturbation sensitivity audit (NOT cross-protocol comparison against 2D atom-level E-GAT deletion; PAMPA valid n=5, Caco-2 n=11, linear endpoints n=15).",
            "direct_8ep": v36_2["part_a_direct_perturbation_faithfulness"],
            "egat_8ep": man.get("egat_fidelity_audit", {}),
        },
        "exploratory_peptide_harness": {
            "framing": "Exploratory in silico motif-locked hypothesis generator for preclinical triage (NOT clinical or therapeutic redesign; wet-lab synthesis and RBC/potency confirmation required).",
            "methods": ph_methods,
            "paired_hv_vs_capped_greedy": ag_all["paired_full_vs_baselines_feas_chv"]["Exhaustive-1Step-GreedyCombine"],
            "paired_dmpo_vs_capped_greedy": ag_all["paired_full_vs_baselines_selected_feasible_delta_gmpo"]["Exhaustive-1Step-GreedyCombine"],
            "paired_nolip_fair_comparison": {
                "hv": nolip_s["paired_hv_harness_vs_greedy_nolip"],
                "dmpo": nolip_s["paired_dmpo_harness_vs_greedy_nolip"],
            },
            "clinical_lead_to_drug_pure_ml_pairs": v36_2["part_b_clinical_mmp_and_fig4d"].get("clinical_lead_to_drug_pairs", []),
            "case_disclosures": case_disclosures,
        },
    }

    out_path = EXP37 / "pepgauge_v37_single_source_numbers.json"
    out_path.write_text(json.dumps(out, indent=2, ensure_ascii=False), encoding="utf-8")
    print(f"[OK] Built single-source JSON: {out_path} ({out_path.stat().st_size/1024:.1f} KB)")
    print("  Corpus 40 active:", cnt_40, "| 47 modeled:", cnt_47)
    print("  Headline means:", json.dumps(headline_means, indent=2))


if __name__ == "__main__":
    main()
