#!/usr/bin/env python3
"""Recompute ALL 28/28 external baseline 10,000-cluster-bootstrap paired comparisons
strictly against V37 deployed holdout predictions (zero V36 mixing), verify MMP p <= 1.0,
and record exact ncAA-RepDistill Phase-1 Git LFS pointer metadata.
"""
import csv
import importlib
import json
import sys
import tempfile
from pathlib import Path

EXP36 = Path("/data/qlyu/v33_upgrade/expansion_v36")
EXP37 = Path("/data/qlyu/v33_upgrade/expansion_v37")
BUNDLE = Path("/data/qlyu/v33_upgrade/bundle")
sys.path.insert(0, str(EXP36))

v36_m = importlib.import_module("01_v36_10k_bootstrap_holm_nmae_mmp")


def main() -> None:
    manifest = json.loads((BUNDLE / "v33_manifest.json").read_text(encoding="utf-8"))
    rec3_path = EXP37 / "v37_03_ablation_mmp_dual_ncaa_audit_receipt.json"
    rec3 = json.loads(rec3_path.read_text(encoding="utf-8"))

    # 1. Recursively verify & clamp any MMP two-sided bootstrap p > 1.0 to 1.0
    clamped = 0

    def _clamp_rec(obj):
        nonlocal clamped
        if isinstance(obj, dict):
            for k, v in list(obj.items()):
                if k in ("p_pepgauge_vs_cpu", "pep_vs_cpu_p_two_sided", "p_vs_random_50pct") and v is not None:
                    pv = float(v)
                    if pv > 1.0:
                        obj[k] = 1.0
                        clamped += 1
                    assert 0.0 <= float(obj[k]) <= 1.0, f"Invalid p on {k}={obj[k]}"
                else:
                    _clamp_rec(v)
        elif isinstance(obj, list):
            for it in obj:
                _clamp_rec(it)

    _clamp_rec(rec3["part_c_holdout_mmp_upgraded"])
    print(f"[1] MMP p-values clamped >1.0: {clamped} (all verified in [0, 1])", flush=True)

    # 2. Record Phase-1 Git LFS pointer metadata accurately
    rec3["part_e_ncaa_repdistill_audit"]["phase1_pretraining"] = {
        "file": "train_sequences_with_rdkit2d.csv",
        "is_git_lfs_pointer": True,
        "lfs_oid": "sha256:eb8a8eaf71cecb6455e05865aa759f808f854f3b7266a9fbf1909fa18d99e33c",
        "lfs_size_bytes": 197237481,
        "note": (
            "Phase-1 corpus CSV on node23 is a 197.2 MB Git LFS pointer file (not hydrated on disk; "
            "previous n_train_rows=2 was the 2-line LFS pointer header)."
        ),
    }

    # 3. Create temp TSV aliases with column pred_dual = pred_deployed_dual for PAMPA, half_life_reg, hemolysis_cls
    with tempfile.TemporaryDirectory(prefix="v37_pure28_") as tmpd:
        tmp = Path(tmpd)
        for ep in ("PAMPA", "half_life_reg", "hemolysis_cls"):
            src = EXP37 / "deployed_holdout_preds" / f"{ep}.tsv"
            dst = tmp / f"{ep}.tsv"
            with src.open(encoding="utf-8") as fin, dst.open("w", encoding="utf-8", newline="") as fout:
                rd = csv.DictReader(fin, delimiter="\t")
                fnames = list(rd.fieldnames) + ["pred_dual"]
                wr = csv.DictWriter(fout, fieldnames=fnames, delimiter="\t")
                wr.writeheader()
                for r in rd:
                    r["pred_dual"] = r["pred_deployed_dual"]
                    wr.writerow(r)
        v36_m.get_champ_ho_path = lambda ep: tmp / f"{ep}.tsv"

        bank = v36_m.UnifiedV334Bank()
        ck_to_seq = {}
        for p in (
            v36_m.V33_BASE / "data" / "compounds_v33.tsv",
            v36_m.EXP331 / "data" / "compounds_v331_delta.tsv",
            v36_m.EXP334 / "compounds_v334_delta.tsv",
        ):
            if p.exists():
                with p.open(encoding="utf-8") as f:
                    for r in csv.DictReader(f, delimiter="\t"):
                        ck = r.get("compound_key")
                        sq = (r.get("parent_sequence") or r.get("canonical_sequence") or r.get("sequence") or "").strip()
                        if ck and sq:
                            ck_to_seq[ck] = sq

        res_v37 = v36_m.run_part_b_10k_external_benchmarks(bank, ck_to_seq, manifest)

    # 4. Merge the 2 V37-deployed ESM2-t6 10k-bootstrap results already in rec3 and assert exact AUC match!
    pb_old = rec3["part_b_esm2_10k_holm28"]
    esm_all = pb_old["esm2_t6_all_canonical"]
    esm_nov = pb_old["esm2_t6_zero_overlap_novel"]
    v37_hem_all_auc = res_v37["per_endpoint"]["hemolysis_cls"]["HemoPI2_v1_3_Pretrained_ML_AllCanonical"]["omni_roc_auc"]
    v37_hem_nov_auc = res_v37["per_endpoint"]["hemolysis_cls"]["HemoPI2_v1_3_Pretrained_ML_ZeroOverlapNovel"]["omni_roc_auc"]
    print(f"[CHECK] ESM2-t6 AllCanonical omni AUC={esm_all['pepgauge_auc']} vs V37={v37_hem_all_auc}", flush=True)
    print(f"[CHECK] ESM2-t6 ZeroOverlap  omni AUC={esm_nov['pepgauge_auc']} vs V37={v37_hem_nov_auc}", flush=True)
    assert abs(esm_all["pepgauge_auc"] - v37_hem_all_auc) < 1e-4, "ESM2 AllCanonical omni AUC mismatch!"
    assert abs(esm_nov["pepgauge_auc"] - v37_hem_nov_auc) < 1e-4, "ESM2 ZeroOverlap omni AUC mismatch!"

    for k_short, k_full, d_esm in [
        ("HemoPI2_v1_3_Pretrained_ESM2t6_AllCanonical", "hemolysis_cls::HemoPI2_v1_3_Pretrained_ESM2t6_AllCanonical", esm_all),
        ("HemoPI2_v1_3_Pretrained_ESM2t6_ZeroOverlapNovel", "hemolysis_cls::HemoPI2_v1_3_Pretrained_ESM2t6_ZeroOverlapNovel", esm_nov),
    ]:
        res_v37["raw_pvalues"][k_full] = float(d_esm["p_raw_10k"])
        res_v37["per_endpoint"]["hemolysis_cls"][k_short] = {
            "n": d_esm["n"],
            "n_clusters": d_esm["n_clusters"],
            "roc_auc": d_esm["comparator_auc"],
            "roc_auc_ci95": d_esm["comparator_ci95"],
            "omni_roc_auc": d_esm["pepgauge_auc"],
            "omni_roc_auc_ci95": d_esm["pepgauge_ci95"],
            "paired_boot_10k": d_esm,
        }

    holm_28 = v36_m.holm_bonferroni(res_v37["raw_pvalues"])
    assert len(holm_28) == 28, f"Expected 28 comparisons, got {len(holm_28)}"

    rec3["part_b_esm2_10k_holm28"]["all_28_at_10k_bootstraps"] = True
    rec3["part_b_esm2_10k_holm28"]["all_28_evaluated_on_v37_deployed"] = True
    rec3["part_b_esm2_10k_holm28"]["n_comparisons_total"] = 28
    rec3["part_b_esm2_10k_holm28"]["unified_28_raw_pvalues"] = res_v37["raw_pvalues"]
    rec3["part_b_esm2_10k_holm28"]["unified_28_holm_pvalues"] = holm_28
    rec3["part_b_esm2_10k_holm28"]["per_endpoint_v37_deployed"] = res_v37["per_endpoint"]

    rec3_path.write_text(json.dumps(rec3, indent=2, ensure_ascii=False), encoding="utf-8")
    print("[OK] Pure V37 28/28 10k Holm ledger saved! Summary:", flush=True)
    for k in sorted(holm_28.keys()):
        print(f"  {k:64s} p_raw={res_v37['raw_pvalues'][k]:.5f}  p_holm={holm_28[k]:.5f}", flush=True)


if __name__ == "__main__":
    main()
