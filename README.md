# PepGauge

**An applicability-domain-gated, evidence-graded web server for ADMET profiling and selectivity screening of linear, cyclic, and chemically modified peptides.**

- **Live Web Server (Free, No Login, HTTPS):** <https://lmmd.ecust.edu.cn/peptide-omnipanel/>
- **Interactive OpenAPI Documentation:** <https://lmmd.ecust.edu.cn/peptide-omnipanel/docs>
- **Host Laboratory:** Laboratory of Molecular Modeling and Design (LMMD), School of Pharmacy, East China University of Science and Technology (ECUST), Shanghai, China
- **Source Code License:** MIT (`LICENSE`)
- **Model Weights & Hosted Web Service:** Free without registration for academic and non-commercial preclinical research (`internal_research_only`; not for clinical diagnosis or patient management; see `DATA_LICENSES.md` and `NOTICE`)

---

## Overview

Therapeutic peptides—including macrocycles, N-methylated backbones, disulfide-bridged scaffolds, non-canonical amino acids (ncAAs), and fatty-acylated analogues—span beyond-Rule-of-Five (bRo5) chemical space poorly served by small-molecule ADMET platforms. **PepGauge** delivers an applicability-domain-gated, evidence-graded, failure-transparent CPU-only web server uniting core ADMET profiling, optional antimicrobial selectivity screening, adaptive conformal uncertainty quantification, perturbation sensitivity mapping, regulatory clinical pharmacokinetic (PK) context, and exploratory motif-locked analog triage:

| Capability | Summary |
| :--- | :--- |
| **Unified Peptide Corpus** | **51,007** unique curated peptides (**50,994** SMILES-indexed for AD lookup; 13 sequence-only), **81,589** active experimental measurements (**65,289** cluster-CV + **16,300** cluster-isolated holdout), and **4,461** censored assay-limit records (**3,535** CV + **926** holdout) across **40 active endpoints** |
| **40 Active Endpoints** | **22 core ADMET, PK & safety tasks** (17 intrinsic properties: 6 permeability, 3 physicochemical incl. macrocycle chameleonicity ΔLogD, 5 PK incl. half-life, PPB, CL/kg, Vd/kg, F, and 3 safety families) + **optional 18-assay antimicrobial/antifungal selectivity module** (11 antibacterial MICs, 2 antifungal MICs, 5 bactericidal MBC/LC). Seven sparse or dose-confounded endpoints (`Vd_absolute`, `CL_absolute`, `Cmax`, `MBEC_biofilm`, `MFC_C_albicans`, `MBIC_biofilm`, `MBC_E_faecalis`; 825 rows) were retired prior to deployment. |
| **Flexible Peptide Inputs** | Accepts canonical 20-amino-acid sequences (2–1,022 residues), covalent SMILES (cyclic, D-amino acids, N-methylated, disulfides, lipidated, ncAAs), or approved peptide names |
| **Multimodal Super-Ensemble** | Nested 5-fold cluster-out-of-fold stacking combining four frozen pretrained encoders (`ESM-C`, `PeptideCLM`, `ChemBERTa-MTR`, internal SMILES-distilled `ncAA-RepDistill`) with explicit modification descriptors and chiral 2D fingerprints, plus censoring-aware heads across 31 active regression endpoints |
| **Objective 3-Tier Grading, AD & UQ** | Objective deployed-checkpoint grading: **20 quantitative**, **18 rank-only** (`R² ≥ 0`, `ρ ≥ 0.30`), and **2 exploratory/not recommended** (`MDCK`, `MIC_P_aeruginosa`, visually muted with explicit caution warnings and blocked from optimization). Real-time chiral Morgan Tanimoto AD over 50,994 references (fail-closed Tier C pointer-redacted top-3 nearest analogs) + AD-stratified adaptive conformal 80%/90% intervals (19 CW-CQR + 15 Mondrian AD-EB; 34-endpoint macro mean **83.8% / 92.4%**) |
| **Perturbation Sensitivity Audit** | Internal direct ensemble multi-site perturbation sensitivity mapping across all 40 active endpoints (7/8 audited endpoints CI > 1.0× matched random baseline), alongside separate 2D E-GAT atom-deletion diagnostics |
| **FDA Clinical PK Archive** | **57** deduplicated US FDA/DailyMed-indexed approved peptide products (**413** factual clinical PK records: **399** linked to exact NLM DailyMed SPL `setid` entries + **14** linked to Drugs@FDA reviews for 4 discontinued products), providing route-stratified clinical reference context |
| **Exploratory Motif-Locked Triage** | Built-in **Peptide-Harness** and **PeptideOpt** exploratory in silico triage studios with core/disulfide locking, safety/AD gating, and multi-parameter ranking (wet-lab confirmation required) |
| **Programmatic Access & Batch** | **25** REST API endpoints (`/api/v1/*`), interactive Swagger/ReDoc docs, synchronous/asynchronous batch uploads (≤500 peptides via CSV/TSV/FASTA), and batch MPO screening (≤100 peptides) |

---

## Validation Summary (Single-Source V37 Deployed Checkpoints)

All numbers below are strictly generated from exact deployed single-seed production checkpoints and reconciled in [`v33_upgrade/expansion_v37/pepgauge_v37_single_source_numbers.json`](v33_upgrade/expansion_v37/pepgauge_v37_single_source_numbers.json):

- **Exact Deployed Checkpoint Holdout (`16,300` rows across 40 active endpoints):** Mean **ROC-AUC = 0.888** (ECE `0.038`) across 6 core classifiers; mean **Spearman ρ = 0.653** across 15 core ADMET/PK/safety regressors (excluding `n_cl = 4` `LogD_decadiene`; `ρ = 0.675` across the 14 non-demoted core regressors); mean **Spearman ρ = 0.549** across 17 non-demoted antimicrobial selectivity assays (`0.526` across all 18).
- **Unconfounded Multimodal Ablation & kNN Stress Test:** Deployed multimodal ensembles outperform descriptor-only CPU QSAR on **27/33** ablated regression tasks (median `+3.66%` MAE reduction, Wilcoxon `P = 1.0e-4`; **11/15** core ADMET, `+5.06%`, `P = 0.013`; **16/18** antimicrobial, `P = 1.0e-3`). Across all **5/5** nearest-neighbor chemical-similarity (`NN-Tc`) bins on Core-15, deployed PepGauge outperforms CPU QSAR, Tanimoto 5-NN, and 1-NN (`-25.3%` NMAE vs. 5-NN even at `Tc ≥ 0.85`).
- **Same-Split External & Strong Internal Baselines (Uniform 28/28 10,000-Bootstrap Holm Ledger):**
  - *PAMPA (`n = 1,715`, 124 clusters):* Matches strong `QSAR-LGBM` (`MAE 0.374` vs. `0.373`, `ns`), outperforms `Multi_CycGT Tanimoto-SVR` (`0.374` vs. `0.422`, `p_holm = 0.048`), and trends ahead of `CycPeptMP RF-750` (`0.393`, `ns`) and `2D-SVR` (`0.413`, `ns`).
  - *Canonical Hemolysis (`n = 3,230`, 1,164 clusters):* Outperforms pretrained `HemoPI2 ML` (`ROC-AUC 0.896` vs. `0.830`, `p_holm = 0.024`), pretrained `HemoPI2 ESM2-t6` (`0.896` vs. `0.831`, `p_holm = 0.010`), and same-split retrained `HemoPI2` models (`RF-FullLength 0.856`, `p_holm = 0.010`; `LGBM 0.850`, `p_holm = 0.004`).
  - *Half-life (`n = 567`):* Beats `QSAR-RF` (`MAE 0.659` vs. `0.750`, `p_holm = 0.034`) and single-FM probes (`0.788–0.821`, `p_holm ≤ 0.004`), and trends ahead of `PLifePred SVR` (`0.762`, `p_raw = 0.0052`, `p_holm = 0.055 ns`).
- **Temporal Failure Boundary & Adaptive Conformal Trade-Off:** Under a 2024–2026 PAMPA scaffold shift (`n = 1,177`, median `NN-Tc = 0.30`, ungated `ρ = -0.007`), the AD gate automatically flags **89.5%** of queries as OOD, while accepted queries (`Tc ≥ 0.40, n = 123`) recover **`ρ = +0.650, R² = +0.302`** (`In-AD Tc ≥ 0.65, n = 95`: **`ρ = +0.736, R² = +0.332`**). Across the 32 regression endpoints with valid unweighted OOF split baselines (`18 CW-CQR + 14 Mondrian`, `n = 173` OOD), adaptive conformal calibration lifts row-level OOD 80% coverage from **65.9% to 80.9%** (cluster-weighted **59.7% to 74.9%**) at an explicit **+61.1%** standardized width trade-off (`In-AD +2.7%`, `Borderline +24.8%`; 34-endpoint macro mean **83.8% / 92.4%**).
- **Retrospective Pure-ML Blind Clinical Evaluations (`anchor OFF`):**
  - *Cluster-LOO clinical panel (`n = 16`):* Half-life `ρ = 0.894`, `R² = 0.771`, `MAE = 0.319 log₁₀ h`.
  - *Unified zero-prefilter FDA 2019–2023 blind set (exact chiral fingerprint `Tc < 0.40`):* Half-life `ρ = 0.809` (`n = 11`, `P = 0.0026`, Fisher CI `[0.41, 0.95]`, `MAE = 0.443`; strict `Tc < 0.30` sensitivity `n_tr = 529` yields `ρ = 0.38 ns`); censored/interval-aware PPB (`n = 8`, 4 censored/interval) yields comparable-pair **`C-index = 0.630`**, bound-violation `MAE = 0.314` (consistent with `rank_only` grading).
- **Exploratory In Silico Triage (`Peptide-Harness`, 16 leads, 20 evals):** Expands feasible Pareto hypervolume (`0.637` vs. capped greedy `0.605`, within-metric `p_holm = 0.029`, global 18-test Holm `p = 0.075 ns`; No-Lipidation `0.393` vs. `0.367`, `p = 0.096 ns`) with `0/16` in silico safety-gate violations (vs. `3/16` unconstrained greedy). Experimental synthesis and RBC/potency confirmation remain essential.

---

## Quick API Example

```bash
# Single peptide prediction (sequence, SMILES, or clinical drug name)
curl -X POST "https://lmmd.ecust.edu.cn/peptide-omnipanel/api/v1/predict" \
  -H "Content-Type: application/json" \
  -d '{"query": "Semaglutide", "include_tier2": false}'

# Service health & active 40-endpoint catalog (20 quantitative / 18 rank_only / 2 exploratory)
curl "https://lmmd.ecust.edu.cn/peptide-omnipanel/api/v1/health"
curl "https://lmmd.ecust.edu.cn/peptide-omnipanel/api/v1/endpoints"
```

---

## Local Verification & Reproducibility

All web-server tests, API contracts, evidence-grading logic, and optimization harness tests run offline without GPU dependencies:

```bash
V33_OFFLINE_ONLY=1 pytest v33_upgrade/web/tests/ -v
```

### Repository Contents & Data Policy

- `v33_upgrade/web/` — Production FastAPI server, bilingual frontend SPA (`PepGauge`), clinical PK evidence index, fail-closed Tier C analog license map (`analog_license_tiers.json.gz`), and automated test suite (`54` tests).
- `v33_upgrade/bundle/` — CPU-only inference engine and audited endpoint manifest (`v33_manifest.json`).
- `v33_upgrade/expansion_v335/`, `expansion_v336/`, `expansion_v34/`, `expansion_v35/`, `expansion_v37/` — Reproducible evaluation, external baseline, applicability-domain stress test, and single-source reconciliation scripts with aggregate JSON receipts (see `REPRODUCIBILITY.md`).
- `benchmark/case17/` — Clinical 17-peptide reference benchmark tables.
- `DATA_LICENSES.md`, `NOTICE`, `THIRD_PARTY_NOTICES.md`, `REPRODUCIBILITY.md`, `SHA256SUMS` — License ledger, verbatim third-party notices, reproducibility protocol, and integrity checksums for tracked repository files.

**Data Redistribution Policy:** This repository distributes **no row-level third-party observation tables** and excludes large binary model checkpoints and precomputed embeddings. On the hosted REST API, restricted Tier C nearest training analogues are redacted fail-closed to pointer-only entries. See `DATA_LICENSES.md`, `NOTICE`, and `THIRD_PARTY_NOTICES.md` for upstream database portals, attribution, and non-commercial research terms.

---

## Citation & Contact

**Authors:** Qiule Yu, Maidinaimu Aobuliaisan, Zhixing Zhang, Weihua Li, Guixia Liu\*, Yun Tang\*  
**Affiliation:** Shanghai Frontiers Science Center of Optogenetic Techniques for Cell Metabolism, Shanghai Key Laboratory of New Drug Design, School of Pharmacy, East China University of Science and Technology, 130 Meilong Road, Shanghai 200237, China  
**Correspondence:** `ytang234@ecust.edu.cn` (Y.T.); `gxliu@ecust.edu.cn` (G.L.)
