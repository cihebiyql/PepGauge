# PepGauge

**A web server for evidence-graded ADMET profiling, antimicrobial selectivity and constraint-guided redesign of linear, cyclic and chemically modified peptides.**

- **Live Web Server (Free, No Login, HTTPS):** <https://lmmd.ecust.edu.cn/peptide-omnipanel/>
- **Interactive OpenAPI Documentation:** <https://lmmd.ecust.edu.cn/peptide-omnipanel/docs>
- **Host Laboratory:** Laboratory of Molecular Modeling and Design (LMMD), School of Pharmacy, East China University of Science and Technology (ECUST), Shanghai, China
- **Source Code License:** MIT (`LICENSE`)
- **Model Weights & Hosted Web Service:** Free for non-commercial academic and preclinical research only (`internal_research_only`; see `DATA_LICENSES.md` and `NOTICE`)

---

## Overview

Therapeutic peptides—including macrocycles, N-methylated backbones, disulfide-bridged scaffolds, non-canonical amino acids (ncAAs), and fatty-acylated long-acting analogues—span beyond-Rule-of-Five (bRo5) chemical space poorly served by small-molecule ADMET platforms. **PepGauge** unifies evidence-graded multi-endpoint ADMET profiling, optional antimicrobial selectivity screening, applicability-domain-stratified uncertainty quantification, ensemble-faithful attribution, regulatory clinical pharmacokinetic (PK) context, and constraint-guided redesign in a single CPU-only web platform:

| Capability | Summary |
| :--- | :--- |
| **Unified Peptide Corpus** | **51,007** unique peptides, **81,589** curated experimental measurements (**65,289** cluster-CV + **16,300** cluster-isolated holdout), and **4,461** censored assay-limit measurements |
| **40 Active Endpoints** | **22 core ADMET, PK & safety tasks** (covering **17** distinct intrinsic properties: 6 permeability, 3 physicochemical incl. macrocycle chameleonicity ΔLogD, 5 PK incl. half-life, PPB, CL/kg, Vd/kg and oral bioavailability F, and 3 safety families) + **optional 18-assay antimicrobial selectivity module** (11 antibacterial MICs, 2 antifungal MICs, 5 bactericidal MBC/LC). Seven sparse/unreliable endpoints (`Vd_absolute`, `CL_absolute`, `Cmax`, `MBEC_biofilm`, `MFC_C_albicans`, `MBIC_biofilm`, `MBC_E_faecalis`) were retired prior to deployment by the automated evidence-grading audit. |
| **Flexible Peptide Inputs** | Accepts **either** canonical 20-amino-acid sequences (2–1,022 residues) **or** arbitrary covalent SMILES (cyclic, D-amino acids, N-methylated, disulfides, lipidated, ncAAs), plus clinical drug name lookup |
| **Multimodal Super-Ensemble** | Nested 5-fold cluster-out-of-fold stacking combining four frozen complementary foundation models (`ncAA-RepDistill`, `PeptideCLM`, `ChemBERTa-MTR`, `ESM-C`) with explicit peptide-modification descriptors and 2D fingerprints, plus censoring-aware AFT/hinge heads across 31 active regression endpoints |
| **Evidence Grading, AD & UQ** | Confidence-interval-aware reliability grades (**20 quantitative**, **20 rank-only**, **0 exploratory**), exact Morgan Tanimoto applicability domain over 50,994 reference peptides (with fail-closed Tier C pointer-redacted top-3 nearest training analogues), and cluster-weighted conformal 80%/90% intervals (mean holdout coverage **84.1% / 92.5%** across all 34 regression endpoints; OOD weighted 80% coverage **78.3%**) |
| **Dual-Layer Interpretability** | Production-ensemble-faithful direct perturbation attribution (residue masking / substituent pruning across all **40/40** active endpoints) complemented by a fidelity-audited E-GAT graph surrogate |
| **FDA Clinical PK Archive** | **57** deduplicated US FDA/DailyMed-indexed approved peptide drug products (**413** factual clinical PK records: **399** linked to exact NLM DailyMed SPL `setid` pages + **14** linked to exact US FDA Drugs@FDA NDA/BLA archives for 4 discontinued products; **0** `search.cfm` links), powering route-stratified approved-peptide clinical percentiles across all 40 endpoints |
| **Constraint-Guided Redesign** | Built-in **Peptide-Harness** multi-round evolutionary optimizer and interactive **PeptideOpt** workbench with pharmacophore/disulfide core-locking, safety/AD gating, and Pareto/MPO ranking |
| **Programmatic Access & Batch** | **25** REST API endpoints (`/api/v1/*`), interactive Swagger/ReDoc docs, synchronous/asynchronous batch prediction (up to 500 peptides via CSV/TSV/FASTA), and batch multi-parameter optimization screening (up to 100 peptides) |

---

## Validation Summary

All performance figures are audited under strict leakage controls and stored in machine-readable JSON receipts in this repository:

- **Cluster-Isolated Holdout (`16,300` rows across 40 active endpoints):** Mean **ROC-AUC = 0.888** (ECE `0.038`) across 6 classification endpoints; mean **MAE = 0.414** (Spearman `ρ = 0.674`, `R² = 0.461`) across 16 core ADMET/PK/safety regression endpoints; mean Spearman `ρ = 0.525` (`MAE = 0.497`) across 18 optional antimicrobial selectivity assays. Multimodal foundation-model fusion independently outperforms descriptor-only models on **26/33** active ablated regression endpoints (paired Wilcoxon `p = 1.58 × 10⁻⁴`; **27/34** across all active regression endpoints, `p = 9.72 × 10⁻⁵`; **32/41**, Holm-adjusted `p = 3.05 × 10⁻⁴` on SD-normalized MAE across the full pre-pruning regression panel).
- **Same-Split Comparisons Against Published Peptide Predictors:**
  - *Macrocycle PAMPA permeability (`n = 1,715`, 124 clusters):* Outperforms Multi_CycGT (`MAE 0.374` vs. `0.422`, `p_holm = 0.021`) and trends ahead of CycPeptMP RF (`0.393`) and 2D-SVM (`0.413`).
  - *Peptide hemolysis (`n = 3,230` canonical / `n = 2,334` zero-overlap novel):* Outperforms pretrained HemoPI2 (`ROC-AUC 0.896` vs. `0.830`, `p_holm = 0.036`; novel `0.887` vs. `0.805`, `p_holm = 0.028`) and same-split retrained HemoPI2 models (`RF 0.856`, `LGBM 0.850`).
  - *Peptide half-life (`n = 567`):* Improves over PLifePred-style SVR (`MAE 0.664` vs. `0.762`, `p_raw = 0.010`, `p_holm = 0.070`).
- **Clinical & Prospective Blind Generalization:**
  - *Leave-cluster-out clinical peptide panel (`n = 16`):* Pure-ML half-life `R² = 0.771`, `ρ = 0.894`, `MAE = 0.319 log₁₀ h`; plasma protein binding (`n = 14`) `ρ = 0.700`; `0/17` false-positive hemolysis calls (`> 0.50`).
  - *Prospective 2019–2023 FDA-approved peptide blind set (`n = 11`, strict Tanimoto `< 0.40` & 3-mer `< 0.40` exclusion):* Half-life `ρ = 0.800`, `R² = 0.640`, `MAE = 0.428`; PPB (`n = 8`) `ρ = 0.731`.
- **Constraint-Guided Redesign Benchmark (`16` leads × `7` methods, equal 20-eval live oracle budget):** Peptide-Harness expands feasible Pareto hypervolume (`Feas-cHV = 0.637`) over a capped 1-step + greedy-combine baseline (`0.605`, `p_holm_6 = 0.0289`, `p_holm_18 = 0.0750`) and a no-lipidation ablation (`0.393`, `p_holm_18 = 0.0118`), achieving **`0/16`** in-silico safety-gate violations (vs. `3/16` unconstrained greedy). Single-best `ΔgMPO` vs. the capped baseline is non-significant (`p_raw = 0.1730`), and modest (`< 0.45`) predicted hemolysis shifts on lipidated/N-methylated analogues require experimental RBC verification.
- **Transparent Scope & Limitations:** Seven sparse or dose-confounded endpoints were retired prior to deployment so zero `exploratory` endpoints remain in the serving panel. Remaining rank-only endpoints (20/40) and out-of-distribution temporal macrocycle permeability shifts (where offline 3D intramolecular hydrogen-bond descriptors partially recover ranking, `ρ = +0.351`) are openly flagged via evidence grades and applicability-domain warnings.

---

## Quick API Example

```bash
# Single peptide prediction (sequence, SMILES, or clinical drug name)
curl -X POST "https://lmmd.ecust.edu.cn/peptide-omnipanel/api/v1/predict" \
  -H "Content-Type: application/json" \
  -d '{"query": "Semaglutide", "include_tier2": false}'

# Service health & active 40-endpoint catalog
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
- `v33_upgrade/expansion_v335/`, `expansion_v336/`, `expansion_v34/`, `expansion_v35/` — Reproducible evaluation, external baseline, and optimization benchmark scripts with machine-readable JSON receipts (see `REPRODUCIBILITY.md`).
- `benchmark/case17/` — Clinical 17-peptide reference benchmark tables.
- `DATA_LICENSES.md`, `NOTICE`, `THIRD_PARTY_NOTICES.md`, `REPRODUCIBILITY.md`, `SHA256SUMS` — License ledger, verbatim third-party notices, reproducibility protocol, and integrity checksums for all tracked repository files.

**Data Redistribution Policy:** This repository distributes **no row-level third-party observation tables** and excludes large binary model checkpoints and precomputed embeddings. On the hosted REST API, restricted Tier C nearest training analogues are redacted fail-closed to pointer-only entries. See `DATA_LICENSES.md`, `NOTICE`, and `THIRD_PARTY_NOTICES.md` for upstream database portals, attribution, and non-commercial research terms.

---

## Citation & Contact

**Authors:** Qiule Yu, Zhixing Zhang, Weihua Li, Guixia Liu\*, Yun Tang\*  
**Affiliation:** Shanghai Frontiers Science Center of Optogenetic Techniques for Cell Metabolism, Shanghai Key Laboratory of New Drug Design, School of Pharmacy, East China University of Science and Technology, 130 Meilong Road, Shanghai 200237, China  
**Correspondence:** `ytang234@ecust.edu.cn` (Y.T.); `gxliu@ecust.edu.cn` (G.L.)
