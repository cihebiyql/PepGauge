# Peptide OmniPanel

**A web server for evidence-graded multi-endpoint ADMET, pharmacokinetic, safety and antimicrobial profiling and constraint-guided optimization of linear, cyclic and chemically modified peptides.**

- **Live Web Server (Free, No Login, HTTPS):** <https://lmmd.ecust.edu.cn/peptide-omnipanel/>
- **Interactive OpenAPI Documentation:** <https://lmmd.ecust.edu.cn/peptide-omnipanel/docs>
- **Host Laboratory:** Laboratory of Molecular Modeling and Design (LMMD), School of Pharmacy, East China University of Science and Technology (ECUST), Shanghai, China
- **Source Code License:** MIT (`LICENSE`)
- **Model Weights & Hosted Web Service:** Free for non-commercial academic and preclinical research only (`internal_research_only`; see `DATA_LICENSES.md` and `NOTICE`)

---

## Overview

Therapeutic peptides—including macrocycles, N-methylated backbones, disulfide-bridged scaffolds, non-canonical amino acids (ncAAs), and fatty-acylated long-acting analogues—span beyond-Rule-of-Five (bRo5) chemical space poorly served by small-molecule ADMET platforms. **Peptide OmniPanel** unifies multi-endpoint prediction, applicability-domain-stratified uncertainty quantification, ensemble-faithful attribution, regulatory clinical pharmacokinetic (PK) context, and constraint-guided lead optimization in a single, CPU-only web platform:

| Capability | Summary |
| :--- | :--- |
| **Unified Peptide Corpus** | **51,007** unique peptides, **82,414** curated experimental measurements (**65,947** cluster-CV + **16,467** cluster-isolated holdout), and **4,535** censored assay measurements |
| **47 Predictive Endpoints** | **25 core ADMET, PK & safety endpoints** (6 permeability, 4 physicochemical incl. macrocycle chameleonicity ΔLogD, 9 PK incl. half-life, PPB, CL, Vd, F, Cmax, and 6 safety endpoints) + **22 antimicrobial, antifungal, bactericidal & antibiofilm endpoints** |
| **Flexible Peptide Inputs** | Accepts **either** canonical 20-amino-acid sequences (2–1,022 residues) **or** arbitrary covalent SMILES (cyclic, D-amino acids, N-methylated, disulfides, lipidated, ncAAs), plus clinical drug name lookup |
| **Multimodal Super-Ensemble** | Nested 5-fold cluster-out-of-fold stacking combining four frozen complementary foundation models (`ncAA-RepDistill`, `PeptideCLM`, `ChemBERTa-MTR`, `ESM-C`) with explicit peptide-modification descriptors and 2D fingerprints, plus censoring-aware AFT/hinge heads across 36 endpoints |
| **Evidence Grading, AD & UQ** | Confidence-interval-aware reliability grades (**20 quantitative**, **26 rank-only**, **1 exploratory** [`Vd_absolute`]), exact Morgan Tanimoto applicability domain over 50,994 reference peptides (with top-3 nearest training analogues), and cluster-weighted conformal 80%/90% intervals (mean holdout coverage **80.9% / 90.3%**; OOD 80% coverage improved from **49.1% to 71.5%**) |
| **Dual-Layer Interpretability** | Production-ensemble-faithful direct perturbation attribution (residue masking / substituent pruning across all **47/47** endpoints) complemented by a fidelity-audited E-GAT graph surrogate |
| **FDA Clinical PK Archive** | **57** deduplicated US FDA-approved peptide drug products (**413** factual clinical PK records, **399** linked to exact NLM DailyMed SPL `setid` pages), powering approved-peptide clinical percentiles across all 47 endpoints |
| **Constraint-Guided Optimization** | Built-in **Peptide-Harness** multi-round evolutionary optimizer and interactive **PeptideOpt** workbench with pharmacophore/disulfide core-locking, safety/AD gating, and Pareto/MPO ranking |
| **Programmatic Access & Batch** | **25** REST API endpoints (`/api/v1/*`), interactive Swagger/ReDoc docs, synchronous/asynchronous batch prediction (up to 500 peptides via CSV/TSV/FASTA), and batch multi-parameter optimization screening (up to 100 peptides) |

---

## Validation Summary

All performance figures are audited under strict leakage controls and stored in machine-readable JSON receipts in this repository:

- **Cluster-Isolated Holdout (`16,467` rows):** Mean **ROC-AUC = 0.888** (ECE `0.038`) across 6 classification endpoints; mean **MAE = 0.505** (Spearman `ρ = 0.623`) across 18 core regression endpoints. Multimodal foundation-model fusion outperforms descriptor-only models on **32/41** regression endpoints (paired Wilcoxon `p_holm = 3.05 × 10⁻⁴`).
- **Same-Split Comparisons Against Published Peptide Predictors:**
  - *Macrocycle PAMPA permeability (`n = 1,715`, 124 clusters):* Outperforms Multi_CycGT (`MAE 0.374` vs. `0.422`, `p_holm = 0.021`) and trends ahead of CycPeptMP RF (`0.393`) and 2D-SVM (`0.413`).
  - *Peptide hemolysis (`n = 3,230` canonical / `n = 2,334` zero-overlap novel):* Outperforms pretrained HemoPI2 (`ROC-AUC 0.896` vs. `0.830`, `p_holm = 0.036`; novel `0.887` vs. `0.805`, `p_holm = 0.028`) and same-split retrained HemoPI2 models (`RF 0.856`, `LGBM 0.850`).
  - *Peptide half-life (`n = 567`):* Improves over PLifePred-style SVR (`MAE 0.664` vs. `0.762`, `p_raw = 0.010`, `p_holm = 0.070`).
- **Clinical & Prospective Blind Generalization:**
  - *Leave-cluster-out clinical peptide panel (`n = 16`):* Pure-ML half-life `R² = 0.771`, `ρ = 0.894`, `MAE = 0.319 log₁₀ h`; plasma protein binding (`n = 14`) `ρ = 0.700`; `0/17` false-positive hemolysis calls (`> 0.50`).
  - *Prospective 2019–2023 FDA-approved peptide blind set (`n = 11`, strict Tanimoto `< 0.40` & 3-mer `< 0.40` exclusion):* Half-life `ρ = 0.800`, `R² = 0.640`, `MAE = 0.428`; PPB (`n = 8`) `ρ = 0.731`.
- **Constraint-Guided Optimization Benchmark (`16` leads × `7` methods, equal 20-eval live oracle budget):** Peptide-Harness expands feasible Pareto hypervolume (`Feas-cHV = 0.637`) over a capped 1-step + greedy-combine baseline (`0.605`, `p_holm_6 = 0.0289`, `p_holm_18 = 0.0750`) and a no-lipidation ablation (`0.393`, `p_holm_18 = 0.0118`), achieving **`0/16`** in-silico safety-gate violations (vs. `3/16` unconstrained greedy). Single-best `ΔgMPO` vs. the capped baseline is non-significant (`p_raw = 0.1730`), and modest (`< 0.45`) predicted hemolysis shifts on lipidated/N-methylated analogues require experimental RBC verification.
- **Transparent Scope & Limitations:** Lower-R² antimicrobial endpoints, sparse systemic PK endpoints, and out-of-distribution temporal macrocycle permeability shifts (where offline 3D intramolecular hydrogen-bond descriptors partially recover ranking, `ρ = +0.351`) are openly surfaced via evidence grades and applicability-domain warnings.

---

## Quick API Example

```bash
# Single peptide prediction (sequence, SMILES, or clinical drug name)
curl -X POST "https://lmmd.ecust.edu.cn/peptide-omnipanel/api/v1/predict" \
  -H "Content-Type: application/json" \
  -d '{"query": "Semaglutide", "include_tier2": false}'

# Service health & endpoint catalog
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

- `v33_upgrade/web/` — Production FastAPI server, bilingual frontend SPA, clinical PK evidence index, and automated test suite (`51` tests).
- `v33_upgrade/bundle/` — CPU-only inference engine and audited endpoint manifest (`v33_manifest.json`).
- `v33_upgrade/expansion_v335/`, `expansion_v336/`, `expansion_v34/`, `expansion_v35/` — Reproducible evaluation, external baseline, and optimization benchmark scripts with machine-readable JSON receipts.
- `benchmark/case17/` — Clinical 17-peptide reference benchmark tables.
- `SHA256SUMS` — Integrity checksums for all tracked repository files.

**Data Redistribution Policy:** This repository distributes **no row-level third-party observation tables** and excludes large binary model checkpoints and precomputed embeddings. See `DATA_LICENSES.md` and `NOTICE` for upstream database portals, attribution, and non-commercial research terms.

---

## Citation & Contact

**Authors:** Qiule Yu, Zhixing Zhang, Weihua Li, Guixia Liu\*, Yun Tang\*  
**Affiliation:** Shanghai Frontiers Science Center of Optogenetic Techniques for Cell Metabolism, Shanghai Key Laboratory of New Drug Design, School of Pharmacy, East China University of Science and Technology, 130 Meilong Road, Shanghai 200237, China  
**Correspondence:** `ytang234@ecust.edu.cn` (Y.T.); `gxliu@ecust.edu.cn` (G.L.)
