# Reproducibility & Verification Guide (`REPRODUCIBILITY.md`)

This guide explains how to reproduce **PepGauge** web/API contract checks, audited benchmark statistics, clinical PK index regeneration, and full corpus reconstruction from upstream public portals.

---

## 1. Offline Web Server, API & Legal Guardrail Verification (No GPU Required)

All 54 automated tests—covering the 40 active endpoints (7 retired endpoints excluded), SMILES/sequence/drug-name parsing, clinical PK index integrity (`0` `search.cfm` URLs, route-split Semaglutide bioavailability), fail-closed Tier C `nearest_analogs` redaction, direct ensemble perturbation attribution, Batch-MPO screening, and Peptide-Harness Stage A/B gating—run completely offline on CPU:

```bash
# Python 3.10+ with RDKit, FastAPI, Pydantic, pytest
export V33_OFFLINE_ONLY=1
pytest v33_upgrade/web/tests/ -v
```

### Verify Repository Checksums
```bash
python -c "import hashlib, pathlib; root=pathlib.Path('.'); bad=0; [bad:=bad+(hashlib.sha256((root/p).read_bytes()).hexdigest()!=h) for h,p in (l.split(None,1) for l in (root/'SHA256SUMS').read_text(encoding='utf-8').splitlines() if l.strip())]; print('BAD:', bad)"
```

---

## 2. Regenerating the Clinical PK Index & Route-Stratified Percentiles

The factual FDA/DailyMed PK reference index (`57` products, `413` PK records: `399` exact DailyMed SPL `setid` URLs + `14` exact US FDA Drugs@FDA NDA/BLA archive URLs, `0` `search.cfm` URLs) is deterministically rebuilt and verified idempotently via:

```bash
python v33_upgrade/expansion_v335/build_public_domain_clinical_index.py
# Optional live refresh against NLM DailyMed v2 REST API:
# python v33_upgrade/expansion_v335/build_public_domain_clinical_index.py --refresh-setids

python -m v33_upgrade.web.clinical_percentile_engine
```

---

## 3. Auditing Published Benchmark Receipts & Evaluation Scripts

All manuscript and proposal numbers are stored in machine-readable JSON receipts paired with their exact evaluation scripts:

| Audit Stage | Script Directory | Primary Machine-Readable Receipts |
| :--- | :--- | :--- |
| Core 40-EP Manifest, CIs & Grading | `v33_upgrade/bundle/` | `v33_upgrade/bundle/v33_manifest.json` |
| Protocol Audit, ΔLogD, E-GAT & Temporal | `v33_upgrade/expansion_v335/` | `v335_protocol_audit_receipt.json`, `v335_external_egat_temporal_receipt.json` |
| Bootstrap 95% CIs, Independent Wilcoxon & Same-Split Baselines | `v33_upgrade/expansion_v336/` | `v336_stats_ci_logd_egat_receipt.json`, `v336_prod_blind_temporal_published_tools_receipt.json` |
| HemoPI2-ML Recovery, `≤40 aa` Sensitivity, 3D-IMHB & Domain-MTL | `v33_upgrade/expansion_v34/` | `v34_hemopi2_ml_receipt.json`, `v34_3d_conformer_imhb_receipt.json`, `v34_domain_mtl_and_blind_receipt.json` |
| Peptide-Harness 16-Lead × 7-Method Redesign Benchmark | `v33_upgrade/expansion_v35/` | `v35_peptide_harness_benchmark_receipt.json` |

### Environment Variables for Re-Running Full Evaluation Scripts
All published scripts avoid hardcoded cluster paths and accept standard environment overrides:
- `PEPGAUGE_HEMOPI_ROOT` / `PEPGAUGE_HEMOPI_MODEL_DIR` / `PEPGAUGE_HEMOPI_SKLEARN_PATH`: local checkout of `hemopi2==1.3` (GPL-3.0, obtained separately from https://github.com/raghavagps/hemopi2) for out-of-process external benchmark comparison.
- `PEPGAUGE_MODELS_CPU_DIR`: path to locally trained 5-fold CPU model bundles when re-running live inference benchmarks.
- `V33_REMOTE_URL`: URL of a running `v33_inference_service.py` instance (default `http://127.0.0.1:8902`).

---

## 4. Reconstructing the Training Corpus Under Upstream Licenses

Because this public repository redistributes **zero row-level third-party observation tables**, researchers wishing to retrain models from scratch must obtain upstream datasets directly from their authoritative portals under the licenses listed in [`DATA_LICENSES.md`](DATA_LICENSES.md) and [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md):

1. **Macrocycle & Permeability:** CycPeptMPDB v1.2 (https://cycpeptmpdb.com/), SweMacrocycleDB (Figshare CC BY 4.0), Naylor et al. *J. Med. Chem.* 2018 / 2024 SI tables.
2. **Antimicrobial, Hemolysis & Cytotoxicity:** DBAASP v4.0.1 (https://dbaasp.org/), DRAMP (http://dramp.cpu-bioinfor.org/), Hemolytik 2.0 & HemoPI2 (https://webs.iiitd.edu.in/raghava/).
3. **Peptide Pharmacokinetics & BBB:** PEPlife 2.0, THPdb, B3Pdb (Raghava Lab), PepTherDia, ChEMBL v33–v35 (https://www.ebi.ac.uk/chembl/), and US FDA DailyMed / Drugs@FDA labels.
4. **Frozen Foundation Model Encoders:** Obtain directly from upstream repositories: `PeptideCLM-2` (MIT), `ChemBERTa-77M-MTR` (MIT), `ESM-C 600M` (EvolutionaryScale Cambrian Non-Commercial License).
5. Run the modular cleaning, cluster-splitting, feature extraction, and training pipeline in `v33_upgrade/data_pipeline/`, `models_cpu/`, `models_fusion/`, `models_gpu_deep/`, and `bundle/build_v33_champions_and_manifest.py`.
