# Data & Pretrained Model License Ledger (`DATA_LICENSES.md`)

> **Code License**: MIT (original source code only — see `LICENSE`).  
> **Trained Model Weights & Hosted Web Service**: Strictly **Non-Commercial Academic & Early Preclinical Research Only** (`internal_research_only`), respecting the most restrictive non-commercial upstream terms among constituent corpora and foundation model encoders.  
> **Public Repository Redistribution Policy**: This public repository redistributes **zero row-level third-party observation tables**. Only original code, audited evaluation manifests, aggregate corpus statistics, opaque hash-keyed license-tier maps, and factual FDA/DailyMed numeric PK pointers are hosted here.

---

## 1. Upstream Experimental Datasets (Training-Only — NOT Redistributed in Public Repo)

| Dataset / Source | Endpoints Covered | Verified Upstream License / Terms | Redistributed in Public Repo? | Primary Citation / Portal |
| :--- | :--- | :--- | :---: | :--- |
| **CycPeptMPDB (v1.2)** | PAMPA, Caco-2, MDCK, RRCK, LogD7.4 | CC BY 4.0 declared on portal; underlying source copyrights retained by original papers (treated conservatively as **Tier C pointer-only** in live API) | **No** (training-only; aggregate stats only) | Li et al., *J. Chem. Inf. Model.* 2023; https://cycpeptmpdb.com/ |
| **SweMacrocycleDB** | PAMPA, Efflux Ratio | CC BY 4.0 (Figshare release) | **No** (training-only) | SweMacrocycleDB Figshare v1 (2024–2025) |
| **Naylor LPE 2018 / JMC 2024 Macrocycle Lipophilicity** | LogD7.4 (octanol/water), LogD_decadiene (1,9-decadiene/water) | Published literature factual measurements (JMC 2024 decadiene measurements ingested via ADMETatlas V1.0 structured table, CC-BY-NC 4.0 upstream curation; strictly non-commercial training-only) | **No** (training-only) | Naylor et al., *J. Med. Chem.* 2018; *J. Med. Chem.* 2024; Yi et al., *NAR* 2026 |
| **DBAASP v4.0.1** | Hemolysis (cls/HC50/MHC), Cytotoxicity, ESKAPE MIC/MBC/LC | Academic / Non-Commercial (DBAASP Terms of Use; **Tier C pointer-only**) | **No** (training-only) | Pirtskhalava et al., *Nucleic Acids Res.* 2021; https://dbaasp.org/ |
| **DRAMP / Hemolytik2 / HemoPI2** | Hemolysis, Cytotoxicity, AMP MIC | Academic / Non-Commercial (Raghava Lab / DRAMP academic terms; HemoPI2 GPL-3.0 code; **Tier C pointer-only**) | **No** (training-only) | Shi et al., *NAR* 2022; Rathore et al., *Protein Sci.* 2025 (HemoPI2) |
| **PEPlife2 / THPdb / PepTherDia** | Half-life (`half_life_reg/cls`), PPB, CL, Vd, F | Academic / Non-Commercial (Raghava Lab / PepTherDia CC BY-NC 4.0; **Tier C pointer-only**) | **No** (training-only) | Mathur et al. (*PEPlife*); Usmani et al. (*THPdb*); D'Aloisio et al. (*PepTherDia*) |
| **B3Pdb** | Blood-Brain Barrier (`BBB`) | Academic / Non-Commercial (Raghava Lab academic terms; **Tier C pointer-only**) | **No** (training-only) | Kumar et al., *J. Chem. Inf. Model.* 2021 |
| **ChEMBL (v33–v35)** | Multi-endpoint PK / Toxicity / MIC | CC BY-SA 3.0 | **No** (training-only) | Zdrazil et al., *Nucleic Acids Res.* 2024 |
| **NLM DailyMed SPL & US FDA Drugs@FDA NDA/BLA Reviews** | Clinical & Regulatory PK Reference Panel (`clinical_evidence_index.json`) | Factual numeric PK measurements (non-copyrightable facts); FDA NDA/BLA reviews are US Federal Government works (17 U.S.C. § 105); DailyMed SPL contains manufacturer-submitted prescribing text (not reproduced; official `setid` and Drugs@FDA application URLs linked directly) | **Yes** (factual numeric PK table + verified DailyMed `setid` & FDA Drugs@FDA application URLs only) | https://dailymed.nlm.nih.gov/ ; https://www.accessdata.fda.gov/ |
| **ADMETatlas V1.0** | Outbound portal interoperability link; non-commercial training-only source for JMC 2024 `LogD_decadiene` table (not redistributed) | CC BY-NC 4.0 | **No** (zero derivative mirroring; outbound link only) | Yi et al., *Nucleic Acids Res.* 2026, doi:10.1093/nar/gkag1147 |

---

## 2. Pretrained Foundation Models (Frozen Feature Encoders — Weights Not Redistributed)

| Model | Modality | Verified Upstream License | Source / Repository |
| :--- | :--- | :--- | :--- |
| **ESM-C 600M (`esmc_600m`)** | Canonical 20-AA Sequence (4-region pooling) | **EvolutionaryScale Cambrian Non-Commercial License** | https://github.com/evolutionaryscale/esm |
| **ncAA-RepDistill v2** | Covalent SMILES (cyclic / modified peptides) | Non-Commercial Academic Research (upstream distilled checkpoint; weights not redistributed) | Internal distilled checkpoint |
| **PeptideCLM-2** | Covalent Peptide SMILES | **MIT License** (official PeptideCLM / AaronFeller GitHub release) | https://github.com/AaronFeller/PeptideCLM |
| **ChemBERTa-MTR (`ChemBERTa-77M-MTR`)** | Small-molecule / Peptide SMILES | **MIT License** (DeepChem / Seyone Chithrananda HuggingFace release) | https://huggingface.co/DeepChem/ChemBERTa-77M-MTR |

---

## 3. External Published Benchmark Tools Evaluated (Non-Redistributed Evaluation Only)

| Tool | Endpoint Benchmarked | Upstream License | Source |
| :--- | :--- | :--- | :--- |
| **HemoPI2 (v1.3)** | `hemolysis_cls`, `hemolysis_HC50` | GPL-3.0 (PyPI `hemopi2==1.3`; evaluated out-of-process only) | Rathore et al., *Protein Sci.* 2025; https://github.com/raghavagps/hemopi2 |
| **CycPeptMP** | `PAMPA` | MIT License | Li et al., *Brief. Bioinform.* 2024; https://github.com/akiyamalab/cycpeptmp |
| **Multi_CycGT** | `PAMPA` | GPL-3.0 License (evaluated out-of-process only) | Cao et al., *J. Chem. Inf. Model.* 2024; https://github.com/hongliangduan/Multi_CycGT |

---

## 4. Compliance Notes for Journal Data Availability Review
1. **Strict Separation of Code, Data, and Weights**: Original code is MIT-licensed. Because constituent training corpora (DBAASP, PEPlife2, THPdb, ADMETatlas-extracted JMC 2024 decadiene table) and ESM-C 600M carry non-commercial terms, trained model weights and hosted predictions are strictly limited to non-commercial academic research (`internal_research_only`). See [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md) for verbatim upstream license notices.
2. **Public Repository Cleanup & GitHub Cache Status**: All row-level third-party observation tables and prior CC-BY-NC clinical index versions have been removed from the working tree and rewritten out of the `main` branch via `git-filter-repo`, and all legacy non-`main` branches have been deleted from `origin` (`git ls-remote origin` confirms only `refs/heads/main`). **Factual cache-status disclosure (verified 2026-12-04)**: GitHub's object cache still serves previously force-pushed dangling commit `04213b4` (`HTTP 200`) until cleared by GitHub Support; a GitHub Support cached-commit purge request is required to permanently expire `04213b4`, and a clean zero-history Zenodo archival snapshot will be minted for final manuscript publication.
3. **DailyMed & Drugs@FDA Clinical PK Provenance**: All **57** deduplicated FDA/DailyMed-indexed approved peptide products in `clinical_evidence_index.json` (**413** factual numeric PK records) contain strictly factual numeric PK values. Numeric entries were pre-screened from public FDA label compilations and independently verified line-by-line against live NLM DailyMed v2 SPL text (**87.3%** verbatim numeric match), with all CC-BY-NC derivative fields, FAERS summaries, and third-party portal identifiers stripped. **53** active products (**399** records) link directly to verified NLM DailyMed SPL `setid` URLs, and the **4** discontinued products (`Abarelix` NDA021320, `Enfuvirtide` NDA021481, `Nesiritide` NDA020920, `Parathyroid hormone` BLA125511; **14** records) link directly to official US FDA Drugs@FDA application pages (`0` `search.cfm` URLs).
4. **Live API Nearest-Analog Tier C Protection (`web/adapter.py`)**: To prevent row-level redistribution of restricted third-party records via REST API (`POST /api/v1/predict`), every nearest training analogue is checked fail-closed against `web/analog_license_tiers.json.gz`. Only explicitly verified open-redistribution sources (Tier A: FDA/EMA regulatory, SweMacrocycleDB CC BY 4.0, PMC CC BY 4.0; Tier B: ChEMBL CC BY-SA 3.0, PubChem) return structure and observed values with attribution. All Tier C / non-commercial / GPL / ambiguous / unidentified sources (including CycPeptMPDB, DBAASP, PEPlife 2.0, Hemolytik 2.0, HemoPI2, PepTherDia, THPdb, B3Pdb, and default unknown keys) are strictly redacted to **pointer-only** entries (`smiles: null`, `sequence: null`, `observed_value: null`, `observed_display: "Pointer only (see upstream source)"`), exposing only Tanimoto similarity, opaque internal hash ID, and upstream source citation.
