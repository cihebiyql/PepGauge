# Third-Party Notices (`THIRD_PARTY_NOTICES.md`)

This file compiles upstream copyright notices, license texts, and non-commercial attribution statements for open-source libraries, pretrained foundation models, external benchmark tools, and public datasets referenced by **PepGauge**.

Original source code in this repository is licensed under the MIT License (`LICENSE`). Trained model weights and the hosted web service are restricted to **non-commercial academic and preclinical research (`internal_research_only`)** in compliance with the most restrictive upstream terms below.

---

## 1. MIT-Licensed Pretrained Models & Open Tools

### 1.1 PeptideCLM-2
- **Source:** https://github.com/AaronFeller/PeptideCLM
- **License:** MIT License
- **Copyright Notice:** Copyright (c) Aaron Feller & PeptideCLM Contributors
```text
Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in all
copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
```

### 1.2 ChemBERTa-77M-MTR
- **Source:** https://huggingface.co/DeepChem/ChemBERTa-77M-MTR
- **Citation:** Ahmad et al., *ChemBERTa-2: Towards Chemical Foundation Models*, arXiv:2209.01712 (2022).
- **License:** MIT License (DeepChem / Seyone Chithrananda & Contributors).

### 1.3 CycPeptMP (Evaluated Baseline Reference)
- **Source:** https://github.com/akiyamalab/cycpeptmp
- **Citation:** Li et al., *Briefings in Bioinformatics* 25(5), bbae417 (2024).
- **License:** MIT License (Akiyama Laboratory, Tokyo Institute of Technology).

---

## 2. BSD / Apache-2.0 Core Scientific Runtime Dependencies

- **RDKit** (BSD-3-Clause): Copyright (c) 2006–present, Greg Landrum and RDKit Contributors. https://github.com/rdkit/rdkit
- **PyTorch** (BSD-3-Clause): Copyright (c) Meta Platforms, Inc. and affiliates. https://pytorch.org/
- **XGBoost** (Apache License 2.0): Copyright (c) XGBoost Contributors. https://github.com/dmlc/xgboost
- **CatBoost** (Apache License 2.0): Copyright (c) Yandex LLC and CatBoost Contributors. https://github.com/catboost/catboost
- **LightGBM** (MIT License): Copyright (c) Microsoft Corporation. https://github.com/microsoft/LightGBM
- **HuggingFace Transformers** (Apache License 2.0): Copyright (c) HuggingFace Inc. https://github.com/huggingface/transformers
- **FastAPI / Pydantic / Uvicorn** (MIT / BSD-3-Clause): Copyright (c) respective authors.

> Standard Apache-2.0 summary notice: Licensed under the Apache License, Version 2.0; you may not use these dependencies except in compliance with the License. A copy of the License is available at https://www.apache.org/licenses/LICENSE-2.0.

---

## 3. Creative Commons Open Datasets (Training-Only — NOT Redistributed in Repo)

### 3.1 SweMacrocycleDB (CC BY 4.0)
- **Source:** Figshare v1 release (2024–2025).
- **License:** Creative Commons Attribution 4.0 International (CC BY 4.0), https://creativecommons.org/licenses/by/4.0/.
- **Attribution:** Cited and attributed on eligible open-tier API analogue entries; raw tables are not redistributed in this repository.

### 3.2 ChEMBL (CC BY-SA 3.0)
- **Source:** European Bioinformatics Institute (EMBL-EBI), https://www.ebi.ac.uk/chembl/
- **Citation:** Zdrazil et al., *Nucleic Acids Res.* 52(D1), D1180–D1192 (2024).
- **License:** Creative Commons Attribution-ShareAlike 3.0 Unported (CC BY-SA 3.0), https://creativecommons.org/licenses/by-sa/3.0/.
- **Note:** Raw ChEMBL tables are not redistributed in this repository.

### 3.3 Open-Access PMC Primary Article Supplementary Tables (CC BY 4.0)
- **Sources:** PMC12990038, PMC13138696 (CC BY 4.0). Raw tables are not redistributed in this repository.

---

## 4. Non-Commercial / Academic-Only Upstream Resources (Weights & Raw Rows NOT Redistributed)

- **ESM-C 600M (`esmc_600m`):** EvolutionaryScale Cambrian Non-Commercial License (https://github.com/evolutionaryscale/esm). Used strictly as a frozen feature encoder for non-commercial academic inference; weights are not redistributed.
- **ncAA-RepDistill v2:** Non-commercial academic distilled checkpoint; weights are not redistributed.
- **DBAASP v4.0.1:** Academic / non-commercial terms (https://dbaasp.org/); Pirtskhalava et al., *Nucleic Acids Res.* 49(D1), D288–D297 (2021). Redacted to pointer-only in live API `nearest_analogs`.
- **CycPeptMPDB v1.2:** Portal declares CC BY 4.0 while underlying literature source copyrights remain with original authors (https://cycpeptmpdb.com/); Li et al., *J. Chem. Inf. Model.* 63, 2240–2250 (2023). Treated conservatively as Tier C pointer-only in live API `nearest_analogs`.
- **PEPlife 2.0 / THPdb / B3Pdb / Hemolytik 2.0 / DRAMP:** Academic / non-commercial terms (Raghava Lab / DRAMP). Treated as Tier C pointer-only in live API `nearest_analogs`.
- **PepTherDia:** CC BY-NC 4.0; D'Aloisio et al., *Drug Discov. Today* (2021). Treated as Tier C pointer-only.
- **ADMETatlas V1.0:** CC BY-NC 4.0; Yi et al., *Nucleic Acids Res.* (2026), doi:10.1093/nar/gkag1147. Referenced via outbound portal link and literature citation only; zero CC BY-NC derivative fields are redistributed.

---

## 5. GPL-3.0 External Benchmark Baselines (Evaluated Out-of-Process Only)

- **HemoPI2 (v1.3):** GPL-3.0 (https://github.com/raghavagps/hemopi2); Rathore et al., *Protein Sci.* (2025). Invoked solely in isolated offline evaluation scripts to measure same-split benchmark performance; not linked into or redistributed with PepGauge server code.
- **Multi_CycGT:** GPL-3.0 (https://github.com/hongliangduan/Multi_CycGT); Cao et al., *J. Chem. Inf. Model.* (2024). Invoked solely in offline evaluation scripts; not linked into or redistributed with PepGauge.

---

## 6. US Federal Government Works & Public Regulatory Sources

- **US FDA Drugs@FDA NDA/BLA Clinical Pharmacology Reviews:** US Federal Government works (17 U.S.C. § 105), linked directly via official application URLs (`https://www.accessdata.fda.gov/scripts/cder/daf/index.cfm?event=overview.process&ApplNo=...`).
- **NLM DailyMed SPL:** Manufacturer-submitted prescribing information hosted by the US National Library of Medicine (https://dailymed.nlm.nih.gov/). PepGauge stores strictly factual numeric PK observations and official `setid` hyperlinks without reproducing narrative label text.

---

## 7. Self-Hosted Web Fonts (SIL Open Font License 1.1)

To ensure zero third-party CDN tracking requests, the PepGauge web interface self-hosts Latin WOFF2 subsets of the following open-source typefaces under `v33_upgrade/web/static/fonts/`:

- **Source Serif 4** (Regular/Semibold/Bold Latin WOFF2): Copyright 2014–2024 Adobe (http://www.adobe.com/), with Reserved Font Name 'Source'. Licensed under the SIL Open Font License, Version 1.1 (https://scripts.sil.org/OFL).
- **IBM Plex Sans & IBM Plex Mono** (Regular/Medium/Semibold/Bold Latin WOFF2): Copyright © 2017–2024 IBM Corp., with Reserved Font Name 'Plex'. Licensed under the SIL Open Font License, Version 1.1 (https://scripts.sil.org/OFL).
