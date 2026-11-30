# Clinical 17-Peptide Reference Benchmark (`case17`)

## Overview

This directory contains the machine-readable reference benchmark tables for **17 marketed clinical peptide therapeutics** spanning linear peptides, disulfide-bridged peptides, macrocycles, fatty-acylated GLP-1/GIP analogues, lipopeptides, echinocandins, and basal insulin analogues:

> Leuprolide, Bivalirudin, Glucagon, Teriparatide, Exenatide, Liraglutide, Semaglutide, Tirzepatide, Cyclosporine A, Oxytocin, Octreotide, Linaclotide, Ziconotide, Daptomycin, Caspofungin, Insulin detemir, Insulin degludec.

Reference clinical pharmacokinetic values (half-life $t_{1/2}$, plasma protein binding PPB, permeability, and dosing context) were curated from public US FDA prescribing information (DailyMed SPL / Drugs@FDA).

## Directory Contents

- `data/case17_reference_values.tsv` — Curated clinical reference PK values and regulatory label context for the 17 marketed peptides.
- `data/case17_platform_predictions.tsv` — Full historical platform predictions exported across endpoints.
- `data/case17_comparison_base.tsv` — Joined reference-vs-prediction comparison table.
- `data/key_endpoints.json` — Key endpoint subset extracted for visualization in the Peptide OmniPanel web interface (`Case17` parity view).

## Usage Note

All computational predictions are provided strictly for early preclinical academic research (`internal_research_only`) and must not be used for clinical, diagnostic, or regulatory decision-making.
