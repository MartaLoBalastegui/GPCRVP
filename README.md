# GPCRVP

> GPCR Variant Predictor — feature extraction and LOOCV optimization for GPCR variants.

## Overview

This repository contains code and data for extracting features from GPCR WT MDs and MV minimized poses and running leave-one-out cross-validation (LOOCV) optimization to evaluate variant prediction models. It was used to generate feature tables and predictions for GLP1R training, internal and external datasets.

## Repository structure

- `code/` : analysis scripts and notebooks
  - `extract_features.py` : feature extraction utilities
  - `allos_paths_togdp.py` : allosteric networks utilities
  - `wt_getcontacts.py`, `getContacts_of_minimizations.sh` : GetContact analysis tools
  - `LOOCV_optimization.ipynb` : notebook performing LOOCV optimization and evaluation
- `data/` : inputs and generated outputs
  - `inputs/` : source inputs (e.g. `GPCRtm.csv`)
  - `outputs/` : results and intermediate files (feature tables, predictions)

See the notebook [code/LOOCV_optimization.ipynb](code/LOOCV_optimization.ipynb) for the main analysis workflow and example usage.

## Quick usage

1. Prepare inputs under `data/inputs/` (e.g., sequence/structure lists and CSVs expected by the scripts).
2. Run feature extraction (scripts in `code/`) to produce feature CSVs in `data/outputs/`.
3. Open and run the `LOOCV_optimization.ipynb` notebook to perform model selection and evaluation.

Example (from repository root):

```bash
# Extract features
python code/extract_features.py

# open the notebook to optimize models
jupyter lab code/LOOCV_optimization.ipynb
```

## Dependencies

Recommended: Python 3.8+ and common data-science packages such as `pandas`, `numpy`, `scikit-learn`, and `jupyter`. If you maintain a `requirements.txt`, install with:

```bash
pip install -r requirements.txt
```

## Outputs

Generated feature tables and predictions are placed under `data/outputs/`, organized by analysis (for example, `extract_features/GLP1R_human/` and LOOCV outputs).

