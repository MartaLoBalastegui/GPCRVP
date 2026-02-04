# GPCRVP

> GPCR Variant Predictor — feature extraction and LOOCV optimization for GPCR variants.

## Overview

This repository contains code and data for extracting features from GPCR structures/sequences and running leave-one-out cross-validation (LOOCV) optimization to evaluate variant prediction models. It was used to generate feature tables and predictions for GLP1R and related datasets.

## Repository structure

- `code/` : analysis scripts and notebooks
  - `extract_features.py` : feature extraction utilities
  - `allos_paths_togdp.py` : allosteric path utilities
  - `wt_getcontacts.py`, `getContacts_of_minimizations.sh` : contact analysis tools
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
# open the notebook
jupyter lab code/LOOCV_optimization.ipynb

# or run a script (adjust arguments as needed)
python code/extract_features.py
```

## Dependencies

Recommended: Python 3.8+ and common data-science packages such as `pandas`, `numpy`, `scikit-learn`, and `jupyter`. If you maintain a `requirements.txt`, install with:

```bash
pip install -r requirements.txt
```

## Outputs

Generated feature tables and predictions are placed under `data/outputs/`, organized by analysis (for example, `extract_features/GLP1R_human/` and LOOCV outputs).

## Next steps / Suggestions

- Add a `requirements.txt` (or `environment.yml`) to pin dependencies.
- Document any script-specific command-line arguments in the top of each script or in a `docs/` folder.
- Add example input files or a small test dataset for quick verification.

## Contact

Project files maintained in this workspace. For questions, inspect the scripts in `code/` and the `LOOCV_optimization.ipynb` notebook.
