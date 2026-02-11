# GPCRVP

> GPCR Variant Predictor — feature extraction and LOOCV optimization for GPCR variants.

## Overview

This repository contains code and data for extracting GPCR-specific features from WT molecular dynamics simulations (MDs) and MV minimized poses. This features were combined with standalone predictors REVEL and AlphaMissense to build different regression models running leave-one-out cross-validation (LOOCV) optimization to test performance on GLP1R variants. 

The best performing model, GPCRvp, combines GPCR-specific features with REVEL and AlphaMissense. Code to compute GPCRvp predictions on all human GLP1R MVs is also provided. 

## Repository structure

- `data/` : inputs and generated outputs
  - `inputs/` : source inputs (e.g. location substitution matrices)
  - `outputs/` : results and intermediate files (feature tables, predictions)

- `code/` : analysis scripts and notebooks
  - `allosteric_network.py` : for allosteric network feature computation
  - `ligand_gprot_contacts.py`, `contacts.sh` : for ligad/Gprot and global/local conectivity features computation
  - `extract_features.py` : final feature extraction utilities
  - `LOOCV_optimization.ipynb` : notebook performing LOOCV optimization and evaluation of internal and external datasets.
  - `new_prediction.ipynb` : notebook computing the prediction for human observed GLP1R MVs.



## Quick usage
To compute GPCRvp on a set of mutants:

1. Run WT MDs and minimize mutated poses. 

2. Obtain required files before feature extraction: `code/allosteric_network.py`, `code/ligand_gprot_contacts.py` and `code/contacts.py`.

3. Run feature extraction (`code/extract_features`) to produce table with computed features, saved in `data/outputs/`. `receptorInfo` should be filled in with:

- The paths of the WT MD's psf and xtc
- The output of GetContacts for WT (`code/ligand_gprot_contacts.py`)
- The output from Alloviz for WT  (`code/allosteric_network.py`)
- CSV file with a first column 'Var' with the MVs to analyse, format A100T
- The path to the minimized poses for all MVs (format sysminA100T) containing 
  the output.pdb of each minimized pose 
- The output of GetContacts for the minimized poses (`code/contacts.sh`)
- The output path to save the pkl with the MV neighbours computation
- The output path for the final pkl and csv files where the final features of each MV will be stored

4. Compute new predictions following `code/new_prediction.ipynb` using model optimized in Optimization performed in `code/LOOCV_optimization.ipynb` 




## Dependencies
To run GPCRvp optimization and compute new predictions a conda environment required:

```bash
conda env create -f environment.yml
conda activate GPCRvp
```

For allosteric network and conectivity features Alloviz (https://github.com/frannerin/AlloViz) and GetContacts (https://github.com/getcontacts/getcontacts) independent repos are required. 

## Outputs
Generated feature tables and predictions are placed under `data/outputs/predictions_human.csv`, organized by analysis, ex: human predictions `data/new_prediction/`.

