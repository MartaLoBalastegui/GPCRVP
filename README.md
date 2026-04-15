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
  - `MV_system_build.py` : builds GPCR-ligand-Gprotein systems with mutations using CHARMM and HTMD
  - `allosteric_network.py` : for allosteric network feature computation
  - `ligand_gprot_contacts.py`, `contacts.sh` : for ligad/Gprot and global/local conectivity features computation
  - `extract_features.py` : final feature extraction utilities
  - `LOOCV_optimization.ipynb` : notebook performing LOOCV optimization and evaluation of internal and external datasets.
  - `new_prediction.ipynb` : notebook computing the prediction for human observed GLP1R MVs.

## MV System Building

`code/MV_system_build.py` introduces mutations into a GPCR-ligand-Gprotein system solvated, ionized and embedded in a membrane using CHARMM.

### Input Requirements

1. **Mutation file** (`mutations.pkl`): Dictionary with keys:
   - `"residues"`: list of residue names (e.g., `["ALA"]`)
   - `"positions"`: list of positions (e.g., `["92"]`)
   - `"originals"`: list of original residues (e.g., `["ASP"]`)

2. **System components** (PDB files):
   - `gpcr.pdb`: protein structure
   - `memb.pdb`: membrane
   - `waters_part*.pdb`: solvent (split into multiple files if >10,000 waters)
   - `lig.pdb`: ligand
   - `gprot*.pdb`: G-protein subunits

3. **CHARMM topologies and parameters**: Available from https://www.charmm.org/charmm-gui/downloads/

### Usage

Edit the following variables in `MV_system_build.py`:
- `inputPath`: path to `mutations.pkl`
- `inputs_path`: path to input PDB files
- `output_path`: output directory for built systems
- `topparpath`: path to CHARMM topology and parameter files
- Residue range filter (default: 31-426, for PDB:6X18 GLP1R-GLP1-Gs)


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

