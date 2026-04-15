##############################################
###  Introduce mutations into GPCR system  ###
##############################################

# Code to introduce mutations into a GPCR-ligand-Gprotein system, 
# solvated ionized and embedded in a membrane, using charmm.

# Split your sysmtem into different parts:
# protein, membrane, solvent, ions, ligand, gprot, etc. 
# If the total waters are above 10000, separate them into different files, 
# for example waters_part1.pdb, waters_part2.pdb, etc.
 
# Prepare the mutations you want to introduce, in a .pkl file:
# with the format of a dictionary with the keys "residues", "positions", "originals", 
# with the lists of the original residues, positions and originals for each MV.

# Edit the XXX variables in the code, such as the input path to the .pkl file, 
# the output path for the built systems, the paths to the different components 
# of the system (protein, membrane, solvent, ions, ligand, gprot), and the paths
# to the topologies and parameters files.

# Charmm parameters and topolgies can be downloaded from the Charmm website: https://www.charmm.org/charmm-gui/downloads/


#### Run file
# cd /data/gpcr/mlopez/variants/Obelisk/GLP1R/code/14_active_wooten
# conda activate /data/gpcr/mlopez/envs/htmd
# nohup python3 1_MV_system_build_ori.py > MV_system_build_0.log &


import sys
# import pandas as pd
from htmd.ui import *
from htmd import _disableWarnings
from htmd.builder.builder import removeAtomsInHull
# import pandas as pd
import os
import pickle as pkl
import shutil
import numpy as np
import pandas as pd
import re

def three_to_one_raw(threeAA):
    """From ALA to A"""
    three_to_one_letter = {
    'ala': 'A',  # Alanine
    'arg': 'R',  # Arginine
    'asn': 'N',  # Asparagine
    'asp': 'D',  # Aspartic Acid
    'cys': 'C',  # Cysteine
    'glu': 'E',  # Glutamic Acid
    'gln': 'Q',  # Glutamine
    'gly': 'G',  # Glycine
    'his': 'H',  # Histidine
    'hsd': 'H',  # Histidine
    'hse': 'H',  # Histidine
    'hsp': 'H',  # Histidine
    'ile': 'I',  # Isoleucine
    'leu': 'L',  # Leucine
    'lys': 'K',  # Lysine
    'met': 'M',  # Methionine
    'phe': 'F',  # Phenylalanine
    'pro': 'P',  # Proline
    'ser': 'S',  # Serine
    'thr': 'T',  # Threonine
    'trp': 'W',  # Tryptophan
    'tyr': 'Y',  # Tyrosine
    'val': 'V'   # Valine
    }
    return three_to_one_letter[threeAA.lower()]


# Load mutations 
inputPath='/path_to_mutations/' # XXX
with open(inputPath+'mutations.pkl', 'rb') as f: # XXX
    mut_data= pkl.load(f) # all the mutations to be built
resnames= mut_data["residues"]
residues=mut_data["positions"]
originals = mut_data["originals"]

# Ex, only one mutation A92P, then the lists would be:
# resnames= ["ALA"]
# residues=["92"]
# originals = ["ASP"]

print(resnames, residues, originals)

inputs_path='/path_to_input_pdbs/' # XXX
output_path='/sysBuild/' # XXX

# path to the folder with parameters
topparpath = '/toppar' # XXX
toposfilenames = ['top_all36_prot.rtf','top_all36_na.rtf','top_all36_lipid.rtf','top_all36_carb.rtf','top_all36_cgenff.rtf','waterions.rtf']
paramsfilenames = ['par_all36m_prot.prm','par_all36_na.prm','par_all36_lipid.prm','par_all36_carb.prm','par_all36_cgenff.prm','waterions.prm']
topo = toposfilenames
param = paramsfilenames
topos = [os.path.join(topparpath,file) for file in toposfilenames]
params = [os.path.join(topparpath,file) for file in paramsfilenames]

#GPCR pdb
prot = Molecule(inputs_path +'/proa.pdb')


for (pos, alt, org) in zip(residues, resnames, originals):
    if int(pos)>=31 and int(pos)<=426: # XXX, only mutate residues in the range of the protein sequence, adjust if needed

      #check if outfolder already exist and has structure.pdb created
      outFolder=output_path+'sysbuild' + three_to_one_raw(org) + pos + three_to_one_raw(alt)
      structure_path = os.path.join(outFolder, "structure.pdb")
      if os.path.isdir(outFolder) and os.path.isfile(structure_path):
          print(f"\nSystem {org.upper()}{pos}{alt.upper()} already built\n")
      else:

        print(f'\n ### Building {org.upper()}{pos}{alt.upper()}### ')
        prottemp = prot.copy()
        print(f'resid {pos} {alt.upper()}')
        prottemp.mutateResidue('resid ' + pos, alt.upper()) # introduce mutation
        prota = proteinPrepare(prottemp, pH=7.4)
        prota.set('segid', 'A', sel='all')

        # Add PDBs of different components
        mol = Molecule()
        mol.append(prota)
        lipids = Molecule(inputs_path +'/memb.pdb') # membrane
        lipids.set('segid', 'MEMB', sel='all')

        solv0 = Molecule(inputs_path +'/waters_partMW.pdb') # solvs
        solv0.set('segid', 'SLV0', sel='all')
        solv1 = Molecule(inputs_path +'/waters_partWAT.pdb') 
        solv1.set('segid', 'SLV1', sel='all')
        solv2 = Molecule(finputs_path +'/waters_part0.pdb')
        solv2.set('segid', f'SLV2', sel='all')
        solv3 = Molecule(finputs_path +'/waters_part1.pdb')
        solv3.set('segid', f'SLV3', sel='all')
        solv4 = Molecule(finputs_path +'/waters_part2.pdb')
        solv4.set('segid', f'SLV4', sel='all')
        solv5 = Molecule(finputs_path +'/waters_part4.pdb')
        solv5.set('segid', f'SLV5', sel='all')
        solv6 = Molecule(finputs_path +'/waters_part5.pdb')
        solv6.set('segid', f'SLV6', sel='all')
        solv7 = Molecule(finputs_path +'/waters_part6.pdb')
        solv7.set('segid', f'SLV7', sel='all')
        solv8 = Molecule(finputs_path +'/waters_part8.pdb')
        solv8.set('segid', f'SLV8', sel='all')
        solv9 = Molecule(finputs_path +'/waters_part9.pdb')
        solv9.set('segid', f'SLV9', sel='all')
        solv10 = Molecule(finputs_path +'/waters_part10.pdb')
        solv10.set('segid', f'SLV10', sel='all')
        solv11 = Molecule(finputs_path +'/waters_part12.pdb')
        solv11.set('segid', f'SLV11', sel='all')
        solv12 = Molecule(finputs_path +'/waters_part13.pdb')
        solv12.set('segid', f'SLV12', sel='all')
        solv13 = Molecule(finputs_path +'/waters_part14.pdb')
        solv13.set('segid', f'SLV13', sel='all')
        solv14 = Molecule(finputs_path +'/waters_part16.pdb')
        solv14.set('segid', f'SLV14', sel='all')
        solv15 = Molecule(finputs_path +'/waters_part17.pdb')
        solv15.set('segid', f'SLV15', sel='all')
        solv16 = Molecule(finputs_path +'/waters_part18.pdb')
        solv16.set('segid', f'SLV16', sel='all')
        solv17 = Molecule(finputs_path +'/waters_part20.pdb')
        solv17.set('segid', f'SLV17', sel='all')
        solv18 = Molecule(finputs_path +'/waters_part21.pdb')
        solv18.set('segid', f'SLV18', sel='all')
        solv19 = Molecule(finputs_path +'/waters_part22.pdb')
        solv19.set('segid', f'SLV19', sel='all')
        solv20 = Molecule(finputs_path +'/waters_part24.pdb')
        solv20.set('segid', f'SLV20', sel='all')
        solv21 = Molecule(finputs_path +'/waters_part25.pdb')
        solv21.set('segid', f'SLV21', sel='all')
        solv22 = Molecule(finputs_path +'/waters_part26.pdb')
        solv22.set('segid', f'SLV22', sel='all')
        solv23 = Molecule(finputs_path +'/waters_part28.pdb')
        solv23.set('segid', f'SLV23', sel='all')
        solv24 = Molecule(finputs_path +'/waters_part29.pdb')
        solv24.set('segid', f'SLV24', sel='all')
        solv25 = Molecule(finputs_path +'/waters_part30.pdb')
        solv25.set('segid', f'SLV25', sel='all')
        solv26 = Molecule(finputs_path +'/waters_part32.pdb')
        solv26.set('segid', f'SLV26', sel='all')
        solv27 = Molecule(finputs_path +'/waters_part33.pdb')
        solv27.set('segid', f'SLV27', sel='all')
        solv28 = Molecule(finputs_path +'/waters_part34.pdb')
        solv28.set('segid', f'SLV28', sel='all')        

        ligand = Molecule(inputs_path +'/lig.pdb') # ligs
        ligand.set('segid', 'GLP1', sel='all')

        gprot1 = Molecule(inputs_path +'/gprot1.pdb') # gprots
        gprot1.set('segid', 'GP1', sel='all')
        gprot2 = Molecule(inputs_path +'/gprot2.pdb')
        gprot2.set('segid', 'GP2', sel='all')
        gprot3 = Molecule(inputs_path +'/gprot3.pdb')
        gprot3.set('segid', 'GP3', sel='all')

        #here the protein is put into a membrane that i got from previous experiments and solvated consistently over the Z-coordinate
        mol.append(lipids, collisions=False)
        mol.append(solv0, collisions=False)
        mol.append(solv1, collisions=False)
        mol.append(solv2, collisions=False)
        mol.append(solv3, collisions=False)
        mol.append(solv4, collisions=False)
        mol.append(solv5, collisions=False)
        mol.append(solv6, collisions=False)
        mol.append(solv7, collisions=False)
        mol.append(solv8, collisions=False)
        mol.append(solv9, collisions=False)
        mol.append(solv10, collisions=False)
        mol.append(solv11, collisions=False)
        mol.append(solv12, collisions=False)
        mol.append(solv13, collisions=False)
        mol.append(solv14, collisions=False)
        mol.append(solv15, collisions=False)
        mol.append(solv16, collisions=False)
        mol.append(solv17, collisions=False)
        mol.append(solv18, collisions=False)
        mol.append(solv19, collisions=False)
        mol.append(solv20, collisions=False)
        mol.append(solv21, collisions=False)
        mol.append(solv22, collisions=False)
        mol.append(solv23, collisions=False)
        mol.append(solv24, collisions=False)
        mol.append(solv25, collisions=False)
        mol.append(solv26, collisions=False)
        mol.append(solv27, collisions=False)
        mol.append(solv28, collisions=False)
        mol.append(ligand, collisions=False)
        mol.append(gprot1, collisions=False)
        mol.append(gprot2, collisions=False)
        mol.append(gprot3, collisions=False)

        # built and save system
        bmol = charmm.build(mol, topo=topos, param=params, saltconc=0.15, outdir=outFolder)
        print('Done\n')


    else:
       print(f'\n System {org.upper()}{pos}{alt.upper()} not in model, skipping...')
       continue
    

