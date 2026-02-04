#####################################################
# Extract all features for a set of  given MVs      # 
#####################################################

#####################################################
# Marta Lopez-Balastegui
# 2026-IMIM
#####################################################

# The precomputed data needed to run this code is:

# WT MDs:
# - The paths of the WT psf and xtc (extracted from GPCRmd entry 1861, 3 reps)
# - The output of GetContacts for WT (/code/wt_getcontacts.py)    -> for ligand and G-prot contacts
# - The output from Allovizn for WT  (/code/allos_paths_togdp.py) -> for allosteric network

# MVs minimizations:
# - csv file with a FIRST column 'Var' with the MVs to analyse, format A100T
# - The path to the minimized poses for all MVs (format sysminA100T) containing 
#   the output.pdb of each minimized pose 
# - The output of GetContacts for the minimized poses, after previous step, 
#   (/code/getContacts_of_minimizations.sh)  -> for connectivity 


# - The output path to save the pkl with the neighbours computation
# - The output path for the resulting pkl and csv files where the final features of each MV will be stored

# This information should be introduced in receptorInfo dictionary.


# The output of this script is a pkl and a csv with the features of all the MVs of the set.


######## To run this file:
# cd /GPCRVP/code
# conda activate obelisk

### TRAINING  (58)
# python3 extract_features.py --name train  --neig --prot glp1r --states active > glp1r_active_train.log 
### INTERNAL VALIDATION (15)
# python3 extract_features.py --name test_internal   --neig --prot glp1r --states active > glp1r_active_test_internal.log 
### EXTERNAL VALIDATION (35)
# python3 extract_features.py --name test_external --neig --prot glp1r --states active > glp1r_active_test_external.log 
### HUMAN (174)
# python3 extract_features.py --name human  --neig --prot glp1r --states active > glp1r_active_human.log


import sys
from Bio.Align import substitution_matrices
import pandas as pd
import os
from scipy.stats import linregress
import seaborn as sns
import matplotlib.pyplot as plt
import numpy as np
from sklearn.metrics import r2_score
from sklearn.linear_model import LinearRegression
from matplotlib.lines import Line2D
import seaborn as sns
from matplotlib.colors import Normalize
from matplotlib import cm
from matplotlib.colors import to_rgba
import json
import csv
import re
import MDAnalysis as mda
from MDAnalysis.analysis import distances
import mdtraj as md
import pickle as pkl
import inspect
import argparse

#######################
# Functions
#######################

#### 0. Utils ####
def print_feature(variable, text=False):
    """Print the final feature value"""
    if not text:
        # Get the name of the calling function
        caller_function_name = inspect.stack()[1].function
        # Extract the initial part from the calling function's name
        feature_name = caller_function_name.split('_')[0]
        print(f'-> {feature_name.capitalize()}: {variable}')
    else:
        print(f'-> {text}: {variable}')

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

def three_to_one_pos(res):
    """From the value type ASN:100 transform it to N100"""
    three_to_one_letter = {
    'Ala': 'A',  # Alanine
    'Arg': 'R',  # Arginine
    'Asn': 'N',  # Asparagine
    'Asp': 'D',  # Aspartic Acid
    'Cys': 'C',  # Cysteine
    'Glu': 'E',  # Glutamic Acid
    'Gln': 'Q',  # Glutamine
    'Gly': 'G',  # Glycine
    'His': 'H',  # Histidine
    'Hsd': 'H',  # Histidine
    'Hse': 'H',  # Histidine
    'Hsp': 'H',  # Histidine
    'Ile': 'I',  # Isoleucine
    'Leu': 'L',  # Leucine
    'Lys': 'K',  # Lysine
    'Met': 'M',  # Methionine
    'Phe': 'F',  # Phenylalanine
    'Pro': 'P',  # Proline
    'Ser': 'S',  # Serine
    'Thr': 'T',  # Threonine
    'Trp': 'W',  # Tryptophan
    'Tyr': 'Y',  # Tyrosine
    'Val': 'V'   # Valine
    }
    threeVal=res[0:3]
    threeVal_aux=threeVal[0] + threeVal[1].lower() + threeVal[2].lower()
    num=res[4:]
    return three_to_one_letter[threeVal_aux]+num

def get_data_dic(project, receptor):
    section=os.path.abspath(os.path.join(os.getcwd(), os.pardir))
    print(project)
    receptorInfo={  'GLP1R':    {'active':{
                                    'dyn_md':1861,
                                    'psf':'/DATA/protwis/sites/files/Dynamics/dyn2090/22967_dyn_1861.psf',
                                    'pdb':'/data/gpcr/mlopez/variants/Obelisk/GLP1R/data/inputs/9_MDs/structure_6X18_active_edited_new.pdb',#gprot chain renamed
                                    'traj':'/DATA/protwis/sites/files/Dynamics/dyn2090/22964_trj_1861.xtc',
                                    'contact_ids':{'gpcr':'P', 'lig':'L', 'gprot':'G'}, # in WT lig contacts

                                    # 'path_min_systems':'/users/gpcr/mlopez/variants/Obelisk/GLP1R/data/outputs/12_active_MVs/sysMin/',
                                    'path_min_systems':'/users/gpcr/mlopez/variants/Obelisk/GLP1R/data/outputs/11_human_MVs/sysMin/',
                                    # 'path_min_systems':'/users/gpcr/mlopez/variants/Obelisk/GLP1R/data/outputs/13_active_MVs_validation_set/sysMin/',
                                    # 'path_min_systems':'/users/gpcr/mlopez/variants/Obelisk/GLP1R/data/outputs/14_active_wooten/sysMin/',

                                    'min_gpcr_chain':'A', # check the chain ID of the min poses, to compute neighbours

                                    # 'getContacts_path_min_systems': '/data/gpcr/mlopez/variants/Obelisk/common/data/outputs/extract_features/GLP1R/active/getContacts_minimizations/',
                                    'getContacts_path_min_systems': '/data/gpcr/mlopez/variants/Obelisk/common/data/outputs/extract_features/GLP1R/active_human/getContacts_minimizations/',
                                    # 'getContacts_path_min_systems': '/data/gpcr/mlopez/variants/Obelisk/common/data/outputs/extract_features/GLP1R/active_validation/getContacts_minimizations/',
                                    # 'getContacts_path_min_systems': '/data/gpcr/mlopez/variants/Obelisk/common/data/outputs/extract_features/GLP1R/active_wooten/getContacts_minimizations/', 

                                    'num_shortest_paths':100,                                    
                                    'shortest_path_freqs':'/data/gpcr/mlopez/software/shortest_pathways/data/outputs/GLP1R_endogenous/6X18/',
                                    'shortest_path_freqs_ligChain':'P' # check the ligand/peptide chain in shortest path freqs file 
                                    },
                                'inputs':{
                                    # 'inputs_path_0':project+'/'+receptor+'/data/inputs/12_active_MVs/', # path of next row's file
                                    # 'mvsCSVfile_crystal':'datadf.csv',# already filtered -> only crystal MVs, dataframe with col 'Var' with MVs to analyse as 'A108T'
                                    'inputs_path_0':'/data/gpcr/mlopez/variants/Obelisk/GLP1R/data/inputs/11_human_MVs/',
                                    'mvsCSVfile_crystal':'human_GLP1R_variants_to_compute.csv',
                                    # 'inputs_path_0':'/data/gpcr/mlopez/variants/Obelisk/GLP1R/data/inputs/13_active_MVs_validation_set/',
                                    # 'mvsCSVfile_crystal':'validation_mvs.csv',
                                    # 'inputs_path_0':'/data/gpcr/mlopez/variants/Obelisk/GLP1R/data/outputs/14_active_wooten/',
                                    # 'mvsCSVfile_crystal':'wooten_exp_predictions.csv',

                                    'inputs_path':section+'/data/inputs/extract_inputs/', # for gpctm and location matricices pkls
                                    'inputs_path_receptor':section+'/data/inputs/extract_inputs/'+receptor.upper()+'/', # for WT lig and gprotein contacts
                                    
                                    # 'outputs_path':section+'/data/outputs/extract_features/'+receptor.upper(),
                                    'outputs_path':section+'/data/outputs/extract_features/'+receptor.upper()+'_human',
                                    # 'outputs_path':section+'/data/outputs/extract_features/'+receptor.upper()+'_validation',
                                    # 'outputs_path':section+'/data/outputs/extract_features/'+receptor.upper()+'_wooten',
                                     
                                    # 'output_neigh_pkl':section+'/data/inputs/extract_inputs/'+receptor.upper()+'/', 
                                    'output_neigh_pkl':section+'/data/inputs/extract_inputs/'+receptor.upper()+'_human/',
                                    # 'output_neigh_pkl':section+'/data/inputs/extract_inputs/'+receptor.upper()+'_validation/', 
                                    # 'output_neigh_pkl':section+'/data/inputs/extract_inputs/'+receptor.upper()+'_wooten/',
                                    }
                                },
                 }
    return receptorInfo

#### 1. Subtitution matrix blosum 62 and GPCRtm ####
def blosum62_compute(org, alt, matrix):
    """ Get the blosum62 sustitution value"""  
    print('\n1. Extract Blosum62')    
    feature = matrix.get((org, alt), matrix.get((org, alt)))
    if not feature:
        feature=0 # they get 0 in the matrix
    print_feature(feature)
    return feature

#### 2. Subtitution matrix GPCRtm ####
def gpcrtm_compute(org,alt,gpcrtmdf):
    """Get the GPCRtm matrix substitution value"""
    print('\n2. Extract GPCRtm') 
    feature=gpcrtmdf.loc[org,alt]
    if feature=='x':
        feature=gpcrtmdf.loc[alt,org] 
    print_feature(feature)
    return float(feature)


#### 3. Helix breaker ####
def helixBreaker_compute(org, alt):
    """   
    Check if the presence of helix breakers PRO (P) or GLY (G):
        Org and alt are helix breakers, no penalty.
        Org and alt are not helix breakers, no penalty.
        Org is a helix breaker and alt no, or the other way around, penalty.
    """
    print('\n3. Extract Helix Breaker') 
    feature=None # value to store if the change breaks and helix (1) or not (0)

    # Define a list of amino acids known to disrupt alpha helices
    helix_breakers = ['P', 'G']

    # Check if original residue is not an helix breaker but alternative amino acid is 
    if org not in helix_breakers and alt in helix_breakers:
        print(f'\t\t- Helix breaker substitution.')
        feature= 1  # Helix breaker substitution
    elif alt not in helix_breakers and org in helix_breakers:
        print(f'\t\t- Helix breaker substitution.')
        feature= 1
    else:
        print(f'\t\t- No helix breaker substitution or both are helix breakers.')
        feature= 0  # Not a helix breaker substitution
    print_feature(feature)
    return feature

def helixBreaker_compute_old(org, alt, pos, receptor_gpcrmdDic):
    """
    1. First we check if the residue is in the TM region (the GPCRnum has only one integer before the ‘x’). If the 
    residue is in a loop, we put no penalty.
    
    2.If it is a TM residue, then we check if the presence of helix breakers PRO (P) or GLY (G):
        Org and alt are helix breakers, no penalty.
        Org and alt are not helix breakers, no penalty.
        Org is a helix breaker and alt no, or the other way around.
    """
    print('\n3. Extract Helix Breaker') 
    feature=None # value to store if the change breaks and helix (1) or not (0)
    tm=False
    # check if mv have gpcrnum and its data     
    gpcr_pdb=receptor_gpcrmdDic['gpcr_pdb'] #  {'1x23': '103-C-GLN', '1x24': '104-C-GLU', ...}

    print(f'\t3.1. Check if residue is located in TM region:')
    for key, value in gpcr_pdb.items():
        posData=value.split('-')
        resThree=posData[-1]
        
        if pos==int(posData[0]) and org==three_to_one_raw(resThree):
            print(f'\t\t- GPCRnum for {org}{pos}: {key}')
            # check if the first part of the gpcrnum is a single number, so its a TM residue
            gpcrnumData=key.split('x')
            if len(gpcrnumData[0])==1:
                print(f'\t\t- TM residue, check if its breaking the helix.\n')
                tm=True
            else:# not part of the TM region
                print(f'\t\t- Loop residue.\n')
                feature= 0

    if not tm and not feature: # no gprc number for this res+position
        print(f'\t\t- Not GPCRnum for this residue.\n')
        feature= 0

    elif feature != 0: # TM residue, check if the residue is in TM region check if it breaks the helix
        print(f'\t3.2. Check if the substituion suppose a helix break:')
        # Define a list of amino acids known to disrupt alpha helices
        helix_breakers = ['P', 'G']

        # Check if original residue is not an helix breaker but alternative amino acid is 
        if org not in helix_breakers and alt in helix_breakers:
            print(f'\t\t- Helix breaker substitution.')
            feature= 1  # Helix breaker substitution
        elif alt not in helix_breakers and org in helix_breakers:
            print(f'\t\t- Original residue is a helix breaker but the subtitution no.')
            feature= 1
        else:
            print(f'\t\t- No helix breaker substitution or both are helix breakers.')
            feature= 0  # Not a helix breaker substitution
    print_feature(feature)
    return feature


#### 4. Change of charge ####
def changeCharge_compute(org, alt):
    """Compute the difference of charge org-alt"""
    print('\n4. Extract Change of Charge') 
    feature=None # value to store if there is a change in charge (1) or not (0)
    
    # Define dictionaries to map amino acids to their charges
    aa_charges = {
        'A': 0, 'C': 0, 'D': -1, 'E': -1,
        'F': 0, 'G': 0, 'H': 1, 'I': 0,
        'K': 1, 'L': 0, 'M': 0, 'N': 0,
        'P': 0, 'Q': 0, 'R': 1, 'S': 0,
        'T': 0, 'V': 0, 'W': 0, 'Y': 0
    }

    # Check if both reference and alternative amino acids are in the dictionary
    if org in aa_charges and alt in aa_charges:
        feature=aa_charges[alt]-aa_charges[org]
    print_feature(feature)
    return feature


#### 5. Orientation value ####
def is_memebrane_oriented(position, res, u, dist=4.0):
    """Given the sequence position of the residue check if its in contact with the membrane or not"""
    memOriented=False

    # Select atoms of interest
    residue_selection = "resname "+ res +" and resid "+position
    lipid_selection = "resname POPC"  # Lipid molecules

    residue_atoms = u.select_atoms(residue_selection)
    lipid_atoms = u.select_atoms(lipid_selection)

    # print('residue_selection', residue_selection) # XXXX we may need to plot this for the H residues 

    # Compute distances between residue atoms and lipid atoms
    distances_array = distances.distance_array(residue_atoms.positions, lipid_atoms.positions, box=u.dimensions)

    # Check if any distance is less than 4 angstroms
    min_distance = distances_array.min()  # Minimum distance between any residue atom and any lipid atom
    if min_distance < dist:
        memOriented=True

    return memOriented

def contact_polar_heads(position, res, u, dist=5.0):
    """True if in contact with polar heads of the lipid and False otherwise        
    """
    headContact=False

    # VMD example: 
    # resname ARG and same residue as within 4 of (lipid and name P N O22 O21 O32 O31 O11 O12 O13 O14)
    # (lipid and name P N O22 O21 O32 O31 O11 O12 O13 O14) and within 4 of (resname ARG)

    # Select atoms of interest
    residue_selection = "resname "+ res +" and resid "+position
    lipid_selection = "resname POPC and name P N O22 O21 O32 O31 O11 O12 O13 O14 C12 C13 C14 C15"  # Lipid head atoms

    residue_atoms = u.select_atoms(residue_selection)
    lipid_atoms = u.select_atoms(lipid_selection)

    # Compute distances between residue atoms and lipid atoms
    distances_array = distances.distance_array(residue_atoms.positions, lipid_atoms.positions, box=u.dimensions)

    # Check if any distance is less than 4 angstroms
    min_distance = distances_array.min()  # Minimum distance between any residue atom and any lipid atom
    if min_distance < dist:
        headContact=True

    return headContact

def orientation_compute(org, pos, receptor_gpcrmdDic, u):
    """
    Return 'core', 'loop', 'membrane', 'polar_heads' depending on the location of the residue
    """
    print('\n5. Extract Orientation')
    feature='X'  
    gpcr_pdb=receptor_gpcrmdDic['gpcr_pdb'] #  {'1x23': '103-C-GLN', '1x24': '104-C-GLU', ...}

    for key, value in gpcr_pdb.items():
        posData=value.split('-')
        resThree=posData[-1]
        if org=='H': # XXXX in b2ar we found that HIS were HSD in the traj but HSE in the GPCRmd 
            resThree='HSD'
        else:
            resThree=posData[-1]
        if pos==int(posData[0]) and org==three_to_one_raw(resThree):
            print(f'\t5.1. Check if it is located in TM region:')
            print(f'\t\t- GPCRnum for {org}{pos}: {key}')
            # check if the first part of the gpcrnum is a single number, so its a TM residue
            gpcrnumData=key.split('x')
            if len(gpcrnumData[0])==1:
                print(f'\t\t- TM residue.\n')

                print(f'\t5.2. Check if it is in contact with membrane lipids:')
                membraneOriented=is_memebrane_oriented(str(pos),resThree,u)
                if membraneOriented: # is in contact with membrane 
                    print("\t\t- TM residue is closer than 4 angstroms to a lipid.\n")

                    print(f'\t5.3. Check if the residue is in contact with polar heads of the lipids:')
                    contactHeads=contact_polar_heads(str(pos),resThree,u)
                    if contactHeads: # also contact with polar heads   
                        print("\t\t- Residue in contact with polar heads.\n")

                        feature='polar_heads'
                            
            
                    else: # contact with lipid but not polar head
                        print("\t\t- Residue not in contact with polar heads.\n")

                        feature='membrane'
            

                else: # not in contact with membrane, TM susbtitution towards the core
                    feature='core'
                    print(f'\t\t- TM residue is not closer than 4 angstroms to any lipid (oriented to the core).')
    
                                    
            else: # not located at the TM region
                feature='loop' 
                print(f'\t\t- Non TM residue.')
        
    if feature=='X':
        print('\tWARNING: the analyzed position do not have GPCRnum.')
        feature='loop'
    print_feature(feature)
    return feature


#### 6. Location subtitution matrix ####
def location_compute(org, alt, region, residues, substitution_matrices):
    """With the order of residues and the dictionary with the substitution matrices
    for each region, return the correct value for a susbtitution in a region"""
    print('\n6. Extract Location')
    # Get the indices of the residues in the residues list
    i = residues.index(org)
    j = residues.index(alt)
    
    # Access the specific substitution matrix for the region and get the score
    feature = substitution_matrices[region][i, j]
    # print('\t',i,j,feature)
    print_feature(feature)
    return feature


#### 7. Ligand contact affectation ####
# To do this we need the _ligandContacts_freqs.csv file obtained with GetContacts, check module/ligand_contacts.py
def filter_contacts(df,chainID):
    """Filter only gpcr contacts with the specified other element (ligand or Gprot)"""
    filtered_df = df[df['residue_1'].str.startswith(chainID) | df['residue_2'].str.startswith(chainID)]
    return filtered_df

def add_lig_contacts_edit(org, pos, gpcrLetter, contactdf):
    residueLig_contact_freqs = []
    
    for indexx, roww in contactdf.iterrows(): # iterate through the list of ligand contacts 
        res1=roww['residue_1']
        res2=roww['residue_2']
        # print(res1, res2)

        if res1[0]==gpcrLetter and res2[0]==gpcrLetter: # both gpcr residues -> bad previous computation
            print('\t\tERROR both residues of same protein, check letter identification!')
            break
        elif res1[0]==gpcrLetter: # check if the first or the second residue of the contact is from the gpcr
            threeRes=res1[2:]
        elif res2[0]==gpcrLetter:
            threeRes=res2[2:]
        
        else:
            print('\t\tERROR check letter identification!')
            break
        contactRes=three_to_one_pos(threeRes) # transform the GPCR res in contactRes with ligand to one letter


        if org+str(pos)==contactRes:
            foundFreq=roww['contact_frequency']
            residueLig_contact_freqs.append(foundFreq)
            print(f'\t- Found contact of org residue with ligand: {org+str(pos)}: {foundFreq}')

    if len(residueLig_contact_freqs)>1: # there is already a value there, get the max
        print(f'\tReturning the max frequency of {residueLig_contact_freqs}')
        return max(residueLig_contact_freqs)
    elif len(residueLig_contact_freqs)==1:
        return residueLig_contact_freqs[0]
    else:
        return 0.0

def ligandContacts_compute(org, pos, gpcrLetter, dfFiltered):
    """Check if the residue in the WT is in contact with ligand and return the frequency"""
    print('\n7. Extract Ligand Contacts')
    print('Total GPCR-ligand contacts in WT:',len(dfFiltered))
    

    feature=add_lig_contacts_edit(org, pos, gpcrLetter, dfFiltered)

    print_feature(feature)
    return feature


#### 8. Gprotein contact affectation ####
# To do this we need the _gProteinContacts_freqs.csv file obtained with GetContacts, 
# check module/gprotein_contacts.py
def gprotein_contacts_compute(org, pos, gpcrLetter, dfFiltered):
    """Check if the residue in the WT is in contact with ligand and return the frequency"""
    print('\n8. Extract G-Protein Contacts')
    print('Total GPCR-GProtein contacts in WT:',len(dfFiltered))

    feature=add_lig_contacts_edit(org, pos, gpcrLetter, dfFiltered)

    print_feature(feature)
    return feature


#### 9. Residue connectivity differences: number of different contacts WT system contacts - Mut system contacts ####
# For this feature we use the minimized poses of the mutated system -> the getContact files of each system
def build_list_of_contacts(file_path):
    """From the _freqs.tsv file get all the contacts in a list: set(Column1-colum2). 
    We use a set because the contact res1-res2 is equal to res2-res1.
    """
    data = set()
    non_interesting_contacts=['vdw', 'lhb', 'wb', 'wb2'] 
    with open(file_path, 'r', newline='') as file:
        tsv_reader = csv.reader(file, delimiter='\t')
        for row in tsv_reader:
            if not row[0].startswith('#') and row[1] not in non_interesting_contacts:  # Ignore rows starting with # and vdw contacts etc
                res1 = row[2].rsplit(":", 1)[0]
                res2 = row[3].rsplit(":", 1)[0]
                data.add(frozenset([res1, res2])) # add contacts in a set, do not consider the atoms
    return list(data)

def compute_diff(var,contactDic, gpcrChain):
    """Get the total num of contacts lost in the WT and gained in mut system. Only consider contacts
    involving the GPCR (at least one residue) and do not consider the contacts of the MV residue"""
    diff=[]
    pos=var[1:-1]
    
    # add the WT contacts (contacts are sets with two elements, so res1-res2 == res2-res1) not present in mutant contacts
    for contact in contactDic['WT']:
        has_A_chain = any(entry.startswith(gpcrChain) for entry in contact)
        has_A_pos_MV = any(entry.startswith(gpcrChain+':') and entry.split(':')[-1] == pos for entry in contact)

        if has_A_chain and not has_A_pos_MV and contact not in contactDic[var]:
            diff.append(contact)


    # now the mut contacts not present in WT
    for contact in contactDic[var]:
        has_A_chain = any(entry.startswith(gpcrChain) for entry in contact)
        has_A_pos_MV = any(entry.startswith(gpcrChain+':') and entry.split(':')[-1] == pos for entry in contact)

        if has_A_chain and not has_A_pos_MV and contact not in contactDic['WT']:
            diff.append(contact)

    print(diff)
    return len(diff)

def build_contact_dictionary(minContactsPath): 
    """With all the getContact tsv files build the dictionary: 
    {MVmin_system1:[(contact1), (contact2),...], MVmin_system2:[],...} with the _contacts.tsv files:
    Ex: {L231P: [{'G:GLU:3', 'A:TYR:152'}, {'A:LEU:144', 'A:LEU:388'}, ...],...}
    Filtering out vdw (everywhere, not very specific), lhb (weak), wb, wb2 (context-dependent; can be critical but also noisy)
    """
    # Build dictionary {MVmin_system1:[(contact1), (contact2),...], MVmin_system2:[],...} with the -freqs.tsv files
    contacts={}
    for filename in os.listdir(minContactsPath):
        file_path = os.path.join(minContactsPath, filename)
        if os.path.isfile(file_path) and filename.endswith('_contacts.tsv'): 
            # get key of dictionary -> name of variant
            if filename.count('sysmin')!=0: #ex: sysminA208T
                aux=filename.split('sysmin')
            else: #ex: sysmin118VAL
                aux=filename.split('sysmin')
            auxx=aux[1].split('_')
            varKey=auxx[0]
            contacts[varKey]=build_list_of_contacts(file_path)
            # get all the contacts in a list of tuples
    # print(contacts['WT'])

    return contacts

def residue_connectivity_different_compute(mv, contacts,gpcrChain):
    """Get the total num of contacts lost in the WT and gained in mut system. Only consider contacts
    involving the GPCR (at least one residue) and do not consider the contacts of the MV residue"""    
    
    print('\n10*. Residue connectivity differences: number of lost contacts WT + gained Mut system contacts (GPCR-mediated)') 
    ### Calculate number of different contacts between WT and mutants
    try:
        feature=compute_diff(mv,contacts,gpcrChain)
    except:
        feature=None
        print(f'\t- No data for {mv} in contact dictionary')

    print(feature, 'Different contacts')
    return feature


#### 10. Neighbours connectivity affectation ####
# We need the minimized PDB poses of all the systems
def protein_residue_from_id(topology, id_list):
    """Transform the mdtraj atom indices to set of residue objects and filter only protein residues"""
    res_list = []# list of residue objects
    for id in id_list:
        a = topology.atom(id)# get the atom object using its index
        r = a.residue# residue object
        if r not in res_list and r.is_protein:
            res_list.append(r)
    return res_list

def three_to_one_aa_aux(value, three=True):
    """If three==True transform the value type ASN transform it to N.
    If not do the inverse, from N to ASN"""
    three_to_one_letter = {
    'ala': 'A',  # Alanine
    'arg': 'R',  # Arginine
    'asn': 'N',  # Asparagine
    'asp': 'D',  # Aspartic AcidOnly considering the contacts at 5A away from mutant
    'cys': 'C',  # Cysteine
    'glu': 'E',  # Glutamic Acid
    'gln': 'Q',  # Glutamine
    'gly': 'G',  # Glycine
    'his': 'H',  # Histidine
    'hse': 'H',  # Histidine
    'hsd': 'H',  # Histidine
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
    if three: # from ASN to N
        transformed= three_to_one_letter[value.lower()]
    else:# from N to ASN
        for key, val in three_to_one_letter.items():
            if val == value.upper():
                transformed=key
    return transformed.upper()

def get_neighbors(var, filePath, gpcrchain):
    """Load a pdb file name as a mdtraj object and compute the protein residues that are
    closer than 0.5nm from variant. return the residue ids (resSeqs) of the neighbours"""
    # Load the PDB file
    print(f"\tComputing neighbours os system {var}, {filePath}:")
    traj = md.load(filePath)

    res= var[-1]
    res3=three_to_one_aa_aux(res, False)
    position=re.findall(r'\d+', var)[0]
    print('\t- Data:', position,res3)


    # Select the atoms of the variant
    if res=='H': # it cannot read HSD, transform to HIS
        var_atoms = traj.topology.select("residue "+ position+" and resname HIS")
    else:
        var_atoms = traj.topology.select("residue "+ position+" and resname "+ res3)

    # Calculate neighbors within 5 angstroms of variant
    if gpcrchain=='A':
        chain_A_atoms = traj.topology.select('chainid == 0')  # chainid 0 is usually chain A
    else:
        print('Special chain ID for the GPCR in the minimized poses, please chain it in initial info dic')
        quit()
    neighbors = md.compute_neighbors(traj, 0.5, var_atoms,chain_A_atoms)
    print('\t- Total number of neigbours atoms:', len(neighbors[0]))
    print('\t- Total neigbours atoms:', neighbors[0])
    neig_res=protein_residue_from_id(traj.topology, neighbors[0])
    residues=set()
    for element in neig_res:
        if element.resSeq != int(position): # do not consider the variant as neighbor
            residues.add(element.resSeq)    

    print(f'\t- Total number of protein neighbors: {len(residues)}\n')
    print(f'\t- Total protein neighbors: {residues}\n')
    return residues

def build_neighbours_dic(minPath,pdbMinPaths, gpcrchain):
    """ Build a dictionary with the keys as the varPos and values as a list of residues which are closer than 
    5A to the variant """
    neighbors={}
    noPDB=[]
    print('### Starting neighbour computation of all MVs...')
    for folder in pdbMinPaths:
        if folder.count('sysmin')==1 and folder.count('WT')==0:# only consider the correct folders
            # get key of dictionary -> name of variant
            aux=folder.split('sysmin')
            auxx=aux[1].split('_')
            varKey=auxx[0]
            filename=minPath+folder+'/output.pdb'
            # print(f"\t- Computing neighbors in file {filename}")
            if os.path.isfile(filename):# check if pdb exist
                neighbors[varKey]=get_neighbors(varKey, filename, gpcrchain)
            else:
                print('\t- No minimized PDB pose found for', filename, '\n')
                noPDB.append(folder)
    print(f"\tComputed neighbors dictionary:\n{neighbors}")
    if len(noPDB)>0:
        print(f'\t\tWARNING: systems without final minimized pose: {noPDB}')
    print('\tDone!\n')
    return neighbors

def check_contacts(resPos, listContacts,minGPCRchain):
    """If residue is affecting some contacts of the list add it to the list to be returned"""
    affected=[]
    
    for contact in listContacts: # [(res1-res2), (res1-res3),...]
        conPos=[]# postions of the residues of the contact
        chains=[]# chains of the contact
        for i in contact:
            conPos.append(i.split(':')[-1]) 
            chains.append(i.split(':')[0])
        matchIndex=0 
        for i in conPos:
            if str(resPos)==i:# contact affecting the nieghbor position
                if chains[matchIndex]==minGPCRchain: # check that this neighbor is a GPCR residue
                    affected.append(contact)
            matchIndex+=1
    print(f'\t\tAffected contacts: {len(affected)} - {affected}')
    print(print(f'\t\t{affected}'))
    return affected

def build_no_yes_dictionaries(contacts,neighbors,minGPCRchain):
    """Return two dictionaries: WT_neig_lost_contacts (lost in with the introduction of the 
    mutation) and WT_neig_gained_contacts (gained with the introduction of the mutation).
    ex: 'S258L': {257: [{'A:PHE:257', 'G:HSD:41'}],
                  259: [{'A:SER:261', 'A:VAL:259'}],..}"""

    no_var_yes_WT={}# contact affecting a variant neighbour is in WT but not in the mutated system
    yes_var_no_WT={}# contact affecting a variant neighbour is in mutated system but not in WT

    print('### Computing neighbours contact differences for al MVs...')
    for variant, neigList in neighbors.items(): # {mv:[neig1, neig2,..],...}
        WTfreqs=contacts['WT'] # list of contacts of the WT residue, which are set(res1-res2)
        varfreqs=contacts[variant] # list of contacts of the MV residue
        
        inWTDic={}
        inVarDic={}

        print('\n\t- Checking neighbors of', variant)
        for neig in neigList:        
            # Identify the contacts in WT and MUT systems in which the neighbour is present
            print(f'\tContacts of variant neighbor {neig} in WT:')
            inWT=check_contacts(neig, WTfreqs,minGPCRchain) # list of WT contacts with presence of the neighbor of the MV
            print(f'\tContacts of variant neighbor {neig} in mutated system:')
            inVar=check_contacts(neig, varfreqs,minGPCRchain) # list of mutated sys contacts with presence of the neighbor of the MV

            for element in inWT:
                print(f'\tChecking neig contacts of WT:')
                # check if this different contact is the only due to the mutation: the positions are the neigbour and the variant
                contactPos = [int(re.search(r'\d+', item).group()) for item in element]
                neigVarPos= [neig, int(variant[1:-1])] # neighbor and variant positions
                print('\t\t',contactPos, neigVarPos)
                if set(contactPos)!=set(neigVarPos): 
                    print('\t\t-> in')
                    if element not in inVar:                
                        if neig in inWTDic.keys():
                            inWTDic[neig].append(element)
                        else:
                            inWTDic[neig]=[element]
                        print(f'\t\t{element}: contact not in MV but yes in WT')
            for element in inVar:
                print(f'\tChecking neig contacts of {variant}:')
                # check if this different contact is the only due to the mutation: the positions are the neigbour and the variant
                contactPos = [int(re.search(r'\d+', item).group()) for item in element]
                neigVarPos= [neig, int(variant[1:-1])]
                print('\t\t',contactPos, neigVarPos)
                if set(contactPos)!=set(neigVarPos):
                    print('\t\t-> in')
                    if element not in inWT:
                        if neig in inVarDic.keys():
                            inVarDic[neig].append(element)
                        else:
                            inVarDic[neig]=[element]
                        print(f'\t\t{element}: contact not in WT but yes in MV')
        
        no_var_yes_WT[variant]=inWTDic
        yes_var_no_WT[variant]=inVarDic
    print(f'\tinWTDic: {inWTDic}\n')
    print(f'\tinWTDic: {inVarDic}\n')
    print('\tDone!')
    return [no_var_yes_WT, yes_var_no_WT]

def compute_diff_neigbors(noVar_yesWT, yesVar_noWT):
    """Get the total num of different contacts LOST + GAINED""" 
    total=0
    for neig, listCont in noVar_yesWT.items():
        total+=len(listCont)
    for neig, listCont in yesVar_noWT.items():
        total+=len(listCont)
    return total

def neighbours_connectivity_compute(mv, no_var_yes_WT_mv, yes_var_no_WT_mv):
    """Compute the TOTAl number of GAINED and LOST contacts in neighbour residues"""
    print('\n11. Neighbours connectivity differences: total lost contacts of WT and gained of MV in neigh contacts - Mut system neigh contacts') 
    ### Calculate number of different contacts between WT and mutants
    try:
        feature=compute_diff_neigbors(no_var_yes_WT_mv, yes_var_no_WT_mv)# {neigh1:[lits of contacts],...}
    except:
        feature=None
        print(f'\t- No data for {mv} in contact dictionary')

    print_feature(feature, 'Total gained and lost contacts in MV neighbours')
    return feature


#### 11. Allosteric network affectation ####
def build_orgXXX(value):
    """From the value type ASN:100 transform it to N100"""
    three_to_one_letter = {
    'Ala': 'A',  # Alanine
    'Arg': 'R',  # Arginine
    'Asn': 'N',  # Asparagine
    'Asp': 'D',  # Aspartic Acid
    'Cys': 'C',  # Cysteine
    'Glu': 'E',  # Glutamic Acid
    'Gln': 'Q',  # Glutamine
    'Gly': 'G',  # Glycine
    'His': 'H',  # Histidine
    'Hsd': 'H',  # Histidine
    'Hse': 'H',  # Histidine
    'Ile': 'I',  # Isoleucine
    'Leu': 'L',  # Leucine
    'Lys': 'K',  # Lysine
    'Met': 'M',  # Methionine
    'Phe': 'F',  # Phenylalanine
    'Pro': 'P',  # Proline
    'Ser': 'S',  # Serine
    'Thr': 'T',  # Threonine
    'Trp': 'W',  # Tryptophan
    'Tyr': 'Y',  # Tyrosine
    'Val': 'V'   # Valine
    }
    threeVal=value[0:3]
    threeVal_aux=threeVal[0] + threeVal[1].lower() + threeVal[2].lower()
    num=value[4:]
    return three_to_one_letter[threeVal_aux]+num

def process_allosteric_data(residCSV, ligandLetter):
    """With the shortest_path file build a dic wth the residues appearing on it and the freq
    , ex: {'P:324':1.0, 'R:284':0.98,...} """

    print(f"### Obtaining allosteric network data...\n")
    # Get set of resids present in resid col of residCSV, store them as XXX:pos
    resid={}
    for row in residCSV.index:
        resInfo=residCSV.loc[row, 'resid'] # ex: A:TYR:316
        if resInfo[0]==ligandLetter:# ligand data not necessary
            continue
        res=resInfo[2:]
        resid[build_orgXXX(res)]=residCSV.loc[row, 'rel_freq'] # ex-> Y316:0.1

    print(f'\tTotal resids in the allosteric network: {len(resid.keys())}')
    # print(resid,'\n')
    print('\tDone!')
    return resid

def allosteric_network_compute(org, pos, resids):
    """Check if the WT residue of the mv position is present in the resids list of the allosteric network. 
    If it is return the frequency"""
    print('\n12. Allosteric network affectation') 
    feature=None
    affectation=False
    matchRes=None
    for resid in resids.keys(): # ex C174
        if org+str(pos)==resid:# MV org and pos in allosteric list
            affectation=True
            matchRes=resid
            # print(f'\t Match variant {val} - with allosteric residue {matchRes}')
    if affectation:
        # if there is a match add the relfreq of the allosteric residue into the variant data csv
        feature=resids[matchRes]
        print(f'\t- Allosteric residue {matchRes} - {feature} rel frequency')
    else:
        feature=0.0

    print_feature(feature, 'Allosteric network')
    return feature


#######################
# MV class 
#######################
class MV:
    def __init__(self, mv, blosum62, gpcrtm, helixBreaker, changeCharge, orientation, location, ligandContacts, gprotContacts, residueDifferentConnectivity, neighbourConnectivity, allostericNetwork):
        self.mv = mv
        self.blosum62 = blosum62
        self.gpcrtm = gpcrtm
        self.helixBreaker = helixBreaker
        self.changeCharge = changeCharge
        self.orientation = orientation
        self.location = location 
        self.ligandContacts = ligandContacts
        self.gprotContacts = gprotContacts
        self.residueDifferentConnectivity = residueDifferentConnectivity
        self.neighbourConnectivity = neighbourConnectivity
        self.allostericNetwork = allostericNetwork

    def __repr__(self):
        return (f"MV(mv={self.mv}, blosum62={self.blosum62}, GPCRtm={self.gpcrtm}, "
                f"helixBreaker={self.helixBreaker}, changeCharge={self.changeCharge}, "
                f"orientation={self.orientation}, location={self.location}, "
                f"ligandContacts={self.ligandContacts}, gprotContacts={self.gprotContacts}, "
                f"residueDifferentConnectivity={self.residueDifferentConnectivity}, " 
                f"neighbourConnectivity={self.neighbourConnectivity}, allostericNetwork={self.allostericNetwork}"
                )


#######################
# Main
#######################

def main():
    
    ### Read args 
    parser = argparse.ArgumentParser(description="Process command line arguments.")

    # Add the --name as the job name
    parser.add_argument("--name", type=str, required=True, help="Job name to be added to the output pkl and csv.")

    # Add the --neig flag as a boolean switch
    parser.add_argument("--neig", action="store_true", help="Re-compute neighbours of each MV and store them in new pkl.")

    # Add the --prot argument (required string)
    parser.add_argument("--prot", type=str, required=True, help="Introduce the name of the preotein")

    # Add the --states argument (choice of 'active', 'inactive', or 'both')
    parser.add_argument("--states", choices=['active', 'inactive', 'both'], required=True, help="Choose a state: active, inactive, or both")

    # Add the --mvList argument (string with the MVs)
    parser.add_argument("--mvList", type=str, required=False, help="Introduce list of MVs. Ex: R227D L244V")

    # Add the --mvMins argument (location of the minimized poses)
    parser.add_argument("--mvMins", type=str, required=False, help="Introduce path of minimized poses of the MVs. Ex: /data/gpcr/shared/MLB/test_set/")

    # Add the --mvGC argument (location of the minimized poses)
    parser.add_argument("--mvGC", type=str, required=False, help="Introduce path of minimized poses of the MVs GetContacts outputs. Ex: /data/gpcr/mlopez/variants/Obelisk/common/data/outputs/extract_features/GLP1R/getContacts_minimizations/test_set/")

    # Parse arguments
    args = parser.parse_args()

    # Assign values to variables
    name = args.name
    neigComputation = args.neig
    receptor = args.prot.upper()
    if args.states == "active":
        states = ["active"]
    elif args.states == "inactive":
        states = ["inactive"]
    else:  # "both"
        states = ["active", "inactive"]

    # Define 'mvs' only if --mvList was provided
    if args.mvList is not None:
        if not args.mvMins or not args.mvGC:
            print('Introduce also the path where the minimized poses of the system with the MVs are located and the getContacts outputs (--mvMins --mvGC).')
            quit()
        else:
            mvsList = args.mvList.split()  # Split into a list (assuming space-separated MVs)
            mvMinsPath=args.mvMins
            mvMinsGC=args.mvGC
    else:
        mvsList=None

    print(f'\n####################################################')
    print(f'########## FEATURE EXTRACTION OF {receptor} ########')
    print(f'####################################################')

    ### Manage paths and get receptor info
    section=os.path.abspath(os.path.join(os.getcwd(), os.pardir))
    project = os.path.abspath(os.path.join(section, os.pardir)) 

    ### Initialize general variables
    receptorInfo=get_data_dic(project, receptor)
    recDic=receptorInfo[receptor]

    ### Pathings
    inputs_path=recDic['inputs']['inputs_path']
    inputs_path_receptor=recDic['inputs']['inputs_path_receptor']
    outputs_path=recDic['inputs']['outputs_path']
    if not os.path.exists(outputs_path):
        os.makedirs(outputs_path)
        print(f'Output folder created!  {outputs_path}')
    outputs_path_neig_pkl=recDic['inputs']['output_neigh_pkl']
    if not os.path.exists(outputs_path_neig_pkl):
        os.makedirs(outputs_path_neig_pkl)
        print(f'Output folder created!  {outputs_path_neig_pkl}')
    
    blosum62matrix = substitution_matrices.load('BLOSUM62')  # Load BLOSUM62 matrix
    gpcrtmPath=inputs_path+'GPCRtm.csv'
    gpcrtmdf = pd.read_csv(gpcrtmPath, index_col=0)
    
    dicPath="/DATA/protwis/sites/files/Precomputed/compl_info.json" # read json with all receptor data including gpcrnum correspondence
    with open(dicPath, "r") as f:
        all_gpcrmdDic = json.load(f)

    pklDic='location_susb_matrices.pkl' # load location substitution matrices
    with open(inputs_path+pklDic, 'rb') as file:
        locationMatrices, residueOrder =pkl.load(file) # matrices per region, residue order of the matrices


    ### Get list of MVs
    if not mvsList:
        mvsRawData=pd.read_csv(recDic['inputs']['inputs_path_0']+recDic['inputs']['mvsCSVfile_crystal'], index_col=0)
        mvs=list(mvsRawData.index) # set the 'Var' column also as the index
    else:
        mvs=mvsList
    print(f'Total mvs to analyze: {len(mvs)} in {states}')    


    for state in states:
        print(f'\n##### Analysis of {state} state #####')

        ### Get variables of the state
        for value in all_gpcrmdDic.values(): # get the dictionary of the corresponding receptor and state
            if value['dyn_id']==recDic[state]['dyn_md']:   
                receptor_gpcrmdDic=value
                break

        topo=recDic[state]['psf'] # load traj object in mdanalysis
        trajs=recDic[state]['traj']
        print(f'### Loading {topo} and trajectory {trajs}... ')
        u = mda.Universe(topo, trajs)
        print('\tDone!\n')

        ### Ligand contacts data from WT MD
        # ligandPath=inputs_path+receptor.lower()+'_'+state+'_ligandContacts_freqs_edited.csv' #load ligand contact data
        # liganddf = pd.read_csv(ligandPath, delimiter='\t')
        contact_ids=recDic[state]['contact_ids']#IDs of the GPCR, ligand, Gprotein in the PDB
        ligandPath=inputs_path_receptor+receptor.lower()+'_'+state+'_ligandContacts_freqs.tsv' #load ligand contact data
        liganddf = pd.read_csv(ligandPath, delimiter='\t',skiprows=2, names=['residue_1', 'residue_2', 'contact_frequency'])
        liganddfFiltered=filter_contacts(liganddf, contact_ids["lig"])

        ### Gprot contacts data from WT MD
        if state=='active':
            gprotPath=inputs_path_receptor+receptor.lower()+'_'+state+'_gproteinContacts_freqs.tsv'
            gprotdf = pd.read_csv(gprotPath, delimiter='\t',skiprows=2, names=['residue_1', 'residue_2', 'contact_frequency'])
            gprotdffiltered=filter_contacts(gprotdf, contact_ids["gprot"])

        ### Connectivity analysis data from min poses (WT and MVs)
        ## Contacts for each system
        if not mvsList:
            minContactsPath=recDic[state]['getContacts_path_min_systems']# folder with files with freq.tsv of all mvs
        else:
            minContactsPath=mvMinsGC
        minContactsDic=build_contact_dictionary(minContactsPath) # {MV: [(res1-res2), (res1-res3),...], ...}
        if not mvsList: # output for the training
            pklNeig = f"{receptor}_{state}_{name}_neigbours.pkl"
        else:
            pklNeig = f"{receptor}_{state}_neigbours_with_MVlist.pkl"
        ## Neighbours for each MV system
        neig_path = os.path.join(outputs_path_neig_pkl, pklNeig)      
        minGPCRchain = recDic[state]['min_gpcr_chain']  
        if not os.path.exists(neig_path) or neigComputation:# If not pkl compute neighbour dictionaries
            if not mvsList:
                minPath=recDic[state]['path_min_systems']
            else:
                minPath=mvMinsPath
            pdbMinPaths=[folder for folder in os.listdir(minPath) if os.path.isdir(os.path.join(minPath, folder))]
            neighbors=build_neighbours_dic(minPath,pdbMinPaths, minGPCRchain)#{mv:[neig1, neig2, ...]} closer than 5A to MV res
            varNeigDic=build_no_yes_dictionaries(minContactsDic,neighbors, minGPCRchain)              
            with open(outputs_path_neig_pkl + pklNeig, 'wb') as file:# Save the dictionaries to the pkl file
                pkl.dump((neighbors, varNeigDic), file)
            print(f"\tNeighbours data saved to {outputs_path_neig_pkl + pklNeig}\n") 
        else:# neighbour dictionaries already computed, load them
            with open(outputs_path_neig_pkl+pklNeig, 'rb') as file:
                neighbors, varNeigDic =pkl.load(file)
            print(f"### Neighbours data loaded from {outputs_path_neig_pkl + pklNeig}\n") 
        no_var_yes_WT=varNeigDic[0]
        yes_var_no_WT=varNeigDic[1]

        ### Allosteric network
        # resid_path=recDic[state]['shortest_path_freqs']+str(recDic[state]['dyn_md'])
        resid_path=recDic[state]['shortest_path_freqs']
        resid_ligChain=recDic[state]['shortest_path_freqs_ligChain']
        residCSV = pd.read_csv(resid_path+str(recDic[state]['num_shortest_paths'])+'resids.csv')
        resAllosteric=process_allosteric_data(residCSV, resid_ligChain)
        
        ### Create a list of MV objects, and attribute per featureD192R	0.690687504202453	0.049861496577073	0.731574252386687	0.089971840642012	1.23161494984585	0.023067781372101	0.6345	-2	-1	1	0	0	0.086	0	noTM

        mv_objects = []
        mv_not_processed=[]# store list of unfinished MVs
        # mvs=mvs[3:6]
        count=1
        # mvs=['H93V']
        for mv in mvs:
            try:
                print(f'\n## Analysing {mv} ({count}/{len(mvs)}) ##') 
                org=mv[0]
                alt=mv[-1]
                pos=int(mv[1:-1])
                blosum62 = blosum62_compute(org, alt, blosum62matrix)
                gpcrtm = gpcrtm_compute(org, alt, gpcrtmdf)
                helixBreaker = helixBreaker_compute(org, alt)
                changeCharge = changeCharge_compute(org, alt)
                orientation = orientation_compute(org, pos, receptor_gpcrmdDic, u) 
                location = location_compute(org, alt, orientation, residueOrder, locationMatrices)
                ligandContacts = ligandContacts_compute(org, pos, contact_ids["gpcr"], liganddfFiltered)
                if state == 'active':
                    gprotContacts = gprotein_contacts_compute(org, pos, contact_ids["gpcr"], gprotdffiltered)
                else:
                    gprotContacts = None
                residueDifferentConnectivity = residue_connectivity_different_compute(mv, minContactsDic,minGPCRchain)
                neighbourConnectivity = neighbours_connectivity_compute(mv, no_var_yes_WT[mv], yes_var_no_WT[mv]) 
                allostericNetwork = allosteric_network_compute(org, pos, resAllosteric)
                mv_objects.append(MV(mv, blosum62, gpcrtm, helixBreaker, changeCharge, orientation, location, 
                                    ligandContacts, gprotContacts, residueDifferentConnectivity, neighbourConnectivity, allostericNetwork))
                count+=1
            except:
                print(f'\n## Analysis of {mv} FAILED ##')
                mv_not_processed.append(mv)

        # Print MV objects
        print(f'\n### Final data:') 
        print(f'- Total MVs processed: {len(mv_objects)}')
        print(f'- Total MVs non-processed: {len(mv_not_processed)}\n')
        # for mv in mv_objects:
        #     print(f"{mv}\n")

        ## Save list of MV objects into pkl for each receptor and state
        if not os.path.exists(outputs_path+'/'+state):
            os.makedirs(outputs_path+'/'+state)
            print(f'Output folder created!  {outputs_path}/{state}')
        if not mvsList: # output for the training            
            outMVs=f'{outputs_path}/{state}/mvs_{receptor}_{state}_{name}.pkl' 
        else:
            outMVs=f'{outputs_path}/{state}/mvs_{receptor}_{state}_test_{name}.pkl' 

        with open(outMVs, "wb") as file:
            pkl.dump(mv_objects, file)

        ## Add to the MV dataframe the features
        for item in mv_objects: # iterate through object of lists    
            if item.mv in mvsRawData.index: #    
                for col in mvsRawData.columns:
                    setattr(item, col, mvsRawData.at[item.mv, col])  # Dynamically add attributes
        # transform list of objects to a dataframe
        datadf = pd.DataFrame([vars(item) for item in mv_objects])
        # Set 'mv' as the index, and create a column as well with them called 'Var'
        datadf= datadf.rename(columns={'mv': 'Var'}).set_index('Var', drop=False)
        datadf.to_csv(f"{outputs_path}/{state}/features_{name}.csv")
       
        print(f'\n##### Process finished! Output in {outMVs} #####\n\n') 




    



if __name__ == "__main__":
    main()