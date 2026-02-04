#####################################
# Obtain the Ligand/Gprot-GPCR contacts
# To do this we need to use GetContacts
# specifying the GPCR chain and the
# Gprotein chain and psf xtc files
# We need to first check if in the
# PDB the GPCR and the Gprot have 
# different chain ids, if not change
# them (check code in drive)

# Check if GPRC and Gprot have same chain ID
# if they do set renameChains to True

# We will obtain 6 files file:
# 1) All contacs tsvs, ref and freq
# 2) Ligand conacts and freqs: protein_state_ligandContacts_ref.tsv and ..._freqs.tsv
# 3) Same for Gprot
# The contacts freqs will need to edited to obtain 
# a clean csv

# To run this script:

# !! EDIT variables with XXX !!

# $ source /soft/system/software/Miniconda3/20230719/bin/activate getcontacts
# $ cd /data/gpcr/mlopez/variants/Obelisk/common/code/modules
# $ python3 wt_getcontacts.py

#####################################

import os
import subprocess

def run_command(command, description=None):
    """Run a shell command and handle errors."""
    print('\n####EXECUTING:\n')
    print(command)
    if description:
        print(f"\n[INFO] {description}")
    try:
        subprocess.run(command, shell=True, check=True)
        print("DONE!\n")
    except subprocess.CalledProcessError as e:
        print(f"[ERROR] Command failed: {command}\n{e}")
        exit(1)

def main():
    # Step 0: pathing

    # XXX Fill in dictionary to compute contacts
    glp1rdata=  {'active':{'protein':'glp1r',
                        'topo':'/data/gpcr/mlopez/variants/Obelisk/GLP1R/data/inputs/9_MDs/structure_6X18_active_edited_new.pdb',
                        'traj':'/DATA/protwis/sites/files/Dynamics/dyn2090/22964_trj_1861.xtc',
                        'gpcrSelector':'chain P',
                        'ligs':['chain L'] #ligand, gprot   ,  'chain G'                       
                        }
                }
    
    b2ardata=  {
                # 'active':{'protein':'b2ar',
                #         'topo':'/data/gpcr/mlopez/variants/Obelisk/B2AR/data/inputs/1_MDs/active/structure_7DHR_active_edited.pdb',
                #         'traj':'/users/gpcr/daranda/doctorat/3th_simround/simulation_output/production/7DHR/rep_1/output_wrapped.xtc',
                #         'gpcrSelector':'chain P',
                #         'ligs':['resname 5FW','chain G'] #ligand, gprot                      
                #         },
                 'inactive':{'protein':'b2ar',
                        'topo':'/data/gpcr/mlopez/variants/Obelisk/B2AR/code/3_inactive_WT_MD/WT_NVT_out/structure.psf',
                        'traj':'/data/gpcr/mlopez/variants/Obelisk/B2AR/code/3_inactive_WT_MD/WT_NVT_out/nvt.xtc',
                        'gpcrSelector':'chain P',
                        'ligs':['resname 5FW'] #only ligand in inactive                
                        }
                }
    toCompute=b2ardata # XXX change to the dic you want to compute
    renameChains=False # XXX change to True if GPCR and Gprot have same chain ID
    gprotSelector=''
    if renameChains:
        gprotChangeSelector='segname P1 P2 P3' # XXX select Gprot in PDB (check the psf)
        gprotSelector='chain G' # the new chain to assign to Gprot
    

    for state, data in toCompute.items():
        print(f'\n\n### Computing GetContacts for WT system (lig and Gprot) of {data["protein"]}-{state} ###')
    
        
           
        # Step 2: Run get_dynamic_contacts.py to generate the 'long' tsv file with all contacts
        tsvLong=False # XXX set to True if you need to compute the long tsv with all the contacts
        outpathAllContacts='/data/gpcr/mlopez/variants/Obelisk/common/data/inputs/extract_inputs/'+data['protein'].upper()+'/'+data['protein']+'_'+state+'_allContacts.tsv'
        long_tsv_command = (
            f"python3 /home/daranda/bin/get_dynamic_contacts.py "
            f"--topology {data['topo']} "
            f"--trajectory {data['traj']} "
            f"--itypes all "
            f"--output {outpathAllContacts}"
        )
        if tsvLong:
            run_command(long_tsv_command, "Generating 'long' tsv file with get_dynamic_contacts.py")

        # Step 3: If no contacts with ligand, specify ligand and protein explicitly to get the contacts
        extracelLig=True # variable needed for the ouput naming
        for lig in data['ligs']:

            # ouput filenames
            if extracelLig:#ligand
                outpathLigandContacts='/data/gpcr/mlopez/variants/Obelisk/common/data/inputs/extract_inputs/'+data['protein'].upper()+'/'+data['protein']+'_'+state+'_ligandContacts_ref.tsv'
                outpathLigandContactsFreqs='/data/gpcr/mlopez/variants/Obelisk/common/data/inputs/extract_inputs/'+data['protein'].upper()+'/'+data['protein']+'_'+state+'_ligandContacts_freqs.tsv'
                extracelLig=False # next loop would be the Gprot
            else:#gprot
                outpathLigandContacts='/data/gpcr/mlopez/variants/Obelisk/common/data/inputs/extract_inputs/'+data['protein'].upper()+'/'+data['protein']+'_'+state+'_gproteinContacts_ref.tsv'
                outpathLigandContactsFreqs='/data/gpcr/mlopez/variants/Obelisk/common/data/inputs/extract_inputs/'+data['protein'].upper()+'/'+data['protein']+'_'+state+'_gproteinContacts_freqs.tsv'

                # Step X: Edit chain IDs in PSF files using VMD commands (variables set after visual inspection)
                if renameChains:
                    # Write the VMD commands to a temporary file
                    vmd_script = f"""
                        set sel [atomselect top \"{gprotChangeSelector}\"]
                        $sel set {gprotSelector}
                        $sel update
                        $sel delete
                        set all [atomselect top \"all\"]
                        $all writepdb {gprotPDBEdit}/structure_6X18_active_edited.pdb
                        """
                    gprotPDBEdit='/data/gpcr/mlopez/variants/Obelisk/common/data/inputs/extract_inputs/'+data['protein']+'_'+state+'_gprotChainEdit.pdb'
                    vmd_script_path = "/tmp/edit_chain_ids.tcl"
                    with open(vmd_script_path, "w") as file:
                        file.write(vmd_script)

                    # Run VMD with the script
                    run_command(f"vmd -dispdev text -e {vmd_script_path}", "Editing chain IDs with VMD")
                    data['topo']=gprotPDBEdit

            ligand_specific_command = (
                f"python3 /home/daranda/bin/get_dynamic_contacts.py "
                f"--topology {data['topo']} "
                f"--trajectory  {data['traj']} "
                f"--itypes all "
                f"--output {outpathLigandContacts} "
                f"--sele \"{data['gpcrSelector']}\" --sele2 \"{lig}\" "
            )
            run_command(ligand_specific_command, "Running get_dynamic_contacts.py with ligand and G protein (if specified)")
            

            # Step 4: Obtain frequencies
            python_command_freqs = (
                f"python3 /home/daranda/bin/get_contact_frequencies.py "
                f"--input_files  {outpathLigandContacts} "
                f"--itypes all "
                f"--output_file {outpathLigandContactsFreqs} "
            )
            run_command(python_command_freqs, "Running get_contact_frequencies.py")

if __name__ == "__main__":
    main()