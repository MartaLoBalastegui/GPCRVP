#!/bin/bash 

#####################################################
# Compute GetContacts for minimized MV poses        # 
#####################################################

###############################
# To run this file:
# GetContacts should be installed and its env activated
# -> Compute GetContacts in all the minimized poses (output.pdb)

# Edit XXX variables:
# - Path to the GetContacts scripts (get_static_contacts.py and get_contact_frequencies.py)
# - Output path for the tsv files with the contacts and frequencies
# - Directory containing the folders with output.pdb files (minimized poses)

# Outputs:
# For each MV output.pdb file, two tsv files will be generated:
# 1) {parent_folder}_contacts.tsv: contains the contacts identified in the structure
# 2) {parent_folder}_freqs.tsv: contains the frequencies of each contact 
###############################

# Path to the Python script
python_script_0=/home/daranda/bin/get_static_contacts.py # XXX
python_script_1=/home/daranda/bin/get_contact_frequencies.py # XXX

output_path="/data/gpcr/mlopez/variants/Obelisk/common/data/outputs/extract_features/B2AR/inactive/getContacts_minimizations/" # XXX

# Directory containing the folders with minimized poses -> output.pdb files
directory="/data/gpcr/shared/MLB_inactive/adrb2_inactive/building" # XXX

# Loop through each output.pdb file in the directory and run the Python script
count=0
for file in "$directory"/*/output.pdb; do
    
    if [ -f $file ]; then
        # echo "--- XXX $file  ---"

        # Extract parent folder name
        parent_folder=$(basename "$(dirname "$file")")
        echo "--- Processing $parent_folder ($count)---"

        # Define output file names
        output_file_0="${parent_folder}_contacts.tsv"
        output_file_1="${parent_folder}_freqs.tsv"
        # echo "Output files: $output_file_0, $output_file_1"


        #run commands
        $python_script_0 --structure $file --itypes all --output $output_path$output_file_0
        $python_script_1 --input_files $output_path$output_file_0 --itypes all --output_file $output_path$output_file_1
        echo "--- Finished analysis of $parent_folder ---"
        echo " "
        echo " "
        ((count=count+1))
    fi
done
