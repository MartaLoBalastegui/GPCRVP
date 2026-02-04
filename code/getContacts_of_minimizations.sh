#!/bin/bash 

### Compute getcontacts in all the minimized poses (output.pdb)

## Check in the output.pdb that GPCR, Gprot and Lig HAVE DIFFERENT CHAIN IDs!!

## Edit output and input paths

# To run this script:
# $ source /soft/system/software/Miniconda3/20230719/bin/activate getcontacts
# $ cd /data/gpcr/mlopez/variants/Obelisk/common/code/modules
# $ ./getContacts_of_minimizations.sh

# Path to the Python script
python_script_0=/home/daranda/bin/get_static_contacts.py
python_script_1=/home/daranda/bin/get_contact_frequencies.py

output_path="/data/gpcr/mlopez/variants/Obelisk/common/data/outputs/extract_features/B2AR/inactive/getContacts_minimizations/"

# Directory containing the folders with output.pdb files
directory="/data/gpcr/shared/MLB_inactive/adrb2_inactive/building"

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
