#####################################################
# Compute shortest pathways for WT MDs              # 
#####################################################

###############################
# To run this file:
# alloviz should be installed and its env activated
# -> Calculate the shortest paths connecting the ligand to the intracellular sinks in our WT MDs, and the contact frequencies among those paths

# Edit XXX variables:
# - Number of shortest paths to calculate
# - Sinks to use (depending on the class of the GPCR)
# - Paths to input (MD files) and output files 
# Ex. use:
# python3 allos_paths_togdp.py --pdbid ['6X18']

# Outputs:
# 1) csv with paths
# 2) csv with contact frequencies
###############################


###################################
# 1. IMPORT PACKAGES AND FUNCTIONS
###################################

# Others
from gpcr_functions import create_labelfile
import os
import csv
import pickle
import pandas as pd
import networkx as nx
from itertools import combinations, chain
import traceback
import AlloViz
import argparse as ap
import warnings
warnings.filterwarnings("ignore")

def json_dict(path):
    """Converts json file to pyhton dict."""
    from json import loads, dump
    json_file=open(path)
    json_str = json_file.read()
    json_data = loads(json_str)
    return(json_data)

def path_to_vmd_selection(residues):
    import ast
    if type(residues) == str:
        residues = ast.literal_eval(residues)  # Convert string representation to a list
    selection = " or ".join(
        [
            f"(chain {res.split(':')[0]} and resname {res.split(':')[1]} and resid {res.split(':')[2]})"
            for res in residues
        ]
    )
    return "name CA and ("+selection+')'

def obtain_gennum_label_dict(labelfile,gpcr_class):
    """
    Obtain a dictionary with the generic numberings (single-class) of a dynid as keys and 
    its GetContacts label-identified as values. Ligands are always labeled as "Ligand" in our system, so we assume that 
    """
    gpcrdb_dict = {}

    # Open labelfile
    with open(labelfile, mode='r') as labfile:
        reader = csv.reader(labfile, delimiter = "\t")
        for rows in reader:
            if rows[1] != "Ligand":
                specif_num = rows[0]
                gpcrdb_num = rows[1].replace('_','.')
                
                gpcrdb_dict[gpcrdb_num] = specif_num
            # Ligand as source
            else:
                source = rows[0]
    
    gpcrdb_dict["LIG"] = source  # Add ligand
    gpcrdb_dict_inv = {v: k for k, v in gpcrdb_dict.items()} # Invert for later
    return(gpcrdb_dict,gpcrdb_dict_inv)

def peplig_singleres(network,peplig_chain):
    """
    Convert all residues belonging to a peptidic ligand chain into a single mega-residue, 
    in a network object
    """

    # Define the merging rule (all nodes containing "A" become "A")
    merge_target = peplig_chain+":"
    new_node = f"{peplig_chain}:XXX:X"

    # Identify nodes to merge
    nodes_to_merge = [node for node in network.nodes if node.startswith(merge_target)]

    # Create a new graph with merged nodes
    network_merged = nx.Graph()

    # Transfer edges, replacing merged nodes with the new node name
    for u, v, entrydata in network.edges(data=True):
        new_u = new_node if u in nodes_to_merge else u
        new_v = new_node if v in nodes_to_merge else v
        weight = entrydata.get("weight", 1)

        # If the edge already exists, sum the weights
        if network_merged.has_edge(new_u, new_v):
            network_merged[new_u][new_v]["weight"] += weight
        else:
            network_merged.add_edge(new_u, new_v, weight=weight)

    return(network_merged,new_node)

def run_dynamic_contacts(pdb, trajs, prot_sel, lig_sel, cores=4, outfolder='./'):
    """
    Run first script of GetContacts and place output in specified folder
    """
    prot_sel = prot_sel.replace('chainID','chain')
    lig_sel = lig_sel.replace('chainID','chain')
    sel_line = prot_sel+' or '+lig_sel
    traj_i = 1
    for traj in trajs:
        outfile = '%s/%d.tsv'%(outfolder,traj_i)
        # Skip if already computed
        if os.path.exists(outfile):
            continue
        print('calculating dynamics ',outfile)
        os.system('python %sget_dynamic_contacts.py         \
        --topology %s  \
        --trajectory %s       \
        --cores %s \
        --sele  "%s"  \
        --ligand "%s" \
        --itypes all    \
        --output %s'  % (get_contacts_path, pdb, traj, cores, sel_line, lig_sel, outfile)
        )
        traj_i += 1

##############
# 2. Arguments
##############

parser = ap.ArgumentParser(description="this calculates interaction frequencies for given simulation")
parser.add_argument(
	'--pdbid',
	dest='pdbids',
	action='store',
	nargs='+',
	default=['7L0P','5UZ7','6WPW','7S1M','4X1H','6NIY','4PXF','4A4M','7E9G','5EN0','5VAI','6OIK','6OIJ','6OY9','6GDG','6LFO','6OS9','6OMM','6QNO','6LFM','6U1N','6NI3','6TKO','7E2Z','6LI3','7E9H','6XBJ','7DHR','7E2Y','6PEL','7L0R','6WHC','6VCB','6XOX','6X18','6LMK','7CMU','7E2X','7E33','7JVR','7S8O','6XBL','7S8M','7O7F','7LD4','7EVM','7MTS','7WF7','7EO4','7EZK','7VDM','7DB6','7F1R','7KI1','7VDL','7BZ2','7VUG','7EO2','7VV5','6OYA','6PH7','7L0S','6N4B','7EW1','3PQR','7DHI','7DH5','6KPF','6PGS','7D68','7F1Q','6XBM','5WKT','6E67','6OSA','6D9H','7DUR','6NWE','7E14','6PWC','6DDE','7DUQ','6UP7','6X19','7F1S','6LML','6XBK','3SN6','7S8P','6WWZ','6DDF','7EXD','7E32','7VDH','7DFL','4BEY','7RTB','7JJO','6CMO','7CMV','6B3J','7DTY','4J4Q','7LD3','3DQB','6PT0','7L0Q'],
	help='pdbid ids to be processed'
)
parser.add_argument(
	'--cores',
	dest='cores',
	action='store',
	default=4,
	help='(int) Number of cores for get_dynamic contacts.'
)
parser.add_argument(
	'--overwrite',
	dest='overwrite',
	action='store_true',
	default=False,
	help='(bool) Repeat processing of this dynamics, even if results are already avaliable for it.'
)
parser.add_argument(
	'--no_interhel',
	dest='overwrite',
	action='store_true',
	default=False,
	help='(bool) Repeat processing of this dynamics, even if results are already avaliable for it.'
)


args = parser.parse_args()
pdbids = args.pdbids
overwrite = args.overwrite
cores = str(args.cores)


###############################
# 3. SET DIRECTORIES AND VARIABLES
###############################

# Input paths
basepath = '/users/gpcr/daranda/doctorat/3th_simround/'
buildpath = basepath + "simulation_output/build/"
prodpath = basepath + "simulation_output/production/"

# Output paths
analrespath = basepath+'analysis/analysis_results/' 
# outpath = analrespath+'/allosteric_paths/'
outpath='/data/gpcr/mlopez/software/shortest_pathways/data/outputs/GLP1R_chaperone/'  # XXX
get_contacts_path = '/data/gpcr/shared/getcontacts/'
os.makedirs(outpath, exist_ok=True)

# Variables
os.environ["XDG_CACHE_HOME"] = "./"
numpaths_options = [100] # 1, 10, 20, 30, 40, 50, 60, 70, 80, 90, XXX
numreps = 1 #3

# Load compl_info.json (copy of GPCRmd database, stored into a json and downloaded from Ori)
gpcrmd_info = json_dict(analrespath+'compl_info.json')

# Load dynid dictionary, with the DynID in GPCRmd of each of our systems
dyn_dict = json_dict(basepath+'dyn_ids.json')

# Extract and combine information from previous dictionaries
gpcrmd_info_pdb = {}
for pdbid in pdbids:
    for apo in ('_complex','_apo'):
        sysname = pdbid+apo
        if sysname in dyn_dict:
            dyn_id = str(dyn_dict[sysname])
            gpcrmd_info_pdb[sysname] = gpcrmd_info['dyn'+dyn_id]
            gpcrmd_info_pdb[sysname]['dynid'] = dyn_id

print(f"gpcrmd_info_pdb for {pdbids} \n: {gpcrmd_info_pdb}  \n \n") 
# {'dyn_id': 1861, 'class': 'B', 'prot_id': 1869, 'comp_id': 1868, 'lig_lname': 'Pro-glucagon....

sinks_gpcrdb={'A': ["2x39", "3x54", "5x65", "6x36", "8x47"], #XXX
       'B': ['2x46', '3x58', '5x61', '6x41', '8x47']}

###############################
# 4. RUN PIPELINE
###############################

for pdbid in pdbids:

    try:
        # Skip non-simulated systems
        sysname = pdbid+'_complex'
        strucfile = prodpath+pdbid+'/rep_1/structure.pdb'
        if not os.path.exists(strucfile):
            continue

        # Skip systems with no complex form
        if sysname not in gpcrmd_info_pdb:
            continue        

        # Check if all shortest paths have been calculated for this system
        outfolder = "%s/%s/"%(outpath,pdbid)
        if all([ os.path.exists("%spaths_data.csv"% (outfolder)) for numpath in numpaths_options]) and not overwrite:
            print("***Shortest paths for %s already computed. Skipping...***"%pdbid)
            continue

        print("***Calculating shortest paths for " + pdbid + "***") # Keep progress in log file 

        # We work with complex forms only in this script
        sysname = pdbid+'_complex'

        # Input files XXX
        # strucfile = prodpath+pdbid+'/rep_1/structure.pdb'
        # topfile = prodpath+pdbid+'/rep_1/structure.psf'
        # traj_files_paths = [ prodpath+pdbid+'/rep_%d/output_wrapped.xtc' % rep for rep in range(1,numreps+1)] 
        # For GLP1R chaperone
        strucfile = '/users/gpcr/mlopez/variants/Obelisk/GLP1R_chaperone/code/2_chaperone_MD/NVT_out/GLP1R_chaperone_WT_active_NVT/structure_editedChains.pdb'
        topfile = '/users/gpcr/mlopez/variants/Obelisk/GLP1R_chaperone/code/2_chaperone_MD/NVT_out/GLP1R_chaperone_WT_active_NVT/structure.psf'
        traj_files_paths = [ '/users/gpcr/mlopez/variants/Obelisk/GLP1R_chaperone/code/2_chaperone_MD/NVT_out/GLP1R_chaperone_WT_active_NVT/wrapped.dcd']

        # Skip non-simulated systems
        if not os.path.exists(strucfile):
            print("System %s not simulated. Skipping..." % pdbid)
            continue

        # Skip systems with no complex form
        if sysname not in gpcrmd_info_pdb:
            print("System %s has no complex form. Skipping..."% pdbid) 
            continue

        # Output folder        
        os.makedirs(outfolder,exist_ok=True)

        # Obtain data for this dynamic
        gpcrmd_entry = gpcrmd_info_pdb[sysname]
        gpcr_class = gpcrmd_entry['class']
        # lig_sname = gpcrmd_entry['lig_sname']#XXX
        # peplig = gpcrmd_entry['peplig']
        # Chaperone:
        lig_sname = 'V6G'
        peplig = False
        print(f"System data: gpcr_class - {gpcr_class}, lig_sname - {lig_sname}, peplig - {peplig}")
        #  gpcr_class - B, lig_sname - P, peplig - P

        # Skip complex systems without ligand
        if not lig_sname:
            print('system %s has no simulated ligand. Skipping...'%pdbid)
            continue
        # Skip complex systems without G prot
        if not gpcrmd_entry['gprot_name']:
            print('system %s has no simulated G protein. Skipping...'%pdbid)
            continue
        # Skip complex systems with only a fragment of G prot
        if ('gprot_pdb' not in gpcrmd_entry) or (len(gpcrmd_entry['gprot_pdb'].keys())<15) :
            print('system %s has an incomplete simulated G protein. Skipping...'%pdbid)
            continue

        # Obtain generic numbering for this dynamic
        gennum_dict = {}
        gennum_dict.update(gpcrmd_entry['gpcr_pdb'])
        gennum_dict.update(gpcrmd_entry['gprot_pdb'])

        # Identify if ligand is peptide or small molecule by its name
        peplig_chain = lig_sname if len(lig_sname) == 1 else False
        lig_resname = lig_sname if len(lig_sname) == 3 else False

        # Obtain GetContact label identifiers
        labelfile = outfolder + '/labelfile.tsv'
        print('lig_resname - ', lig_resname, 'peplig_chain - ', peplig_chain, '\n')
        # lig_resname -  False peplig_chain -  P 
        create_labelfile(gennum_dict, labelfile, strucfile, gpcr_class, peplig_chain=peplig_chain, lig_resname=lig_resname)

        # Obtain GetContact label identifiers
        (gpcrdb_dict,gpcrdb_dict_inv) = obtain_gennum_label_dict(labelfile,gpcr_class)
        print(f"??? gpcrdb_dict - {gpcrdb_dict} \n, gpcrdb_dict_inv - {gpcrdb_dict_inv} \n")
        # {'1x33': 'R:GLU:138', '1x34': 'R:GLU:139', '1x35': 'R:GLN:140',...
        # {'R:GLU:138': '1x33', 'R:GLU:139': '1x34', 'R:GLN:140': '1x35',...

        # Select sinks (S54, K293, A366)
        # sinks_gpcrdb = ["G.H1.02", "G.s5hg.01", "G.s6h5.03"]
    
        # Some sinks may be missing
        # ChatGPT: take note and handle the exception by skipping the dynamic (for now)
        sinks = [gpcrdb_dict.get(x) for x in sinks_gpcrdb[gpcr_class]]  # Use .get() to handle KeyError

        # Check for KeyError and write only specific sinks to the exception file
        missing_sinks = [sink_gpcrdb for sink, sink_gpcrdb in zip(sinks, sinks_gpcrdb) if sink is None]
        if missing_sinks:
            os.makedirs(outpath+"no_sink_exceptions",exist_ok=True)
            with open(outpath+"no_sink_exceptions/" + pdbid + "_no_sink.txt", 'w') as exception_file:
                exception_file.write("KeyError occurred for the following sinks: " + ", ".join(missing_sinks))
            # REmove nones
            sinks = [x for x in sinks if x is not None]
        print(f"SINKS?? {sinks} \n")
        # ['B:SER:54', 'B:LYS:293', 'B:ALA:366'] 


        # Make directories for the AlloViz data
        AV_dirs = [outpath+"AlloViz_data/" + pdbid + "/",
                    outpath+"AlloViz_data/" + pdbid + "/data/",
                    outpath+"AlloViz_data/" + pdbid + "/data/GetContacts",
                    outpath+"AlloViz_data/" + pdbid + "/data/GetContacts/raw"]
        for directory in AV_dirs:
            os.makedirs(directory, exist_ok=True)
        
        # Obtain ligand selection from compl_info
        # If ligand is a peptide (lig_sname = residue name)
        if len(lig_sname )== 1:
            (ligchain,ligresname,ligresid) = gpcrdb_dict["LIG"].split(':')
            lig_sel = "(chainID %s)" % ligchain
        # If ligand is a small molecule (lig_sname = residue name)
        else:
            (ligchain,ligresname,ligresid) = gpcrdb_dict["LIG"].split(':')
            lig_sel = "(chainID %s and resname %s and resid %s)"%(ligchain, ligresname, ligresid)

        # Obtain GPCR selection (and hope nobody uses multiple chains for a GPCR....)
        gpcr_chain = gpcrmd_entry['gpcr_chain']
        gprot_chain = gpcrmd_entry['gprot_chain_a']
        prot_sel = "(protein and chainID %s %s)" % (gpcr_chain,gprot_chain)
        print(f'Chains: gpcr_chain - {gpcr_chain}, gprot_chain - {gprot_chain} \n')

        # Run get contacts with ligand (AlloViz doesnt allow us to do so)
        getcontacts_out = outpath+"AlloViz_data/" + pdbid + "/data/GetContacts/raw/" 
        os.makedirs(getcontacts_out, exist_ok=True)
        run_dynamic_contacts(strucfile, traj_files_paths, prot_sel, lig_sel, cores=cores, outfolder=getcontacts_out)

        ############ CALCULATE NETWORK                          
        # Create AlloViz Protein object
        GPCR = AlloViz.Protein(pdb = strucfile,
                            psf = topfile,
                            trajs = traj_files_paths,
                            protein_sel = prot_sel+" or "+lig_sel, # Include ligand
                            name = "GPCR",
                            path = outpath+"AlloViz_data/" + pdbid + "/")


        # Calculate networks
        print('getcontacting \n')
        GPCR.calculate("GetContacts")

        # Filter network
        # Filtering method: no sequence neighbors, lower cutoff = 0.1, no upper cutoff (1.1 > any possible frequency)
        GPCR.filter(filterings=[["GetContacts_edges", "No_Sequence_Neighbors"]], 
                    Sequence_Neighbor_distance = 1, GetContacts_threshold = [0.3,1])
        
        # If there is only one replica, the graph will be called "weight"
        # Add key "1" in the dictionary to calculate the shortest paths
        if len(GPCR.GetContacts.GetContacts_edges_No_Sequence_Neighbors.graphs) == 1:
            GPCR.GetContacts.GetContacts_edges_No_Sequence_Neighbors.graphs["1"] = GPCR.GetContacts.GetContacts_edges_No_Sequence_Neighbors.graphs["weight"]

        # Save networks in .pickle
        pickle_path = "nw_pickles/" + pdbid
        os.makedirs(pickle_path,exist_ok=True)

        print('graphing \n')
        for graph in GPCR.GetContacts.GetContacts_edges_No_Sequence_Neighbors.graphs:
            if graph != "weight":  # Avoid the average network. The average doesn't work with distances, as edges
                                    # with NaN, which represent no connection, are taken as 0 (a very tight connection) for
                                    # the calculation
                pickle.dump(GPCR.GetContacts.GetContacts_edges_No_Sequence_Neighbors.graphs[graph],
                            open("nw_pickles/" + pdbid + "/" + graph + '.pickle', 'wb'))

        print('posgraphing \n')
        ############ CALCULATE 100 SHORTEST PATHS CONNECTING THE LIGAND (SOURCE) TO THE INTRACELLULAR RESIDUES (SINKS)
        # Make a dictionary to store the information
        # Later it is converted to data frame subopt_paths_df
        subopt_paths_dict = {"source": [],
                            "sink": [],
                            "rank": [],
                            "replica": [],
                            "path": [],
                            "nresidues": [],
                            "w_path_length": [],
                            "u_path_length": []}
        
        # Establishing ligand as source
        source = gpcrdb_dict["LIG"]

        # Get 100 shortest paths going from the ligand to each sink
        for sink in sinks:
            for graph in GPCR.GetContacts.GetContacts_edges_No_Sequence_Neighbors.graphs: # Iterate to get each replicate's graph


                i = 0 # Initiate counter to get X shortest paths
                if graph != "weight": # Avoid the average network
                    
                    try: # THERE IS NOT ALWAYS A PATH!

                        # The functions that calcualtes all simple paths returns a generator object
                        network = GPCR.GetContacts.GetContacts_edges_No_Sequence_Neighbors.graphs[graph]

                        # In case of peptidic ligand, we will convert the whole peptide chain into a mega-residue
                        if peplig:
                            pass
                            (network,source) = peplig_singleres(network,peplig_chain)


                        # Network time
                        generator = nx.shortest_simple_paths(G = network,
                                                            source = source,
                                                            target = sink,
                                                            weight = "weight")

                        for path in generator: # Each item for the generator is a path from the source to the sink
                            if i < 100: # Get just 100 shortest paths

                                # Save data to dictionary
                                subopt_paths_dict["source"].append(source)
                                subopt_paths_dict["sink"].append(sink)
                                subopt_paths_dict["rank"].append(i + 1)
                                subopt_paths_dict["replica"].append(graph)
                                subopt_paths_dict["path"].append(path)
                                subopt_paths_dict["nresidues"].append(len(path))

                                # Calculate weighted path length and save data to dictionary
                                w_path_length = nx.path_weight(G = network, 
                                                            path = path, 
                                                            weight = "weight") 
                                subopt_paths_dict["w_path_length"].append(w_path_length)

                                # Calculate unweighted path length and save data to dictionary
                                u_path_length = len(path) - 1
                                subopt_paths_dict["u_path_length"].append(u_path_length)

                                i = i + 1 # Increment counter

                            # Derired number of shortest paths calculated
                            # Select the next graph
                            else:
                                break
                    
                    # nx.shortest_simple_paths() is returning an error
                    # There is no path connecting the source to the sink
                    # Select the next graph
                    except Exception as e:
                        excep_path = 'no_path_exceptions/'
                        os.makedirs(excep_path,exist_ok=True)
                        with open(excep_path + pdbid + "_no_path.txt", 'a') as file:
                            file.write("No path for dynamic " + pdbid +
                                    " from source " + source +
                                    " to sink " + sink +
                                    " in replica " + graph +
                                    "\n")
                        print("%s allosteric pathsfailed because of: %s"%(pdbid,e))
                        print(traceback.format_exc())
                        
                        pass
        
        # Convert results to data frame
        subopt_paths_df = pd.DataFrame(subopt_paths_dict)
        
        # Save results in a .csv
        subopt_paths_df.to_csv(outfolder + "paths_data.csv")

        # Save paths as vmd selections
        df_vmdsels = subopt_paths_df['path'].apply(path_to_vmd_selection)
        df_vmdsels.to_csv(outfolder + "paths_sels.csv")               

        ############ INCREMENTALLY CHOP DATA FRAME BY RANK
        # To have 1, 10... 100 shortest paths
        # and save the results in separate files
        for numpaths in numpaths_options:
            subopt_paths_chopped_df = subopt_paths_df[numpaths >= subopt_paths_df["rank"]]

            ############ CALCULATE CONTACT FREQUENCIES AMONG THE SHORTEST PATHS AND
            ############ FORMAT DATA AS DAVID
            # Select the suboptimal paths to use (really all)
            subopt_paths = list(subopt_paths_chopped_df.path)

            # Empty dictionary to fill with all possible contacts and how many
            # times they are present among the shortest paths
            possible_contacts_dict = {}

            # Create possible_contacts_dict keys, which are
            # All possible residue combinations (in tuple form)
            # An assign to each a default value of 0
            residues = list(set(list(chain(*subopt_paths))))

            for combi in combinations(residues, 2):
                possible_contacts_dict[(combi[0], combi[1])] = 0

            # Count contacts in the shortest pathways and fill possible_contacts_dict
            for path in subopt_paths:
                for i in range(len(path) - 1):
                    current_res = path[i] # Example: ALA:100
                    next_res = path[i + 1] # Example: LEU:157

                    # They key in possible_contacts_dict can either be (ALA:100, LEU:157)
                    # or (LEU:157, ALA:100)
                    if (current_res, next_res) in possible_contacts_dict:
                        possible_contacts_dict[(current_res, next_res)] += 1

                    else:
                        possible_contacts_dict[(next_res, current_res)] += 1

            # Make a new dictionary from possible_contacts_dict
            # with the right format for the web application
            path_contacts_dict = {"resid1": [], "resid2": [], "resid1_gennum": [], "resid2_gennum": [], "contacts": []}

            for contact in possible_contacts_dict:
                if possible_contacts_dict[contact] > 0:
                    
                    # Separate the residues that interact into two columns
                    path_contacts_dict["resid1"].append(contact[0])
                    path_contacts_dict["resid2"].append(contact[1])

                    # Get generic numbering for the residues
                    if contact[0] in gpcrdb_dict_inv:
                        path_contacts_dict["resid1_gennum"].append(gpcrdb_dict_inv[contact[0]])
                    elif 'XXX' in contact[0]: 
                        path_contacts_dict["resid1_gennum"].append("LIG")
                    else:
                        path_contacts_dict["resid1_gennum"].append("-")

                    if contact[1] in gpcrdb_dict_inv:
                        path_contacts_dict["resid2_gennum"].append(gpcrdb_dict_inv[contact[1]])
                    elif 'XXX' in contact[1]: 
                        path_contacts_dict["resid2_gennum"].append("LIG")
                    else:
                        path_contacts_dict["resid2_gennum"].append("-")

                    # Add total number of contacts
                    path_contacts_dict["contacts"].append(possible_contacts_dict[contact])
                    
            # Convert dictionary to data frame
            path_contacts_df = pd.DataFrame(path_contacts_dict)
            
            # Relativize total number of contacts: what percentage of all the paths contain a given contact?
            path_contacts_df["frequency"] = path_contacts_df["contacts"]/len(subopt_paths)
            
            # Sort data frame by contact frequency
            path_contacts_df = path_contacts_df.sort_values("contacts", ascending = False)
            
            # Save result for representation
            if not path_contacts_df.empty: 
                path_contacts_df.to_csv(outfolder + 
                                    str(numpaths) + "paths.csv", # David file names
                                    index = False)
            
            ############ CALCULATE RESIDUE (NODE) FREQUENCIES AMONG THE SHORTEST PATHS
            resid_freq_dict = {} # Dictionary to count how many times a residue appears
                                # among the shortest paths
            
            for path in subopt_paths_chopped_df.path:
                for resid in path:

                    # If its the first time the residue appears, add it as a new key with an
                    # initial value of 1. If not, update the value incrementing it by 1
                    if resid in resid_freq_dict:
                        resid_freq_dict[resid] += 1
                        
                    else:
                        resid_freq_dict[resid] = 1

            # Convert counts dictionary to data frame
            resid_freq_df = pd.DataFrame(resid_freq_dict.items(), columns=['resid', 'count'])
            
            # Add additional info: relative frequency and generic residue number
            resid_freq_df['rel_freq'] = resid_freq_df['count'] / len(subopt_paths_chopped_df) 
            resid_freq_df['resid_gennum'] = resid_freq_df["resid"].apply(lambda x: gpcrdb_dict_inv[x] if x in gpcrdb_dict_inv else '-')
            
            # Sort data frame by residue frequency
            resid_freq_df = resid_freq_df.sort_values("count", ascending = False)
            
            # Save result for representation
            if not resid_freq_df.empty:
                resid_freq_df.to_csv(outfolder + str(numpaths) + "resids.csv", # Keep consistent with David file names
                                index = False)
            
            ############ CALCULATE NETWORK SIZE (NUMBER OF RESIDUES)
            nw_size = len(resid_freq_df)

            # Save result to add information to representation
            nw_path = "nw_sizes/%s/" % pdbid
            os.makedirs(nw_path, exist_ok=True)

            with open(nw_path + str(numpaths) + "size.txt", "w") as f: # Keep consistent with David file names
                f.write(str(nw_size))

        ############ REMOVE FILES WHICH ARE NO LONGER NECESSARY
        # Before proceding to run the pipeline for the nexy dynamic
        # os.system("rm -r AlloViz_data/" + pdbid)

    except Exception as e:
        print("system %s could not be processed due to %s"%(pdbid,e))
        print(traceback.format_exc())
