from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.NeighborSearch import NeighborSearch
from Bio.PDB import *
import os
import glob
import py3Dmol

# pdb_info = MMCIF2Dict("/Users/Sheva/PDB/CIFFiles/4k22.cif")
# var = pdb_info["_cell.length_a"]
# print(var)
# pdb_info.keys()

# for key, val in pdb_info.items():
#     if "?" not in val:
        # if "_cell." not in key:
        #     pass
        # else:
        #     print(key, val)
        # if "_entity." in key:
        #     print(key, val)
        # if "entity_poly.pdbx_seq_one_letter_code" in key:
        #     print(key, val)

ciffParser = MMCIFParser(QUIET=True)
mmcifStructure = ciffParser.get_structure("e-coli","/Users/Sheva/PDB/CIFFiles/4k22.cif")

atoms = mmcifStructure.get_atoms()
type = type(atoms)
print(type)

atom_list = list(atoms)
for atom in atom_list:
    if atom.element == 'N':
        hydrogen_atom = atom
        hydrogen_coord = atom.get_coord()
        # print(hydrogen_atom,hydrogen_coord)

cutoff_distance = 4
neighbor_search = NeighborSearch(atom_list)
hydrogen_residue = hydrogen_atom.get_parent()
neighbors = neighbor_search.search(hydrogen_coord,cutoff_distance)

for neighbor in neighbors:
    residue = neighbor.get_parent()
    if residue != hydrogen_residue:
        print(neighbor.element, residue.get_resname(), residue.get_id()[1])


folder_path = os.path.join("PDBFiles")
file_location = os.path.join("PDBFiles", "*.pdb")
filenames = glob.glob(file_location)

for f in filenames:
    with open(f, 'r') as outfile:
        data = outfile.readlines()
        for line in data:
            if 'RESOLUTION.' in line:
                res_line = line
                # print(res_line)
                words = res_line.split()
                resolution = float(words[3])
                print(resolution)

first_file = filenames[0]
file_name = os.path.basename(first_file)

pdb_split = file_name.split(".")
pdb_id = pdb_split[0]
print(pdb_id)



with open("resolutions.txt",'w+') as datafile:
    for f in filenames:
   
    #Get PDB ID
        file_name = os.path.basename(f)
        split_file_name = file_name.split(".")
        PDB_ID = split_file_name[0]

    #Read the data
        with open(f, 'r') as outfile:
            data = outfile.readlines()
            for line in data:
                if 'RESOLUTION.' in line:
                    res_line = line
                    words = res_line.split()
                    resolution = float(words[3])
                    datafile.write(F'{PDB_ID}\t {resolution}\n')


parser = PDBParser(PERMISSIVE=True)
structure = parser.get_structure("E_Coli", "/Users/Sheva/PDB/PDBFiles/3h74.pdb")
print(structure)
py3Dmol.view(structure)

with open("/Users/Sheva/PDB/PDBFiles/4h33.pdb1") as file:
    system = "".join([x for x in file])
    view = py3Dmol.view(width=400, height=300)
    view.addModelsAsFrames(system)
    view.setStyle({'model': -1}, {"cartoon": {'color': 'spectrum'}})
    view.zoomTo()
    view.show()
