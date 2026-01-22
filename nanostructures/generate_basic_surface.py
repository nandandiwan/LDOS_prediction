import os
import time
import numpy as np
from mpi4py import MPI
from NanoLanguage import *

comm = MPI.COMM_WORLD
rank = comm.Get_rank()

if rank == 0:
    print(f'Process {rank} running!')

def get_crystalline_si(n_layers, a=5.431 * Angstrom, h=1, k=0, l=0,
                        vacuum_gap=20 * Angstrom, should_passivate=True):
    lattice = FaceCenteredCubic(a)
    elements = [Silicon, Silicon]

    fractional_coordinates = [[0, 0, 0],
                              [0.25, 0.25, 0.25]]
    bulk_si_structure = BulkConfiguration(
        bravais_lattice=lattice,
        elements=elements,
        fractional_coordinates=fractional_coordinates
    )
    cleave_parameters = {'h': h, 'k': k, 'l': l, 'layers': n_layers / 2,
                         'top_vacuum': vacuum_gap, 'bottom_vacuum': 0.0 * Angstrom}

    slab = bulk_si_structure.cleave(**cleave_parameters).center()

    if should_passivate:
        slab = passivate(slab, All)

    return slab
def make_supercell(structure, rep_a=1, rep_b=1, rep_c=1):
    return structure.repeat(rep_a, rep_b, rep_c)


h, k, l = 1, 0, 0
a = 5.431 * Angstrom
a_values =  [a] 
n_layer_values = [20] 

check_file = "super_cell_structures.hdf5"

if rank == 0 and os.path.exists(check_file):
    os.remove(check_file)

comm.barrier() # Sync

for n_layers in n_layer_values:
    for a_val in a_values:
        
        structure = make_supercell(get_crystalline_si(n_layers=n_layers, a=a_val, h=h, k=k, l=l), 3,3,1)


        if rank == 0:
            obj_id = f"Si_Layers_{n_layers}_a_{a_val.inUnitsOf(Angstrom):.3f}"
            
            print(f"Saving {obj_id} to {check_file}...")
            
            nlsave(check_file, structure, object_id=obj_id)

comm.barrier()
if rank == 0:
    print(f"Done! Open '{check_file}.hdf5' in the QuantumATK GUI.")