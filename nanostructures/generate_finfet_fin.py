import os
import time
import numpy as np
from mpi4py import MPI
from NanoLanguage import *

comm = MPI.COMM_WORLD
rank = comm.Get_rank()

if rank == 0:
    print(f'Process {rank} running!')

def _format_float_for_filename(x: float) -> str:
    return (f"{x:.2f}").replace(".", "p")


def get_si_slab(n_layers, a=5.431 * Angstrom, h=1, k=0, l=0, top_vacuum=40.0 * Angstrom):
    lattice = FaceCenteredCubic(a)
    elements = [Silicon, Silicon]
    fractional_coordinates = [[0, 0, 0], [0.25, 0.25, 0.25]]

    bulk = BulkConfiguration(
        bravais_lattice=lattice,
        elements=elements,
        fractional_coordinates=fractional_coordinates,
    )

    cleave_parameters = {
        'h': h,
        'k': k,
        'l': l,
        'layers': n_layers / 2,
        'top_vacuum': top_vacuum,
        'bottom_vacuum': 0.0 * Angstrom,
    }

    return bulk.cleave(**cleave_parameters).center()

def create_fin(
    a=5.431 * Angstrom,
    fin_width_bottom=80 * Angstrom,
    fin_height=120 * Angstrom,
    taper_ratio=0.7,
    substrate_height=40.0 * Angstrom,
    margin=20.0 * Angstrom,
    top_vacuum=40.0 * Angstrom,
    surface_hkl=(1, 0, 0),
    fin_position="right",
):

    h, k, l = surface_hkl
    layer_spacing = 1.357 * Angstrom
    needed_thickness = substrate_height + fin_height + margin
    n_layers = int(np.ceil(float(needed_thickness.inUnitsOf(Angstrom) / layer_spacing.inUnitsOf(Angstrom))))
    # Keep it even to match the 2-atom basis convention used by cleave(layers=n_layers/2)
    if n_layers % 2 == 1:
        n_layers += 1

    slab = get_si_slab(
        n_layers=n_layers,
        a=a,
        h=h,
        k=k,
        l=l,
        top_vacuum=top_vacuum,
    )

    # Make the in-plane cell wide enough in y to fit the fin + margins.
    total_width = fin_width_bottom + 2.0 * margin
    v = slab.bravaisLattice().primitiveVectors().inUnitsOf(Angstrom)
    nx = 1
    step_y = float(np.linalg.norm(v[1]))
    ny = max(1, int(np.ceil(float(total_width.inUnitsOf(Angstrom)) / step_y)))

    block = slab.repeat(nx, ny, 1).center()

    coords = block.cartesianCoordinates().inUnitsOf(Angstrom)
    elements = block.elements()
    
    # Place the fin within the periodic y direction.
    # - "right": fin near +y edge (leaves long substrate on left)
    # - "left":  fin near -y edge
    # - "center": fin centered
    y = coords[:, 1]
    y_min = float(np.min(y))
    y_max = float(np.max(y))
    fin_w_bot_A = float(fin_width_bottom.inUnitsOf(Angstrom))
    margin_A = float(margin.inUnitsOf(Angstrom))

    if fin_position == "center":
        fin_center_y = 0.5 * (y_min + y_max)
    elif fin_position == "right":
        fin_center_y = y_max - (margin_A + 0.5 * fin_w_bot_A)
    elif fin_position == "left":
        fin_center_y = y_min + (margin_A + 0.5 * fin_w_bot_A)
    else:
        raise ValueError('fin_position must be one of: "left", "center", "right"')

    y_rel = y - fin_center_y
    z = coords[:, 2]

    z_min = np.min(z)
    z_substrate_top = z_min + substrate_height.inUnitsOf(Angstrom)
    
    fin_w_bot = fin_width_bottom.inUnitsOf(Angstrom)
    fin_w_top = fin_w_bot * taper_ratio
    fin_h = fin_height.inUnitsOf(Angstrom)
    
    indices_to_keep = []
    
    # now we delete
    for i in range(len(elements)):
        h_from_sub = z[i] - z_substrate_top
        if h_from_sub <= 0:
            indices_to_keep.append(i)
            continue
            
        if h_from_sub > fin_h:
            continue
        current_width = fin_w_bot + (h_from_sub / fin_h) * (fin_w_top - fin_w_bot)
        y_limit = current_width / 2.0
        
        if abs(y_rel[i]) <= y_limit:
            indices_to_keep.append(i)
        
    final_elements = [elements[i] for i in indices_to_keep]
    final_coords = coords[indices_to_keep] * Angstrom
    
    new_config = BulkConfiguration(
        bravais_lattice=block.bravaisLattice(),
        elements=final_elements,
        cartesian_coordinates=final_coords
    )
    new_config = new_config.center()
    final_config = passivate(new_config, All)
    
    return final_config


def relax_structure(
    configuration,
    substrate_height=40.0 * Angstrom,
    fix_bottom_thickness=5.0 * Angstrom,
    fix_left_substrate=True,
    left_fixed_width=60.0 * Angstrom,
):
  
    calculator = TremoloXCalculator(parameters=Tersoff_SiNH_1999())
    configuration.setCalculator(calculator)
    coords = configuration.cartesianCoordinates()
    y = coords[:, 1]
    z = coords[:, 2]
    min_z = np.min(z)

    fixed_indices = set(np.where(z < (min_z + fix_bottom_thickness))[0].tolist())


    if fix_left_substrate:
        y_min = np.min(y)
        in_left_strip = y < (y_min + left_fixed_width)
        in_substrate = z < (min_z + substrate_height)
        fixed_indices.update(np.where(in_left_strip & in_substrate)[0].tolist())

    fixed_indices = sorted(fixed_indices)
    
    constraints = [FixAtomConstraints(fixed_indices)]

    relaxed_config = OptimizeGeometry(
        configuration,
        max_forces=0.05 * eV / Angstrom,
        constraints=constraints,
        disable_stress=True
    )
    return relaxed_config
# different shapes
taper_ratios = [1.0, 0.7, 0.4] 

# diff dims
fin_dims = [
    (60.0, 100.0),
    (80.0, 120.0)
]

out_dir = os.path.join(os.path.dirname(__file__), "fin_structures")
if rank == 0:
    os.makedirs(out_dir, exist_ok=True)
    print(f"Saving fin structures to: {out_dir}")

comm.barrier()

total = len(taper_ratios) * len(fin_dims)
job_idx = 0

for width_val, height_val in fin_dims:
    for taper_val in taper_ratios:
        job_idx += 1
        fin_struct = create_fin(
            fin_width_bottom=width_val * Angstrom,
            fin_height=height_val * Angstrom,
            taper_ratio=taper_val,
            fin_position="right",
        )
        relaxed_fin = relax_structure(
            fin_struct,
            substrate_height=40.0 * Angstrom,
            fix_bottom_thickness=5.0 * Angstrom,
            fix_left_substrate=True,
            left_fixed_width=60.0 * Angstrom,
        )
        if rank == 0:
            w_tag = int(width_val)
            h_tag = int(height_val)
            t_tag = _format_float_for_filename(taper_val)
            
            out_name = f"fin_Si_W{w_tag}_H{h_tag}_taper{t_tag}.hdf5"
            out_path = os.path.join(out_dir, out_name)

            if os.path.exists(out_path):
                os.remove(out_path)

            obj_id = f"Fin_W{w_tag}_H{h_tag}_taper{t_tag}"
            nlsave(out_path, relaxed_fin, object_id=obj_id)
        comm.barrier()
