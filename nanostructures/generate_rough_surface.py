import os
import numpy as np
from scipy.spatial import cKDTree
from mpi4py import MPI

from QuantumATK import *

comm = MPI.COMM_WORLD
rank = comm.Get_rank()

if rank == 0:
    print(f'Process {rank} running!')

def generate_height_map(shape_x, shape_y, rms_height, correlation_length, grid_res=128):
    """
    Generates a 2D surface height map
    """
    
    L1, L2 = shape_x, shape_y
    q_x = np.fft.fftfreq(grid_res, d=L1/grid_res)
    q_y = np.fft.fftfreq(grid_res, d=L2/grid_res)
    Qx, Qy = np.meshgrid(q_x, q_y)
    Q_sq = Qx**2 + Qy**2

    # fourier transform of the auto correlation given 
    power_spectrum = (2 * np.pi * correlation_length**2) / ((1 + Q_sq * correlation_length**2) ** 1.5)
    
    np.random.seed(rank + 234) 
    noise = np.random.normal(0, 1, (grid_res, grid_res)) + 1j * np.random.normal(0, 1, (grid_res, grid_res))
    
    roughness_k = noise * np.sqrt(power_spectrum)
    roughness_real = np.fft.ifft2(roughness_k).real
    
    # Normalize
    current_rms = np.std(roughness_real)
    if current_rms > 0:
        roughness_real *= (rms_height / current_rms)
        
    return roughness_real

def apply_roughness_and_clean(structure, target_n_layers, rms_height, correlation_length):
    """carves the silicon according the height map"""
    lattice_vectors = structure.bravaisLattice().primitiveVectors().inUnitsOf(Angstrom)
    Lx = np.linalg.norm(lattice_vectors[0])
    Ly = np.linalg.norm(lattice_vectors[1])
    
    grid_res = 128
    height_map = generate_height_map(Lx, Ly, rms_height, correlation_length, grid_res)

    coords = structure.cartesianCoordinates().inUnitsOf(Angstrom)
    elements = structure.elements()
    
    si_indices = [i for i, e in enumerate(elements) if e != Hydrogen]
    si_z = coords[si_indices, 2]
    z_min = np.min(si_z)
    
    z_levels = np.unique(np.round(si_z, 1))
    
    if len(z_levels) < target_n_layers:
        print(f"Warning: Input slab is thinner than target layers! ({len(z_levels)} < {target_n_layers})")
        target_z = np.max(si_z)
    else:
        target_z = z_levels[target_n_layers - 1]
    frac_coords = structure.fractionalCoordinates()
    indices_to_keep = []
    
    safe_z_cutoff = target_z - (2.0 * rms_height)

    potential_survivors = []

    for i in range(len(elements)):
        if elements[i] == Hydrogen:
            continue
            
        x, y, z = coords[i]
        
        if z < safe_z_cutoff:
            indices_to_keep.append(i)
            continue
            
        # map
        u, v, w = frac_coords[i]
        ix = int(u * grid_res) % grid_res
        iy = int(v * grid_res) % grid_res
        
        # only atoms below the threshold
        roughness_offset = height_map[ix, iy]
        threshold = target_z + roughness_offset
        
        if z < threshold:
            potential_survivors.append(i)

    survivor_indices = indices_to_keep + potential_survivors
    
    survivor_coords = coords[survivor_indices]
    
    shifts = []
    for dx in [-Lx, 0, Lx]:
        for dy in [-Ly, 0, Ly]:
            shifts.append([dx, dy, 0.0])
            
    cloud_coords = []
    for shift in shifts:
        cloud_coords.append(survivor_coords + shift)
    big_cloud = np.vstack(cloud_coords)
    
    # build tree 
    tree = cKDTree(big_cloud)
    dists, _ = tree.query(survivor_coords, k=2)
    bond_cutoff = 2.8
    mask_connected = dists[:, 1] < bond_cutoff
    
    final_indices = [survivor_indices[i] for i in range(len(survivor_indices)) if mask_connected[i]]
    
    deleted_islands = len(survivor_indices) - len(final_indices)
    if rank == 0 and deleted_islands > 0:
        print(f"  [KD-Tree] Removed {deleted_islands} isolated floating atoms.")

    # rebuild 
    final_elements = [elements[i] for i in final_indices]
    final_coords = coords[final_indices] * Angstrom
    
    new_config = BulkConfiguration(
        bravais_lattice=structure.bravaisLattice(),
        elements=final_elements,
        cartesian_coordinates=final_coords
    )
    
    final_config = passivate(new_config, All)
    return final_config


def get_crystalline_si(n_layers, a=5.431 * Angstrom, h=1, k=0, l=0, vacuum_gap=20*Angstrom):
    lattice = FaceCenteredCubic(a)
    elements = [Silicon, Silicon]
    fractional_coordinates = [[0, 0, 0], [0.25, 0.25, 0.25]]
    
    bulk = BulkConfiguration(lattice, elements, fractional_coordinates=fractional_coordinates)
    
    cleave_parameters = {'h': h, 'k': k, 'l': l, 'layers': n_layers / 2,
                         'top_vacuum': vacuum_gap, 'bottom_vacuum': 0.0 * Angstrom}
    return bulk.cleave(**cleave_parameters).center()

def make_supercell(structure, rep_a=1, rep_b=1, rep_c=1):
    return structure.repeat(rep_a, rep_b, rep_c)

def create_rough_surface_configuration(a = 5.431 * Angstrom, n_layer_value = 10, rms = .14, corr = .7):
    rms, corr = rms * 10, corr * 10
    buffer_layers = int(np.ceil((2.5 * rms) / 1.357)) + 2
    n_total_layers = n_layer_value + buffer_layers
    base = get_crystalline_si(n_layers=n_total_layers, a=a)
    v = base.bravaisLattice().primitiveVectors().inUnitsOf(Angstrom)
    size_x = np.linalg.norm(v[0])
    size_y = np.linalg.norm(v[1])
    
    req_width = max(2.0 * corr, 10)
    rep_x = int(np.ceil(req_width / size_x))
    rep_y = int(np.ceil(req_width / size_y))
    if rank == 0: print(rep_x)

    structure = make_supercell(base, rep_x, rep_y, 1)
    rough_slab = apply_roughness_and_clean(structure, n_layer_value, rms_height=rms, correlation_length=corr)

    return rough_slab

a = 5.431 * Angstrom


def _format_float_for_filename(x: float) -> str:
    return (f"{x:.2f}").replace(".", "p")


if __name__ == "__main__":
    # Requested batch parameters
    rms = [.14]
    corr = [.7]
    n_layer_values = [5, 10,20]

    out_dir = os.path.join(os.path.dirname(__file__), "rough_silicon_slabs")
    if rank == 0:
        os.makedirs(out_dir, exist_ok=True)
        print(f"Saving rough structures to: {out_dir}")
        print(f"Parameters: rms={rms}, corr={corr}, n_layers={n_layer_values}")

    comm.barrier()

    total = len(rms) * len(corr) * len(n_layer_values)
    job_idx = 0

    for rms_val in rms:
        for corr_val in corr:
            for n_layers_target in n_layer_values:
                job_idx += 1
                comm.barrier()
                if rank == 0:
                    print(
                        f"[{job_idx}/{total}] Generating rough slab: "
                        f"n_layers={n_layers_target}, rms={rms_val}, corr={corr_val}"
                    )

                rough_slab = create_rough_surface_configuration(
                    a=a,
                    n_layer_value=int(n_layers_target),
                    rms=float(rms_val),
                    corr=float(corr_val),
                )

                comm.barrier()
                if rank == 0:
                    rms_tag = _format_float_for_filename(float(rms_val))
                    corr_tag = _format_float_for_filename(float(corr_val))
                    out_name = f"rough_Si_{n_layers_target}L_rms{rms_tag}_corr{corr_tag}.hdf5"
                    out_path = os.path.join(out_dir, out_name)

                    if os.path.exists(out_path):
                        os.remove(out_path)

                    obj_id = f"Si_Roughness_{n_layers_target}L_rms{rms_tag}_corr{corr_tag}"
                    nlsave(out_path, rough_slab, object_id=obj_id)
                    print(f"Saved: {out_path}")

    comm.barrier()
    if rank == 0:
        print("Done.")
