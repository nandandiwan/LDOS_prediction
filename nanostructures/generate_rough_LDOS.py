import os
import time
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
    
    np.random.seed(rank + 345) 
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
    buffer_layers = int(np.ceil((2.5 * rms) / 1.357)) + 2
    n_total_layers = n_layer_value + buffer_layers
    base = get_crystalline_si(n_layers=n_total_layers, a=a)
    v = base.bravaisLattice().primitiveVectors().inUnitsOf(Angstrom)
    size_x = np.linalg.norm(v[0])
    size_y = np.linalg.norm(v[1])
    
    req_width = max(2.0 * corr, 5)
    rep_x = int(np.ceil(req_width / size_x))
    rep_y = int(np.ceil(req_width / size_y))

    structure = make_supercell(base, rep_x, rep_y, 1)
    rough_slab = apply_roughness_and_clean(structure, n_layer_value, rms_height=rms, correlation_length=corr)

    return rough_slab
def add_calculator(geometry, calculator_type='SE', k_points=10, density_mesh_cutoff=10.0 * Hartree,
                   **calculator_parameters):
    k_point_sampling = MonkhorstPackGrid(
        na=k_points,
        nb=k_points,
    )
    numerical_accuracy_parameters = NumericalAccuracyParameters(
        k_point_sampling=k_point_sampling,
        density_mesh_cutoff=density_mesh_cutoff,
    )

    if calculator_type == 'SE':
        if calculator_parameters.get('SCC_on', True):
            iteration_control_parameters = IterationControlParameters()
        else:
            iteration_control_parameters = None

        # Some MPI layouts can trigger internal distributed sparse gather issues
        # for SemiEmpirical calculations. Force the calculator to use a single
        # MPI process unless the user explicitly overrides.
        parallel_parameters = calculator_parameters.get('parallel_parameters', None)
        if parallel_parameters is None:
            try:
                world_size = MPI.COMM_WORLD.Get_size()
            except Exception:
                world_size = 1

            if world_size > 1:
                parallel_parameters = ParallelParameters(processes_per_individual=1)

        hamiltonian_parametrization = SlaterKosterHamiltonianParametrization(
            basis_set=Bassani.SiH_Basis)
        calculator = SemiEmpiricalCalculator(
            hamiltonian_parametrization=hamiltonian_parametrization,
            numerical_accuracy_parameters=numerical_accuracy_parameters,
            iteration_control_parameters=iteration_control_parameters,
            parallel_parameters=parallel_parameters,
        )
    elif calculator_type == 'LCAO':
        calculator = LCAOCalculator(
            numerical_accuracy_parameters=numerical_accuracy_parameters,
        )
    else:
        raise ValueError(f'Calculator type {calculator_type} is unknown!')

    geometry.setCalculator(calculator)
    geometry.update()

    return


def generate_ldos(geometry, energies_eV, k_points=150, broadening_eV=0.05):
    """LDOS proxy for SemiEmpirical: site-resolved DOS vs energy.

    Your QuantumATK build reports that SemiEmpiricalCalculator does not support
    the LocalDensityOfStates analysis object. For TB, the closest supported
    LDOS-like quantity is a site-projected DOS on an explicit energy grid.
    """

    energies = np.asarray(energies_eV, dtype=float) * eV
    k_point_grid = MonkhorstPackGrid(
        na=k_points,
        nb=k_points,
    )

    dos = ProjectedDensityOfStates(
        configuration=geometry,
        projections=ProjectOnSites,
        kpoints=k_point_grid,
        energies=energies,
        energy_zero_parameter=FermiLevel,
        bands_above_fermi_level=All,
        spectrum_method=GaussianBroadening(broadening=float(broadening_eV) * eV),
    )

    dos_values = dos.evaluate()
    dos_energies = dos.energies()
    dos_energy_fermi = dos.fermiLevel()

    return dos_energies, dos_values, dos_energy_fermi


FORCE_OVERWRITE = False
SCC_on = False

# Output
OUTPUT_DIR = "rough_ldos_outputs"

# Roughness + structure parameters
N_LAYERS_VALUES = [5]
RMS_VALUES = [0.14]
CORR_VALUES = [0.7]

# Electronic structure parameters
K_POINTS_LDOS = 150
E_RANGE = 3.0
E_POINTS = 201
DOS_BROADENING_eV = 0.05


run_index = 1
total_runs = len(N_LAYERS_VALUES) * len(RMS_VALUES) * len(CORR_VALUES)

for n_layers in N_LAYERS_VALUES:
    for rms in RMS_VALUES:
        for corr in CORR_VALUES:
            comm.barrier()
            start_time = 0.0
            end_time = 0.0

            tag = f"rough_n{n_layers}_rms{rms}_corr{corr}_kldos{K_POINTS_LDOS}" \
                  f"_Erange{E_RANGE}_Epts{E_POINTS}".replace(".", "p")
            npz_path = os.path.join(OUTPUT_DIR, f"{tag}.npz")
            h5_path = os.path.join(OUTPUT_DIR, f"{tag}.hdf5")

            skip = False
            if rank == 0:
                print(f"Run {run_index} / {total_runs}: n_layers={n_layers}, rms={rms}, corr={corr}")
                if (os.path.exists(npz_path) or os.path.exists(h5_path)) and not FORCE_OVERWRITE:
                    print("  Skipping (output exists).")
                    skip = True

            skip = comm.bcast(skip, root=0)
            if skip:
                run_index += 1
                continue

            if rank == 0 and not os.path.exists(OUTPUT_DIR):
                os.makedirs(OUTPUT_DIR, exist_ok=True)

            comm.barrier()
            if rank == 0:
                start_time = time.process_time()

            rough_slab = create_rough_surface_configuration(
                n_layer_value=int(n_layers),
                rms=float(rms),
                corr=float(corr),
            )

            comm.barrier()
            add_calculator(geometry=rough_slab, SCC_on=SCC_on)

            comm.barrier()
            energies_eV = np.linspace(-E_RANGE, E_RANGE, E_POINTS)
            ldos_energies, ldos_values, fermi = generate_ldos(
                geometry=rough_slab,
                energies_eV=energies_eV,
                k_points=K_POINTS_LDOS,
                broadening_eV=DOS_BROADENING_eV,
            )

            comm.barrier()
            if rank == 0:
                end_time = time.process_time()

            if rank == 0:
                # Structure metadata
                positions_angstroms = rough_slab.cartesianCoordinates().inUnitsOf(Angstrom)
                atomic_numbers = np.array(rough_slab.atomicNumbers())
                primitive_vectors_angstroms = rough_slab.primitiveVectors().inUnitsOf(Angstrom)

                # Convert quantities to plain numpy arrays
                fermi_eV = fermi.inUnitsOf(eV)
                ldos_energies_eV = ldos_energies.inUnitsOf(eV)
                ldos_values_inv_eV = ldos_values.inUnitsOf(eV ** -1)

                arrays = {
                    "positions_angstroms": positions_angstroms,
                    "atomic_numbers": atomic_numbers,
                    "primitive_vectors_angstroms": primitive_vectors_angstroms,
                    "fermi_energy_eV": fermi_eV,
                    "ldos_energies_eV": ldos_energies_eV,
                    "ldos_values_inv_eV": ldos_values_inv_eV,
                }

                attrs = {
                    "n_layers": int(n_layers),
                    "rms": float(rms),
                    "corr": float(corr),
                    "k_points_ldos": int(K_POINTS_LDOS),
                    "e_range": float(E_RANGE),
                    "e_points": int(E_POINTS),
                    "dos_broadening_eV": float(DOS_BROADENING_eV),
                    "scc_on": bool(SCC_on),
                    "runtime_process_time_s": float(end_time - start_time),
                }

                np.savez(npz_path, **arrays, **attrs)

                if os.path.exists(h5_path):
                    os.remove(h5_path)

                nlsave(h5_path, rough_slab, object_id="configuration")
                for name, arr in arrays.items():
                    nlsave(h5_path, arr, object_id=name)
                nlsave(h5_path, attrs, object_id="metadata")

                print(f"  Saved: {npz_path}")
                print(f"  Saved: {h5_path}")
                print(f"  Runtime: {end_time - start_time:.2f} s")

            run_index += 1

