import os
import time
import numpy as np

# Prefer importing QuantumATK explicitly; it also provides NanoLanguage symbols.
from QuantumATK import *

print('Running device DOS/LDOS workflow (single process).')


def _parse_int_list_env(name: str, default: str):
    raw = os.environ.get(name, default)
    return [int(x.strip()) for x in raw.split(',') if x.strip()]


def _parse_float_list_env(name: str, default: str):
    raw = os.environ.get(name, default)
    return [float(x.strip()) for x in raw.split(',') if x.strip()]

def build_bulk_si(a=5.431 * Angstrom):
    lattice = SimpleCubic(a)

    # Diamond cubic conventional cell basis (8 atoms).
    elements = [Silicon] * 8
    fractional_coordinates = [
        [0.0, 0.0, 0.0],
        [0.0, 0.5, 0.5],
        [0.5, 0.0, 0.5],
        [0.5, 0.5, 0.0],
        [0.25, 0.25, 0.25],
        [0.25, 0.75, 0.75],
        [0.75, 0.25, 0.75],
        [0.75, 0.75, 0.25],
    ]
    return BulkConfiguration(
        bravais_lattice=lattice,
        elements=elements,
        fractional_coordinates=fractional_coordinates,
    )


def _unitcell_volume_cm3(configuration):
    volume = configuration.bravaisLattice().unitCellVolume()
    # Convert m^3 -> cm^3
    return float(volume / (0.01 * Meter) ** 3)


def _equivalent_electrode_length(configuration):
    # DeviceConfiguration transport direction is C.
    pv = configuration.bravaisLattice().primitiveVectors()
    pv_ang = pv.inUnitsOf(Angstrom)
    return float(np.linalg.norm(pv_ang[2])) * Angstrom


def _device_length_c(configuration):
    pv = configuration.bravaisLattice().primitiveVectors().inUnitsOf(Angstrom)
    return float(pv[2][2]) * Angstrom


def build_si_device(
    n_cells_c,
    a,
    doping_density_cm3,
):
    """Build a simple Si two-terminal DeviceConfiguration along C.

    Electrodes are heavily n-doped Si (via AtomicCompensationCharge) to mimic
    metal-like contacts. This function builds geometry only (no calculator).
    """

    electrode = build_bulk_si(a=a)
    left_electrode = electrode.copy()
    right_electrode = electrode.copy()

    if doping_density_cm3 and doping_density_cm3 > 0.0:
        volume_cm3 = _unitcell_volume_cm3(electrode)
        # Charge per atom to reach a target doping density.
        doping_per_atom = float(doping_density_cm3 * volume_cm3 / len(electrode.elements()))

        # Use n-type doping on both electrodes to make them conducting.
        left_electrode.setExternalPotential(
            AtomicCompensationCharge([(Silicon, doping_per_atom)])
        )
        right_electrode.setExternalPotential(
            AtomicCompensationCharge([(Silicon, doping_per_atom)])
        )

    # Repeat along the transport direction (C).
    central_region = electrode.repeat(1, 1, int(n_cells_c))

    device = DeviceConfiguration(
        central_region,
        [left_electrode, right_electrode],
        equivalent_electrode_lengths=[
            _equivalent_electrode_length(left_electrode),
            _equivalent_electrode_length(right_electrode),
        ],
        transverse_electrode_repetitions=[[1, 1], [1, 1]],
    )
    return device


def add_device_calculator(
    device,
    electrode_voltages,
    k_points: int,
    density_mesh_cutoff,
    basis_set=None,
):
    if basis_set is None:
        basis_set = Bassani.Si_Basis

    k_point_sampling = MonkhorstPackGrid(
        na=int(k_points),
        nb=int(k_points),
    )
    numerical_accuracy_parameters = NumericalAccuracyParameters(
        k_point_sampling=k_point_sampling,
        density_mesh_cutoff=density_mesh_cutoff,
    )
    hamiltonian_parametrization = SlaterKosterHamiltonianParametrization(
        basis_set=basis_set
    )
    calculator = DeviceSemiEmpiricalCalculator(
        hamiltonian_parametrization=hamiltonian_parametrization,
        numerical_accuracy_parameters=numerical_accuracy_parameters,
        iteration_control_parameters=IterationControlParameters(),
        electrode_voltages=electrode_voltages,
        checkpoint_handler=NoCheckpointHandler,
    )
    device.setCalculator(calculator)
    device.update()
    return calculator


def evaluate_device_dos_and_ldos(
    device,
    energies,
    k_points: int,
    density_mesh_cutoff,
    ldos_reduce: str,
):
    """Compute device DOS and LDOS.

    QuantumATK V-2023.12 does not have a ProjectedDeviceDensityOfStates class.
    As a practical substitute, we compute:
    - Device DOS (total)
    - Device DOS contributions from Left / Right electrodes
    - Local Device DOS (LDOS) on a real-space grid
    """

    kpoints = MonkhorstPackGrid(na=int(k_points), nb=int(k_points))

    dos_total_obj = DeviceDensityOfStates(
        configuration=device,
        energies=energies,
        kpoints=kpoints,
        energy_zero_parameter=AverageFermiLevel,
    )
    dos_left_obj = DeviceDensityOfStates(
        configuration=device,
        energies=energies,
        kpoints=kpoints,
        contributions=Left,
        energy_zero_parameter=AverageFermiLevel,
    )
    dos_right_obj = DeviceDensityOfStates(
        configuration=device,
        energies=energies,
        kpoints=kpoints,
        contributions=Right,
        energy_zero_parameter=AverageFermiLevel,
    )

    dos_total = dos_total_obj.evaluate()
    dos_left = dos_left_obj.evaluate()
    dos_right = dos_right_obj.evaluate()
    dos_energies = dos_total_obj.energies()
    dos_e0 = dos_total_obj.energyZero()

    ldos_reduce = (ldos_reduce or 'sum_xy').lower()
    ldos_unit_str = None
    ldos_shape = None
    ldos_primitive_vectors = None
    ldos_z = None
    ldos_reduced_list = []
    for energy in energies:
        ldos_obj = LocalDeviceDensityOfStates(
            configuration=device,
            energy=energy,
            kpoints=kpoints,
            density_mesh_cutoff=density_mesh_cutoff,
            energy_zero_parameter=AverageFermiLevel,
        )

        if ldos_unit_str is None:
            try:
                ldos_unit_str = str(ldos_obj.unit())
            except Exception:
                ldos_unit_str = None
        if ldos_shape is None:
            try:
                ldos_shape = tuple(int(x) for x in ldos_obj.shape())
            except Exception:
                ldos_shape = None
        if ldos_primitive_vectors is None:
            try:
                ldos_primitive_vectors = np.array(ldos_obj.primitiveVectors().inUnitsOf(Angstrom))
            except Exception:
                ldos_primitive_vectors = None

        if ldos_reduce == 'none':
            grid = ldos_obj.spinProjection(spin=Spin.Sum).toArray()
            ldos_reduced_list.append(np.asarray(grid, dtype=np.float32))
            continue

        if ldos_reduce == 'sum_all':
            proj_type = 'sum'
        elif ldos_reduce == 'sum_xy':
            proj_type = 'sum'
        elif ldos_reduce in {'avg_xy', 'average_xy'}:
            proj_type = 'average'
        else:
            raise ValueError('LDOS_REDUCE must be one of: none, sum_xy, avg_xy, sum_all')

        z_axis, ldos_c = ldos_obj.axisProjection(
            projection_type=proj_type,
            axis='c',
            spin=Spin.Sum,
            coordinate_type=Cartesian,
        )
        z_axis = np.asarray(z_axis)
        ldos_c = np.asarray(ldos_c)

        if ldos_z is None:
            ldos_z = z_axis
        elif ldos_z.shape != z_axis.shape or np.max(np.abs(ldos_z - z_axis)) > 1e-12:
            raise RuntimeError('LDOS z-axis grid changed between energies; cannot stack results reliably.')

        if ldos_reduce == 'sum_all':
            ldos_reduced_list.append(float(np.sum(ldos_c)))
        else:
            ldos_reduced_list.append(ldos_c)

    if ldos_reduce == 'none':
        try:
            ldos_reduced = np.stack(ldos_reduced_list, axis=0)
        except Exception:
            ldos_reduced = np.array(ldos_reduced_list, dtype=object)
    elif ldos_reduce == 'sum_all':
        ldos_reduced = np.array(ldos_reduced_list, dtype=float)
    elif ldos_reduce == 'sum_xy':
        ldos_reduced = np.stack(ldos_reduced_list, axis=0)
    else:
        # Should be unreachable due to the checks above.
        ldos_reduced = np.array(ldos_reduced_list, dtype=object)

    return {
        'dos_energies': dos_energies,
        'dos_total': dos_total,
        'dos_left': dos_left,
        'dos_right': dos_right,
        'dos_energy_zero': dos_e0,
        'ldos_reduced': ldos_reduced,
        'ldos_z': ldos_z,
        'ldos_unit_str': ldos_unit_str,
        'ldos_grid_shape': (np.array(ldos_shape, dtype=int) if ldos_shape is not None else np.array([], dtype=int)),
        'ldos_primitive_vectors_A': (
            np.array(ldos_primitive_vectors, dtype=float) if ldos_primitive_vectors is not None else np.array([], dtype=float)
        ),
    }

FORCE_OVERWRITE = os.environ.get('FORCE_OVERWRITE', '').lower() in {'1', 'true', 'yes'}

DEVICE_CONFIGS_DIR = os.environ.get('DEVICE_CONFIGS_DIR', 'device_configs')
OUTPUT_DIR = os.environ.get('OUTPUT_DIR', 'device_outputs')

# Device settings (override via env):
# - N_LAYER_VALUES="5,10,15"
# - A_VALUES_ANG="5.431"
# - E_FIELD_VALUES_V_PER_ANG="0.0,0.01,0.05"
a_values = [x * Angstrom for x in _parse_float_list_env('A_VALUES_ANG', '5.431')]
n_layer_values = _parse_int_list_env('N_LAYER_VALUES', '5,10,15')  # unit cells along C

# Doping density for the electrodes (cm^-3). Large values mimic metallic contacts.
DOPING_DENSITY_CM3 = float(os.environ.get('DOPING_DENSITY_CM3', '1e20'))

e_field_values = [
    x * Volt / Angstrom
    for x in _parse_float_list_env('E_FIELD_VALUES_V_PER_ANG', '0.0,0.01,0.05')
]

# Calculator / analysis settings
k_points = int(os.environ.get('K_POINTS', '21'))
density_mesh_cutoff = float(os.environ.get('DENSITY_MESH_CUTOFF_HA', '10.0')) * Hartree
energy_window_eV = float(os.environ.get('ENERGY_WINDOW_EV', '2.0'))
energy_points = int(os.environ.get('ENERGY_POINTS', '401'))
LDOS_REDUCE = os.environ.get('LDOS_REDUCE', 'none')

os.makedirs(DEVICE_CONFIGS_DIR, exist_ok=True)
os.makedirs(OUTPUT_DIR, exist_ok=True)

i = 1
for n_layers in n_layer_values:
    for a_val in a_values:
        for e_field in e_field_values:
            # Clean filename
            e_field_str = f"{e_field.inUnitsOf(Volt / Angstrom):.4f}VAng"
            base_name = f"SiDevice_n={n_layers}_a={a_val.inUnitsOf(Angstrom):.3f}_E={e_field_str}"

            device_file = os.path.join(DEVICE_CONFIGS_DIR, f"{base_name}.hdf5")
            output_npz = os.path.join(OUTPUT_DIR, f"{base_name}.npz")

            print(f'[{i}] n={n_layers}, E={e_field_str}, k={k_points}x{k_points}')

            if os.path.isfile(output_npz) and not FORCE_OVERWRITE:
                print(f'  > NPZ exists, skipping: {output_npz}')
                i += 1
                continue

            if os.path.isfile(device_file) and not FORCE_OVERWRITE:
                print(f'  > Loading existing device: {device_file}')
                device = nlread(device_file, DeviceConfiguration)[0]
            else:
                device = build_si_device(
                    n_cells_c=n_layers,
                    a=a_val,
                    doping_density_cm3=DOPING_DENSITY_CM3,
                )

                Lc = _device_length_c(device)
                bias = e_field * Lc  # UnitQuantity in Volt
                # Symmetric bias: [-V/2, +V/2]
                electrode_voltages = [(-0.5 * bias), (0.5 * bias)]

                print(
                    f"  > Bias = {bias.inUnitsOf(Volt):.6g} V "
                    f"(Lc={Lc.inUnitsOf(Angstrom):.3f} Å)"
                )
                add_device_calculator(
                    device=device,
                    electrode_voltages=electrode_voltages,
                    k_points=k_points,
                    density_mesh_cutoff=density_mesh_cutoff,
                    basis_set=Bassani.Si_Basis,
                )

                # Save device+calculator for Builder/restart.
                nlsave(device_file, device)

            # If we loaded from disk, infer bias/Lc for metadata.
            Lc = _device_length_c(device)
            bias = e_field * Lc

            energies = np.linspace(-energy_window_eV, energy_window_eV, energy_points) * eV
            t0 = time.time()
            results = evaluate_device_dos_and_ldos(
                device=device,
                energies=energies,
                k_points=k_points,
                density_mesh_cutoff=density_mesh_cutoff,
                ldos_reduce=LDOS_REDUCE,
            )
            print(f"  > DOS/LDOS done in {time.time() - t0:.1f}s")

            np.savez_compressed(
                output_npz,
                energies_eV=results['dos_energies'].inUnitsOf(eV),
                dos_total_inv_eV=results['dos_total'].inUnitsOf(eV ** -1),
                dos_left_inv_eV=results['dos_left'].inUnitsOf(eV ** -1),
                dos_right_inv_eV=results['dos_right'].inUnitsOf(eV ** -1),
                dos_energy_zero_eV=results['dos_energy_zero'].inUnitsOf(eV),
                ldos_reduced=results['ldos_reduced'],
                ldos_z_A=(results['ldos_z'] if results.get('ldos_z', None) is not None else np.array([])),
                ldos_reduce_mode=str(LDOS_REDUCE),
                ldos_unit_str=str(results.get('ldos_unit_str', '')),
                ldos_grid_shape=np.array(results.get('ldos_grid_shape', np.array([], dtype=int))),
                ldos_primitive_vectors_A=np.array(results.get('ldos_primitive_vectors_A', np.array([], dtype=float))),
                bias_voltage_V=bias.inUnitsOf(Volt),
                e_field_V_per_A=e_field.inUnitsOf(Volt / Angstrom),
                device_length_c_A=Lc.inUnitsOf(Angstrom),
                doping_density_cm3=DOPING_DENSITY_CM3,
                lattice_constant_A=a_val.inUnitsOf(Angstrom),
                n_cells_c=int(n_layers),
                k_points=int(k_points),
                density_mesh_cutoff_Ha=float(density_mesh_cutoff.inUnitsOf(Hartree)),
            )

            print(f"  > Saved device: {device_file}")
            print(f"  > Saved arrays: {output_npz}")
            i += 1