# %% SiDevice_n=15_a=5.431_E=0.0000VAng.hdf5

# -------------------------------------------------------------
# Left Electrode
# -------------------------------------------------------------

# Set up lattice
left_electrode_lattice = SimpleCubic(5.431*Angstrom)

# Define elements
left_electrode_elements = [Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon]

# Define coordinates
left_electrode_coordinates = [[ 0.     ,  0.     ,  0.     ],
                              [ 0.     ,  2.7155 ,  2.7155 ],
                              [ 2.7155 ,  0.     ,  2.7155 ],
                              [ 2.7155 ,  2.7155 ,  0.     ],
                              [ 1.35775,  1.35775,  1.35775],
                              [ 1.35775,  4.07325,  4.07325],
                              [ 4.07325,  1.35775,  4.07325],
                              [ 4.07325,  4.07325,  1.35775]]*Angstrom

# Set up configuration
left_electrode = BulkConfiguration(
    bravais_lattice=left_electrode_lattice,
    elements=left_electrode_elements,
    cartesian_coordinates=left_electrode_coordinates
    )

# Add external potential
external_potential = AtomicCompensationCharge([
    (Silicon, 0.0020023934748875003)
    ])

left_electrode.setExternalPotential(external_potential)

# -------------------------------------------------------------
# Right Electrode
# -------------------------------------------------------------

# Set up lattice
right_electrode_lattice = SimpleCubic(5.431*Angstrom)

# Define elements
right_electrode_elements = [Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                            Silicon]

# Define coordinates
right_electrode_coordinates = [[ 0.     ,  0.     ,  0.     ],
                               [ 0.     ,  2.7155 ,  2.7155 ],
                               [ 2.7155 ,  0.     ,  2.7155 ],
                               [ 2.7155 ,  2.7155 ,  0.     ],
                               [ 1.35775,  1.35775,  1.35775],
                               [ 1.35775,  4.07325,  4.07325],
                               [ 4.07325,  1.35775,  4.07325],
                               [ 4.07325,  4.07325,  1.35775]]*Angstrom

# Set up configuration
right_electrode = BulkConfiguration(
    bravais_lattice=right_electrode_lattice,
    elements=right_electrode_elements,
    cartesian_coordinates=right_electrode_coordinates
    )

# Add external potential
external_potential = AtomicCompensationCharge([
    (Silicon, 0.0020023934748875003)
    ])

right_electrode.setExternalPotential(external_potential)

# -------------------------------------------------------------
# Central Region
# -------------------------------------------------------------

# Set up lattice
vector_a = [5.431, 0.0, 0.0]*Angstrom
vector_b = [0.0, 5.431, 0.0]*Angstrom
vector_c = [0.0, 0.0, 81.465]*Angstrom
central_region_lattice = UnitCell(vector_a, vector_b, vector_c)

# Define elements
central_region_elements = [Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
                           Silicon]

# Define coordinates
central_region_coordinates = [[  0.     ,   0.     ,   0.     ],
                              [  0.     ,   2.7155 ,   2.7155 ],
                              [  2.7155 ,   0.     ,   2.7155 ],
                              [  2.7155 ,   2.7155 ,   0.     ],
                              [  1.35775,   1.35775,   1.35775],
                              [  1.35775,   4.07325,   4.07325],
                              [  4.07325,   1.35775,   4.07325],
                              [  4.07325,   4.07325,   1.35775],
                              [  0.     ,   0.     ,   5.431  ],
                              [  0.     ,   2.7155 ,   8.1465 ],
                              [  2.7155 ,   0.     ,   8.1465 ],
                              [  2.7155 ,   2.7155 ,   5.431  ],
                              [  1.35775,   1.35775,   6.78875],
                              [  1.35775,   4.07325,   9.50425],
                              [  4.07325,   1.35775,   9.50425],
                              [  4.07325,   4.07325,   6.78875],
                              [  0.     ,   0.     ,  10.862  ],
                              [  0.     ,   2.7155 ,  13.5775 ],
                              [  2.7155 ,   0.     ,  13.5775 ],
                              [  2.7155 ,   2.7155 ,  10.862  ],
                              [  1.35775,   1.35775,  12.21975],
                              [  1.35775,   4.07325,  14.93525],
                              [  4.07325,   1.35775,  14.93525],
                              [  4.07325,   4.07325,  12.21975],
                              [  0.     ,   0.     ,  16.293  ],
                              [  0.     ,   2.7155 ,  19.0085 ],
                              [  2.7155 ,   0.     ,  19.0085 ],
                              [  2.7155 ,   2.7155 ,  16.293  ],
                              [  1.35775,   1.35775,  17.65075],
                              [  1.35775,   4.07325,  20.36625],
                              [  4.07325,   1.35775,  20.36625],
                              [  4.07325,   4.07325,  17.65075],
                              [  0.     ,   0.     ,  21.724  ],
                              [  0.     ,   2.7155 ,  24.4395 ],
                              [  2.7155 ,   0.     ,  24.4395 ],
                              [  2.7155 ,   2.7155 ,  21.724  ],
                              [  1.35775,   1.35775,  23.08175],
                              [  1.35775,   4.07325,  25.79725],
                              [  4.07325,   1.35775,  25.79725],
                              [  4.07325,   4.07325,  23.08175],
                              [  0.     ,   0.     ,  27.155  ],
                              [  0.     ,   2.7155 ,  29.8705 ],
                              [  2.7155 ,   0.     ,  29.8705 ],
                              [  2.7155 ,   2.7155 ,  27.155  ],
                              [  1.35775,   1.35775,  28.51275],
                              [  1.35775,   4.07325,  31.22825],
                              [  4.07325,   1.35775,  31.22825],
                              [  4.07325,   4.07325,  28.51275],
                              [  0.     ,   0.     ,  32.586  ],
                              [  0.     ,   2.7155 ,  35.3015 ],
                              [  2.7155 ,   0.     ,  35.3015 ],
                              [  2.7155 ,   2.7155 ,  32.586  ],
                              [  1.35775,   1.35775,  33.94375],
                              [  1.35775,   4.07325,  36.65925],
                              [  4.07325,   1.35775,  36.65925],
                              [  4.07325,   4.07325,  33.94375],
                              [  0.     ,   0.     ,  38.017  ],
                              [  0.     ,   2.7155 ,  40.7325 ],
                              [  2.7155 ,   0.     ,  40.7325 ],
                              [  2.7155 ,   2.7155 ,  38.017  ],
                              [  1.35775,   1.35775,  39.37475],
                              [  1.35775,   4.07325,  42.09025],
                              [  4.07325,   1.35775,  42.09025],
                              [  4.07325,   4.07325,  39.37475],
                              [  0.     ,   0.     ,  43.448  ],
                              [  0.     ,   2.7155 ,  46.1635 ],
                              [  2.7155 ,   0.     ,  46.1635 ],
                              [  2.7155 ,   2.7155 ,  43.448  ],
                              [  1.35775,   1.35775,  44.80575],
                              [  1.35775,   4.07325,  47.52125],
                              [  4.07325,   1.35775,  47.52125],
                              [  4.07325,   4.07325,  44.80575],
                              [  0.     ,   0.     ,  48.879  ],
                              [  0.     ,   2.7155 ,  51.5945 ],
                              [  2.7155 ,   0.     ,  51.5945 ],
                              [  2.7155 ,   2.7155 ,  48.879  ],
                              [  1.35775,   1.35775,  50.23675],
                              [  1.35775,   4.07325,  52.95225],
                              [  4.07325,   1.35775,  52.95225],
                              [  4.07325,   4.07325,  50.23675],
                              [  0.     ,   0.     ,  54.31   ],
                              [  0.     ,   2.7155 ,  57.0255 ],
                              [  2.7155 ,   0.     ,  57.0255 ],
                              [  2.7155 ,   2.7155 ,  54.31   ],
                              [  1.35775,   1.35775,  55.66775],
                              [  1.35775,   4.07325,  58.38325],
                              [  4.07325,   1.35775,  58.38325],
                              [  4.07325,   4.07325,  55.66775],
                              [  0.     ,   0.     ,  59.741  ],
                              [  0.     ,   2.7155 ,  62.4565 ],
                              [  2.7155 ,   0.     ,  62.4565 ],
                              [  2.7155 ,   2.7155 ,  59.741  ],
                              [  1.35775,   1.35775,  61.09875],
                              [  1.35775,   4.07325,  63.81425],
                              [  4.07325,   1.35775,  63.81425],
                              [  4.07325,   4.07325,  61.09875],
                              [  0.     ,   0.     ,  65.172  ],
                              [  0.     ,   2.7155 ,  67.8875 ],
                              [  2.7155 ,   0.     ,  67.8875 ],
                              [  2.7155 ,   2.7155 ,  65.172  ],
                              [  1.35775,   1.35775,  66.52975],
                              [  1.35775,   4.07325,  69.24525],
                              [  4.07325,   1.35775,  69.24525],
                              [  4.07325,   4.07325,  66.52975],
                              [  0.     ,   0.     ,  70.603  ],
                              [  0.     ,   2.7155 ,  73.3185 ],
                              [  2.7155 ,   0.     ,  73.3185 ],
                              [  2.7155 ,   2.7155 ,  70.603  ],
                              [  1.35775,   1.35775,  71.96075],
                              [  1.35775,   4.07325,  74.67625],
                              [  4.07325,   1.35775,  74.67625],
                              [  4.07325,   4.07325,  71.96075],
                              [  0.     ,   0.     ,  76.034  ],
                              [  0.     ,   2.7155 ,  78.7495 ],
                              [  2.7155 ,   0.     ,  78.7495 ],
                              [  2.7155 ,   2.7155 ,  76.034  ],
                              [  1.35775,   1.35775,  77.39175],
                              [  1.35775,   4.07325,  80.10725],
                              [  4.07325,   1.35775,  80.10725],
                              [  4.07325,   4.07325,  77.39175]]*Angstrom

# Set up configuration
central_region = BulkConfiguration(
    bravais_lattice=central_region_lattice,
    elements=central_region_elements,
    cartesian_coordinates=central_region_coordinates
    )

sidevice_n15_a5431_e00000vanghdf5 = DeviceConfiguration(
    central_region,
    [left_electrode, right_electrode],
    equivalent_electrode_lengths=[5.431, 5.431]*Angstrom,
    transverse_electrode_repetitions=[[1, 1], [1, 1]],
    )
sidevice_n15_a5431_e00000vanghdf5_name = "sidevice_n15_a5431_e00000vanghdf5"


# %% Set DeviceSemiEmpiricalCalculator

# %% DeviceSemiEmpiricalCalculator

hamiltonian_parametrization = SlaterKosterHamiltonianParametrization(
    basis_set=Bassani.Si_Basis)

k_point_sampling = KpointDensity(
    density_a=4.0*Angstrom,
    density_b=4.0*Angstrom,
    density_c=150.0*Angstrom
)

numerical_accuracy_parameters = NumericalAccuracyParameters(
    k_point_sampling=k_point_sampling
)

calculator = DeviceSemiEmpiricalCalculator(
    hamiltonian_parametrization=hamiltonian_parametrization,
    numerical_accuracy_parameters=numerical_accuracy_parameters,
    checkpoint_handler=NoCheckpointHandler
)


# %% Set Calculator

sidevice_n15_a5431_e00000vanghdf5.setCalculator(calculator)

sidevice_n15_a5431_e00000vanghdf5.update()

nlsave('SiDevice_n15_a5431_E00000VAnghdf5_results.hdf5', sidevice_n15_a5431_e00000vanghdf5)


# %% DeviceDensityOfStates

device_density_of_states = DeviceDensityOfStates(
    configuration=sidevice_n15_a5431_e00000vanghdf5
)
nlsave('SiDevice_n15_a5431_E00000VAnghdf5_results.hdf5', device_density_of_states)


# %% LocalDeviceDensityOfStates

local_device_density_of_states = LocalDeviceDensityOfStates(
    configuration=sidevice_n15_a5431_e00000vanghdf5
)
nlsave('SiDevice_n15_a5431_E00000VAnghdf5_results.hdf5', local_device_density_of_states)
