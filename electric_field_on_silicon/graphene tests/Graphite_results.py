# %% Graphite

# Set up lattice
lattice = Hexagonal(2.4612*Angstrom, 25.0*Angstrom)

# Define elements
elements = [Carbon, Carbon, Carbon, Carbon]

# Define coordinates
fractional_coordinates = [[ 0.25          ,  0.25          ,  0.43291       ],
                          [ 0.25          ,  0.25          ,  0.56709       ],
                          [ 0.583333333333,  0.916666666667,  0.43291       ],
                          [ 0.916666666667,  0.583333333333,  0.56709       ]]

# Set up configuration
graphite = BulkConfiguration(
    bravais_lattice=lattice,
    elements=elements,
    fractional_coordinates=fractional_coordinates
    )

# Add metallic region
metallic_region_0 = BoxRegion(
    0.0*Volt,
    xmin = 0.0*Angstrom, xmax = 4.0*Angstrom,
    ymin = -3.0*Angstrom, ymax = 3.0*Angstrom,
    zmin = 0.0*Angstrom, zmax = 1.0*Angstrom,
)

metallic_region_1 = BoxRegion(
    10.0*Volt,
    xmin = 0.0*Angstrom, xmax = 4.0*Angstrom,
    ymin = -3.0*Angstrom, ymax = 3.0*Angstrom,
    zmin = 24.0*Angstrom, zmax = 25.0*Angstrom,
)

metallic_regions = [metallic_region_0, metallic_region_1]
graphite.setMetallicRegions(metallic_regions)
graphite_name = "graphite"


# %% Set LCAOCalculator

# %% LCAOCalculator

poisson_solver = MultigridSolver(
    boundary_conditions=[
        [PeriodicBoundaryCondition(), PeriodicBoundaryCondition()],
        [PeriodicBoundaryCondition(), PeriodicBoundaryCondition()],
        [DirichletBoundaryCondition(), DirichletBoundaryCondition()]
    ]
)

k_point_sampling = KpointDensity(
    density_a=4.0*Angstrom,
    density_b=4.0*Angstrom,
    density_c=4.0*Angstrom
)

numerical_accuracy_parameters = NumericalAccuracyParameters(
    k_point_sampling=k_point_sampling
)

calculator = LCAOCalculator(
    numerical_accuracy_parameters=numerical_accuracy_parameters,
    poisson_solver=poisson_solver,
    checkpoint_handler=NoCheckpointHandler
)


# %% Set Calculator

graphite.setCalculator(calculator)

graphite.update()

nlsave('Graphite_results.hdf5', graphite)


# %% Bandstructure

bandstructure = Bandstructure(
    configuration=graphite
)
nlsave('Graphite_results.hdf5', bandstructure)


# %% ProjectedDensityOfStates

projected_density_of_states = ProjectedDensityOfStates(
    configuration=graphite,
    projections=ProjectOnSites
)
nlsave('Graphite_results.hdf5', projected_density_of_states)
