# %% Silicon (alpha) (2)

# Set up lattice
vector_a = [7.680028171823331, 0.0, 0.0]*Angstrom
vector_b = [0.0, 7.680028171823331, 0.0]*Angstrom
vector_c = [0.0, 0.0, 26.2918]*Angstrom
lattice = UnitCell(vector_a, vector_b, vector_c)

# Define elements
elements = [Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Hydrogen, Hydrogen, Hydrogen,
            Hydrogen, Hydrogen, Hydrogen, Hydrogen, Hydrogen, Hydrogen,
            Hydrogen, Hydrogen, Hydrogen, Hydrogen, Hydrogen, Hydrogen,
            Hydrogen]

# Define coordinates
fractional_coordinates = [[ 0.25          ,  0.            ,  0.241811135031],
                          [ 0.75          ,  0.            ,  0.241811135031],
                          [ 0.25          ,  0.5           ,  0.241811135031],
                          [ 0.75          ,  0.5           ,  0.241811135031],
                          [ 0.25          ,  0.25          ,  0.293448908024],
                          [ 0.75          ,  0.25          ,  0.293448908024],
                          [ 0.25          ,  0.75          ,  0.293448908024],
                          [ 0.75          ,  0.75          ,  0.293448908024],
                          [ 0.            ,  0.25          ,  0.345086681018],
                          [ 0.5           ,  0.25          ,  0.345086681018],
                          [ 0.            ,  0.75          ,  0.345086681018],
                          [ 0.5           ,  0.75          ,  0.345086681018],
                          [ 0.            ,  0.            ,  0.396724454012],
                          [ 0.5           ,  0.            ,  0.396724454012],
                          [ 0.            ,  0.5           ,  0.396724454012],
                          [ 0.5           ,  0.5           ,  0.396724454012],
                          [ 0.25          ,  0.            ,  0.448362227006],
                          [ 0.75          ,  0.            ,  0.448362227006],
                          [ 0.25          ,  0.5           ,  0.448362227006],
                          [ 0.75          ,  0.5           ,  0.448362227006],
                          [ 0.25          ,  0.25          ,  0.5           ],
                          [ 0.75          ,  0.25          ,  0.5           ],
                          [ 0.25          ,  0.75          ,  0.5           ],
                          [ 0.75          ,  0.75          ,  0.5           ],
                          [ 0.            ,  0.25          ,  0.551637772994],
                          [ 0.5           ,  0.25          ,  0.551637772994],
                          [ 0.            ,  0.75          ,  0.551637772994],
                          [ 0.5           ,  0.75          ,  0.551637772994],
                          [ 0.            ,  0.            ,  0.603275545988],
                          [ 0.5           ,  0.            ,  0.603275545988],
                          [ 0.            ,  0.5           ,  0.603275545988],
                          [ 0.5           ,  0.5           ,  0.603275545988],
                          [ 0.25          ,  0.            ,  0.654913318981],
                          [ 0.75          ,  0.            ,  0.654913318981],
                          [ 0.25          ,  0.5           ,  0.654913318981],
                          [ 0.75          ,  0.5           ,  0.654913318981],
                          [ 0.25          ,  0.25          ,  0.706551091975],
                          [ 0.75          ,  0.25          ,  0.706551091975],
                          [ 0.25          ,  0.75          ,  0.706551091975],
                          [ 0.75          ,  0.75          ,  0.706551091975],
                          [ 0.            ,  0.25          ,  0.758188864969],
                          [ 0.5           ,  0.25          ,  0.758188864969],
                          [ 0.            ,  0.75          ,  0.758188864969],
                          [ 0.5           ,  0.75          ,  0.758188864969],
                          [ 0.            ,  0.            ,  0.809826637963],
                          [ 0.            ,  0.5           ,  0.809826637963],
                          [ 0.402029393753, -0.            ,  0.210409297739],
                          [ 0.097970606247, -0.            ,  0.210409297739],
                          [ 0.902029393753, -0.            ,  0.210409297739],
                          [ 0.597970606247, -0.            ,  0.210409297739],
                          [ 0.402029393753,  0.5           ,  0.210409297739],
                          [ 0.097970606247,  0.5           ,  0.210409297739],
                          [ 0.902029393753,  0.5           ,  0.210409297739],
                          [ 0.597970606247,  0.5           ,  0.210409297739],
                          [ 0.5           ,  0.402029393753,  0.789590702261],
                          [ 0.5           ,  0.097970606247,  0.789590702261],
                          [ 0.5           ,  0.902029393753,  0.789590702261],
                          [ 0.5           ,  0.597970606247,  0.789590702261],
                          [-0.152029393753, -0.            ,  0.841228475255],
                          [ 0.152029393753, -0.            ,  0.841228475255],
                          [-0.152029393753,  0.5           ,  0.841228475255],
                          [ 0.152029393753,  0.5           ,  0.841228475255]]

# Set up configuration
silicon_alpha_2 = BulkConfiguration(
    bravais_lattice=lattice,
    elements=elements,
    fractional_coordinates=fractional_coordinates
    )

# Add metallic region
metallic_region_0 = BoxRegion(
    0.0*Volt,
    xmin = 0.0*Angstrom, xmax = 7.68002817182*Angstrom,
    ymin = 0.0*Angstrom, ymax = 7.68002817182*Angstrom,
    zmin = 0.0*Angstrom, zmax = 1.0*Angstrom,
)

metallic_region_1 = BoxRegion(
    10.0*Volt,
    xmin = 0.0*Angstrom, xmax = 7.68002817182*Angstrom,
    ymin = 0.0*Angstrom, ymax = 7.68002817182*Angstrom,
    zmin = 25.503046*Angstrom, zmax = 26.2918*Angstrom,
)

metallic_regions = [metallic_region_0, metallic_region_1]
silicon_alpha_2.setMetallicRegions(metallic_regions)

# Add tags
silicon_alpha_2.addTags('H_Si', [46, 47, 48, 49, 50, 51, 52, 53, 54, 55, 56, 57, 58,
                                 59, 60, 61])
silicon_alpha_2_name = "silicon_alpha_2"


# %% Set LCAOCalculator

# %% LCAOCalculator

poisson_solver = MultigridSolver(
    boundary_conditions=[
        [PeriodicBoundaryCondition(), PeriodicBoundaryCondition()],
        [PeriodicBoundaryCondition(), PeriodicBoundaryCondition()],
        [DirichletBoundaryCondition(), DirichletBoundaryCondition()]
    ]
)

density_mesh_cutoff = calculateDefaultDensityMeshCutoff(
    calculator_type=LCAOCalculator,
    configuration=silicon_alpha_2,
    basis_set=None,
    wave_function_cutoff=None
)

k_point_sampling = MonkhorstPackGrid(
    na=4,
    nb=4
)

numerical_accuracy_parameters = NumericalAccuracyParameters(
    density_mesh_cutoff=density_mesh_cutoff,
    k_point_sampling=k_point_sampling
)

calculator = LCAOCalculator(
    numerical_accuracy_parameters=numerical_accuracy_parameters,
    poisson_solver=poisson_solver,
    checkpoint_handler=NoCheckpointHandler
)


# %% Set Calculator

silicon_alpha_2.setCalculator(calculator)

silicon_alpha_2.update()

nlsave('silicon_defect_e_field.hdf5', silicon_alpha_2)


# %% OptimizeGeometry

restart_strategy = RestartFromTrajectory(
    trajectory_filename='silicon_defect_e_field.hdf5',
    object_id='optimize_trajectory'
)

optimized_configuration = OptimizeGeometry(
    configuration=silicon_alpha_2,
    constraints=[
        BravaisLatticeConstraint()
    ],
    trajectory_filename='silicon_defect_e_field.hdf5',
    trajectory_object_id='optimize_trajectory',
    restart_strategy=restart_strategy
)

nlsave('silicon_defect_e_field.hdf5', optimized_configuration)


# %% ProjectedDensityOfStates

kpoints = MonkhorstPackGrid(
    na=6,
    nb=6,
    nc=2
)

projected_density_of_states = ProjectedDensityOfStates(
    configuration=optimized_configuration,
    kpoints=kpoints,
    projections=ProjectOnSites
)
nlsave('silicon_defect_e_field.hdf5', projected_density_of_states)
