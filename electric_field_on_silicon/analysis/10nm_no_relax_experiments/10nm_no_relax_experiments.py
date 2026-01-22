
# %% Silicon (alpha) Setup - Large Structure
# (Defined once as these do not change with voltage)

vector_a = [3.8400140859116654, 0.0, 0.0]*Angstrom
vector_b = [0.0, 3.8400140859116654, 0.0]*Angstrom
vector_c = [0.0, 0.0, 110.46609999999998]*Angstrom
lattice = UnitCell(vector_a, vector_b, vector_c)

elements = [Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Hydrogen, Hydrogen, Hydrogen,
            Hydrogen]

fractional_coordinates = [[ 0.            ,  0.5           ,  0.051407852726],
                          [ 0.            ,  0.            ,  0.063698048542],
                          [ 0.5           ,  0.            ,  0.075988244357],
                          [ 0.5           ,  0.5           ,  0.088278440173],
                          [ 0.            ,  0.5           ,  0.100568635989],
                          [ 0.            ,  0.            ,  0.112858831805],
                          [ 0.5           ,  0.            ,  0.12514902762 ],
                          [ 0.5           ,  0.5           ,  0.137439223436],
                          [ 0.            ,  0.5           ,  0.149729419252],
                          [ 0.            ,  0.            ,  0.162019615067],
                          [ 0.5           ,  0.            ,  0.174309810883],
                          [ 0.5           ,  0.5           ,  0.186600006699],
                          [ 0.            ,  0.5           ,  0.198890202515],
                          [ 0.            ,  0.            ,  0.21118039833 ],
                          [ 0.5           ,  0.            ,  0.223470594146],
                          [ 0.5           ,  0.5           ,  0.235760789962],
                          [ 0.            ,  0.5           ,  0.248050985778],
                          [ 0.            ,  0.            ,  0.260341181593],
                          [ 0.5           ,  0.            ,  0.272631377409],
                          [ 0.5           ,  0.5           ,  0.284921573225],
                          [ 0.            ,  0.5           ,  0.29721176904 ],
                          [ 0.            ,  0.            ,  0.309501964856],
                          [ 0.5           ,  0.            ,  0.321792160672],
                          [ 0.5           ,  0.5           ,  0.334082356488],
                          [ 0.            ,  0.5           ,  0.346372552303],
                          [ 0.            ,  0.            ,  0.358662748119],
                          [ 0.5           ,  0.            ,  0.370952943935],
                          [ 0.5           ,  0.5           ,  0.383243139751],
                          [ 0.            ,  0.5           ,  0.395533335566],
                          [ 0.            ,  0.            ,  0.407823531382],
                          [ 0.5           ,  0.            ,  0.420113727198],
                          [ 0.5           ,  0.5           ,  0.432403923013],
                          [ 0.            ,  0.5           ,  0.444694118829],
                          [ 0.            ,  0.            ,  0.456984314645],
                          [ 0.5           ,  0.            ,  0.469274510461],
                          [ 0.5           ,  0.5           ,  0.481564706276],
                          [ 0.            ,  0.5           ,  0.493854902092],
                          [ 0.            ,  0.            ,  0.506145097908],
                          [ 0.5           ,  0.            ,  0.518435293724],
                          [ 0.5           ,  0.5           ,  0.530725489539],
                          [ 0.            ,  0.5           ,  0.543015685355],
                          [ 0.            ,  0.            ,  0.555305881171],
                          [ 0.5           ,  0.            ,  0.567596076987],
                          [ 0.5           ,  0.5           ,  0.579886272802],
                          [ 0.            ,  0.5           ,  0.592176468618],
                          [ 0.            ,  0.            ,  0.604466664434],
                          [ 0.5           ,  0.            ,  0.616756860249],
                          [ 0.5           ,  0.5           ,  0.629047056065],
                          [ 0.            ,  0.5           ,  0.641337251881],
                          [ 0.            ,  0.            ,  0.653627447697],
                          [ 0.5           ,  0.            ,  0.665917643512],
                          [ 0.5           ,  0.5           ,  0.678207839328],
                          [ 0.            ,  0.5           ,  0.690498035144],
                          [ 0.            ,  0.            ,  0.70278823096 ],
                          [ 0.5           ,  0.            ,  0.715078426775],
                          [ 0.5           ,  0.5           ,  0.727368622591],
                          [ 0.            ,  0.5           ,  0.739658818407],
                          [ 0.            ,  0.            ,  0.751949014222],
                          [ 0.5           ,  0.            ,  0.764239210038],
                          [ 0.5           ,  0.5           ,  0.776529405854],
                          [ 0.            ,  0.5           ,  0.78881960167 ],
                          [ 0.            ,  0.            ,  0.801109797485],
                          [ 0.5           ,  0.            ,  0.813399993301],
                          [ 0.5           ,  0.5           ,  0.825690189117],
                          [ 0.            ,  0.5           ,  0.837980384933],
                          [ 0.            ,  0.            ,  0.850270580748],
                          [ 0.5           ,  0.            ,  0.862560776564],
                          [ 0.5           ,  0.5           ,  0.87485097238 ],
                          [ 0.            ,  0.5           ,  0.887141168195],
                          [ 0.            ,  0.            ,  0.899431364011],
                          [ 0.5           ,  0.            ,  0.911721559827],
                          [ 0.5           ,  0.5           ,  0.924011755643],
                          [ 0.            ,  0.5           ,  0.936301951458],
                          [ 0.            ,  0.            ,  0.948592147274],
                          [ 0.304058787505,  0.5           ,  0.04393396865 ],
                          [-0.304058787505,  0.5           ,  0.04393396865 ],
                          [-0.304058787505,  0.            ,  0.95606603135 ],
                          [ 0.304058787505,  0.            ,  0.95606603135 ]]

# %% Calculator Settings
# (Reuse base calculator settings)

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

base_calculator = LCAOCalculator(
    numerical_accuracy_parameters=numerical_accuracy_parameters,
    poisson_solver=poisson_solver,
    checkpoint_handler=NoCheckpointHandler
)

# %% Voltage Loop

# List of voltages to scan
voltage_list = [0.0, 0.001, 0.01, 0.1, 0.5, 1.0, 5.0]

for voltage_val in voltage_list:
    
    # 1. Define Dynamic Filename
    #    e.g., "Silicon_Large_relaxed_0.5V.hdf5"
    filename = 'Silicon_Large_relaxed_{}V.hdf5'.format(voltage_val)
    print("Processing Voltage: {} V -> Saving to {}".format(voltage_val, filename))

    # 2. Reset Configuration
    bulk_configuration = BulkConfiguration(
        bravais_lattice=lattice,
        elements=elements,
        fractional_coordinates=fractional_coordinates
    )

    # 3. Setup Metallic Regions with Current Voltage and New Z-coordinates
    # Region 0 (Ground)
    metallic_region_0 = BoxRegion(
        0.0*Volt,
        xmin = 0.0*Angstrom, xmax = 3.84001408591*Angstrom,
        ymin = 0.0*Angstrom, ymax = 3.84001408591*Angstrom,
        zmin = 0.0*Angstrom, zmax = 1.0*Angstrom,
    )

    # Region 1 (High Potential) - Note the Z coordinates match the new larger lattice
    metallic_region_1 = BoxRegion(
        voltage_val*Volt,  # Applying loop voltage
        xmin = 0.0*Angstrom, xmax = 3.84001408591*Angstrom,
        ymin = 0.0*Angstrom, ymax = 3.84001408591*Angstrom,
        zmin = 109.361439*Angstrom, zmax = 110.4661*Angstrom,
    )

    bulk_configuration.setMetallicRegions([metallic_region_0, metallic_region_1])
    
    # Add tags dynamically for the last 4 atoms (Hydrogen)
    # The list of elements ends with 4 Hydrogens, so we tag the last 4 indices.
    n_atoms = len(elements)
    h_indices = list(range(n_atoms - 4, n_atoms))
    bulk_configuration.addTags('H_Si', h_indices)

    # 4. Attach Calculator
    bulk_configuration.setCalculator(base_calculator)
    bulk_configuration.update()
    
    # Save the initial un-relaxed state
    nlsave(filename, bulk_configuration)

    # 5. Optimize Geometry
    restart_strategy = RestartFromTrajectory(
        trajectory_filename=filename,
        object_id='optimize_trajectory'
    )

    optimized_configuration = OptimizeGeometry(
        configuration=bulk_configuration,
        constraints=[BravaisLatticeConstraint()],
        trajectory_filename=filename,
        trajectory_object_id='optimize_trajectory',
        restart_strategy=restart_strategy
    )

    nlsave(filename, optimized_configuration)

    # 6. Analysis Blocks
    #    All results are saved to the current 'filename'
    
    # Projected DOS
    projected_density_of_states = ProjectedDensityOfStates(
        configuration=optimized_configuration,
        projections=ProjectOnSites
    )
    nlsave(filename, projected_density_of_states)

    # Hartree Potential
    hartree_potential = HartreePotential(
        configuration=optimized_configuration
    )
    nlsave(filename, hartree_potential)

    # Hartree Difference Potential
    hartree_difference_potential = HartreeDifferencePotential(
        configuration=optimized_configuration
    )
    nlsave(filename, hartree_difference_potential)

    # Electrostatic Potential
    electrostatic_potential = ElectrostaticPotential(
        configuration=optimized_configuration
    )
    nlsave(filename, electrostatic_potential)
    
    print("Finished processing {} V".format(voltage_val))