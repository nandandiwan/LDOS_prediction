# %% Silicon (alpha) [100] Setup
# (Lattice and Coordinates remain constant, so we define them once outside the loop)

# Set up lattice
vector_a = [3.8400140859116654, 0.0, 0.0]*Angstrom
vector_b = [0.0, 3.8400140859116654, 0.0]*Angstrom
vector_c = [0.0, 0.0, 37.152899999999995]*Angstrom
lattice = UnitCell(vector_a, vector_b, vector_c)

# Define elements
elements = [Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Silicon,
            Silicon, Silicon, Silicon, Silicon, Silicon, Silicon, Hydrogen,
            Hydrogen, Hydrogen, Hydrogen]

# Define coordinates
fractional_coordinates = [[ 0.5           ,  0.            ,  0.182711174633],
                          [ 0.5           ,  0.5           ,  0.219253409559],
                          [ 0.            ,  0.5           ,  0.255795644486],
                          [ 0.            ,  0.            ,  0.292337879412],
                          [ 0.5           ,  0.            ,  0.328880114339],
                          [ 0.5           ,  0.5           ,  0.365422349265],
                          [ 0.            ,  0.5           ,  0.401964584192],
                          [ 0.            ,  0.            ,  0.438506819118],
                          [ 0.5           ,  0.            ,  0.475049054045],
                          [ 0.5           ,  0.5           ,  0.511591288971],
                          [ 0.            ,  0.5           ,  0.548133523898],
                          [ 0.            ,  0.            ,  0.584675758824],
                          [ 0.5           ,  0.            ,  0.621217993751],
                          [ 0.5           ,  0.5           ,  0.657760228677],
                          [ 0.            ,  0.5           ,  0.694302463604],
                          [ 0.            ,  0.            ,  0.73084469853 ],
                          [ 0.5           ,  0.            ,  0.767386933457],
                          [ 0.5           ,  0.5           ,  0.803929168383],
                          [ 0.            ,  0.5           ,  0.84047140331 ],
                          [ 0.            ,  0.            ,  0.877013638236],
                          [ 0.804058787505, -0.            ,  0.160489199344],
                          [ 0.195941212495, -0.            ,  0.160489199344],
                          [-0.304058787505, -0.            ,  0.899235613525],
                          [ 0.304058787505, -0.            ,  0.899235613525]]

# %% Calculator Settings
# (These parameters are constant across all voltages)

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

# We define the calculator class instance, but we will attach it inside the loop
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
    #    e.g., "Silicon_relaxed_0.5V.hdf5"
    filename = 'Silicon_relaxed_{}V.hdf5'.format(voltage_val)
    print("Processing Voltage: {} V -> Saving to {}".format(voltage_val, filename))

    # 2. Reset Configuration
    #    Re-initialize the bulk config to ensure we start fresh or from a clean state each time
    silicon_alpha_100 = BulkConfiguration(
        bravais_lattice=lattice,
        elements=elements,
        fractional_coordinates=fractional_coordinates
    )

    # 3. Setup Metallic Regions with Current Voltage
    metallic_region_0 = BoxRegion(
        0.0*Volt,
        xmin = 0.0*Angstrom, xmax = 3.84001408591*Angstrom,
        ymin = 0.0*Angstrom, ymax = 3.84001408591*Angstrom,
        zmin = 0.0*Angstrom, zmax = 1.00000002582*Angstrom,
    )

    metallic_region_1 = BoxRegion(
        voltage_val*Volt,  # <--- Applying the current loop voltage here
        xmin = 0.0*Angstrom, xmax = 3.84001408591*Angstrom,
        ymin = 0.0*Angstrom, ymax = 3.84001408591*Angstrom,
        zmin = 36.409842*Angstrom, zmax = 37.1529*Angstrom,
    )

    silicon_alpha_100.setMetallicRegions([metallic_region_0, metallic_region_1])
    
    # Add tags (re-adding tags since we re-initialized the object)
    silicon_alpha_100.addTags('H_Si', [20, 21, 22, 23])

    # 4. Attach Calculator
    silicon_alpha_100.setCalculator(base_calculator)
    silicon_alpha_100.update()
    
    # Save the initial un-relaxed state
    nlsave(filename, silicon_alpha_100)

    # 5. Optimize Geometry
    #    We point the trajectory_filename to the CURRENT filename.
    
    # Optional: Setup restart strategy specifically for this file 
    # (Only useful if the job crashes and you restart the script for the SAME voltage)
    restart_strategy = RestartFromTrajectory(
        trajectory_filename=filename,
        object_id='optimize_trajectory'
    )

    optimized_configuration = OptimizeGeometry(
        configuration=silicon_alpha_100,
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