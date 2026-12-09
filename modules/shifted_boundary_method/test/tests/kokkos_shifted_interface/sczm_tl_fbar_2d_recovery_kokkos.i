# Plane-strain total-Lagrangian shifted cohesive zone using element_linear stress recovery with
# directional_correction = true and native bulk St. Venant-Kirchhoff stress.
# Exercises the general least-squares affine recovery fallback on distorted QUAD4 elements.

theta = 60
theta_rad = '${fparse theta * pi / 180}'

[Mesh]
  [gen]
    type = GeneratedMeshGenerator
    dim = 2
    nx = 4
    ny = 2
    xmax = 2
  []
  [distort]
    type = ParsedNodeTransformGenerator
    input = gen
    x_function = 'x + 0.06 * x * y'
    y_function = 'y + 0.05 * x * y'
  []
  [right_block]
    type = ParsedSubdomainMeshGenerator
    input = distort
    combinatorial_geometry = 'x > 1 + 0.06 * y'
    block_id = 1
  []
  [break]
    type = BreakMeshByBlockGenerator
    input = right_block
    add_interface_on_two_sides = true
  []
[]

[Variables]
  [ux]
  []
  [uy]
  []
[]

[Functions]
  [true_interface]
    type = ParsedFunction
    expression = '(x - 1.1) * sin(${theta_rad}) - (y - 0.5) * cos(${theta_rad})'
  []
  [ux_ic]
    type = ParsedFunction
    expression = '0.04 * x * y + 0.03 * x * x'
  []
  [uy_ic]
    type = ParsedFunction
    expression = '-0.03 * x * y - 0.02 * y * y'
  []
  [ux_right_ic]
    type = ParsedFunction
    expression = '0.01 + f'
    symbol_names = f
    symbol_values = ux_ic
  []
  [uy_right_ic]
    type = ParsedFunction
    expression = '-0.008 + f'
    symbol_names = f
    symbol_values = uy_ic
  []
[]

[ICs]
  [ux_left]
    type = FunctionIC
    variable = ux
    function = ux_ic
    block = 0
  []
  [ux_right]
    type = FunctionIC
    variable = ux
    function = ux_right_ic
    block = 1
  []
  [uy_left]
    type = FunctionIC
    variable = uy
    function = uy_ic
    block = 0
  []
  [uy_right]
    type = FunctionIC
    variable = uy
    function = uy_right_ic
    block = 1
  []
[]

[Kernels]
  [stress_x]
    type = KokkosTotalLagrangianStressDivergence
    variable = ux
    component = 0
    displacements = 'ux uy'
    stabilize_strain = true
  []
  [stress_y]
    type = KokkosTotalLagrangianStressDivergence
    variable = uy
    component = 1
    displacements = 'ux uy'
    stabilize_strain = true
  []
[]

[Physics/SolidMechanics/ShiftedCohesiveZone]
  [sczm]
    boundary = 'Block0_Block1'
    displacements = 'ux uy'
    sbm_distance_uo = distance
    strain = FINITE
    use_kokkos = true
    directional_correction = true
    volumetric_locking_correction = true
    stabilization = weighted_traction
    # beta = gamma |face| (lambda + 2 mu) / V of about 11 (E = 100, nu = 0.3, face-to-volume ratio
    # 2), comparable to the cohesive stiffnesses, so both tractions enter the Jacobian
    stabilization_gamma = 0.04
    stress_recovery = element_linear
    tangent_definition = pk2_wrt_deformation_gradient
  []
[]

[UserObjects]
  [distance]
    type = BoundaryShortestDistanceToSurface
    surfaces = true_interface
    boundary = 'Block0_Block1'
    execute_on = INITIAL
    execution_order_group = -1
  []
[]

[Materials]
  [f_bar_average]
    type = KokkosComputeFbarAverage
    displacements = 'ux uy'
  []
  [def_grad]
    type = KokkosComputeDeformationGradient
    displacements = 'ux uy'
    stabilize_strain = true
  []
  [bulk_pk2]
    type = KokkosComputeStVenantKirchhoffStress
    youngs_modulus = 100
    poissons_ratio = 0.3
  []
  [bulk_pk1]
    type = KokkosComputeLagrangianStressCustomPK2
    displacements = 'ux uy'
    custom_pk2_stress = pk2_stress
    custom_pk2_jacobian = dpk2_dF
    stabilize_strain = true
  []
  [local_traction]
    type = KokkosPureElasticTractionSeparation
    boundary = 'Block0_Block1'
    normal_stiffness = 10
    tangent_stiffness = 8
  []
[]

[BCs]
  [ux_left]
    type = KokkosDirichletBC
    variable = ux
    boundary = left
    value = 0
  []
  [ux_right]
    type = KokkosDirichletBC
    variable = ux
    boundary = right
    value = 0.08
  []
  [uy_left]
    type = KokkosDirichletBC
    variable = uy
    boundary = left
    value = 0
  []
  [uy_right]
    type = KokkosDirichletBC
    variable = uy
    boundary = right
    value = -0.05
  []
[]

[Preconditioning]
  [smp]
    type = SMP
    full = true
  []
[]

[Executioner]
  type = Steady
  solve_type = NEWTON
  petsc_options_iname = '-pc_type'
  petsc_options_value = 'lu'
  nl_abs_tol = 1e-10
  nl_rel_tol = 1e-10
[]
