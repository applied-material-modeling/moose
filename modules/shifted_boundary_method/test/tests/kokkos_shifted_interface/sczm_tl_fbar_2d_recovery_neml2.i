# sczm_tl_fbar_2d_recovery_kokkos.i with the bulk PK2 stress and its derivative evaluated by NEML2
# from a Torch deformation gradient, and still no interface NEML2 block or interface bulk stress.
# The NEML2 outputs replace the native St. Venant-Kirchhoff properties under the same names.

!include sczm_tl_fbar_2d_recovery_kokkos.i

[NEML2]
  eager = true
  input = sczm_tl_fbar_neml2.i
  device = cpu
  [bulk]
    model = bulk_model
    executor_name = neml2_bulk
    input_kernels = deformation_gradient
    auto_output = false
  []
[]

[UserObjects]
  [assembly]
    type = TorchAssembly
  []
  [fe]
    type = TorchFEInterpolation
    assembly = assembly
  []
  [deformation_gradient]
    type = TorchDeformationGradient
    assembly = assembly
    fe = fe
    to_neml2 = deformation_gradient
    displacements = 'ux uy'
    stabilize_strain = true
  []
[]

[Materials]
  active = 'f_bar_average neml2_pk2 neml2_pk2_jacobian bulk_pk1 local_traction'
  [neml2_pk2]
    type = NEML2ToKokkosFullRankTwoMaterialProperty
    neml2_executor = neml2_bulk
    from_neml2 = neml2_stress
    to_moose = pk2_stress
  []
  [neml2_pk2_jacobian]
    type = NEML2ToKokkosFullRankFourMaterialProperty
    neml2_executor = neml2_bulk
    from_neml2 = neml2_stress
    neml2_input_derivative = deformation_gradient
    to_moose = dpk2_dF
  []
[]
