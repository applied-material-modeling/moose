# Physics shared by the affine HEX8 geometry inputs; see affine_hex8.i.

[Variables]
  [u]
  []
[]

[AuxVariables]
  [coef_elem]
    order = CONSTANT
    family = MONOMIAL
  []
[]

[Functions]
  [coef]
    type = KokkosParsedFunction
    expression = '1 + x + 2 * y * y + 0.5 * z'
  []
[]

[Kernels]
  [diff]
    type = KokkosParsedFuncCoefDiffusion
    variable = u
    coef = coef
  []
  [force]
    type = KokkosXYBodyForce
    variable = u
    value = 2
  []
[]

[AuxKernels]
  [coef_elem]
    type = KokkosParsedAux
    variable = coef_elem
    use_xyzt = true
    expression = '1 + x + 2 * y * y + 0.5 * z'
  []
[]

[BCs]
  [left]
    type = KokkosDirichletBC
    variable = u
    boundary = left
    value = 0
  []
  [right]
    type = KokkosDirichletBC
    variable = u
    boundary = right
    value = 1
  []
[]

[Postprocessors]
  [u_integral]
    type = KokkosElementIntegralVariablePostprocessor
    variable = u
  []
  [coef_integral]
    type = KokkosElementIntegralVariablePostprocessor
    variable = coef_elem
  []
  [u_average]
    type = KokkosElementAverageValue
    variable = u
  []
[]

[Executioner]
  type = Steady
  solve_type = NEWTON
  nl_abs_tol = 1e-12
[]

[Outputs]
  exodus = true
  csv = true
[]
