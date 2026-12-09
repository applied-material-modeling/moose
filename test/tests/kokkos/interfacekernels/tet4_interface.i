[Mesh]
  [gen]
    elem_type = TET4
  []
  [perturb]
    type = ParsedNodeTransformGenerator
    input = gen
    # Move interior nodes while fixing the external boundaries and the interface at x = 1.
    x_function = 'x + 2*x*(x-1)*(x-2)*y*(1-y)*z*(1-z)'
    y_function = y
    z_function = z
  []
  [right_block]
    input = perturb
  []
[]

[Variables/u]
  block = '0 1'
[]

[Kernels/u_diffusion]
  block = '0 1'
[]

[InterfaceKernels/penalty]
  neighbor_var = u
[]

[Executioner/Quadrature]
  # A symmetric triangular face rule preserves the physical points under neighbor-node permutations.
  side_order = SECOND
[]
