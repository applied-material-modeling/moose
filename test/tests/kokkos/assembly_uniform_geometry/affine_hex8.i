# Steady diffusion with a spatially varying conductivity, a spatially varying body force, and an
# elemental auxiliary field projected from a function. The residual and Jacobian therefore read the
# inverse Jacobian (gradients), JxW (all integrals and the elemental projection), and the physical
# quadrature points (conductivity, body force, projected function) of the Kokkos assembly.
# The mesh is an offset, anisotropic box of uniform HEX8 elements, which is eligible for the
# shared affine geometry. The tests modify this mesh through cli_args to make it two-dimensional
# (uniform QUAD4, also eligible) or ineligible.

[Mesh]
  [gen]
    type = GeneratedMeshGenerator
    dim = 3
    nx = 4
    ny = 3
    nz = 2
    xmin = 0.3
    xmax = 1.5
    ymin = -0.2
    ymax = 0.7
    zmin = 1
    zmax = 1.6
  []
[]

!include physics.i
