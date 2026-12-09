# Same physics as affine_hex8.i on two blocks of uniform HEX8 elements with different sizes, so each
# block is certified separately. The tests change the intervals
# through cli_args to make one block ineligible.

[Mesh]
  [gen]
    type = CartesianMeshGenerator
    dim = 3
    dx = '0.6 0.6'
    ix = '2 4'
    dy = '0.9'
    iy = '3'
    dz = '0.6'
    iz = '2'
    subdomain_id = '0 1'
  []
[]

!include physics.i
