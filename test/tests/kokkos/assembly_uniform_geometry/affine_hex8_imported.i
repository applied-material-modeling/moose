[Mesh]
  [gen]
    type = FileMeshGenerator
    file = affine_voxels.msh
  []
  [left]
    type = BoundingBoxNodeSetGenerator
    input = gen
    bottom_left = '0.25 -0.5 1'
    top_right = '0.25 1.5 1.5'
    new_boundary = left
  []
  [right]
    type = BoundingBoxNodeSetGenerator
    input = left
    bottom_left = '1.25 -0.5 1'
    top_right = '1.25 1.5 1.5'
    new_boundary = right
  []
[]

!include physics.i
