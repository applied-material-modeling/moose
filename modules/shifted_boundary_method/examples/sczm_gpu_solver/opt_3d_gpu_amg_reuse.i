# Opt-in linear-solver overlay for 3D direct-MATHYPRE Kokkos SCZM benchmarks
# (e.g. plasticity_LD_sczm/step6_ld_sczm_full_gpu_mathypre.i).
#
# Usage:
#   shifted_boundary_method-opt -i step6_ld_sczm_full_gpu_mathypre.i \
#     ../../../../examples/sczm_gpu_solver/opt_3d_gpu_amg_reuse.i --compute-device=cuda \
#     -vec_type cuda -nl0_mat_type hypre -use_gpu_aware_mpi 0
#
# Combines the GPU-safe tuned BoomerAMG parameters with MOOSE's guarded preconditioner reuse.
# The base case continues assembling the Jacobian with the residual. The
# preconditioner is rebuilt when the linear solve exceeds the reuse guard.

[Executioner]
  petsc_options_iname = '-pc_type -pc_hypre_type -ksp_type -pc_hypre_boomeramg_max_iter -pc_hypre_boomeramg_tol -pc_hypre_boomeramg_interp_type -pc_hypre_boomeramg_agg_nl -pc_hypre_boomeramg_strong_threshold'
  petsc_options_value = 'hypre boomeramg gmres 1 0.0 ext+i 1 0.6'
  reuse_preconditioner = true
  reuse_preconditioner_max_linear_its = 60
[]
