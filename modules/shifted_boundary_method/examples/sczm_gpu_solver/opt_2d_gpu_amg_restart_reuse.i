# Opt-in linear-solver overlay for 2D grain-boundary direct-MATHYPRE Kokkos SCZM benchmarks
# (plasticity_LD_sczm_grain_boundaries/step6.i, both F-bar OFF and F-bar ON).
#
# Usage (F-bar OFF):
#   shifted_boundary_method-opt -i step6.i ../../../../examples/sczm_gpu_solver/opt_2d_gpu_amg_restart_reuse.i \
#     --compute-device=cuda -vec_type cuda -nl0_mat_type hypre -use_gpu_aware_mpi 0
# Usage (F-bar ON):
#   shifted_boundary_method-opt -i step6.i fbar_on_kokkos.i \
#     ../../../../examples/sczm_gpu_solver/opt_2d_gpu_amg_restart_reuse.i \
#     --compute-device=cuda -vec_type cuda -nl0_mat_type hypre -use_gpu_aware_mpi 0
#
# Combines GPU-safe tuned BoomerAMG, an expanded GMRES restart (100 vs PETSc default 30,
# preventing Krylov stagnation under tight l_tol = 1e-10), and MOOSE guarded preconditioner reuse
# with a rebuild guard of 250 linear iterations.

[Executioner]
  petsc_options_iname = '-pc_type -pc_hypre_type -ksp_type -ksp_gmres_restart -pc_hypre_boomeramg_max_iter -pc_hypre_boomeramg_tol -pc_hypre_boomeramg_interp_type -pc_hypre_boomeramg_agg_nl -pc_hypre_boomeramg_strong_threshold'
  petsc_options_value = 'hypre boomeramg gmres 100 1 0.0 ext+i 1 0.6'
  reuse_preconditioner = true
  reuse_preconditioner_max_linear_its = 250
[]
