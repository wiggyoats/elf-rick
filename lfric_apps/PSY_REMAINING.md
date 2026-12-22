# Hand-written loops still outside psy::invoke

State of 2026-12-20 (branch `loose-ends`). Done since: the FFSL face selectors (a `sequential` kernel flag in invoke), `pre_print_field_stats` (compute_latlon_kernel, field_stats_kernel) and the spectral-nudging `convolution_weights` (convolution_2d_weights_kernel) are psy::invoke calls and no longer rows below.
State of 2026-12-19 (branch `psy-remaining`). The earlier version of this note (2026-12-10, deleted from main on
2026-12-18, in git history as `docs/notes/PSY_REMAINING.md`) listed everything in the dynamical core as converted except
the rows below under "apps/gungho_model" (now `applications/gungho_model`). It did not cover the files added since: nudging, the IAU, the ancillary and LBC
readers, stochastic physics, checkpoints. This version re-swept all of the port's sources
outside the infrastructure, the I/O and the capture-replay physics layer (which has no PSy layer to compare with). In the
six-repository layout that is `applications/`, `science/gungho/` and, in lfric_core, `components/{driver,science}`; the parts
left out are lfric_core's `infrastructure/` and `components/lfric-xios/`, and `interfaces/`, `science/physics_schemes/` and the
physics libraries. The sweep was made before the move to that layout; no later one is recorded here.

Files in the tables are in `applications/gungho_model/` unless a path is given; paths starting `../lfric_core` are in the lfric_core
clone beside this one.

Reasons used below:
- SERIAL: serial by nature in the Fortran (one generator state, or a counter that depends on cell order); left alone on purpose
- NOT-KERNEL: no Fortran kernel: host set-up, file reading, diagnostics, reductions
- ATM-STORE: the loop runs on the atmosphere store's host arrays (`atm::Fld`, applications/gungho_model/atm_fields.hpp), the data
  model of the capture-replay physics, and calls host-only UM physics routines (qsat, locate_tropopause, pc2_*)
- CHI-2D: needs the coordinate field on the 2D mesh, which the port does not build (its chi is the 3D mesh's, read at the bottom layer)
- LITE-SEQ: hand-written Fortran sequence (psykal_lite) with ordered counters and deep halo set-up

## Converted in this branch

| what | Fortran kernel | how |
|---|---|---|
| nudging.cpp newtonian_nudging | newtonian_nudging_kernel_mod | `nudging_kernels.hpp`; GH_SCALAR_ARRAY (new invoke feature); tropopause level as an integer field |
| nudging.cpp convolution_nudging | convolution_2d_kernel_mod | same file; REGION stencil, weights as a multidata W3 field on the 2D mesh |
| nudging.cpp prolong_scalar_linear | sci_prolong_scalar_linear_kernel_mod | inter-grid kernel with a CROSS stencil on the coarse field (new metadata overload) |
| nudging.cpp vert_interp | nudging_ecmwf_vert_interp_kernel_mod | on the device since 2026-12-22 (not tested yet); the file's fields are multidata W3 fields on the 2D mesh |
| iau.cpp q_limit_test, iau_pc2_cff, enforce lower/upper bound | the kernels of those names | `iau_kernels.hpp` |

## Left as host loops

| file | what | Fortran kernel | reason |
|---|---|---|---|
| gungho_model.cpp (random_perturb, random_perturb_field) | RANDOM_NUMBER draws in cell order | random_perturb_kernel, random_perturb_field_kernel | SERIAL: the Fortran PSy is a serial `do cell` with one generator state |
| gungho_model.cpp (assign_analytic_orography) | chi_3 moved in place cell by cell | assign_orography_field_mod (hand-written Fortran, no kernel_type) | SERIAL / NOT-KERNEL |
| ../lfric_core/components/science/algorithms.cpp assign_field_random_range | gfortran RANDOM_NUMBER in cell order | - | SERIAL |
| nudging.cpp trop_level_of, set_reference_fields' exner restriction | tropopause search | locate_tropopause | ATM-STORE (host UM routine) |
| iau.cpp pc2_homog_iau, level_one_temp_inc, saturation_limit, tropopause_limits, surf_inc_update, limit_soil_moist | IAU kernels of the same names | ATM-STORE: the data are the store's tile/soil/snow arrays, the routines host-only physics (qsat, pc2_homog_plus_turb with std::vector scratch) |
| iau.cpp, nudging.cpp, ancil*.cpp, lbc_file.cpp, time_axis.cpp, checkpoint.cpp, start_dump.cpp | reading files into fields, building time axes, writing dumps | - | NOT-KERNEL |
| stochastic_physics.cpp, atm_physics.cpp, atm_fields.cpp | the stochastic schemes and the capture-replay physics layer | the kcap kernels | ATM-STORE |
| lam.cpp overwrite_blending_zone | copies the 2D onion-layer field onto the layers of another mesh | - | NOT-KERNEL (host set-up) |
| diagnostics.cpp, transport.cpp, semi_implicit.cpp, si_operators.cpp | `to_device`, exchanges and `LFRIC_DUMP_*` / `LFRIC_TRACE` writes | - | NOT-KERNEL (debugging aids, host set-up of small arrays) |
| ../lfric_core/components/driver/coordinates.cpp assign_coordinate_field | the chi fields from the mesh's vertices | assign_coordinate_field (hand-written Fortran) | NOT-KERNEL |
| ../lfric_core/components/science/builtins.hpp X_innerproduct_X | sum reduction | - | NOT-KERNEL (reduction built-in; ordering rule is in the built-in) |
| ffsl.cpp (Watkins failure flags) | max reduction of an integer field | - | NOT-KERNEL |
