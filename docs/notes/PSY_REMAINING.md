# Hand-written parallel loops still outside psy::invoke

2026-12-10: `init_remap_on_extended_mesh` is `init_remap_on_extended_mesh_kernel` (HALO_CELL_COLUMN, CROSS2D stencils of chi and panel_id; its Fortran PSy is psykal_lite_transport_mod's); the vertical semi-Lagrangian coefficients and interpolation are `compute_vertical_linear_coef_kernel`, `compute_vertical_cubic_coef_kernel` and `vertical_cubic_sl_kernel` (ffsl_kernels.hpp), the coefficients held as fields. Of the final sweep's rows only print_field_stats is left (it needs chi on the 2D mesh).
2026-12-10: `split_wind` (diagnostics.cpp) is the Fortran's sequence of invokes: nodal_xyz_coordinates, convert_hdiv_native, inc_X_times_Y by the W2 rmultiplicity, convert_cart2sphere_vector, extract_w and extract_uv (with the face selectors); `get_extended_coordinates` is `extend_chi_field_kernel` (OWNED_AND_HALO_CELL_COLUMN).
2026-12-10: `operator_tri_solve` is `operator_tri_solve_kernel` (`science/mass_matrix_solver.hpp`), the port of sci_operator_tri_solve_kernel_mod (y, x and the operator on ANY_DISCONTINUOUS_SPACE_1), through invoke.
2026-12-10: `vert_balance` is `vert_balance_kernel` (`gungho_model_kernels.hpp`) through invoke: owned cells, Exner written, as the Fortran's PSy; the host `NodalCoordinates` it used is gone.
2026-12-10: the LAM masks are the Fortran's create_*mask* kernels (`lam_kernels.hpp`), evaluator on Wchi, owned cells, with nodal_coordinates_kernel for chi off Wchi.

2026-12-10: the column-assembled (CMA) operators and the two LMA loops beside them (`transpose_matrix`, `enforce_operator_bc`) are kernels in `science/columnwise.hpp` through invoke, which now takes GH_COLUMNWISE_OPERATOR arguments (`psy::in_columnwise_operator` / `out_columnwise_operator`).

2026-12-10: the column-physics sampling operators are `compute_sample_u_ops_kernel` (`column_physics_kernels.hpp`), an evaluator kernel on W2broken through invoke.

2026-12-10: the Helmholtz operators are `helmholtz_operator_kernel` and `elim_helmholtz_operator_kernel` (`si_operators_kernels.hpp`) through invoke. Their Fortran PSy is hand-written (psykal_lite_mod): the port gives the kernels its `cell_stencil` as a port-only mesh property, `psy::LITE_CELL_STENCIL`, and lets them read an operator at another cell (`at_cell`). The rows for `pressure_gradient_bd` and the scalar intergrid kernels were out of date (both have been invokes for some time) and are gone too.

2026-12-09 (late night, local): the horizontal reconstruction coefficients are built by `poly1d_flux_coeffs`, `poly1d_advective_coeffs`, `poly2d_flux_coeffs` and `poly2d_advective_coeffs` kernels (`transport_kernels.hpp`) through invoke, which now takes kernels with two quadrature shapes (`gh_shape = psy::shapes(...)`), LFRic's eight-edge horizontal edge rule (`QuadratureFace::horizontal_edges`) and CROSS / REGION stencils on field vectors.

2026-12-09 (late night, local): the vertical reconstruction coefficients are built by `poly1d_vert_flux_coeffs_kernel` (XYoZ quadrature) and `poly1d_vert_adv_coeffs_kernel` straight into their multidata fields.

2026-12-09 (late night, local): the two FFSL panel-edge loops are kernels: `hori_dep_dist_ffsl_sphere_kernel` and `ffsl_flux_xy_special_edge_kernel` (`ffsl_horizontal_kernels.hpp`), with `dep_lowest_k` / `dep_highest_k` as integer multidata W2H fields on the 2D mesh; `panel_edge_dist_kernel` computes the panel-edge distances. invoke takes a field vector read through a `CROSS2D` stencil (`psy::in_stencil2d_vector<N>`), and there is an `int_setval_c` built-in.

2026-12-09 (night, local): `psy::invoke` takes `HALO_CELL_COLUMN` and `OWNED_AND_HALO_CELL_COLUMN` kernels (the algorithm passes `psy::halo_depth(n)` last). `remap_on_extended_mesh` is a kernel (the weights and line positions are multidata W3 data on the 2D mesh, as in the Fortran), and so is `calc_detj_at_w3` on the extended coordinates. The reason HALO-DEPTH below no longer blocks anything by itself.

2026-12-09 (evening, local): `poly_adv_update`, `w3h_advective_update` and `w3v_advective_update` are `psy::invoke` kernels (`STENCIL(CROSS2D)` on the reconstruction and the wind, the W3 inverse mass matrix as an operator); `reconstruction_view` and the hand exchange of the reconstruction are gone. No hand loop reads a multidata field as a view any more.

2026-12-09 (cloud, multidata): `psy::invoke` takes multidata fields (FunctionSpace ndata); `poly1d/poly2d_reconstruction`, `polyh_wtheta_koren`, `poly1d_vert_w3_reconstruction`, `horizontal_mass_flux`, `vertical_mass_flux`, `poly1d_vert_adv` and the pack/unpack exchange of the reconstruction are converted.

State on 2026-12-08, written before the last merge of that day: since then `pressure_gradient_bd` (face quadrature,
`adjacent_face`, outward normals), `weighted_proj_theta2_bd`, `weighted_proj_2theta_bd`, `weighted_div_bd`, `rtheta_bd` (2026-12-09), `calc_max_cfl`, `vert_dep_dist_ffsl` (transport.cpp), `w3_to_w2_average` and `consistent_dispersion` (ffsl.cpp) and the scalar restriction/prolongation kernels of `science/intergrid.hpp` have been
converted, so entries naming only those are done. Line numbers are approximate (`apps/` = `port/src/apps/`,
`science/` = `port/src/science/`). `atm_*` files (the physics capture-replay layer) are not listed. Entries marked
(unverified) were classified from the code and its comments, not re-checked against the Fortran metadata.
`docs/notes/PSY_RISK_VERDICTS.md` holds the checks of suspected differences between hand loops and the generated PSy layer.

Reasons used below:
- FACE: face quadrature, `adjacent_face`, outward normals (reference element + mesh properties)
- MULTIDATA: multidata fields / GH_SCALAR_ARRAY (data held as a `Kokkos::View` or per-cell table, not a field)
- W2H/W2V: a W2H or W2V argument passed as the whole W2 field (or copies not held as separate fields). invoke now takes W2H/W2V fields under a W2 label for kernels that set `w2_parts` (2026-12-09); the remaining entries with this reason are held up by MULTIDATA as well
- W2BROKEN: broken W2 space. The port has `FsKind::W2Broken` and `FsKind::W2HBroken` since 2026-12-09 and no entry is left with this reason
- CMA: columnwise (CMA) operators. invoke takes GH_COLUMNWISE_OPERATOR arguments since 2026-12-10 and no entry is left with this reason
- INTERGRID: restriction/prolongation kernels
- STENCIL: stencil deeper than 1 or X1D/Y1D, or stencil data held as hand-built views
- LITE: PSyKAl-lite (hand-written Fortran loop, no generated code)
- HALO-DEPTH: HALO_CELL_COLUMN / OWNED_AND_HALO_CELL_COLUMN kernels (supported by invoke since 2026-12-09; the entries left with this reason have another one too)
- NOT-KERNEL: no Fortran kernel (port-only helper, host set-up, solver reduction)

## apps/gungho_model

| file:line | what | Fortran kernel | reason |
|---|---|---|---|
| ffsl.cpp:1218 | parallel_reduce max of the Watkins failure flags | (get_field_minmax of the integer field) | NOT-KERNEL (reduction built-in for integer fields) |
| ffsl.cpp:108 | set-up of the face selectors (owned cells in order, then each halo depth, with a counter on the faces) | sci_face_selector_kernel_mod | sequential, order-dependent set-up on the host (inventory ffsl.cpp:106); HALO-DEPTH |
| ffsl.cpp (consistent_wind) | `exchange_if_dirty` around the method-of-lines path of consistent_wind (hori_wt_update copies) | - | the MoL height exchange in consistent_wind (depth 1 where hori_wt_update_alg's PSy was not compared) |
| gungho_model.cpp:789-835 | theta random perturbation (RANDOM_NUMBER draws in strict cell order) | random_perturb_kernel (sci_random_perturb_kernel_mod) | NOT parallel by nature: the Fortran PSy is a serial `do cell` over last_edge_cell with one generator state (init_thermo_profile_alg_mod_psy.f90:537-546) |
| gungho_model.cpp:916-941 | random_perturb_field: Box-Muller from two draws per dof, cell order | random_perturb_field_kernel | same (random_perturb_field_alg_mod_psy.f90:45-52 is a serial loop) |
| gungho_model.cpp:1454-1478 | assign_analytic_orography: chi_3 moved in place cell by cell, reading a copy | assign_orography_field_mod (hand-written Fortran, procedure pointer, serial `do cell` over ncell, assign_orography_field_mod.F90:268) | LITE/NOT-KERNEL: no kernel_type, no metadata |
| gungho_model.cpp:598,602,603,661,797,803,941,979 | `store()` (deep_copy + set_dirty) and exchanges before host loops | - | belong to the host loops above |
| transport.cpp:561,562,604 | extended coordinates: exchange and `set_clean(halo_depth)` | init_remap/extended coordinates set-up | HALO-DEPTH set-up |
| diagnostics.cpp:38,82,83,108 | `to_device` copy + dirty; exchanges of chi/panel_id/wind before nodal_xyz and convert_hdiv_native | (the kernels are invoked; these are host-side set-up/diagnostic helpers) | NOT-KERNEL |
| ffsl.cpp (pre_print_field_stats) | host loop: latitude and longitude at the cell centres of the 2D mesh, then the excess counts and the levels of the extremes | sci_compute_latlon_kernel (on the 2D mesh's chi), field_stats_kernel | not converted: compute_latlon reads chi on the 2D mesh, which the port does not build (the loop reads the 3D chi at zero height instead); a diagnostic run only when a field leaves its print range (hot Jupiter, Skamarock-Klemp debug) |

(Everything else in `apps/gungho_model/*.cpp` that used a loop is now `psy::invoke` of a kernel in a `*_kernels.hpp`: physics.cpp,
smagorinsky.cpp, conservation.cpp, momentum.cpp, tracer_transport.cpp have no hand loops.)

## apps/gravity_wave

None left: `initial_buoyancy` is `psy::invoke(initial_buoyancy_kernel, ...)` (gravity_wave.cpp, gravity_wave_kernels.hpp); the
mass-matrix solve calls the science/ helpers listed below.

## apps/simple_diffusion

None (only `psy::invoke` of kernels).

## driver/

| file:line | what | Fortran kernel | reason |
|---|---|---|---|
| coordinates.cpp:180-310 | assign_coordinate_field: the chi fields from the mesh's vertices, on the host | assign_coordinate_field (driver_coordinates_mod: hand-written Fortran, no kernel_type) | NOT-KERNEL / set-up |

## science/

| file:line | what | Fortran kernel | reason |
|---|---|---|---|
| builtins.hpp:465 | X_innerproduct_X reduction (`Kokkos::parallel_reduce`, not owned by this package) | sum reduction of the inner-product built-in | reductions are not kernels (NOT-KERNEL); ordering rule is in the built-in |
| algorithms.cpp:33 | assign_field_random_range: sequential host loop with gfortran RANDOM_NUMBER, cell order | assign_field_random (random_perturb-style) | order-dependent by nature (single generator state) |
| operators.hpp:28-35 | `exchange_if_dirty` and `make_geometry` helpers | - | helpers used by the loops above; they should disappear with them |

## Final sweep (2026-12-10)

Every `parallel_for`/`parallel_reduce`/`for_each_cell`, every `dofmap_host` and every host mirror in `port/src` outside
`infrastructure/`, `io/`, `physics/` (capture-replay) and `atm_*` was checked. Besides the rows above, the hits are
debugging aids (LFRIC_TRACE hashes and LFRIC_DUMP_* writes in transport.cpp, ffsl.cpp, semi_implicit.cpp and
si_operators.cpp), host set-up of small arrays (gravity_wave.cpp delta_z, fem_kernels.hpp quadrature weights,
dynamics.hpp face basis, operators.hpp) and the helpers of the host loops already listed.

## Not loops but worth knowing

- `Kokkos::parallel_*` with `RangePolicy` over cells is used only by the Watkins failure reduction in ffsl.cpp.
- Kernel names still containing no `Kokkos::` maths: all `*_kernels.hpp` now use `psy::` names. Names `kernel.hpp` lacks that were
  needed: none. `Kokkos::fabs` was replaced by `psy::abs` (identical for r_def).
