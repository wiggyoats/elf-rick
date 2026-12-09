# Hand-written parallel loops still outside psy::invoke

State on 2026-12-08, written before the last merge of that day: since then `pressure_gradient_bd` (face quadrature,
`adjacent_face`, outward normals) and the scalar restriction/prolongation kernels of `science/intergrid.hpp` have been
converted, so entries naming only those are done. Line numbers are approximate (`apps/` = `port/src/apps/`,
`science/` = `port/src/science/`). `atm_*` files (the physics capture-replay layer) are not listed. Entries marked
(unverified) were classified from the code and its comments, not re-checked against the Fortran metadata.
`PSY_RISK_VERDICTS.md` holds the checks of suspected differences between hand loops and the generated PSy layer.

Reasons used below:
- FACE: face quadrature, `adjacent_face`, outward normals (reference element + mesh properties)
- MULTIDATA: multidata fields / GH_SCALAR_ARRAY (data held as a `Kokkos::View` or per-cell table, not a field)
- W2H/W2V: a W2H or W2V argument passed as the whole W2 field (or copies not held as separate fields)
- W2BROKEN: broken W2 space (hand pack/unpack exchange)
- CMA: columnwise (CMA) operators
- INTERGRID: restriction/prolongation kernels
- STENCIL: stencil deeper than 1 or X1D/Y1D, or stencil data held as hand-built views
- LITE: PSyKAl-lite (hand-written Fortran loop, no generated code)
- HALO-DEPTH: HALO_CELL_COLUMN / OWNED_AND_HALO_CELL_COLUMN kernels
- NOT-KERNEL: no Fortran kernel (port-only helper, host set-up, solver reduction)

## apps/gungho_model

| file:line | what | Fortran kernel | reason |
|---|---|---|---|
| column_physics.cpp:177 | compute_sample_u_ops: operators sampling W2 wind at W3/Wtheta nodes for column physics | sample_u operators (sci_sample_u_ops-style; port-built lon/lat/up matrices) | FACE-like reference-element normals as constants + port-only data layout (unverified); cell kernel into port-held matrices |
| column_physics.cpp:268 | average_w2b_to_w2: broken-W2 wind (from lon/lat/up fields) averaged to W2, coloured | several fused Fortran kernels (column_physics.cpp:388 in the inventory) | W2BROKEN, NOT-1-TO-1 (fused) |
| column_physics.cpp:261,286 | hand exchange of lon/lat/up fields and `u.set_dirty()` | (belongs to the loop above) | same |
| ffsl.cpp:401 | hori_dep_dist_ffsl_sphere: horizontal departure distances on the cubed sphere | calc_ffsl_hori_dep_pts (hori_dep_dist) | MULTIDATA (dep_lowest_k/highest_k tables), panel_edge_dist views, STENCIL up to 16 deep |
| ffsl.cpp:1148 | ffsl_flux_xy_special_edge: flux at panel edges with the extended stencil | ffsl_flux_xy_special_edge_kernel | MULTIDATA + STENCIL (depth up to 16) + panel_edge_dist as views |
| ffsl.cpp:1218 | parallel_reduce max of the Watkins failure flags | (get_field_minmax of the integer field) | NOT-KERNEL (reduction built-in for integer fields) |
| ffsl.cpp:1557 (+1549/1550/1565) | w3_to_w2_average on a W2H field, coloured, with hand exchanges | w3_to_w2_average_kernel | W2H/W2V (W2H result passed as W2) |
| ffsl.cpp:1584 (+1595) | consistent_dispersion: correction on the shifted mesh from the dry flux and the theta factor | consistent_dispersion_kernel (shifted-mesh W2) | W2H/W2V (W2 data seen as W2H/W2V) + face selectors on a shifted mesh |
| ffsl.cpp:208 | exchange_to(f, depth): `halo_exchange` if dirty | (helper) | NOT-KERNEL |
| ffsl.cpp:126,166 | set-up of face selectors / panel-edge fields (`exchange_if_dirty`, `set_clean(max_halo_depth)`) | sci_face_selector_kernel_mod, panel edge fields | HALO-DEPTH + sequential/order-dependent set-up (inventory ffsl.cpp:106) |
| ffsl.cpp:423,424,1187,1939,2262,2501 | `set_dirty` / `exchange_if_dirty` after or beside hand loops above, or around the method-of-lines path of consistent_wind (hori_wt_update copies) | - | belong to the entries above; 2501 is the MoL height exchange in consistent_wind (depth 1 where hori_wt_update_alg's PSy was not compared) |
| gungho_model.cpp:660-766 (vert_balance, host loop) | Newton iteration per column for hydrostatic balance; host loop to last_halo_cell(1) | vert_balance_kernel (9 arguments, Exner written) | not an invoke feature gap: needs the 9-argument form with per-column scratch and the analytic profile data made device-callable; bound/extra exchange differ from the PSy (see RISK_VERDICTS.md) |
| gungho_model.cpp:789-835 | theta random perturbation (RANDOM_NUMBER draws in strict cell order) | random_perturb_kernel (sci_random_perturb_kernel_mod) | NOT parallel by nature: the Fortran PSy is a serial `do cell` over last_edge_cell with one generator state (init_thermo_profile_alg_mod_psy.f90:537-546) |
| gungho_model.cpp:916-941 | random_perturb_field: Box-Muller from two draws per dof, cell order | random_perturb_field_kernel | same (random_perturb_field_alg_mod_psy.f90:45-52 is a serial loop) |
| gungho_model.cpp:1454-1478 | assign_analytic_orography: chi_3 moved in place cell by cell, reading a copy | assign_orography_field_mod (hand-written Fortran, procedure pointer, serial `do cell` over ncell, assign_orography_field_mod.F90:268) | LITE/NOT-KERNEL: no kernel_type, no metadata |
| gungho_model.cpp:598,602,603,661,797,803,941,979 | `store()` (deep_copy + set_dirty) and exchanges before host loops | - | belong to the host loops above |
| lam.cpp (host loops, e.g. :59-128, :185, :344) | LAM boundary masks, restriction of masks | ~12 mask kernels in one loop; INTERGRID kernel on W2broken | INTERGRID + W2BROKEN |
| semi_implicit.cpp:319 | apply_mixed_u_operator (into a broken-W2 field) | apply_mixed_u_operator_kernel-style (opt_apply_variable_hx) | W2BROKEN (broken field has no shared dofs) |
| semi_implicit.cpp:346 (+352) | assemble_w2h_from_w2hb: sum of the two cells' broken values on shared faces, coloured | assemble kernel of the mixed operator | W2BROKEN |
| semi_implicit.cpp:437-443 (+441,442) | pack_broken/unpack_broken: hand halo exchange of the broken W2h field through a W3 scratch field | (Fortran: halo_exchange of y_uv_broken, depth 1) | W2BROKEN |
| si_operators.cpp:192 | weighted_proj_theta2_bd (face part of weighted_proj_theta2) | weighted_proj_theta2_bd_kernel | FACE, STENCIL(CROSS) read from halo cells |
| si_operators.cpp:218 | weighted_proj_2theta_bd | weighted_proj_2theta_bd_kernel | FACE |
| si_operators.cpp:308 (+269, 140-142) | weighted_div_bd + the hand depth-2 exchanges of theta_v, exner, theta | weighted_div_bd_kernel | FACE |
| si_operators.cpp:408 (+384, 453) | elim_helmholtz_operator | elim_helmholtz_operator_kernel via psykal_lite_mod invoke_elim_helmholtz_operator_kernel_type | LITE + stencil access to neighbour operators (cell_stencil, smap_w2), adjacent_face |
| si_operators.cpp:491 (+462, 472, 577) | helmholtz_operator | helmholtz_operator_kernel | stencil access to neighbour cells' operator entries, adjacent_face (STENCIL, FACE-like mesh property) |
| transport.cpp:88 (+100) | calc_detj_at_w3 on the extended coordinates, owned + all halo cells, `set_clean(halo_depth)` | sci_calc_detj_at_w3_kernel | HALO-DEPTH |
| transport.cpp:247 | vert_dep_dist_ffsl: departure distance held on the W2 vertical dofs | vert_dep_dist_ffsl_kernel | W2H/W2V (W2V result held in a W2 field) |
| transport.cpp:401 (+413, 414) | calc_max_cfl | calc_max_cfl_kernel | W2H/W2V (W2 field passed for the W2H and a W2 copy for the W2V argument; the port skips split_w2_field at lowest order); no exchange (matches the PSy) |
| transport.cpp:759 (+749, 752) | remap_on_extended_mesh over cells last_edge_cell..last_halo_cell(depth) | remap_on_extended_mesh_kernel via psykal_lite_transport_mod | LITE + HALO-DEPTH + MULTIDATA (weights/indices as Views, linear branch only) |
| transport.cpp:561,562,604 | extended coordinates: exchange and `set_clean(halo_depth)` | init_remap/extended coordinates set-up | HALO-DEPTH set-up |
| transport.cpp:811,812,819,962,963,970,1078,1606 | `exchange_if_dirty` of chi/panel_id/mass-matrix diagonals/heights before the host coefficient builders | compute_hori_mol_coeffs_1d / compute_hori_mol_coeffs / vert coefficient set-up (the poly*_coeffs kernels, run on the host into Views) | MULTIDATA (coefficients held as Views) |
| transport.cpp:1152 + 1158 (+1156, 1157) | pack/unpack of the reconstruction through a scratch W3 field for the halo exchange | multidata exchange in the Fortran | MULTIDATA |
| transport.cpp:1183 | polyh_wtheta_koren (Koren limiter reconstruction) | polyh_wtheta_koren_kernel | MULTIDATA (reconstruction view), STENCIL(CROSS) |
| transport.cpp:1229 | poly1d_reconstruction | poly1d_reconstruction_kernel | MULTIDATA (coefficients and reconstruction as Views), STENCIL |
| transport.cpp:1253 | poly2d_reconstruction | poly2d_reconstruction_kernel | MULTIDATA, STENCIL (3x3 block) |
| transport.cpp:1286 | poly1d_vert_w3_reconstruction | poly1d_vert_w3_reconstruction_kernel | MULTIDATA |
| transport.cpp:1325 | horizontal_mass_flux (coloured, to halo 1) | (mass flux from the reconstruction and the wind) | MULTIDATA (reconstruction), W2H/W2V |
| transport.cpp:1335 (+1345) | vertical_mass_flux | same family | MULTIDATA, W2H/W2V |
| transport.cpp:1459,1460,1478 (+1520) | rtheta_bd (face part of the Wtheta advective term) | rtheta_bd_kernel | FACE |
| transport.cpp:1667,1684 (+1714) | poly_adv_update (horizontal advective update from the reconstruction) | poly_adv_update_kernel-style (advective update) | MULTIDATA, adjacent_face / cell_next table |
| transport.cpp:1736 | poly1d_vert_adv | poly1d_vert_adv_kernel | MULTIDATA (coefficients as Views), W2H/W2V |
| transport.cpp:1858,1876 (+1907) | w3_advective_update | w3_advective_update_kernel | FACE (adjacent_face), MULTIDATA |
| transport.cpp:1316 | exchange of the wind before the mass-flux loops | - | belongs to 1325/1335 |
| diagnostics.cpp:38,82,83,108 | `to_device` copy + dirty; exchanges of chi/panel_id/wind before nodal_xyz and convert_hdiv_native | (the kernels are invoked; these are host-side set-up/diagnostic helpers) | NOT-KERNEL |

(Everything else in `apps/gungho_model/*.cpp` that used a loop is now `psy::invoke` of a kernel in a `*_kernels.hpp`: physics.cpp,
smagorinsky.cpp, conservation.cpp, momentum.cpp, tracer_transport.cpp have no hand loops.)

## apps/gravity_wave

None left: `initial_buoyancy` is `psy::invoke(initial_buoyancy_kernel, ...)` (gravity_wave.cpp, gravity_wave_kernels.hpp); the
mass-matrix solve calls the science/ helpers listed below.

## apps/simple_diffusion

None (only `psy::invoke` of kernels).

## science/

| file:line | what | Fortran kernel | reason |
|---|---|---|---|
| builtins.hpp:465 | X_innerproduct_X reduction (`Kokkos::parallel_reduce`, not owned by this package) | sum reduction of the inner-product built-in | reductions are not kernels (NOT-KERNEL); ordering rule is in the built-in |
| columnwise.hpp:184 | transpose_matrix (CMA) | columnwise_op transpose kernel (sci_cma_transpose) | CMA |
| columnwise.hpp:201 | enforce_operator_bc on a CMA | enforce_operator_bc_kernel | CMA (operator rows, boundary dofs) |
| columnwise.hpp:218 | columnwise_op_asm (assemble a CMA from a local operator) | columnwise_op_asm_kernel | CMA |
| columnwise.hpp:230 | columnwise_op_asm_m2v_lumped_inv | columnwise_op_asm_m2v_lumped_inv_kernel | CMA |
| columnwise.hpp:243 | columnwise_op_asm_diag_hmht | columnwise_op_asm_diag_hmht_kernel | CMA |
| columnwise.hpp:252 | columnwise_op_mul (CMA x CMA) | columnwise_op_mul_kernel | CMA |
| columnwise.hpp:261 | columnwise_op_scaledadd | columnwise_op_scaledadd_kernel | CMA |
| columnwise.hpp:288 (+277, 292) | columnwise_op_appinv (apply the inverse of a CMA, tri-diagonal solve) | columnwise_op_appinv_kernel | CMA |
| dynamics.hpp:168 (+147, 174) | pressure_gradient_bd (face part of the wind rhs), depth-2 exner exchange | pressure_gradient_bd_kernel | FACE, STENCIL(CROSS) read from the halo-1 loop (depth 2 exchange) |
| intergrid.hpp:116 | restrict_scalar_unweighted | sci_restrict_scalar_kernel | INTERGRID |
| intergrid.hpp:132 | prolong_scalar_unweighted | sci_prolong_scalar_kernel | INTERGRID |
| intergrid.hpp:151 | restrict_scalar_masked | restrict_masked kernel | INTERGRID |
| intergrid.hpp:167 | prolong_scalar_masked | prolong_masked kernel | INTERGRID |
| mass_matrix_solver.hpp:69 (+94) | operator_tri_solve: tri-diagonal solve per column with an operator | (lowest-order W3 diagonal / W2 tri-diagonal mass matrix solve in the Fortran mass-matrix solver algorithm) | NOT-KERNEL as written (column solve over an operator held as a matrix view; two operators); unverified whether a Fortran kernel corresponds |
| algorithms.cpp:33 | assign_field_random_range: sequential host loop with gfortran RANDOM_NUMBER, cell order | assign_field_random (random_perturb-style) | order-dependent by nature (single generator state) |
| operators.hpp:28-35 | `exchange_if_dirty` and `make_geometry` helpers | - | helpers used by the loops above; they should disappear with them |

## Not loops but worth knowing

- `Kokkos::parallel_*` with `RangePolicy` over cells is used for set-up in transport.cpp:88, :759, :1158 (listed above) and
  semi_implicit.cpp:443 only.
- Kernel names still containing no `Kokkos::` maths: all `*_kernels.hpp` now use `psy::` names. Names `kernel.hpp` lacks that were
  needed: none. `Kokkos::fabs` was replaced by `psy::abs` (identical for r_def).
