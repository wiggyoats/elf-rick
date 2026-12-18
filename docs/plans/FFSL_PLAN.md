# FFSL port: working notes (done for the dcmip200 options, 2026-11-27)

Goal: run the Met Office `dcmip200` transport set-up in gungho_model, bit for bit.

## Met Office dcmip200 transport settings (decoded)

- scheme = 3 (split) for all fields; splitting = 2 (Strang V-H-V).
- horizontal_method = vertical_method = 2 (FFSL).
- equation_form: density 1 (conservative), theta 3 (consistent), wind 2 (advective), moisture 3.
- ffsl_unity_3d = true (needs every field split the same way), ffsl_splitting = swift,
  ffsl_vertical_order = 2,2,1,2 (PPM; wind uses Nirvana, order 1, not reversible),
  ffsl_outer_order 1, ffsl_inner_order 0.
- horizontal/vertical_monotone = 1,5,1,5 (relaxed for theta), panel_edge_treatment = special_edges,
  adjust_vhv_wind = true (Watkins algorithm), max_vert_cfl_calc = dep_point, cfl stab 1.0.
- theta (Wtheta) is transported on the SHIFTED mesh (nlayers+1, half layers at top/bottom)
  via inject_wt_to_sh_w3 / inject_sh_w3_to_wt. The port has no shifted mesh yet.

## References made

- reference/gm-fa2-si: stage A. gm-d2-si (C12 mountain, lapse-rate state, 10 m/s wind,
  p2theta_vert false) with scheme 3,3,3, splitting 2,2,2, h/v method 2,2,2,
  equation_form 1,3,2, ffsl_unity_3d true. Monotone none, panel edges special_edges (special_edges_monotone 0),
  adjust_vhv false. 3 SI steps.
- reference/gm-fa2-si-debug: same, 1 step, run_log_level debug (415 lines; shows the
  call sequence: unity dep_dist_z step 1, dep_dist_xy_inner/outer step 2, dep_dist_z step 3,
  end_of_conservative_step x3, wind 3 components x3 advective steps, theta consistent on mesh 3).

## Fortran call path (stage A)

gungho_transport_control -> transport_controller%initialise (ffsl_precomputations
lazily via get_ffsl_precomputations: flux = dt*wind) -> split_transport_control
(3 split steps) -> split_transport_field -> ffsl_control -> ffsl_vert_transport_alg /
ffsl_hori_splitting_alg -> end_of_conservative/consistent/advective_step_alg.

Files: algorithm/transport/{control,common,ffsl}, kernel/transport/{ffsl,common}.
Big ones: flux_precomputations_mod (2366), wind_precomputations_mod (1769),
ffsl_hori_alg_mod (1317), end_of_transport_step_alg_mod (891).

## Next steps

1. flux_precomputations initialise / initialise_step / get_dep_dist / get_frac_flux / get_ref_mass.
2. vertical FFSL: ffsl_flux_z_ppm (density, theta), ffsl_flux_z_nirvana (wind), swift_inner_update_tracer.
3. horizontal swift splitting (ffsl_hori_splitting_alg) and its kernels.
4. end_of_*_step; wind and theta (shifted mesh) paths.
5. Then stage B: monotone relaxed, special edges, Watkins, dep_point CFL; then the real dcmip200 run (C24, 30 levels, 864 steps).

## Notes from reading (flux_precomputations_mod)

- Lazy object: ref_field/ref_mass (num_steps+1), ref_flux/dep_dist/frac_flux/dep_lowest_k/
  dep_highest_k (+ _outer variants, ref_mass_x/y) per mesh (prime, shifted) and step.
  Order of first access decides halo exchanges and debug log order, so mirror the getters.
- unity init (get_ffsl_precomputations): flux = dt_substep * transporting_wind;
  ref_field(1)=1, ref_mass(1)=detj_w3*1; split flux into W2H/W2V (split_w2_field with face
  selectors); ref_flux(step) = factor * flux_{h or v}, factor = splitting factor / num_substeps.
- get_ref_mass(step>1) = ref_mass(step-1) - fv_difference_{z,2d,3d}(ref_flux(step-1)).
  Shifted mesh (idx 2): shift_mass_w3_kernel from prime ref_mass; ref_flux via consist_w2*_to_sh_w2* kernels.
- compute_dep_dist_inner: V -> vert_dep_dist_ffsl(dep, frac, ref_flux, ref_mass(step));
  H -> calc_ffsl_hori_dep_pts(..., ref_flux, ref_mass, ref_mass, extent) with
  dep_lowest/highest_k on W2H multidata (ndata = 2*extent+1) of the 2D mesh.
- compute_dep_dist_outer: H only, uses ref_mass_x/y (= ref_mass - fv_difference_x/y(ref_flux)).
- max stencil extent before computed = min(halo depth, dep_pt_stencil_extent) = 2 here.
- log_courant: loops steps, first H and first V step: max|dep| * splitting_fraction * num_substeps.
- hori_dep_dist_ffsl_sphere_kernel: CROSS2D stencils of ref_mass, panel_edge_dist, face selectors,
  crosses_rotated_panel_edge / rotated_panel_neighbour (panel_edge_support_mod).

## Infrastructure the port lacks (found 2026-11-27)

- Halo depth: Fortran uses get_required_stencil_depth = max(2, dep_pt_stencil_extent(3)
  + max(ffsl_inner, ffsl_outer)(1) + special_edge_pts(1)) = 5 for the FFSL configs. Port uses 2.
- Face selectors (get_face_selector_ew/ns): which cell owns each shared W2H face.
- STENCIL(CROSS2D) dofmaps (separate x and y branches, extent up to 5).
- Multidata W2H fields (ndata = 2*extent+1) for dep_lowest_k/dep_highest_k (integer fields).
- panel_edge_dist (4 integer fields), panel_edge_support_mod.
- SHIFTED mesh (for theta consistent transport) and its coordinates/detj/dz.
- Debug ladder: stage A refs; compare debug-log lines (dep_dist min/max, end_of_*_step min/max).

## Progress

- 2026-11-27: port/src/apps/gungho_model/ffsl.{hpp,cpp}: face selectors, panel edge
  distances, CROSS2D stencil, halo depth rule, FluxPrecomputations (unity), vertical and
  cubed-sphere horizontal departure distances, log_courant, vertical PPM flux, SWIFT inner
  update, end_of_conservative_step, split driver (density only). Against gm-fa2-si-debug:
  every line matches up to the first vertical step's end_of_conservative_step. The port then
  stops at "horizontal FFSL is not ported yet".
- Still to do in this stage: horizontal SWIFT inner/outer with ffsl_flux_xy_special_edge_kernel,
  wind (advective, Nirvana vertical), theta (consistent, shifted mesh), the tracer
  flux_precomputations, Lipschitz debug diagnostics for VHV (debug log only).

- 2026-11-27 (later): horizontal SWIFT inner/outer with ffsl_flux_xy_special_edge (order 1,
  high-order edges, Nirvana special edges), vertical Nirvana for the wind, the tracer
  ("flux") precomputations fed by the density's split fluxes, check_all_reference_field,
  FFSL wind transport via the existing Cartesian-component conversion. Against
  gm-fa2-si-debug every line through density (3 split steps, final rebuild from summed
  flux), the reference check, and the wind (3 components x 3 steps, advection increment)
  matches. The port stops at "FFSL transport of theta is not ported yet".

## Theta (consistent, shifted mesh): what is needed next

- SHIFTED mesh: nlayers+1 layers (half layers at bottom and top), its coordinates, W3/W2/W2V/W2H
  spaces, detj_at_w3, height_w2 -> dz_w3, fourth_dl_dz, rmultiplicity (W2H) on it.
- inject_wt_to_sh_w3 / inject_sh_w3_to_wt (theta <-> shifted W3).
- Tracer precomputations on mesh index 2: shift_mass_w3_kernel (ref_mass), consist_w2v_to_sh_w2v
  and consist_w2h_to_sh_w2h (ref_flux), dep distances on the shifted mesh; ref_field on it.
- ffsl_vert / ffsl_hori consistent branches: step = split step of whole step; horizontal
  dep extent from controller get_dep_stencil_extent(flux_calc=true).
- end_of_consistent_step: theta_dispersion_correction (theta_dispersion_factor_kernel,
  w3_to_w2_average, consistent_dispersion_kernel) on horizontal steps; final step: build_up_flux
  on the shifted mesh, rho*theta update, divide by rho_d_np1, inject back to Wtheta.
- Debug-only: lipschitz_diag_alg for V-H-V (lipschitz_x/y/z, s1, sx2, sy2, s2 lines).

- 2026-11-27 (evening): theta in consistent form on the shifted mesh. Shifted mesh, its
  coordinates/orography/constants, per-mesh precomputations, dispersion correction, consistent
  end-of-step. One last-bit bug found by raw dumps: W2 heights must be built like
  height_continuous_code (multiplicity-weighted sums), which only matters on the shifted mesh's
  lower coordinate order. Stage A (gm-fa2-si, 3 SI steps, serial) is now bit for bit: 122/122.
- 6 processes (gm-fa2-si-mpi6): not yet. Fixed so far: panel_edge_dist halo exchange (integer
  halo exchange added), exchange before w3_to_w2_average. Remaining: last-bit differences at a
  few owned dofs on ranks 1,2,3,5 in the wind's horizontal step (call 8 input already differs);
  per-rank dumps via LFRIC_DUMP_FFSL (port) and reference/install/gungho_model.instrumented10.

- 2026-11-27 (later still): theta consistent on the shifted mesh done; stage A bit for bit on
  1, 1x8, 6, 6x2 (commit 3279924). Next, stage B: relaxed monotone limiter for theta
  (horizontal_monotone/vertical_monotone 5), adjust_vhv_wind (Watkins), max_vert_cfl_calc
  'dep_point', cfl_mol stabilities 1.0, profile_size 4 with a dry 'moisture' entry; then the
  Met Office dcmip200 run (C24, 30 levels, 864 steps, multigrid). Debug-only gap: the VHV
  Lipschitz diagnostics (lipschitz_diag_alg) are not printed by the port.

- 2026-11-27 (night): stage B (relaxed limiter, Watkins, dep_point Courant) bit for bit;
  Met Office dcmip200 bit for bit for 5 steps (1 process, 6 x 2) and the full 864 steps
  on 6 processes, once the coarse multigrid meshes got halo depth 2 as in LFRic.
  Watkins kernel unit-tested with LFRic's two columns; VHV Lipschitz debug lines ported.
  Not ported: other splittings, substepping (adaptive, two, four), remapped panel edges,
  share_stencil_extent false, the full print_field_stats location report.
