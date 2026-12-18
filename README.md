# LFRic → C++/Kokkos pilot

A pilot port of three Met Office LFRic apps, and the slice of LFRic infrastructure they
run through, from Fortran + PSyclone to C++20 + Kokkos:

- `simple_diffusion`, a mini-app: one field, one kernel, halo exchanges.
- `gravity_wave`, the linear core of LFRic's dynamics: mixed finite elements,
  assembled operators, nested Krylov solvers in mixed precision, a vertical
  (tridiagonal) preconditioner and a multigrid V-cycle.
- `gungho_model`, the nonlinear dynamical core, for one family of tests: the
  initial state, LFRic's method-of-lines transport, explicit Runge-Kutta time
  stepping, the semi-implicit scheme used operationally and the TR-BDF2 scheme (iterated transport
  plus a mixed wind-pressure solve). Dry or moist, flat surface or an analytic
  mountain (terrain-following levels), and LFRic's generic physics hook with the
  `evap_condense` cloud scheme (the Met Office `moist_baroclinic_orog` test on C24);
  1 to 24 processes and threads.

The aim was to find out whether a port can be checked exactly against the Fortran,
and to calibrate an estimate for porting the whole model.

Made on 2026-11-24 from `lfric_core` commit `09be496` (2026-11-23) and the matching
`lfric_apps`.

## Licence and affiliation

This is an independent, personal port. It is derived from LFRic, Crown Copyright
Met Office, and like LFRic it is under the BSD 3-Clause Licence: see `LICENCE`.
It is not affiliated with or endorsed by the Met Office. The port was made from
`lfric_core` commit `09be4966f7b383b80fd57ab705e015805216c19a` and `lfric_apps`
commit `614dccfdccbef465f009b59bc2f7a64ee88bf2ce`; the test configurations,
meshes and reference logs under `reference/` come from those versions and their
tools.

## Result

Each reproduces the unmodified Fortran, built here, **bit for bit**: every number
in the logs and every checksum, on the same number of MPI processes.

### simple_diffusion

On the Met Office regression configuration for this app (C24 cubed sphere, 10 layers,
10 steps):

| MPI processes | Min/max log lines identical | Checksum (both codes) |
|---|---|---|
| 1 | 20 of 20 | `41EA61FC1683B987` |
| 2 | 20 of 20 | `41EA5D878E999C11` |
| 3 | 20 of 20 | `41EA6228828BC889` |
| 6 | 20 of 20 | `41EA6837601E2DF7` |
| 12 | 20 of 20 | `41EA60D8C82C3508` |
| 24 | 20 of 20 | `41EA5D927B8719D0` |

Also identical: 300-step runs on 1 and 6 processes (600 of 600 lines), Kokkos threads
on a single process (1, 8, 16 threads), and MPI with threads (6 × 2, 2 × 8).

The same holds in LFRic's native cubed-sphere coordinates, on a freshly generated mesh:

| Configuration | Checksum (both codes) |
|---|---|
| Coordinates in Wtheta or Wchi, 10 steps | `41EA61FD968B25BD` |
| Wtheta, 300 steps, 8 threads | `41EA5A1EDAA8C3E3` |
| Wtheta, 6 MPI processes | `41EA6839CF358249` |

The app's shipped example is also reproduced exactly (600 of 600 lines and a NaN
checksum), in the Fortran's loop order. That run is numerically broken in the Fortran
itself; see "Findings about LFRic" below.

The checksum is the 64-bit pattern of the field's sum of squares, so equal checksums
mean the two codes agree to the last bit. Checksums differ between process counts
because each process fills its own cells from the same random stream; the Fortran
does the same.

### gravity_wave

Compared in the Fortran's loop order on one thread per process (`--reference-order`).
"Lines" are the numeric log lines: every solver residual and field range.

| Configuration | Processes | Steps | Lines identical |
|---|---|---|---|
| Diagonal pressure preconditioner, C24 | 1, 2, 3, 6, 12, 24 | 4 | all (3085–3138 each) |
| Same | 1, 6 | 36 | 412 of 412 |
| Met Office `default-C24` test (tridiagonal preconditioner) | 1, 6 | 36 | 412 of 412 |
| Same, 4 steps with full solver logging | 1, 2, 6 | 4 | all (1533–1547 each) |
| Same in native coordinates | 1 | 4 | 1572 of 1572 |
| Shipped example: 4-level multigrid, C16 to C2 | 1, 2, 6 | 36 | 408 of 408 |
| Met Office `multigrid-C24_MG` test: 4 levels, C24 to C3 | 1, 6 | 36 | 142 of 142 |

The three checksums (wind, buoyancy, pressure) are identical in every row. For the
Met Office `default-C24` test on one process they are `4332D71A7702851C`,
`3F969B98A5FDF167`, `41182ED0EEA7F003`.

Without `--reference-order` the port runs its shared-write loops by colour on Kokkos
threads. For `gravity_wave` that changes the result by about 1e-7 relative (the same
on 1 and 8 threads), as it does between LFRic's own serial and OpenMP builds; that
mode was not compared with a threaded Fortran run.

### gungho_model

Fortran loop order. Single process unless stated.

| Configuration | Steps | Lines identical |
|---|---|---|
| Met Office `no-timestep-method-C12` (the initial state) | – | all |
| Met Office `runge-kutta-for-linear-C12` | 30 | 1082 of 1082 |
| Same, one step; same, not rotating | 1 | all |
| Same with five-stage transport | 5 | 182 of 182 |
| Met Office `semi-implicit-for-linear-C12` | 3 | 128 of 128 |
| Same at debug log level (per-equation residuals) | 1 | all |
| Same with tolerances tightened so the solvers iterate | 2 | 217 of 217 |
| Runge-Kutta on 2 and 6 processes | 30 | 1082 of 1082 |
| Semi-implicit on 2, 3, 6, 12 and 24 processes | 3 | 128 of 128 |
| Semi-implicit on 8 threads; on 6 processes x 2 threads | 3 | all |
| With the DCMIP 2.0.0 mountain (2 km): initial state, Runge-Kutta, semi-implicit | –, 30, 3 | all |
| Mountain with smooth level stretching; with `lagged_orog` off | 3 | 131 of 131 |
| Mountain, Runge-Kutta on 6 processes; semi-implicit on 6 x 2 threads | 30, 3 | all |
| Mountain with the DCMIP 2.0.0 constant-lapse-rate state, a projected constant wind and full (not vertical-only) buoyancy terms: initial state, Runge-Kutta, semi-implicit | –, 30, 3 | all |
| Same, semi-implicit with tightened tolerances; on 6 x 2 threads | 2, 3 | all (258; 134) |
| Semi-implicit with the 4-level multigrid pressure preconditioner (C24 to C3): under BiCGStab, alone (as the Met Office's `dcmip200`), tightened tolerances | 3, 3, 2 | all (128; 104; 231) |
| Multigrid with the mountain, lapse-rate state and full buoyancy terms; on 6 x 2 threads | 3 | 104 of 104 |
| Split FFSL transport of all three fields (V-H-V, SWIFT, special panel edges; theta in consistent form on the shifted mesh); 1, 1 x 8, 6, 6 x 2 | 3 | 122 of 122 |
| Same with the Met Office's full `dcmip200` transport options (relaxed limiter for theta, Watkins wind adjustment, departure-point Courant numbers); 1, 6 x 2 | 3 | all |
| **Met Office `dcmip200`** (C24, 30 levels, multigrid, FFSL): 1 process; at debug log level; 6 x 2 threads | 5, 1, 5 | all |
| **Met Office `dcmip200`, the full run** (6 days), 6 processes | 864 | 27657 of 27657 |
| Diagnostic output through XIOS (`lfric_diag.nc`, UGRID): semi-implicit C12, every step; 1, 1 x 8, 6, 6 x 2 | 3 | all; the file identical value for value |
| **Moist dynamics**: the deep baroclinic wave with `traditional` moisture in a deep, rotating atmosphere (dcmip200 grid and transport, no physics): initial state; 1, 1 x 8, 6 x 2 | –, 3 | all, including the six mixing-ratio checksums |
| The Met Office `moist_baroclinic_orog` options without physics (dcmip levels, bell mountain, projected equation of state, moist theta source, solver moisture conservation), C24; 1, 1 x 8, 6 x 2 | 3 | all |
| The Met Office `moist_baroclinic_orog` test with its physics (`use_physics`, `cloud='evap_condense'` at the fast placement, `zero_w2v_wind`, sampled physics fields), C24; 1, 1 x 8, 6 x 2 | 3 | all, including the `dtheta` and physics-wind log lines |
| The same test on its own mesh, C48 (multigrid C48 to C6, generated here with LFRic's mesh generator); 1 x 8, 6; and the full 10-day run on 12 processes | 3; 480; 960 | all (40196 log lines over 10 days) |
| The Met Office dry `baroclinic` tests (deep baroclinic wave with the perturbed wind; C24 and C48, the `alt3` options, and `baroclinic-pert` with its random initial perturbation drawn with gfortran's generator); 1, 6 | 3 | all |
| The Met Office `sbr` tests (solid-body rotation, deep atmosphere, the UM 70-level set to 80 km); C24 on 6 processes and the `alt3` options on 1 | 3 | all |
| Met Office `dcmip301` (semi-implicit and Runge-Kutta) and `held-suarez` (Held-Suarez forcing in slow physics); 1 and 6 | 3 | all |
| Met Office `earth-like` and `tidally-locked-earth` (isothermal start, planet forcings, the damping layer); 6 | 3 | all |
| Met Office TR-BDF2 tests (`baroclinic`, `held-suarez`, `sbr` with `method='tr_bdf2'`); 1 and 6 | 3 | all |
| Met Office `shallow-hot-jupiter` (conservation diagnostics: energy, angular momentum and entropy budgets, compared to 24 digits); 6 | 3 | all |
| **Planar**: Met Office `skamarock_klemp_gw_p0` (biperiodic 300 x 8 channel, FFSL, multigrid); 1 and 5 | 3 | all |
| **Planar**: Met Office `schar_cart` and `agnesi_hyd_cart` (analytic mountains, damping layer, sampled initial wind) and the TR-BDF2 variants of Schär and Skamarock-Klemp; 1 | 3 | all |
| **Planar**: Met Office `straka_200m` (density current, constant viscosity), its `alt3` options and TR-BDF2 variant; 1 | 3 | all |
| **Planar**: Met Office `schar_cart-consistent` (consistent-metric transport); 1 | 3 | all |
| **Planar**: Met Office `schar_cart-alt2` (the vector-invariant momentum equation in the semi-implicit solver, vorticity in W1 edge elements, theta eliminated analytically, projected equation of state, method-of-lines transport with 1D reconstruction and clipping, consistent metric); 1, 5, 5 x 3; and with discrete elimination | 10 | all |
| **Higher-order elements**: Met Office `skamarock_klemp_gw_p1` (element order 1: the momentum formulation, analytic elimination, the pressure operator applied without an assembled stencil, BiCGStab with the diagonal preconditioner, FEM transport) and the mixed orders `_ph1pv0` and `_ph0pv1`; 1, 3 x 2 (p1), 6 x 2 (mixed) | 5 | all (but the Lipschitz lines, Finding 18) |
| **Planar moist bubbles**: Met Office `bryan_fritsch-dry` and `-moist` (Bryan and Fritsch's bubble, saturated start found by nested Picard iterations on theta_e; the moist one with `evap_condense` physics) and `grabowski-clark` (unsaturated start for a relative-humidity bubble, multigrid); 1 x 4 and 10 (the rose-stem process count, row decomposition) | 10 | all |
| **Planar**: Met Office `warm3dbubble` (Kelly and Giraldo's 3D bubble, 100 x 100 x 150); 5 and 5 x 3 | 10 | all |
| **Planar**: Met Office `robert-moist-smag` (Robert's moist bubble: saturated start, horizontal Smagorinsky mixing with conservative, density-weighted fluxes on the shifted mesh); 5 and 5 x 2 over 10 steps, 5 x 2 over 100; `robert-moist-smag-l300` (300 levels) on 10; and with Smagorinsky off | 10, 100 | all |
| **Planar**: the Met Office single-column tests (4 x 4 cells): `rh_init` (absolute-temperature and relative-humidity profile start), `force_profile` (prescribed tendencies), `geostrophic` (1440 steps), `relax_profile` (relaxation); dynamics off in the last three, Galerkin-projected physics fields; 1 process, and 2 processes or 2 threads for the last three | 90, 1440 | all |
| **Planar**: Met Office `straka_200m-alt2` (3D method of lines with 1D reconstruction and clipping, consistent metric, the momentum formulation; pre-partitioned mesh); 8 and 8 x 2 over 10 steps, 8 over the full 180 | 10, 180 | all |
| **Planar**: Met Office `straka_200m-alt1` (split transport: method-of-lines horizontal steps with the Koren limiter, non-unity vertical FFSL for density, vertical cubic-Hermite semi-Lagrangian steps with the relaxed limiter in log space, the cheap update, the density predictor; 64-bit solver, as the Met Office runs it); 1, 8 and 8 x 2 over 10 steps, 8 over the full 180 | 10, 180 | all |
| **Planar**: Met Office `robert-moist-lam` (Robert's moist bubble as a limited-area model: coordinate-based masks and blending, analytic LBCs, masked solver and multigrid, on the periodic mesh); 5 and 5 x 2 over 10 steps, 5 over the full 648 | 10, 648 | all |
| Met Office `baroclinic-alt2-C24_MG_op` and `sbr-alt2-C24_MG_op` (the alt2 options on the sphere: conjugate-gradient mass solves, transport on the extended mesh across panel edges; the mesh read from the generator's pre-partitioned files); 6, 6 x 4; and the same options on `C24_MG` | 3 | all |

Runge-Kutta, 30 steps: rho `40A3EC6B5F76F0CA`, theta `41BEDEE1B8CBB56F`,
u `43A9CD8E7B0FA0C0`. The first two are also exactly the Met Office's published
values for this test; their wind checksum agrees to nine digits.

Semi-implicit, 3 steps: rho `40A3EC6A14AC65B7`, theta `41BEDEE1880FB537`,
u `4316C180C0B73001`. The Met Office's stored values differ from these in the last
digit for rho and theta and agree to nine digits for wind (their two platforms
differ from each other by as much). The Met Office test's linear solvers stop
after one iteration; the tightened run makes block GCR restart up to six times.

`dcmip200`, 864 steps on 6 processes: rho `40E8EBCD2FEB4055`, theta
`4204E5A9894FB9A8`, u `43F4FE3DAD53DE26`. The Met Office's known-good values are rho
`40E8EBCD2FEB4065`, theta `4204E5A9894FB99D`, u `43F4FE3DAD48953A`: about 15 digits
for rho and theta and 11 for wind, as close as their two platforms are to each other.

`JOURNAL.md` records how this was reached, including what went wrong.

### On the GPU (CUDA)

Since 2026-12-16 the port also builds with Kokkos's CUDA backend (CUDA 13.1, Ampere,
`--fmad=false`) and runs on one NVIDIA RTX 3070 (8 GB), with the same results as the
CPU and the Fortran, bit for bit:

- every unit test, and every one-rank regression and captured-kernel test that fits in
  about 4 GB, including the `lfric_atm` single-column and C12 global cases;
- every 6-rank `lfric_atm` case (20 of them), and the limited-area, biperiodic and
  planar multi-rank cases that fit on the card.

How results stay identical on the GPU:

- **Maths library.** CUDA's `exp`, `log`, `pow`, `sin`, `cos` and the like differ from
  glibc's in the last bits for between 0.03 % and 46 % of arguments (measured on a
  million random arguments each); `sqrt` and division agree exactly. So the 74 kernels
  that reach one of those functions declare `host_libm` and run on the host. Writing
  glibc's algorithms for the device would move them to the GPU; it is not started.
- **Memory.** Fields live in CUDA managed memory, so the translated physics, I/O and
  halo exchange read them on the host. Before each loop the port prefetches its fields
  to where the loop runs.
- **Order.** Sums in the Fortran's order (`--reference-order`) and loops where two cells
  write the same value run in cell order on the host, as on the CPU.

Not run on the GPU: three 10-rank planar tests and the 300-level planar cases, which
need more memory or more levels than the 8 GB card allows; the two 8-rank limited-area
cases need a build with `-DLFRIC_MAX_COLUMN_LAYERS=80` (the CUDA default is 128).

Timings on this one card are given for orientation only; they are not a performance
result (the cases are C12, small enough that launch and synchronisation costs
dominate, and the CPU comparisons were made on a shared, loaded machine). One process:
C12 aquaplanet 29 s, `glob-gal10` 47 s. Six processes need NVIDIA MPS
(`port/tests/gpu_mps_run.sh`) to share the card efficiently: with it the aquaplanet
takes 31 s instead of 82 s, and the 20 six-rank cases 409 s instead of 967 s.

There is no CUDA preset in `CMakePresets.json` yet; `JOURNAL.md` (2026-12-16) gives the
configure line used for `port/build/cuda`.

## What is not established

- **The Met Office's published checksums are not reproduced.** For `simple_diffusion`
  their known-good value with GNU is `41EA6211F0487165`; this machine's Fortran build gives
  `41EA61FC1683B987`, about 1.3e-5 different in relative terms. Regenerating the mesh with
  LFRic's own generator and rebuilding with their `full-debug` profile both gave the same
  value as before, so neither explains it. For `gravity_wave` `default-C24` this
  machine agrees with theirs to about nine digits, and for the multigrid test to about
  three (their own two platforms agree with each other no better). Their compiler is
  gfortran 12.2, this one is 15.2. The port matches the Fortran *as built here*.
- **Threaded `gravity_wave` is not verified.** It differs from the serial order at
  about 1e-7, which is expected, but it was not compared with a threaded Fortran run.
- **Only one GPU.** The CUDA results (above) come from one consumer card, an RTX 3070.
  No other GPU, and no AMD or Intel GPU backend, has been tried.
- **No scaling result.** Everything ran on one 16-core machine; the 24-process run was
  oversubscribed. The MPI set-up code is simple and would not scale to large meshes.
- **No performance result.** The test problems are tens of thousands of values, too
  small to measure anything useful, and the Fortran reference is a debug build.
- **Threaded results on the shipped example differ from the Fortran.** One kernel's
  answer depends on loop order when the geometry is inconsistent, which it is there.
  Every well-formed configuration gave identical results threaded and unthreaded.
- **"Bit for bit" is relative to this machine.** gfortran's matrix product gives
  different last bits depending on the CPU, and the port reproduces what it does on
  this one (an AMD Ryzen) by a measured rule, not from the library's source.
- **`gungho_model` is partly ported.** One configuration family (dry gravity-wave
  test, method-of-lines transport, Runge-Kutta or semi-implicit stepping).
  Analytic orography is ported for the DCMIP 2.0.0 mountain in native coordinates
  only. Physics schemes other than `evap_condense`, Smagorinsky mixing, the idealised theta and wind forcings and the single-column forcings and relaxation, orography from files, the remaining FFSL options and other options stop
  with a message. Moisture is ported for the dynamics (`traditional`) and for the
  generic physics path with only the `evap_condense` cloud scheme. FFSL transport is ported for the options the
  Met Office's `dcmip200` test uses (other splittings, substepping and remapped panel
  edges are not). The Watkins adjustment never triggers in that test; its branches
  are checked only by LFRic's own unit-test columns. File output is ported for the dry
  core's diagnostics through XIOS (`port/src/io`); LFRic's nodal `.m` files, the
  initial-state file, checkpoints and reading through XIOS are not.
- **Only part of `gravity_wave`'s options.** Lowest-order elements, buoyancy in Wtheta,
  no initial wind, global meshes, GCR outer solver; the app stops with a message
  otherwise. The multigrid levels' partitions are assumed to nest.

## Findings about LFRic

Fifteen things turned up that are properties of LFRic or its toolchain, not of the
port. Details and evidence are in `JOURNAL.md`, Stages 3 to 5.

1. **The shipped example runs with an accidental mesh stretch.** Its mesh file lacks an
   attribute, LFRic's missing-data marker slips past the check meant to catch it, and
   in native coordinates the geometry is computed as if the mesh were stretched by a
   factor of 4.33. The run overflows to infinity at step 220 of 300 and ends with a NaN
   checksum. With a regenerated mesh the same configuration is stable.
2. **gfortran's `MATMUL` depends on the CPU.** Its runtime library fuses multiply and
   add on processors that support it, so the Fortran's last bits vary between machines.
3. **The face-area kernel depends on cell order** when neighbouring cells disagree
   about a shared face.
4. **The Met Office's `gravity_wave` checksums are reproduced to about nine digits**,
   not exactly, from a different machine and compiler version.
5. **The solvers run in single precision by default** (`R_SOLVER_PRECISION ?= 32`)
   inside a double-precision model.
6. **`MATMUL`'s summation order depends on precision, length and call form.** On this
   CPU `MATMUL(TRANSPOSE(a), x)` adds six terms in order in single precision and in
   two interleaved lanes in double. A consequence seen here: two codes can agree on
   every output for 22 time steps while disagreeing in the last bit of intermediate
   values, then diverge.
7. **An argument is passed without being set** in the vertical preconditioner (a
   logical that selects the cubed-sphere panel). No effect on results was measurable.
8. **The shipped `gravity_wave` example leaves the perturbation's longitude unset**, so
   LFRic uses its missing-data marker, -1073741824 degrees. The run works, with the
   perturbation at 296 degrees east instead of 120.

9. **The "ssp4" Runge-Kutta scheme does not combine its stages.** The loop that
   should add each earlier stage's tendency adds the current one each time, so the
   stored earlier tendencies are never used. Read from the source and reproduced by
   the port; whether it is intended is for the Met Office to say.
10. **`MATMUL` of two matrices uses four summation rules** depending on where the
    element sits in the result (gfortran library, this CPU).
11. **Three differently-factored formulas for the same cubed-sphere Jacobian**, which
    agree only to the last bit or two.
12. **A value on a partition edge has two copies that disagree.** Both processes
    holding it compute it, adding the two cells' contributions in opposite orders,
    and neither copy is reconciled with the other. Harmless, but one reason the
    results depend on the process count.
13. **The analytic-orography code adds the planet's radius twice.** It passes
    "height + planet radius" to a routine that takes a height and adds the radius
    itself. Only the longitude and latitude are used, so there is no visible effect;
    a port has to copy it to get the same last bits.
14. **On the sphere the `constant_uv` wind ignores `v0`.** The wind kernel passes
    `(u0, sbr_angle_lat, sbr_angle_lon)` to every profile on the sphere, so the
    northward wind comes from `sbr_angle_lat`, a solid-body-rotation angle.
    The Met Office test sets all of them to zero, so it has no effect there.
15. **The projected equation of state uses a lower-order quadrature on every
    multigrid level but the finest.** `compute_si_operators_common` replaces its
    quadrature with a lower-order one inside the level loop and never restores it.
    gfortran's `y**2.0` calling `pow` (not `y*y`) also mattered twice in the moist
    runs (JOURNAL 2026-11-28).
16. **The Earth-like and hot-Jupiter forcings read the stratosphere one level too
    high.** They add `minloc`'s one-based index to the column's first dof as if it
    were zero-based, so `exner_strat` is the level above the one nearest
    `Z_STRAT` (JOURNAL 2026-11-29).
17. **Above lowest order, Exner pressure on Wtheta is scaled by the multiplicity
    instead of averaged.** `compute_si_operators_common` passes the nodal
    multiplicity where `sample_field_kernel` expects its reciprocal, so a level
    shared by two layers gets twice the sum of the two cells' values. It feeds the
    analytic-elimination operators `q22` and `q2t` (JOURNAL 2026-12-01).
18. **Above lowest order the transport's Lipschitz diagnostic reads uninitialised
    memory.** It applies the lowest-order finite-volume divergence to order-1
    fields, which writes one of each cell's eight W3 dofs; the minimum and maximum
    it logs then come from the other seven, which hold whatever was there before
    (in the runs here, dt times the density). Diagnostic only, but the logged
    numbers cannot be reproduced; the comparisons leave those lines out.
19. **The geostrophic forcing discards any wind increment computed before it.** It
    hands `du_forcing` to `set_wind`, which zeroes its output, so `wind_forcing` or
    `wind_relaxation` combined with `geostrophic_forcing` would be lost. No shipped
    configuration combines them (JOURNAL 2026-12-02).
20. **BiCGStab ignores its tolerance unless `monitor_convergence` is on.** The
    convergence test is inside the monitoring branch, so an unmonitored solve
    always runs `max_iter` iterations; once the residual is exactly zero the next
    one divides 0 by 0. `straka_200m-alt1` (Helmholtz BiCGStab, unmonitored, 400
    iterations) gives NaN from the first step with LFRic's default 32-bit solver
    here; it converges in about 49 iterations when monitored (JOURNAL 2026-12-02).
21. **`bl_exp_kernel` reads past the end of a one-element array.** It sets
    `bl_diag%l_weight1d = .true.`, but `alloc_bl_expl`, called next, resets the
    flag from the STASH switches (false in lfric_atm) and allocates
    `weight1d(1,1)`. The kernel then copies `BL_diag%weight1d(i,2)` into the
    `bl_weight_1dbl` diagnostic for every column, outside the array. lfric_atm is
    built without bounds checking (`-fcheck=all,no-bounds`), so the read goes
    unnoticed and returns whatever follows on the heap (1.0 in BOMEX here). Only
    the diagnostic is affected (`bl_extra_diags`); the port writes 1.0, the value
    with Smagorinsky blending off (JOURNAL 2026-12-03 night).
22. **With radiation off, `rad_tile_alg` sizes a field from an unset band count.**
    `n_lw_band` (`socrates_init_mod`, no initial value) is set only when SOCRATES
    is initialised, but `rad_tile_alg` runs anyway and builds a space with
    `n_lw_band * n_surf_tile` values per cell. In the debug build the unset value
    is the 31173 fill, so every step allocates 1.37 million values per cell for
    `tile_lw_albedo` in BOMEX; otherwise it depends on what the compiler leaves
    there. Harmless to the results (JOURNAL 2026-12-04).
23. **JULES's ocean-albedo table has a typo that changes results.** In
    `Jin11_osa_mod`, the 62-wavelength table `wl_bw` behind the water
    backscattering coefficient ends `... 780.0, 790.0, 00.0, 5000.0`: `800.0`
    lost its 8. The table is interpolated linearly, so for wavelengths between
    790 nm and 5000 nm (the near-infrared part of the solar spectrum) the
    interpolation runs over a non-monotonic table, and the sea-surface albedo
    with the Jin et al. (2011) scheme comes out wrong there. The port
    reproduces it (JOURNAL 2026-12-04).

Findings 1 and 8 are the same pattern: a missing input passes through as a large
number instead of being rejected.

These, with the defects found since in the physics, are collected for reporting to the Met Office in
`UPSTREAM_ISSUES.md`, sorted by effect and checked against the source.

## What was ported

| LFRic Fortran | Port |
|---|---|
| Namelist configuration (generated from Rose metadata) | Hand-written reader and typed `Config` for the namelists this app reads |
| UGRID mesh reading, global mesh | `GlobalMesh::read_ugrid` |
| Partitioning | Cubed sphere, automatic decomposition: 1, 2, 3 or a multiple of 6 processes; planar; pre-partitioned mesh files |
| Local mesh with halo and ghost cells, entity ownership | `LocalMesh` |
| 3D extruded mesh, connectivity | `Mesh` (uniform extrusion only) |
| Halo exchange (YAXT library) | `HaloRouting`, written on plain MPI |
| Global sum, min, max; per-process logs | `parallel.hpp`, `log.hpp` |
| Function spaces: dof counts, dofmap numbering | Ported in full |
| Basis functions, nodal points | W1, W2, W2V, W2H, W3, Wtheta, Wchi; element orders 0 and 1 |
| Stencil dofmaps | Depth-1 cross |
| Fields | `Field` over a `Kokkos::View` |
| Kernel metadata (`meta_args`, `meta_funcs`, `gh_shape`, `operates_on`) | `kernel_metadata.hpp`: kernels are functors that declare it as constexpr data |
| PSyclone-generated loop layer and built-ins | `invoke.hpp`: `psy::invoke(kernel, args...)` derives loop bounds, colouring, halo exchanges, dirty/clean marks, dofmaps, stencils and evaluator basis functions from the metadata, by PSyclone 3.3's rules; built-ins are DOF kernels (`builtins.hpp`). Covers fields (multidata ones too), operators, XYoZ/face/edge quadrature, evaluators, mesh and reference-element properties, inter-grid kernels and kernels that loop over halo cells. Most of the dynamics now goes through it (about 200 invokes); what still uses hand-written loops, and why, is listed in `PSY_REMAINING.md` (columnwise operators, broken W2, the FFSL departure-distance and panel-edge kernels, set-up done on the host) |
| Coordinate fields, panel ids | Cartesian and native coordinates; Schmidt-stretched meshes |
| Coordinate transforms and Jacobians | `science/coordinates.hpp` |
| Kernels: face area, Jacobian determinant, multiplicity, random fill, diffusion | Ported |
| Checksum, min/max logging | Ported, with Fortran-identical number formatting |
| gfortran's `RANDOM_NUMBER` | Reimplemented so the initial field is the same |
| Gaussian quadrature | `quadrature.hpp` |
| Cell-local operators (mass matrices, divergence, inverses, products) | `Operator`, `fem_kernels.hpp`, `operators.hpp` |
| Column-assembled operators and the tridiagonal solve | `ColumnwiseOperator`, `columnwise.hpp` |
| Solver-precision fields, operators and built-ins | Templates on the precision |
| Field vectors; BiCGStab, GCR, block GCR, Chebyshev and precondition-only solvers | `solver.hpp`, with the Fortran's log messages |
| Multigrid: mesh chain, cell maps, restriction, prolongation | `init_mesh_map`, `intergrid.hpp` |
| `gravity_wave` algorithms: mixed operator, Schur preconditioner, pressure operator, vertical and multigrid preconditioners, time step | `apps/gravity_wave` |
| `gungho_model` initial state, Runge-Kutta step, method-of-lines transport (any of its Runge-Kutta schemes) | `apps/gungho_model/gungho_model.cpp`, `transport.cpp` |
| `gungho_model` semi-implicit step: residuals, linearised operators, nine-point pressure operator, block GCR, Schur preconditioner | `apps/gungho_model/si_operators.cpp`, `semi_implicit.cpp` |
| lfric_atm physics kernels (UM boundary layer, JULES land, sea and sea ice, UM large-scale precipitation and cloud, PC2, Gregory-Rowntree convection, CoMorph, SOCRATES radiation, CASIM, gravity-wave drag) and the UM/JULES/SOCRATES routines and module state they use | `physics/kernels`, `physics/um`, `physics/jules`, `physics/comorph`; tested on captured Fortran calls (`physics/kcap`, `reference/kcap`) |
| lfric_atm physics algorithms (slow, fast and end-of-step cloud physics, the dynamics-to-physics mappings, tracer transport of the cloud fields, the XIOS axes) | `apps/gungho_model/atm_physics.cpp`, `atm_fields.cpp`, `tracer_transport.cpp` |
| `gungho_model` generic physics: slow and fast physics hooks, `evap_condense`, physics predictors, sampled physics fields, `zero_w2v_wind` | `apps/gungho_model/physics.cpp` |
| Horizontal Smagorinsky mixing (conservative, density-weighted) and its shear | `apps/gungho_model/smagorinsky.cpp` |
| Split transport with method-of-lines and semi-Lagrangian steps: directional method-of-lines steps, the Koren limiter, non-unity vertical FFSL (`reset_unity` precomputations), vertical cubic-Hermite semi-Lagrangian with the relaxed limiter, the cheap update | `apps/gungho_model/ffsl.cpp`, `transport.cpp` |
| Limited-area models on a periodic mesh (coordinate-based boundaries, analytic LBCs): masks and blending weights, LBC right-hand side and blending in the semi-implicit step, masked solver, Helmholtz operator and multigrid | `apps/gungho_model/lam.cpp` |
| Single-column physics: the step without wave dynamics, Galerkin-projected physics fields and `set_wind`, prescribed-profile and geostrophic forcings, relaxation, the thermodynamic profile start | `apps/gungho_model/column_physics.cpp` |

Not ported: rotated meshes in native coordinates, lon-lat coordinates,
limited-area models on non-periodic meshes (and LBCs from files), W1 basis functions, stencils beyond the depth-1
cross, custom panel decompositions, higher-order operators, the other Krylov solvers,
checkpointing, the clock and calendar. Mesh colouring is a simple greedy scheme, not a
port of LFRic's.

The port is about 292,000 lines of C++ plus 4,500 lines of tests (December 2026).
Most of it is the `lfric_atm` physics, about 240,000 lines, of which about 111,000
were translated from the Fortran by `f2c` (the `gen/` and `f2c/` directories under
`port/src/physics`). The `gungho_model` app is about 37,000 lines, of which the
semi-implicit step is 1,520. The `gravity_wave` app is 1,130 lines against 4,000
lines of Fortran algorithm and driver source (before PSyclone generates the loop
layer from it).

## Layout

- `port/` — the C++/Kokkos code, CMake project and tests.
- `reference/` — the Fortran side: sources, dependency builds, scripts, logs and runs.
  - `scripts/build_reference.sh` and `scripts/build_gravity_wave.sh` build the
    unmodified Fortran apps.
  - `run-kgo/` is the single-process reference run the tests compare against;
    `run-kgo-mpi<N>/` are the runs on N processes and `run-native-*/` those in native
    coordinates. `run/` is the shipped example. `gw-*/` are the `gravity_wave` runs.
  - `install/` holds the reference executables, and instrumented copies of
    `gravity_wave` used to find differences (see `JOURNAL.md`).
- `compare.py` — compares a port run with a Fortran run.
- `run-port/` — the port runs behind the table above.
- `JOURNAL.md` — achievements, problems and open questions, in order.
- `ATM_SUITE_ROADMAP.md` — the lfric_atm suite configurations still to cover, and what stops each.
- `PSY_REMAINING.md` — the hand-written loops still outside `psy::invoke`, and why.

## Build and test the port

Needs a C++20 compiler, CMake ≥ 3.25, Ninja, MPI and the NetCDF C library. Kokkos 5.3.0 and
Catch2 3.8.1 are downloaded and built if not installed.

File output needs XIOS: the `release` preset uses the parallel build in
`reference/src/xios-par` (`LFRIC_XIOS_DIR`), with the MPI builds of NetCDF and HDF5. If
that directory has no `lib/libxios.a`, the port is built without file output. A run
with `use_xios_io = .true.` needs LFRic's XML beside `configuration.nml` (`iodef.xml`,
the `file_def_*.xml` files and `metadata/`, as in `reference/gm-io-si`).

```bash
cd port && cmake --preset release && cmake --build --preset release && ctest --preset release
```

Three other presets exist: `debug` (unoptimised, bounds-checked; too slow for the
`gravity_wave` regressions), `checked` (optimised, bounds-checked; runs everything
in about 9 minutes) and `release-rsolver64` (a 64-bit solver, LFRic's `rsolver64`
builds; its `ctest` runs only the cases whose Fortran reference was made with the
64-bit Fortran, marked by a file `rsolver64` in the reference directory).

Run an app by hand from a directory holding `configuration.nml` and its mesh file:

```bash
OMP_NUM_THREADS=8 ../port/build/release/simple_diffusion configuration.nml
```

```bash
OMP_NUM_THREADS=1 mpirun -n 6 ../port/build/release/simple_diffusion configuration.nml
```

A multi-process run writes one log per process, `PET<rank>.simple_diffusion.Log`, as
the Fortran does.

`--reference-order` runs shared-write loops and sums in the Fortran's order on one thread.

Two environment variables help when hunting a difference from the Fortran:
`LFRIC_TRACE=1` logs a fingerprint of chosen fields, and `LFRIC_DUMP_GCR=first,last`
writes the outer solver's vectors for those iterations as raw files.

- **`lfric_atm` (the full model with physics) is ported for the cases that run without Met Office data.**
  Every physics kernel those cases call is ported and bit for bit on calls captured from the Fortran
  (`kcap_*`). The model runs them through the port's own time step:
  - **21 single-column cases** (`regression_atm_scm_*`, one process). Among them: BOMEX with the UM physics and
    with CoMorph, radiation (SOCRATES), JULES land, sea ice and snow, urban tiles, the large-scale-cloud
    convection (`llcs`) and the Met Office suite's gal10, coma9 and ral4 configurations.
  - **Global C12 cases, 24 steps** (`regression_atm_glob_*`): the aquaplanet and gal10 physics (land tiles,
    spectral and orographic drag, sloping-surface radiation), each with full physics and dynamics only, and both on
    6 processes. They write diagnostics through XIOS, with lfric_atm's multidata and zoom axes.
  - Options not ported throw; `ATM_PLAN.md` lists them. Among them: chemistry and aerosol, CASIM activation other
    than fixed, time-varying radiative gases, and some orographic-drag options.
  - Not runnable here: anything needing a start dump, ancillaries or climatologies, such as `ukca_land` and real
    global configurations.
  - **What is left**, configuration by configuration: `ATM_SUITE_ROADMAP.md` takes the Met Office rose-stem suite's
    102 lfric_atm tasks as the list to cover, records which inputs exist here and where the port stops on each
    (`reference/scripts/probe_port_case.sh`; the global tasks are run from an analytic start made by
    `make_analytic_atm_case.sh`), and sets the order of work.

## Fortran reference build

Built from source here: XIOS2 (from the IPSL GitLab mirror), YAXT 0.11.5.2, PSyclone 3.3.1
and rose_picker in `reference/venv`, with the system gfortran 15.2, OpenMPI 5 and serial
NetCDF. Two changes were made to the run configuration, none to the source:

- `using_server` set to false in `iodef.xml`, as no XIOS server process is started.
- `write_diag` is false, as in the Met Office test. XIOS built against serial NetCDF
  cannot write UGRID files, so diagnostic output fails if it is switched on.

Since 2026-11-27 a second XIOS (`reference/src/xios-par`) is built against the system's
MPI NetCDF and OpenMPI HDF5, and `reference/scripts/build_gungho_model_xios_par.sh`
links the model against it. That build writes UGRID diagnostics into one file from any
number of processes (`reference/gm-io-si`, `-mpi6`).

`lfric_atm` (2026-12-03): `reference/scripts/build_lfric_atm.sh`, after shumlib is
built into `reference/install/shumlib`; the external science repositories are cloned
over https at the commits in `lfric_apps/dependencies.yaml`. Run directories live in
`reference/atm` (`make_atm_case.sh`, `run_atm.sh`); a gcov build
(`build_lfric_atm_coverage.sh`, `atm_coverage.py`) shows what a case executes.
See `ATM_PLAN.md`.

On a fresh Ubuntu 24.04 machine (such as a cloud session) `reference/scripts/setup_cloud.sh` installs and builds
what the port's tests need. `build_lfric_atm_cloud.sh` and `build_gungho_model_cloud.sh` build the Fortran
there. Built so on an Intel Xeon, the Fortran gives the committed glob-gal10, glob-aqua and glob-aqua-mpi6 results
bit for bit. 12 tests depend on the machine:
- 3 single-column tests through glibc's `erf`, which is not correctly rounded;
- 5 `gm_moist_metoffice` tests and 4 single-column tests through gfortran's CPU-specific `MATMUL` and libm.

They differ in the last bits off the reference machine (`JOURNAL.md`, the cloud entries). On the reference machine
(AMD Ryzen 7 5700X3D) all 12 pass.

## Why bit-for-bit worked

- Both compilers call the same maths library for `sin`, `cos`, `tan` and the inverse
  functions.
- The port keeps the Fortran's order of arithmetic and of random-number draws.
- Compiled code on both sides rounds each multiply and add separately (the port passes
  `-ffp-contract=off`). The exception is Fortran `MATMUL`, which gfortran's runtime
  library fuses, and in one case reorders, on this CPU; the port does the same sums the
  same way.
- The port follows LFRic's precision exactly: which values are 32-bit, where each is
  rounded, and that sums of 32-bit products are accumulated in 64 bits.
- The port follows the generated loop layer's halo rules exactly: how far each loop
  runs, and which fields it leaves stale.
- Across processes, both codes use the same MPI library and the same reduction call.

None of this holds for every compiler, CPU, MPI library or GPU. There a tolerance will
be needed.

## Tests

`ctest --preset release` runs 289 tests in a few minutes: 33 unit tests, the
halo-exchange tests under 1, 2 and 6 processes, the atmosphere/physics kernel tests
(`kcap_*` — every ported lfric_atm kernel checked bit for bit against captured
Fortran calls: `lw`, `sw`, `lw_mts`, `sw_mts`, `conv_ll`, `process_urban`,
`casim_ice_act`, `casim_activate`, `lsp_precfrac_checks`, `methox`,
`profile_interp`, `bl_exp`, …), and the dynamics regressions that require output
identical to the Fortran (10 for `simple_diffusion`, 15 for `gravity_wave`,
129 for `gungho_model`; three of these also compare the diagnostics file with
`compare_nc.sh`). The full 864-step `dcmip200` run (about 4 minutes) is not in
the suite; `reference/gm-dcmip200-c24-864-mpi6` holds its Fortran output. `ctest --preset release-rsolver64` runs the
7 regression tests whose references were made with the 64-bit-solver Fortran
(`straka_200m`, `straka_200m-alt1` and its two stages), with the unit tests.
