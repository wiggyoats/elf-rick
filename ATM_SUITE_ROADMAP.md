# lfric_atm rose-stem suite: porting roadmap

Goal: the whole of lfric_atm in C++, taking the Met Office rose-stem suite
(`reference/src/lfric_apps/rose-stem`, task list `site/common/lfric_atm/tasks_lfric_atm.cylc`) as the
list of configurations to cover. The suite has 102 lfric_atm tasks; many are the same science at other
resolutions, thread counts or node counts, so they come down to about 45 distinct configurations.

Each configuration needs, in order: (1) inputs that exist locally, (2) a Fortran reference run on this
machine (the suite's own KGO checksums come from Met Office compilers and machines, so they cannot be
matched bit-for-bit), (3) the port running it to the end, and (4) the port matching the reference.

Survey of 2026-12-10: each configuration generated with `make_rose_stem_atm_case.py <task> <dir> 1`
and run for one time step with `reference/scripts/probe_port_case.sh`. The global ones that start from
Met Office data were first switched to the analytic start of `make_glob_cases.sh` (as glob-gal10 is),
with the `no_aerosol` opt; that shows what the port refuses beyond the data. "Ran" means one step ran,
not that it matches anything yet.

## Inputs: what is and is not available here

- Available: the rose-stem apps and opts, the mesh generators (any `BiP*`/`C*` mesh can be made),
  SOCRATES `ga9` spectra, XIOS metadata.
- Not available (Met Office `$BIG_DATA_DIR`): start dumps, ancillaries (orography, land, soil,
  vegetation, ozone, SST/sea ice, aerosol climatologies, UKCA emissions and oxidants, CMIP6 volcanic),
  the radiation-aerosol tables (`um_aux/UKCA/radaer/ga7_1`, `um_aux/spectral/ga7_1`), LBC files from
  um2lfric, DA checkpoint dumps.
- Not in the checkout but possibly obtainable: the `socrates-spectral` repository (exoplanet spectra
  `gj1214b`, `hd209458b`, `thai`).

So only the configurations with an analytic start and no ancillaries can be run exactly as the suite
runs them. The rest can be run with an analytic start and no ancillaries, which exercises their
dynamics and physics options but not the data paths.

## Tier A: runnable as the suite runs them (no Met Office data)

| Configuration | Reference here | Port (one step) |
|---|---|---|
| SCM gal10 bomex, cbl_dry, comp_tran_ref, dice2, gabls4, sahara, seaice, snow, toga; coma9 bomex/toga; comorph_dev bomex/toga; llcs; rad_gas; ral4 constrain/moruses/urban2t | yes (tests) | passes, bit-for-bit |
| scm_gal10_cbl | no | ran |
| scm_gal10_constrain | no | ran |
| scm_ral4_comp_tran_ref | no | ran |
| scm_ral4_dice2 | no | ran |
| scm_ukca_land, scm_ukca_sea | no (needs radaer tables) | `aerosol='um'` (UKCA/GLOMAP) not ported |
| scm_hd209458b | no | `chemistry='um'` not ported |
| rce-BiP64x64 (radiative-convective equilibrium) | no | Smagorinsky Leonard term not ported |
| comp_tran_ref_3d_l120-BiP64x64 | no | extrusion `um_L120_99t_21s_40km` not ported |
| camembert_case3_gj1214b-C12 | no (needs socrates-spectral) | stops on the missing spectral file |
| hd209458b-C24 | no (needs socrates-spectral) | `chemistry='um'` not ported |
| thai_ben1-C48_MG | no (needs socrates-spectral) | extrusion `um_L38_29t_9s_40km` not ported |

## Tier B: global, from Met Office data (run here with an analytic start)

| Configuration | Port (one step, analytic start) |
|---|---|
| aquaplanet-C12 | ran (already a test as glob-aqua) |
| nwp_gal10 (C12, C48, C224, short, debug, 1T/2T/4T, 3n, oper, mol, regrav, pert, coarse_aero, ragged, ls_and_jedi, vernier) | extrusion `um_L70_50t_20s_80km` not ported (glob-gal10 uses the 40 km L70 grid to avoid it) |
| nwp_coma9, nwp_comorph_dev, nwp_comorph_tb | the same extrusion |
| nwp_casim | `casim_activation` other than fixed |
| nwp_gal10-tr_bdf2 | this combination of TR-BDF2 options |
| nwp_gal10-chebyshev, clim_gal10-chebyshev | mixed solver `chebyshev` |
| nwp_gal10_nudging (newtonian, spectral, coarse) | `theta_forcing='nudging'` |
| nwp_gc6-C48_MG | **crash**: `double free or corruption` after the prognostics are initialised (a port bug; also the `coupled` opt, which needs an ocean) |
| clim_gal10 (C12, C48, 1T/2T/4T, short), clim_gal10_chem (and tr_bdf2), clim_gc6, clim_casim_ukca | `chemistry='um'` (UKCA) not ported |
| nwp_gal10_da, nwp_gal10_eda, nwp_gal10_eda_jada | need DA checkpoint dumps and JEDI; not probed |

## Tier C: limited-area (RAL), from Met Office data and LBC files

ral4 (seuk, uk, ukv, melbourne, uk_672; 2T, ens, mixmol, tr_bdf2, ls_and_jedi), ral_dev, 3dte: spherical
rotated LAM meshes with stretching, start dumps, orography from the dump, and LBCs from um2lfric files.
The port refuses spherical LAMs, stretched meshes and file LBCs. Without the LBC files these can only be
approximated (analytic LBCs on a generated regional mesh). Not probed.

## Order of work

1. **Fix the gc6 crash** (memory corruption is a bug whatever the configuration).
2. **Extrusions**: `um_L70_50t_20s_80km` (unblocks about 25 global tasks and the coma9/comorph globals),
   `um_L38_29t_9s_40km`, `um_L120_99t_21s_40km`. Small, and each unblocks the next refusal.
3. **Tier A SCM cases without references**: make the Fortran references for cbl, constrain,
   ral4_comp_tran_ref, ral4_dice2 and add them as tests.
4. **Global configurations with an analytic start**, each as a glob-* test with a Fortran reference:
   gal10 at 80 km, coma9, comorph_dev, comorph_tb, mol, regrav, pert, then casim (activation),
   tr_bdf2, chebyshev, nudging.
5. **Large schemes**: UKCA chemistry and GLOMAP aerosol (`chemistry='um'`, `aerosol='um'`), which
   unblock the clim_* set, the UKCA SCMs and the exoplanet chemistry; the Smagorinsky Leonard term (rce).
6. **Exoplanets**, if socrates-spectral can be obtained.
7. **Limited-area**: spherical rotated LAM, stretched meshes, LBCs from file.
8. **Data paths** (start dumps, ancillaries, updating ancillaries, DA): ported code can be checked
   only against the Fortran reading the same files, so these need the Met Office data or files made
   with the same formats.

Each step ends with the configuration's next refusal recorded here.
