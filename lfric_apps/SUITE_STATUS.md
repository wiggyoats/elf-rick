# What still stops each suite task in the port

The 101 `lfric_atm` tasks of the rose-stem suite (the 102nd, `canned`, is not a model run), evaluated on 2026-12-22 by `tools/suite_status.py`: the port's own refusal
rules over each task's configuration, without building or running anything. **Everything ported since 2026-12-22 is NOT BUILT, NOT TESTED.** "Nothing found" in a
column means that no rule stops the task, not that the task runs or matches the Fortran.

- 101 tasks. 526 statements of the model code can stop a run (diagnostics 1, input 67, internal 107, option 35, rule 289, run 20, size 7)
- options stop 2, diagnostics 45, missing data 75; nothing found for 26
- neither options nor missing data stop 26 (they could run here, with write_diag off where a diagnostic is refused)
  - **All 26 are flat-domain tasks.** 24 are single columns, which already match the Fortran at full length with the diagnostics off. The other two, `rce-BiP64x64` and
    `comp_tran_ref_3d_l120-BiP64x64`, match for 2 steps only, where the suite runs 120 and 1440.
  - **None of the 74 global and regional tasks is among them.** Each needs Met Office data, and two of them an ocean model as well.
  - They are also the 26 with nothing found, and depend on the output code for planar meshes, which has never been built.
- 29 tasks ask for convection diagnostics that the port makes only with LFRIC_UNVERIFIED=1 (until they have been compared)
- not covered: the stop statements of the physics kernels (jules 139, casim 79, socrates 261, ukca 1095, lfric_apps/interfaces 197, lfric_apps/science 725)
- compared: 210 reference cases with results

In short:

- **Options:** only the two coupled tasks are stopped, `nwp_gc6-C48_MG` and `clim_gc6-C48_MG`. They run beside NEMO, SI3 and a river model through OASIS, which the port has none of.
  `sea_ice_source='start_dump'` is part of that: without the coupling the Fortran itself stops on it. The other eight that the first run of this script found were ported the same day:
  a deep atmosphere with `regrav_interp`, `ancil_option='start_dump'`, `auto_nonuniform`, orography on a chain of partitioned meshes, and the checkpoints of
  `3dte-seuk_MG`, `ral4_ens-seuk_MG`, `hd209458b-C24` and `camembert_case3_gj1214b-C12`. Two more stops hit every task with diagnostics on and were in no list: output on planar meshes (all 27 planar tasks), and a
  file in `diag_active_files` that the XML does not define (all 81 that write diagnostics).
- **Diagnostics:** 45 tasks still ask for something the port refuses: 15 for the mean sea level pressure alone (all 13 regional
  tasks and `nwp_gal10_ls_and_jedi`), the other 30 for it and pressure levels (two of them for UKCA's own too, one for the aviation ones and potential vorticity).
  With `write_diag=.false.` that does not matter: it is output only. The letter U marks 29 tasks whose files also ask for convection diagnostics that the port makes only with
  `LFRIC_UNVERIFIED=1`, since none has been compared with the Fortran.
- **Data:** three quarters need Met Office files we do not have: start dumps, ancillaries, boundary, nudging and increment files, or the exoplanets' spectral files. For most of these there are
  stand-ins, and cases on them.

## How far this can be trusted

What makes it evidence:

- Every statement in the model code (`applications/gungho_model`, the configuration reader and the XIOS layer) that can stop a run is listed by the script itself and has to be classified in its table
  `SITES`; it fails on one it does not know. Where the table takes the rest of a file's statements together, they are listed one by one in `tools/suite_status_sites.txt`, and one that is
  not listed is an error too (until 2026-12-22 it was not: 26 of the 33 files took any new statement in silence). So a new refusal cannot be missed, though a rule can still be copied wrongly.
- `--check` evaluates the same rules for the 350 reference cases that have Fortran results, which are the port's tests: none may be refused, and none is.
- The diagnostics come from the table the port itself reads.

What it does not see:

- **The physics kernels' own stops.** They were converted from the Fortran with a stop in the branches that no case had run: about 2500 statements with the Fortran's own error exits, most in UKCA. The last column is the indirect check: the options of each task whose value no
  reference case with results has used while the scheme was on. An option that is not listed has been run with that value, so a branch it chooses alone has been run too. **Combinations** are not checked, nor branches that depend on
  the state of the atmosphere (a longer run, another season or a finer grid can reach new ones).
- **Stops that depend on the run** (20 statements): above all transport substepping and unsafe reference fields, which a high Courant number needs. The high-resolution tasks are the likeliest to meet them.
- **Whether a diagnostic that is ported is empty in a configuration**: the port then stops, and says so.
- **The checks of the input files** (67 statements), the partition for the suite's number of ranks, memory, and speed.
- **Results.** No task has been run as the suite has it. The reference cases that come from a task differ from it in the start, the ancillaries, the output or the length (ATM_SUITE_ROADMAP.md).

## Repeat it

    for t in $(grep -oP 'conf_name == "\K[^"]+' <lfric_apps>/rose-stem/site/common/lfric_atm/tasks_lfric_atm.cylc | grep -v canned); do
      python3 reference/scripts/make_rose_stem_atm_case.py $t <configurations>/$t > <configurations>/$t.out
    done
    python3 tools/suite_status.py <configurations> <lfric_apps> --cases reference/atm [--markdown | --task NAME]
    python3 tools/suite_status.py <configurations> <lfric_apps> --cases "$(ls -d reference/atm reference/gm-* | paste -sd,)" --check

(`--check` takes the `lfric_atm` and `gungho_model` cases only: the gravity wave and diffusion cases, `gw-*` and `run*`, are other programs, and the rules wrongly refuse all 48 of them. `<lfric_apps>`: the Met Office tree. The table below is `--markdown`. The checkpoint rules are applied to the tasks that the suite runs in pieces, `crun`.)

## The tasks

| task | option not ported | diagnostics not written | Met Office data missing | option values not compared yet |
|---|---|---|---|---|
| 3dte-seuk_MG | - | 1 (D1) | start dump astart_lfric; ancillaries; boundary file | activation_scheme=off, glomap_mode=climatology, n_radaer_step=4, output_lbcs=.true., orog_init_option=start_dump |
| aquaplanet-C12 | - | - | start dump aquaplanet_N48L38_C12L38 | ancil_option=start_dump |
| camembert_case3_gj1214b-C12 | - | - | spectral files (socrates-spectral/gj1214b); ancillaries | profile_size=74, ancil_option=idealised, co2_rad_opt=ancil, internal_flux_method=uniform, surf_temp_forcing=int_flux |
| clim_casim_ukca-C12 | - | 21 (D2) U | start dump basic-gal_N96L70_C12L70; ancillaries | reset_hours=24 |
| clim_gal10-C12 | - | 21 (D2) U | start dump basic-gal_N96L70_C12L70; ancillaries | reset_hours=24 |
| clim_gal10-C48_MG | - | 21 (D2) U | start dump basic-gal_N96L70_C48L70; ancillaries | reset_hours=24 |
| clim_gal10-chebyshev-C48_MG | - | 21 (D2) U | start dump basic-gal_N96L70_C48L70; ancillaries | reset_hours=24 |
| clim_gal10_1T-C12 | - | - | start dump basic-gal_N96L70_C12L70; ancillaries | reset_hours=24, gw_segment=32, ls_ppn_segment=32, ussp_segment=4 |
| clim_gal10_1T-C48_MG | - | - | start dump basic-gal_N96L70_C48L70; ancillaries | reset_hours=24, gw_segment=32, ls_ppn_segment=32, ussp_segment=4 |
| clim_gal10_2T-C12 | - | - | start dump basic-gal_N96L70_C12L70; ancillaries | reset_hours=24, gw_segment=32, ls_ppn_segment=32, ussp_segment=4 |
| clim_gal10_2T-C48_MG | - | - | start dump basic-gal_N96L70_C48L70; ancillaries | reset_hours=24, gw_segment=32, ls_ppn_segment=32, ussp_segment=4 |
| clim_gal10_4T-C48_MG | - | - | start dump basic-gal_N96L70_C48L70; ancillaries | reset_hours=24, gw_segment=32, ls_ppn_segment=32, ussp_segment=4 |
| clim_gal10_chem-C12 | - | 26 (D3) U | start dump basic-gal_chem_N96L70_C12L70; ancillaries | reset_hours=24 |
| clim_gal10_chem-tr_bdf2-C12 | - | 26 (D3) U | start dump basic-gal_chem_N96L70_C12L70; ancillaries | reset_hours=24 |
| clim_gal10_chem_1T-C12 | - | - | start dump basic-gal_chem_N96L70_C12L70; ancillaries | reset_hours=24, gw_segment=32, ls_ppn_segment=32, ussp_segment=4 |
| clim_gal10_chem_2T-C12 | - | - | start dump basic-gal_chem_N96L70_C12L70; ancillaries | reset_hours=24, gw_segment=32, ls_ppn_segment=32, ussp_segment=4 |
| clim_gal10_short-C12 | - | - | start dump basic-gal_N96L70_C12L70; ancillaries | reset_hours=24 |
| clim_gc6-C48_MG | coupling to an ocean and sea ice model (sea_ice_source 'start_dump') | - | start dump cf652a.da19880101_00_UM2LFRIC; ancillaries; NEMO, SI3, the river model, their inputs and OASIS | reset_hours=24 |
| comp_tran_ref_3d_l120-BiP64x64-1500x1500_MG | - | - | - | - |
| hd209458b-C24 | - | - | spectral files (socrates-spectral/hd209458b) | - |
| nwp_casim-C12 | - | 9 (D4) U | ancillaries | - |
| nwp_coma9-C12 | - | 9 (D4) | ancillaries | - |
| nwp_comorph_dev-C12 | - | 9 (D4) | ancillaries | - |
| nwp_comorph_tb-C12 | - | 9 (D4) | ancillaries | - |
| nwp_gal10-C12 | - | 9 (D4) U | ancillaries | - |
| nwp_gal10-C224_MG | - | 9 (D4) U | start dump nwp-gal9_N320L70_C224L70; ancillaries | n_radstep=5 |
| nwp_gal10-C224_MG_op | - | 9 (D4) U | start dump nwp-gal9_N320L70_C224L70; ancillaries | prepartitioned=.true., n_radstep=5 |
| nwp_gal10-C48_MG | - | - | start dump nwp-gal9_N320L70_C48L70; ancillaries | - |
| nwp_gal10-chebyshev-C12 | - | 9 (D4) U | ancillaries | - |
| nwp_gal10-chebyshev-C224_MG | - | 9 (D4) U | start dump nwp-gal9_N320L70_C224L70; ancillaries | n_radstep=5 |
| nwp_gal10-pert-C12 | - | - | ancillaries | - |
| nwp_gal10-tr_bdf2-C12 | - | 9 (D4) U | ancillaries | - |
| nwp_gal10-tr_bdf2-C224_MG | - | 9 (D4) U | start dump nwp-gal9_N320L70_C224L70; ancillaries | - |
| nwp_gal10_1T-C12 | - | - | ancillaries | gw_segment=32, ls_ppn_segment=32, ussp_segment=4 |
| nwp_gal10_1T-C48_MG | - | - | start dump nwp-gal9_N320L70_C48L70; ancillaries | gw_segment=32, ls_ppn_segment=32, ussp_segment=4 |
| nwp_gal10_2T-C12 | - | - | ancillaries | gw_segment=32, ls_ppn_segment=32, ussp_segment=4 |
| nwp_gal10_2T-C48_MG | - | - | start dump nwp-gal9_N320L70_C48L70; ancillaries | gw_segment=32, ls_ppn_segment=32, ussp_segment=4 |
| nwp_gal10_3n_1T-C192_MG | - | - | start dump nwp-gal9_N320L70_C192L70; ancillaries | gw_segment=32, ls_ppn_segment=32, ussp_segment=4, n_radstep=5 |
| nwp_gal10_3n_2T-C192_MG | - | - | start dump nwp-gal9_N320L70_C192L70; ancillaries | gw_segment=32, ls_ppn_segment=32, ussp_segment=4, n_radstep=5 |
| nwp_gal10_3n_4T-C192_MG | - | - | start dump nwp-gal9_N320L70_C192L70; ancillaries | gw_segment=32, ls_ppn_segment=32, ussp_segment=4, n_radstep=5 |
| nwp_gal10_4T-C48_MG | - | - | start dump nwp-gal9_N320L70_C48L70; ancillaries | gw_segment=32, ls_ppn_segment=32, ussp_segment=4 |
| nwp_gal10_coarse_aero-C48_MG | - | 9 (D4) U | start dump nwp-gal9_N320L70_C48L70; ancillaries | coarse_aerosol_ancil=.true., coarse_ozone_ancil=.true., coarse_rad_aerosol=.true. |
| nwp_gal10_coarse_aero_threaded-C48_MG | - | 9 (D4) U | start dump nwp-gal9_N320L70_C48L70; ancillaries | glomap_mode=climatology, coarse_aerosol_ancil=.true., coarse_ozone_ancil=.true., coarse_rad_aerosol=.true., gw_segment=32, ls_ppn_segment=32, ussp_segment=4 |
| nwp_gal10_da-C12 | - | 9 (D4) U | checkpoint dump lfric_atm_nwp_gal10_restart-24-03-21-3Z; ancillaries; IAU increments | iau_ainc_multifile=.false., iau_outerloop=.false., iau_tendency_ainc=.false., start_time=23400, start_time=45000, start_time=23400, init_option=checkpoint_dump, sea_ice_source=surf, snow_source=surf, sst_source=surf |
| nwp_gal10_debug-C12 | - | - | ancillaries | - |
| nwp_gal10_debug-C224_MG | - | - | start dump nwp-gal9_N320L70_C224L70; ancillaries | n_radstep=5 |
| nwp_gal10_debug-C48_MG | - | - | start dump nwp-gal9_N320L70_C48L70; ancillaries | - |
| nwp_gal10_eda-C12 | - | 9 (D4) U | checkpoint dump lfric_atm_nwp_gal10_restart-24-03-21-3Z; ancillaries; IAU increments | iau_outerloop=.false., iau_tendency_ainc=.false., iau_window_length=21600, start_time=23400, start_time=45000, start_time=7200, start_time=18000, start_time=23400, init_option=checkpoint_dump, sea_ice_source=surf, snow_source=surf, sst_source=surf |
| nwp_gal10_eda_jada-C12 | - | 9 (D4) U | checkpoint dump lfric_atm_nwp_gal10_restart-24-03-21-3Z; ancillaries; IAU increments | iau_ainc_multifile=.false., iau_outerloop=.false., iau_tendency_ainc=.false., iau_use_addinf=.false., iau_use_bcorr=.false., iau_window_length=21600, init_option=checkpoint_dump, sea_ice_source=surf, snow_source=surf, sst_source=surf |
| nwp_gal10_ls_and_jedi-C12 | - | 1 (D1) U | ancillaries | - |
| nwp_gal10_ls_and_jedi-C224_MG | - | 1 (D1) U | start dump nwp-gal9_N320L70_C224L70; ancillaries | n_radstep=5 |
| nwp_gal10_mol-C12 | - | 9 (D4) U | ancillaries | - |
| nwp_gal10_nudging-newtonian-C48_MG | - | 9 (D4) U | start dump nwp-gal9_N320L70_C48L70; ancillaries; nudging file | - |
| nwp_gal10_nudging-newtonian-coarse-C48_MG | - | 9 (D4) U | start dump nwp-gal9_N320L70_C48L70; ancillaries; nudging file | - |
| nwp_gal10_nudging-spectral-C48_MG | - | 9 (D4) U | start dump nwp-gal9_N320L70_C48L70; ancillaries; nudging file | - |
| nwp_gal10_nudging-spectral-coarse-C48_MG | - | 9 (D4) U | start dump nwp-gal9_N320L70_C48L70; ancillaries; nudging file | - |
| nwp_gal10_oper-C224_MG | - | 16 (D5) U | start dump nwp-gal9_N320L70_C224L70; ancillaries | n_radstep=5 |
| nwp_gal10_ragged-C48_MG | - | - | start dump nwp-gal9_N320L70_C48L70; ancillaries | gw_segment=32, ls_ppn_segment=32, ussp_segment=4 |
| nwp_gal10_regrav-C12 | - | - | ancillaries | - |
| nwp_gal10_short-C12 | - | - | ancillaries | - |
| nwp_gal10_vernier-C12 | - | 9 (D4) U | ancillaries | - |
| nwp_gc6-C48_MG | coupling to an ocean and sea ice model (sea_ice_source 'start_dump') | 9 (D4) U | start dump cf652a.da19880101_00_UM2LFRIC; ancillaries; NEMO, SI3, the river model, their inputs and OASIS | glomap_mode=climatology |
| ral4-2T-seuk_MG | - | 1 (D1) | start dump astart_lfric; ancillaries; boundary file | activation_scheme=off, glomap_mode=climatology, n_radaer_step=4, output_lbcs=.true., orog_init_option=start_dump |
| ral4-melbourne_MG | - | 1 (D1) | start dump astart_lfric; ancillaries; boundary file | activation_scheme=off, glomap_mode=climatology, n_radaer_step=4, output_lbcs=.true., orog_init_option=start_dump |
| ral4-seuk_MG | - | 1 (D1) | start dump astart_lfric; ancillaries; boundary file | activation_scheme=off, glomap_mode=climatology, n_radaer_step=4, output_lbcs=.true., orog_init_option=start_dump |
| ral4-seuk_ls_and_jedi | - | 1 (D1) | start dump astart_lfric; ancillaries; boundary file | activation_scheme=off, glomap_mode=climatology, n_radaer_step=4, output_lbcs=.true., orog_init_option=start_dump |
| ral4-tr_bdf2-seuk_MG | - | 1 (D1) | start dump astart_lfric; ancillaries; boundary file | activation_scheme=off, glomap_mode=climatology, n_radaer_step=4, output_lbcs=.true., orog_init_option=start_dump |
| ral4-uk_672_MG | - | 1 (D1) | start dump astart_lfric; ancillaries; boundary file | activation_scheme=off, glomap_mode=climatology, n_radaer_step=4, output_lbcs=.true., orog_init_option=start_dump |
| ral4-uk_MG | - | 1 (D1) | start dump astart_lfric; ancillaries; boundary file | activation_scheme=off, glomap_mode=climatology, n_radaer_step=4, output_lbcs=.true., orog_init_option=start_dump |
| ral4-ukv_MG | - | 1 (D1) | start dump astart_lfric; ancillaries; boundary file | activation_scheme=off, glomap_mode=climatology, n_radaer_step=4, output_lbcs=.true., orog_init_option=start_dump |
| ral4_ens-seuk_MG | - | 1 (D1) | start dump astart_lfric; ancillaries; boundary file | activation_scheme=off, glomap_mode=climatology, n_radaer_step=4, output_lbcs=.true., orog_init_option=start_dump |
| ral4_mixmol-seuk_MG | - | 1 (D1) | start dump astart_lfric; ancillaries; boundary file | activation_scheme=off, glomap_mode=climatology, n_radaer_step=4, output_lbcs=.true., orog_init_option=start_dump |
| ral4_mixmol-uk_MG | - | 1 (D1) | start dump astart_lfric; ancillaries; boundary file | activation_scheme=off, glomap_mode=climatology, n_radaer_step=4, output_lbcs=.true., orog_init_option=start_dump |
| ral_dev-seuk_MG | - | 1 (D1) | start dump astart_lfric; ancillaries; boundary file | activation_scheme=off, glomap_mode=climatology, n_radaer_step=4, output_lbcs=.true., orog_init_option=start_dump |
| rce-BiP64x64-1500x1500_MG | - | - | - | - |
| scm_coma9_bomex-BiP2x2-50000x50000 | - | - | - | - |
| scm_coma9_toga-BiP2x2-50000x50000 | - | - | - | - |
| scm_comorph_dev_bomex-BiP2x2-50000x50000 | - | - | - | - |
| scm_comorph_dev_toga-BiP2x2-50000x50000 | - | - | - | - |
| scm_gal10_bomex-BiP2x2-50000x50000 | - | - | - | - |
| scm_gal10_cbl-BiP2x2-50000x50000 | - | - | - | - |
| scm_gal10_cbl_dry-BiP2x2-50000x50000 | - | - | - | - |
| scm_gal10_comp_tran_ref-BiP2x2-50000x50000 | - | - | - | - |
| scm_gal10_constrain-BiP2x2-50000x50000 | - | - | - | - |
| scm_gal10_dice2-BiP2x2-50000x50000 | - | - | - | - |
| scm_gal10_gabls4-BiP2x2-50000x50000 | - | - | - | - |
| scm_gal10_sahara-BiP2x2-50000x50000 | - | - | - | - |
| scm_gal10_seaice-BiP2x2-50000x50000 | - | - | - | - |
| scm_gal10_snow-BiP2x2-50000x50000 | - | - | - | - |
| scm_gal10_toga-BiP2x2-50000x50000 | - | - | - | - |
| scm_hd209458b-BiP2x2-50000x50000 | - | - | spectral files (socrates-spectral/hd209458b) | - |
| scm_llcs-BiP2x2-50000x50000 | - | - | - | - |
| scm_rad_gas-BiP2x2-50000x50000 | - | - | - | - |
| scm_ral4_comp_tran_ref-BiP2x2-50000x50000 | - | - | - | - |
| scm_ral4_constrain-BiP2x2-50000x50000 | - | - | - | - |
| scm_ral4_dice2-BiP2x2-50000x50000 | - | - | - | - |
| scm_ral4_moruses-BiP2x2-50000x50000 | - | - | - | - |
| scm_ral4_urban2t-BiP2x2-50000x50000 | - | - | - | - |
| scm_ukca_land-BiP2x2-50000x50000 | - | - | - | - |
| scm_ukca_sea-BiP2x2-50000x50000 | - | - | - | - |
| thai_ben1-C48_MG | - | - | spectral files (socrates-spectral/thai) | - |

### The sets of diagnostics

- **D1** (1): processed__pmsl
- **D2** (21): plev__geopot_clim, plev__heaviside, plev__omega_clim, plev__omom_clim, plev__omt_clim, plev__qv_clim, plev__rh_ice_clim, plev__temp_clim, plev__tt_clim, plev__u_clim, plev__uom_clim, plev__ut_clim, plev__uu_clim, plev__uv_clim, plev__v_clim, plev__vom_clim, plev__vt_clim, plev__vv_clim, plev__w_clim, plev__xi3, processed__pmsl
- **D3** (26): chemistry__o3_column_du, chemistry__photol_rate_jno2, chemistry__photol_rate_jo1d, chemistry__photol_rate_jo3p, chemistry__rxnflux_oh_ch4_trop, plev__geopot_clim, plev__heaviside, plev__omega_clim, plev__omom_clim, plev__omt_clim, plev__qv_clim, plev__rh_ice_clim, plev__temp_clim, plev__tt_clim, plev__u_clim, plev__uom_clim, plev__ut_clim, plev__uu_clim, plev__uv_clim, plev__v_clim, plev__vom_clim, plev__vt_clim, plev__vv_clim, plev__w_clim, plev__xi3, processed__pmsl
- **D4** (9): plev__geopot, plev__rh_ice, plev__rh_water, plev__temp, plev__u, plev__v, plev__w, plev__xi3, processed__pmsl
- **D5** (16): aviation__geopot_thickness_500, aviation__geopot_thickness_850, aviation__snow_probability, aviation__uv_wind_divergence, plev__geopot, plev__rh_ice, plev__rh_water, plev__temp, plev__thetaw, plev__u, plev__v, plev__w, plev__xi3, processed__pmsl, processed__pv_on_theta_levs, processed__theta_on_pv2
