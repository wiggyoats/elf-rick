#!/bin/bash
# Makes the global lfric_atm reference cases reference/atm/glob-<name> from rose-stem tasks, changed
# to need no Met Office data: analytic initial state (init_option 'analytic', ancil_option 'none',
# specified profiles, uniform surface from the ideal_surface namelist) in place of the start dump.
#   make_glob_cases.sh [aqua ...]     (default: all)
source "$(dirname "$0")/env.sh"
P="python3 -I $R/scripts/nml_patch.py"
mk() {  # name task steps
  local d=$R/atm/${CASE_PREFIX:-glob}-$1 mesh
  mkdir -p "$d"
  python3 -I "$R/scripts/make_rose_stem_atm_case.py" "$2" "$d" "$3" > "$d/case_info.txt"
  mesh=$(grep -o "file_prefix='[^']*'" "$d/configuration.nml" | head -1 | cut -d"'" -f2)
  [ -f "$R/mesh-${mesh#mesh_}/$mesh.nc" ] || bash "$R/scripts/make_rose_stem_mesh.sh" "${mesh#mesh_}" > /dev/null
  cp "$R/mesh-${mesh#mesh_}/$mesh.nc" "$d/"
  cp "$R/atm/scm-bomex/iodef.xml" "$d/"
  sed -i 's/^write_diag=.true.,/write_diag=.false.,/' "$d/configuration.nml"
  ln -sfn ../../src/socrates/data/spectra/ga9 "$d/spec"
  $P "$d/configuration.nml" \
    initialization.ancil_option="'none'" initialization.init_option="'analytic'" \
    idealised.test="'specified_profiles'" \
    initial_wind.profile="'constant_uv'" initial_wind.smp_init_wind=.false. initial_wind.u0=0.0 initial_wind.v0=0.0 \
    initial_temperature.profile_variable="'potential'" initial_temperature.profile_size=10 \
    initial_temperature.profile_heights=0.0,800.0,1200.0,3500.0,8200.0,12500.0,13500.0,20000.0,40000.0,90000.0 \
    initial_temperature.profile_data=300.0,300.0,302.0,309.0,321.0,342.0,352.0,445.0,880.0,2000.0 \
    initial_vapour.profile_variable="'mr'" initial_vapour.profile_size=7 \
    initial_vapour.profile_heights=0.0,680.0,1300.0,3500.0,5200.0,7000.0,12000.0 \
    initial_vapour.profile_data=17.0e-3,13.0e-3,8.5e-3,4.3e-3,1.5e-3,1.0e-4,1.0e-6
  echo "$1: $(head -1 $d/case_info.txt)"
}
gen_mesh_c12_mg_l2() {  # reference/mesh-C12_MG_l2: dynamics C12, multigrid_l1 C6, multigrid_l2 C3 and the maps dynamics:l1 and dynamics:l2 (the generator takes (n_meshes-1)! map entries: 2 for 3 meshes)
  [ -f "$R/mesh-C12_MG_l2/mesh_C12_MG_l2.nc" ] && return
  mkdir -p "$R/mesh-C12_MG_l2"
  cat > "$R/mesh-C12_MG_l2/mesh_generation.nml" <<'NML'
&mesh
coord_sys='ll',
geometry='spherical',
mesh_file_prefix='mesh_C12_MG_l2',
mesh_maps='dynamics:multigrid_l1','dynamics:multigrid_l2',
mesh_names='dynamics','multigrid_l1','multigrid_l2',
n_meshes=3,
partition_mesh=.false.,
rotate_mesh=.false.,
topology='periodic',
/
&cubedsphere_mesh
edge_cells=12,6,3,
equatorial_latitude=0.0,
smooth_passes=0,
/
NML
  (cd "$R/mesh-C12_MG_l2" && HWLOC_COMPONENTS=-gl "$R/src/lfric_core/mesh_tools/bin/cubedsphere_mesh_generator" mesh_generation.nml > gen.log 2>&1)
}
gen_mesh_mg2() {  # reference/mesh-<name>: two meshes, dynamics (C12) and multigrid_l2 (C<$2>), with the direct map dynamics:multigrid_l2 (name file prefix mesh_<name>)
  local n=$1 e=$2
  [ -f "$R/mesh-$n/mesh_$n.nc" ] && return
  mkdir -p "$R/mesh-$n"
  cat > "$R/mesh-$n/mesh_generation.nml" <<NML
&mesh
coord_sys='ll',
geometry='spherical',
mesh_file_prefix='mesh_$n',
mesh_maps='dynamics:multigrid_l2',
mesh_names='dynamics','multigrid_l2',
n_meshes=2,
partition_mesh=.false.,
rotate_mesh=.false.,
topology='periodic',
/
&cubedsphere_mesh
edge_cells=12,$e,
equatorial_latitude=0.0,
smooth_passes=0,
/
NML
  (cd "$R/mesh-$n" && HWLOC_COMPONENTS=-gl "$R/src/lfric_core/mesh_tools/bin/cubedsphere_mesh_generator" mesh_generation.nml > gen.log 2>&1)
}
link_ancils() {  # <base> <case>: the case's own ancil directory with links to the entries of glob-<base>'s, for files of its own beside them
  local d=$R/atm/glob-$2/ancil x
  [ -L "$d" ] && rm "$d"
  mkdir -p "$d"
  for x in "$R/atm/glob-$1/ancil"/*; do ln -sfn "../../glob-$1/ancil/$(basename "$x")" "$d/$(basename "$x")"; done
}
radaer_data() {  # RADAER's look-up tables (lut) and precalculated data (precalc): Met Office data in the main checkout's
                 # reference/data-incoming, linked and never copied
  ln -sfn ../../data-incoming/um_aux/um_aux/UKCA/radaer/ga7_1 "$R/atm/$1/lut"
  ln -sfn ../../data-incoming/um_aux/um_aux/spectral/ga7_1 "$R/atm/$1/precalc"
}
for t in ${@:-aqua}; do
  case $t in
    aqua) mk aqua aquaplanet-C12 24 ;;
    gal10)   # nwp_gal10-C12 with the 40 km L70 grid (as the SCM gal10 tasks) and no aerosol ancils; land/sea mix from the ideal_surface namelist
      ATM_EXTRA_OPTS=l70_40km,no_aerosol mk gal10 nwp_gal10-C12 24
      $P "$R/atm/glob-gal10/configuration.nml" \
        orography.orog_init_option="'none'" \
        ideal_surface.surf_tile_fracs=0.1,0.1,0.1,0.05,0.05,0.0,0.0,0.1,0.0,0.5,0.0 \
        ideal_surface.surf_tile_temps=290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,300.0,265.0 ;;
    gal10-dump|gal10-dump-ancil|gal10-dump-ancil-horizon|gal10-dump-ancil-lake|gal10-dump-ancil-upd|gal10-dump-strattrop|gal10-dump-ancil-clim|gal10-dump-ancil-murk|gal10-dump-ancil-murk-casim|gal10-dump-ancil-murk-upd)   # nwp_gal10-C12 (the suite's default 80 km L70 grid, GLOMAP dust_and_clim aerosol) started from the suite's own C12 L70 start
                  # dump (init_option fd_start_dump, snow_source start_dump), reached through the symlink dump -> the Met Office data in
                  # the main checkout's reference/data-incoming (never copied). 4 steps.
                  # gal10-dump: ancil_option 'none' (the C12 ancillaries are not available), so the dump's soil, snow, tile and sea-ice
                  # fields are not read (the Fortran reads them only for ancil option fixed/updating), the surface comes from the
                  # ideal_surface namelist, and orography is flat.
                  # gal10-dump-ancil: the suite's ancil_option 'fixed' and orog_init_option 'ancil', the ancillaries our own stand-ins
                  # (make_standin_ancils.py: the suite's files, names, axes and C12 grid, synthetic values) in the case's ancil directory.
                  # gal10-dump-ancil-upd: as gal10-dump-ancil with ancil_option 'updating' (the time axes stay live and the time-varying
                  # ancillaries are updated at the end of each step), 8 steps from 2021-04-15 21:00 with the calendar origin 2021-03-16:
                  # the daily population (pft, sst, sea ice, aerosols) and the monthly one (ozone, origin + 1 month) fall at midnight,
                  # step 6, the same date as the stand-in files' record boundary (April 16 00:00), so a record is crossed; the aerosol
                  # file's 1ts update frequency re-reads its records every step.
                  # gal10-dump-strattrop: gal10-dump-ancil-upd with the suite's `chemistry` opt (StratTrop chemistry, FastJX photolysis
                  # through the fastj link, ancil_option 'updating') but the NWP start dump (the suite's chemistry dump is missing, so the
                  # StratTrop tracers keep their fixed start values) and stand-in UKCA emission ancillaries (make_standin_ancils.py
                  # --ukca-emissions), which the Fortran reads only with ancil_option 'updating' (the emission fields are otherwise unset,
                  # UPSTREAM_ISSUES N72). The aerosol is GLOMAP-mode (ukca opt), as the suite's climate configuration, since UKCA is not
                  # initialised for dust_and_clim.
      d=$R/atm/glob-$t; mkdir -p "$d"
      upd=; case $t in gal10-dump-ancil-upd|gal10-dump-strattrop|gal10-dump-ancil-clim|gal10-dump-ancil-murk-upd) upd=1 ;; esac
      ATM_EXTRA_OPTS=$([ $t = gal10-dump-strattrop ] && echo ukca,chemistry; [ $t = gal10-dump-ancil-clim ] && echo ukca; case $t in gal10-dump-ancil-murk|gal10-dump-ancil-murk-upd) echo murk ;; esac; [ $t = gal10-dump-ancil-murk-casim ] && echo murk,casim) python3 -I "$R/scripts/make_rose_stem_atm_case.py" nwp_gal10-C12 "$d" $([ -n "$upd" ] && echo 8 || echo 4) > "$d/case_info.txt"
      cp "$R/mesh-C12/mesh_C12.nc" "$d/"
      cp "$R/atm/scm-bomex/iodef.xml" "$d/"
      sed -i 's/^write_diag=.true.,/write_diag=.false.,/' "$d/configuration.nml"
      ln -sfn ../../src/socrates/data/spectra/ga9 "$d/spec"
      ln -sfn ../../data-incoming/nwp-gal9/apps1.1 "$d/dump"
      python3 -I - "$d/iodef.xml" "$R/src/lfric_apps/rose-stem/app/lfric_atm/file/iodef_gal_nwp.xml" <<'PY'
import re, sys
p, suite = sys.argv[1:3]
s = open(p).read()
grp = re.search(r'<field_group id="read_lfric_fd_dump_field_group".*?</field_group>', open(suite).read(), re.S).group(0)
m = re.search(r'(<file id="read_lfric_fd_dump"[^>]*>)\s*(</file>)', s)
assert m and "read_lfric_fd_dump_field_group" not in s
open(p, "w").write(s[:m.end(1)] + "\n" + grp + "\n      " + s[m.start(2):])
PY
      if [ $t = gal10-dump ]; then
        $P "$d/configuration.nml" \
          initialization.ancil_option="'none'" orography.orog_init_option="'none'" \
          files.start_dump_directory="'dump'" \
          ideal_surface.surf_tile_fracs=0.1,0.1,0.1,0.05,0.05,0.0,0.0,0.1,0.0,0.5,0.0 \
          ideal_surface.surf_tile_temps=290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,300.0,265.0
      else
        # the suite's ancillary file definitions (the same ones the suite's iodef includes), with the aerosol-ancillary grid
        python3 -I - "$d/iodef.xml" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
f = "../../src/lfric_apps/rose-stem/app/lfric_atm/file/"
g = '<grid_definition src="../metadata/grid_def_main.xml"/>'
assert g in s
s = s.replace(g, g + '\n    <grid_definition src="../metadata/grid_def_aero_ctl.xml"/>')
fd = '<field_definition src="../metadata/field_def_initial_diags.xml"/>'
assert fd in s
s = s.replace(fd, fd + "".join('\n    <file_definition src="%s%s"/>' % (f, n) for n in
              ("file_def_ancil_main.xml", "file_def_ancil_gal.xml", "file_def_ancil_hadisst.xml")))
open(p, "w").write(s)
PY
        $P "$d/configuration.nml" files.start_dump_directory="'dump'" files.ancil_directory="'ancil'"
        if [ $t = gal10-dump-strattrop ]; then
          $P "$d/configuration.nml" files.start_dump_filename="'nwp-gal9_N320L70_C12L70'" initialization.sst_source="'ancillary'"
          # GLOMAP-mode aerosol (ukca opt) with the GC5 emission ancillaries of the suite's climate opt: UKCA is initialised only for
          # glomap_mode 'ukca' (um_ukca_init: dust_and_clim takes the dust-only branch, and n_phot_spc stays unset, so photol_rates
          # is allocated with garbage ndata, 15 GB), and 'updating' then reads every emission ancillary of the GC5 set
          $P "$d/configuration.nml" \
            files.emiss_bc_biomass_hi_ancil_path="'ukca_emiss/cmip6/timeseries_1849-2015/BC_biomass_high_1849_2015_time_series'" \
            files.emiss_bc_biomass_lo_ancil_path="'ukca_emiss/cmip6/timeseries_1849-2015/BC_biomass_low_1849_2015_time_series'" \
            files.emiss_om_biomass_hi_ancil_path="'ukca_emiss/cmip6/timeseries_1849-2015/OC_biomass_high_1849_2015_time_series'" \
            files.emiss_om_biomass_lo_ancil_path="'ukca_emiss/cmip6/timeseries_1849-2015/OC_biomass_low_1849_2015_time_series'"
          python3 -I "$R/scripts/make_standin_ancils.py" "$d" "$d/mesh_C12.nc" --ukca-emissions --glomap-emissions --chem-start
          # The StratTrop tracers are read from the start dump (init_fd_prognostics_dump reads every field of the FD collection, and XIOS
          # aborts on a variable missing from the file), and the NWP dump has none. The suite's chemistry fields of the read group go in a
          # file of their own, the stand-in chemistry start (the XIOS field ids are the same, so the Fortran reads them unchanged).
          python3 -I - "$d/iodef.xml" "$R/src/lfric_apps/rose-stem/app/lfric_atm/file/iodef_gal_clim_chem.xml" <<'PY'
import re, sys
p, suite = sys.argv[1:3]
s = open(p).read()
t = open(suite).read()
t = t[t.index("<!-- Chemistry fields -->"):]
t = t[:t.index("</field_group>")]
m = re.search(r'(<file id="read_lfric_fd_dump".*?</file>)', s, re.S)
new = ('\n      <file id="read_chem_start" name="ancil/chem_start/chem_start" mode="read" output_freq="1ts" convention="UGRID" cyclic="false" enabled=".TRUE.">\n'
       '       <field_group id="read_chem_start_field_group" >\n' + t + '       </field_group>\n      </file>\n')
open(p, "w").write(s[:m.end()] + new + s[m.end():])
PY
          ln -sfn ../../data-incoming/um_aux/um_aux/UKCA/fastj "$d/fastj"
        elif [ $t = gal10-dump-ancil-clim ]; then
          # The other 'updating' ancillary paths of the suite: the climate opt's GLOMAP-mode aerosol with GC5 emission ancillaries, offline
          # oxidants (h2o2_limit, ho2, no3, o3, oh) and the EasyAerosol shortwave and longwave climatologies (updated every five days);
          # the observed-albedo ancillaries (l_albedo_obs). (The snow analysis, snow_source 'surf', cannot run from a start dump: UPSTREAM_ISSUES N31.)
          # Synthetic stand-ins (make_standin_ancils.py), one case for the paths that do not interact.
          $P "$d/configuration.nml" files.start_dump_filename="'nwp-gal9_N320L70_C12L70'" initialization.sst_source="'ancillary'" \
            jules_radiation.l_albedo_obs=.true. \
            aerosol.easyaerosol_sw=.true. aerosol.easyaerosol_lw=.true. \
            files.emiss_bc_biomass_hi_ancil_path="'ukca_emiss/cmip6/timeseries_1849-2015/BC_biomass_high_1849_2015_time_series'" \
            files.emiss_bc_biomass_lo_ancil_path="'ukca_emiss/cmip6/timeseries_1849-2015/BC_biomass_low_1849_2015_time_series'" \
            files.emiss_om_biomass_hi_ancil_path="'ukca_emiss/cmip6/timeseries_1849-2015/OC_biomass_high_1849_2015_time_series'" \
            files.emiss_om_biomass_lo_ancil_path="'ukca_emiss/cmip6/timeseries_1849-2015/OC_biomass_low_1849_2015_time_series'" \
            files.dms_conc_ocean_ancil_path="'classic_aerosol/lana/qrclim.sulpdms'" files.emiss_dms_land_ancil_path="'ukca_emiss/biogenic/DMS_land_spiro1992'" \
            files.emiss_monoterp_ancil_path="'ukca_emiss/biogenic/ukca_emiss_Monoterp'" files.emiss_so2_nat_ancil_path="'ukca_emiss/aerocom/ukca_emiss_SO2_nat'" \
            files.emiss_bc_biofuel_ancil_path="'ukca_emiss/cmip6/timeseries_1849-2015/BC_biofuel_anthropogenic_1849_2015_time_series'" \
            files.emiss_bc_fossil_ancil_path="'ukca_emiss/cmip6/timeseries_1849-2015/BC_fossil_anthropogenic_1849_2015_time_series'" \
            files.emiss_om_biofuel_ancil_path="'ukca_emiss/cmip6/timeseries_1849-2015/OC_biofuel_anthropogenic_1849_2015_time_series'" \
            files.emiss_om_fossil_ancil_path="'ukca_emiss/cmip6/timeseries_1849-2015/OC_fossil_anthropogenic_1849_2015_time_series'" \
            files.emiss_so2_low_ancil_path="'ukca_emiss/cmip6/timeseries_1849-2015/SO2_all_low_anthropogenic_1849_2015_time_series'" \
            files.albedo_vis_ancil_path="'albedo/standin/qrclim.albedo_vis'" files.albedo_nir_ancil_path="'albedo/standin/qrclim.albedo_nir'" \
            files.h2o2_limit_ancil_path="'oxidants/standin/ukca_oxid_clim_H2O2'" files.ho2_ancil_path="'oxidants/standin/ukca_oxid_clim_HO2'" \
            files.no3_ancil_path="'oxidants/standin/ukca_oxid_clim_NO3'" files.o3_ancil_path="'oxidants/standin/ukca_oxid_clim_O3'" \
            files.oh_ancil_path="'oxidants/standin/ukca_oxid_clim_OH'" files.ea_ancil_directory="'ancil'" \
            files.easy_asymmetry_sw_ancil_path="'easy/standin/volc_aer_asymmetry_sw'" files.easy_absorption_sw_ancil_path="'easy/standin/volc_aer_absorption_sw'" \
            files.easy_extinction_sw_ancil_path="'easy/standin/volc_aer_extinction_sw'" files.easy_asymmetry_lw_ancil_path="'easy/standin/volc_aer_asymmetry_lw'" \
            files.easy_absorption_lw_ancil_path="'easy/standin/volc_aer_absorption_lw'" files.easy_extinction_lw_ancil_path="'easy/standin/volc_aer_extinction_lw'"
          # l_albedo_obs needs the leaf albedo bounds of the five plant functional types (the Fortran stops in check_jules_pftparm without them):
          # JULES's own, as the suite's version31_32 migration macro lists them
          python3 -I - "$d/configuration.nml" <<'PY'
import sys
p = sys.argv[1]
t = open(p).read()
new = {"alnirl_io": ["0.30", "0.23", "0.39", "0.39", "0.39"], "alniru_io": ["0.75", "0.65", "0.95", "0.95", "0.87"],
       "alparl_io": ["0.06", "0.04", "0.06", "0.06", "0.06"], "alparu_io": ["0.15", "0.11", "0.25", "0.25", "0.25"],
       "omegal_io": ["0.10", "0.10", "0.10", "0.12", "0.10"], "omegau_io": ["0.23", "0.23", "0.35", "0.35", "0.35"],
       "omnirl_io": ["0.50", "0.30", "0.53", "0.53", "0.53"], "omniru_io": ["0.90", "0.65", "0.98", "0.98", "0.98"]}
parts = t.split("&jules_pftparm\n")
assert len(parts) == 6 and "alnirl_io" not in t
out = [parts[0]]
for i, body in enumerate(parts[1:]):
    body = body.replace("alnir_io=", "".join("%s=%s,\n" % (k, v[i]) for k, v in new.items()) + "alnir_io=", 1)
    out.append(body)
t = "&jules_pftparm\n".join(out)
# (and the bounds of the non-vegetated tiles' snow-free albedo, which l_albedo_obs clamps the observed albedo to: urban, lake, soil, ice; ours)
assert "albsnf_nvg_io=0.18,0.12,-1.0,0.75,\n" in t
t = t.replace("albsnf_nvg_io=0.18,0.12,-1.0,0.75,\n", "albsnf_nvg_io=0.18,0.12,-1.0,0.75,\nalbsnf_nvgl_io=0.10,0.06,0.05,0.60,\nalbsnf_nvgu_io=0.40,0.20,0.50,0.90,\n", 1)
open(p, "w").write(t)
PY
          python3 -I "$R/scripts/make_standin_ancils.py" "$d" "$d/mesh_C12.nc" --glomap-emissions --albedo --oxidants --easy-aerosol --calendar-start=2021-04-15T21:00:00
        else
          # (gal10-dump-ancil-murk[-casim]: the suite's `murk` opt (the ral4-uk_MG task's murk_prognostic, murk_visibility and murk emission ancillary,
          # a stand-in too: make_standin_ancils.py --murk) on the ancillary case, with the aerosol_um climatology as ral4's; -casim adds the casim opt.
          # Not the LAM seuk case: the Fortran cannot read ancillaries with init_option 'analytic' ("No 64-bit field [tstar_sea] in field collection
          # fd_fields", process_ssi), and the suite's seuk start dump is Met Office data)
          python3 -I "$R/scripts/make_standin_ancils.py" "$d" "$d/mesh_C12.nc" $(case $t in *-murk*) echo --murk ;; *-horizon) echo --horizon ;; esac)
          if [ $t = gal10-dump-ancil-lake ]; then
            # lake water conservation (nwp_gc6, clim_gc6): the lake evaporation is taken from the soil moisture of the moist land points
            # (the Fortran writes surface__lake_evap unconditionally, which stops it ("write_method not set up") unless diagnostics are
            # on: write_diag on, and a lfric_lake file with the two lake diagnostics, 4ts average, as the murk visibility case)
            $P "$d/configuration.nml" surface.lake_water_conservation=.true. surface.check_soilm_negatives=.true. \
              io.write_diag=.true. io.diag_active_files="'lfric_lake'" io.write_initial=.false.
            python3 -I - "$d/iodef.xml" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
blk = '      <file id="lfric_lake" name="lfric_lake" output_freq="4ts" convention="UGRID" enabled=".TRUE.">\n        <field_group operation="average" freq_op="1ts">\n'
blk += '          <field field_ref="surface__lake_evap" />\n          <field field_ref="soil__soilm_change_lakes" />\n        </field_group>\n      </file>\n\n'
k = s.index('      <file id="lfric_averages"')
open(p, 'w').write(s[:k] + blk + s[k:])
PY
            echo "lfric_lake.nc --skip Mesh2d" > "$d/nc_bits_args.txt"
          fi
          if [ $t = gal10-dump-ancil-horizon ]; then
            # (gal10-dump-ancil-horizon: the regional (RAL) tasks' radiation topography 'horizon' (16 horizon directions, one layer): the
            # orography ancillary also holds horizon_angle and horizon_aspect (file_def_ancil_ral.xml has the two fields; our iodef takes
            # the gal file definitions, so they are added to its orography_subgrid_ancil file in a copy)
            $P "$d/configuration.nml" radiation.topography="'horizon'" radiation.n_horiz_ang=16 radiation.n_horiz_layer=1
            python3 -I - "$d" "$R/src/lfric_apps/rose-stem/app/lfric_atm/file" <<'PY'
import re, sys
d, suite = sys.argv[1:3]
ral = open(suite + "/file_def_ancil_ral.xml").read()
fields = re.findall(r'<field id="horizon_[^>]*/>', ral)
assert len(fields) == 2
gal = open(suite + "/file_def_ancil_gal.xml").read()
m = re.search(r'(<file id="orography_subgrid_ancil".*?)(</field_group>)', gal, re.S)
gal = gal[:m.end(1)] + "".join("    " + f + "\n" for f in fields) + "   " + gal[m.start(2):]
open(d + "/file_def_ancil_gal_horizon.xml", "w").write(gal)
s = open(d + "/iodef.xml").read()
old = '<file_definition src="../../src/lfric_apps/rose-stem/app/lfric_atm/file/file_def_ancil_gal.xml"/>'
assert old in s
open(d + "/iodef.xml", "w").write(s.replace(old, '<file_definition src="file_def_ancil_gal_horizon.xml"/>'))
PY
          fi
        fi
        if [ -n "$upd" ]; then
          # (gal10-dump-ancil-clim: origin 2021-01-16, so that the five-day population of the easy aerosol files also falls at midnight of
          # step 6, 2021-04-16, with the daily and monthly ones: 90 days = 18 x 5 and 3 months)
          origin=$([ $t = gal10-dump-ancil-clim ] && echo 2021-01-16 || echo 2021-03-16)
          $P "$d/configuration.nml" initialization.ancil_option="'updating'" \
            time.calendar_origin="'$origin 00:00:00'" time.calendar_start="'2021-04-15 21:00:00'"
          # update frequencies (the file's output_freq, which the time axis reads): the suite's are 1mo, and 1ts for the aerosol file, which
          # XIOS cannot read twice (cyclic false, operation once: "all the records of the field have been already read"), so the aerosol
          # file is made cyclic and, with the ozone file, given a short update frequency so that the records are re-read within the run
          # (aerosols every 2 h; ozone every 3 h, which falls on the step that crosses the record boundary)
          python3 -I - "$d/iodef.xml" $([ $t = gal10-dump-ancil-clim ] && echo clim; [ $t = gal10-dump-ancil-murk-upd ] && echo murk) <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
k = 'file_def_ancil_hadisst.xml"/>'
assert k in s
more = ""
if "clim" in sys.argv[2:]:
    # the monthly climatologies (the oxidants, easy aerosol, observed albedo) re-read every 3 h, at the record boundary of step 6
    for f in ("h2o2_limit", "ho2", "no3", "o3", "oh", "easy_asymmetry_sw", "easy_absorption_sw", "easy_extinction_sw", "easy_asymmetry_lw",
              "easy_absorption_lw", "easy_extinction_lw", "albedo_vis", "albedo_nir"):
        more += '<file id="%s_ancil" output_freq="3h"/>' % f
if "murk" in sys.argv[2:]:
    more += '<file id="emiss_murk_ancil" output_freq="3h"/>'   # (the monthly emission re-read at the record boundary of step 6)
s = s.replace(k, k + '\n    <file_definition><file id="aerosols_ancil" output_freq="2h" cyclic="true"/><file id="ozone_ancil" output_freq="3h"/>' + more + '</file_definition>')
open(p, "w").write(s)
PY
        fi
      fi
      [ $t = gal10-dump-ancil-murk-casim ] && $P "$d/configuration.nml" microphysics.casim_cdnc_opt="'fixed'"   # (ral4's, as lam-ral4-seuk)
      radaer_data glob-$t ;;
    gal10-cons)   # as gal10 (4 steps) with io.write_conservation_diag, as the rose-stem nwp_gal10_debug-C12 task (cons_diag opt)
      ATM_EXTRA_OPTS=l70_40km,no_aerosol mk gal10-cons nwp_gal10-C12 4
      $P "$R/atm/glob-gal10-cons/configuration.nml" \
        orography.orog_init_option="'none'" io.write_conservation_diag=.true. \
        ideal_surface.surf_tile_fracs=0.1,0.1,0.1,0.05,0.05,0.0,0.0,0.1,0.0,0.5,0.0 \
        ideal_surface.surf_tile_temps=290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,300.0,265.0 ;;
    gal10-trbdf2-cons)   # nwp_gal10-tr_bdf2-C12 (the default 80 km L70 grid, sea only, as glob-gal10-trbdf2) with
                         # io.write_conservation_diag: moisture_conservation_alg at the TR and BDF2 solve stages
      ATM_EXTRA_OPTS=no_aerosol mk gal10-trbdf2-cons nwp_gal10-tr_bdf2-C12 4
      $P "$R/atm/glob-gal10-trbdf2-cons/configuration.nml" \
        orography.orog_init_option="'none'" io.write_conservation_diag=.true. \
        ideal_surface.surf_tile_fracs=9*0.0,1.0,0.0 \
        ideal_surface.surf_tile_temps=9*295.0,300.0,265.0 \
        initial_temperature.profile_size=15 \
        initial_temperature.profile_heights=0.0,800.0,1200.0,3500.0,8200.0,12500.0,13500.0,20000.0,30000.0,40000.0,50000.0,60000.0,70000.0,80000.0,90000.0 \
        initial_temperature.profile_data=300.0,300.0,302.0,309.0,321.0,342.0,352.0,496.0,802.0,1336.0,2108.0,2742.0,3690.0,5240.0,8150.0 ;;
    gal10-glomap)   # as gal10 but with GLOMAP-mode aerosol (dust_and_clim); radaer off (its tables are Met Office data)
      ATM_EXTRA_OPTS=l70_40km mk gal10-glomap nwp_gal10-C12 4
      $P "$R/atm/glob-gal10-glomap/configuration.nml" \
        orography.orog_init_option="'none'" aerosol.l_radaer=.false. \
        ideal_surface.surf_tile_fracs=0.1,0.1,0.1,0.05,0.05,0.0,0.0,0.1,0.0,0.5,0.0 \
        ideal_surface.surf_tile_temps=290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,300.0,265.0 ;;
    gal10-ukca|gal10-ukca-long)   # as gal10-glomap but with the full GLOMAP-mode aerosol (ukca opt: glomap_mode ukca, offline oxidants) and RADAER on, as the suite
                   # gal10-ukca-long: the same for 24 steps, past step 12 where the Vehkamaki and boundary-layer nucleation branches of
                   # ukca_calcnucrate first run
      n=4; [ $t = gal10-ukca-long ] && n=24
      ATM_EXTRA_OPTS=l70_40km,ukca mk $t nwp_gal10-C12 $n
      $P "$R/atm/glob-$t/configuration.nml" \
        orography.orog_init_option="'none'" aerosol.l_radaer=.true. \
        ideal_surface.surf_tile_fracs=0.1,0.1,0.1,0.05,0.05,0.0,0.0,0.1,0.0,0.5,0.0 \
        ideal_surface.surf_tile_temps=290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,300.0,265.0 
      radaer_data glob-$t ;;
    gal10-ukca-long-mpi6)   # gal10-ukca-long on 6 ranks (one cubed-sphere panel each): the same mesh and configuration.nml (24 steps).
                   # The port matches the Fortran on 6 ranks over all 24 steps since the physics' dA stopped being exchanged where the
                   # Fortran never exchanges it (Finding 13: nwp_gal10 has no reader of dA into the halo).
      d=$R/atm/glob-$t; mkdir -p "$d"
      for f in configuration.nml iodef.xml mesh_C12.nc; do cp "$R/atm/glob-gal10-ukca-long/$f" "$d/"; done
      for l in lut precalc spec; do cp -P "$R/atm/glob-gal10-ukca-long/$l" "$d/"; done
      echo "glob-gal10-ukca-long on 6 processes (one cubed-sphere panel each), 24 steps." > "$d/case_info.txt" ;;
    gal10-dump-fields-mpi6|gal10-dump-fields-co1-mpi6|gal10-dump-fields-mg-mpi6|gal10-dump-mpi6|gal10-dump-ancil-mpi6|gal10-dump-ancil-horizon-mpi6|gal10-dump-ancil-lake-mpi6|gal10-dump-ancil-upd-mpi6|gal10-dump-ancil-clim-mpi6|gal10-dump-ancil-murk-mpi6|gal10-dump-ancil-murk-upd-mpi6|gal10-dump-ancil-caero-mpi6|gal10-dump-ancil-caero-nodust-mpi6|gal10-dump-ancil-caero-upd-mpi6|gal10-dump-ancil-caero-mg-mpi6|gal10-dump-ancil-nodust-mpi6|gal10-dump-ancil-nodust-upd-mpi6|gal10-dump-ancil-nodust-casim-mpi6|gal10-dump-ancil-nodust-aero-out-mpi6|gal10-dump-ancil-opt-out-mpi6|gal10-dump-ancil-plev-opt-out-mpi6|gal10-dump-ancil-plevclim-opt-out-mpi6|gal10-dump-ancil-fields-out-mpi6|gal10-dump-ancil-clim-fields-out-mpi6|gal10-dump-strattrop-fields-out-mpi6|gal10-dump-ancil-aero-out-mpi6|gal10-dump-ancil-clim-aero-out-mpi6|gal10-dump-ancil-caero-aero-out-mpi6|gal10-dump-ancil-caero-nodust-aero-out-mpi6|gal10-dump-strattrop-mpi6|gal10-iau-mpi6|gal10-iau-inst-mpi6|gal10-iau-da-mpi6|gal10-iau-mixed-mpi6|gal10-iau-eda-mpi6)   # a start-dump (or IAU) case on 6 ranks (one cubed-sphere panel each): the 1-rank case's
                   # configuration.nml, iodef.xml, mesh and links, its stand-in ancil directory linked (not copied). The Fortran must be
                   # reference/install/lfric_atm.xios-par: the serial-NetCDF XIOS cannot read a file on several ranks.
      b=${t%-mpi6}; d=$R/atm/glob-$t; mkdir -p "$d"
      for f in configuration.nml iodef.xml mesh_C12.nc mesh_C12_MG_l2.nc nc_bits_args.txt; do [ -f "$R/atm/glob-$b/$f" ] && cp "$R/atm/glob-$b/$f" "$d/"; done
      for l in lut precalc spec dump fastj; do [ -L "$R/atm/glob-$b/$l" ] && cp -P "$R/atm/glob-$b/$l" "$d/"; done
      for f in "$R"/atm/glob-$b/file_def_*.xml; do [ -f "$f" ] && cp "$f" "$d/"; done
      # the stand-in ancillaries, converted to NetCDF-4 (nccopy -k 4): the parallel-NetCDF XIOS opens a file on several ranks with
      # nc_open_par, which a NetCDF classic file (as make_standin_ancils.py writes) cannot be opened with ("Attempt to use feature
      # that was not turned on"). Same names and values; the case's ancil/ is git-ignored.
      if [ -L "$R/atm/glob-$b/ancil" ]; then   # (gal10-iau-eda: the start-dump case's ancillaries, here its 6-rank copy)
        a=gal10-dump-ancil; case $b in *-aero-out) a=${b%-aero-out} ;; *-fields-out) a=${b%-fields-out} ;; *-opt-out) a=${b%-opt-out}; a=${a%-plev}; a=${a%-plevclim} ;; esac   # (-aero-out, -fields-out: the base case's 6-rank copy; make that case first)
        ln -sfn ../glob-$a-mpi6/ancil "$d/ancil"
      elif [ -d "$R/atm/glob-$b/ancil" ]; then
        rm -rf "${d:?}/ancil"
        (cd "$R/atm/glob-$b/ancil" && find -L . -type f) | while read -r f; do
          mkdir -p "$d/ancil/$(dirname "$f")"; nccopy -k 4 "$R/atm/glob-$b/ancil/$f" "$d/ancil/$f" || exit 1
        done
      fi
      # the stand-in IAU increments, converted likewise (git-ignored iau/)
      if [ -d "$R/atm/glob-$b/iau" ]; then
        rm -rf "${d:?}/iau"; mkdir -p "$d/iau"
        for f in "$R"/atm/glob-$b/iau/*.nc; do nccopy -k 4 "$f" "$d/iau/$(basename "$f")" || exit 1; done
      fi
      { echo "glob-$b on 6 processes (one cubed-sphere panel each): the same configuration, mesh and iodef.xml, $(grep -o 'steps=[0-9]*' "$R/atm/glob-$b/case_info.txt" | head -1)."
        echo "reference made with install/lfric_atm.xios-par (parallel-NetCDF XIOS), 6 ranks: run_atm.sh glob-$t reference/install/lfric_atm.xios-par 6"
        case $b in *-aero-out|*-fields-out|*-opt-out) echo "(for this case the Fortran is install/lfric_atm.xios-par-notrap, as its 1-rank one)" ;; esac
        echo "change from the 1-rank case: none in the configuration (the stand-in ancil/ and iau/ files, if any, are the 1-rank case's converted to NetCDF-4 so that the parallel XIOS can open them); the checksums differ from it in about the 8th figure, as across rank counts."; } > "$d/case_info.txt" ;;
    gal10-strattrop)   # as gal10-ukca with the StratTrop chemistry (the chemistry opt's i_ukca_chem_version 117) and the
                       # data-free prescribed photolysis profile in place of FastJX (its spectral data files are Met Office data)
                       # The Fortran stops on it with SIGFPE: its StratTrop emission fields are never set without ancillaries
                       # (UPSTREAM_ISSUES N72), so the case has no reference yet.
      ATM_EXTRA_OPTS=l70_40km,ukca mk gal10-strattrop nwp_gal10-C12 4
      $P "$R/atm/glob-gal10-strattrop/configuration.nml" \
        orography.orog_init_option="'none'" aerosol.l_radaer=.false. \
        chemistry.chem_scheme="'strattrop'" chemistry.photol_scheme="'prescribed'" chemistry.i_ukca_chem_version=117 \
        chemistry.l_ukca_quasinewton=.true. chemistry.l_ukca_ro2_ntp=.false. chemistry.l_ukca_linox_scaling=.false. \
        chemistry.top_bdy_opt="'overwrt_top_two_lev'" \
        ideal_surface.surf_tile_fracs=0.1,0.1,0.1,0.05,0.05,0.0,0.0,0.1,0.0,0.5,0.0 \
        ideal_surface.surf_tile_temps=290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,300.0,265.0 ;;
    gal10-casim-ukca)   # as gal10-ukca with CASIM microphysics activated from the UKCA aerosol (casim_ukca opt, as clim_casim_ukca)
      ATM_EXTRA_OPTS=l70_40km,ukca,casim,casim_ukca mk gal10-casim-ukca nwp_gal10-C12 4
      $P "$R/atm/glob-gal10-casim-ukca/configuration.nml" \
        orography.orog_init_option="'none'" aerosol.l_radaer=.true. \
        ideal_surface.surf_tile_fracs=0.1,0.1,0.1,0.05,0.05,0.0,0.0,0.1,0.0,0.5,0.0 \
        ideal_surface.surf_tile_temps=290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,300.0,265.0 
      radaer_data glob-gal10-casim-ukca ;;
    gal10-clim)   # nwp_gal10-C12 with the climate configuration (clim_gal10-C12's climate, reynolds, lowres_stp opts: GLOMAP-mode aerosol
                  # with offline oxidants, stochastic physics, time-varying radiative gases, the energy correction, transport_ageofair,
                  # amip_ice_thick, ussp_launch_factor 1.3) on the 40 km L70 grid and an analytic start. l_cosp is on (the climate opt's; COSP runs only when a COSP diagnostic
                  # is sampled, which the case's diagnostics output off never does). Off: l_radaer, easyaerosol_lw/sw (volcanic ancillaries), and every ancillary and start-dump path. The energy correction's
                  # reset interval is one hour (rose-stem: 24), so that it is updated at steps 2 and 4 and applied at steps 3 and 4.
      ATM_EXTRA_OPTS=l70_40km mk gal10-clim clim_gal10-C12 4
      $P "$R/atm/glob-gal10-clim/configuration.nml" \
        orography.orog_init_option="'none'" aerosol.l_radaer=.false. aerosol.easyaerosol_lw=.false. aerosol.easyaerosol_sw=.false. \
        cosp.l_cosp=.true. energy_correction.reset_hours=1 \
        ideal_surface.surf_tile_fracs=0.1,0.1,0.1,0.05,0.05,0.0,0.0,0.1,0.0,0.5,0.0 \
        ideal_surface.surf_tile_temps=290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,300.0,265.0 ;;
    gal10-clim-cosp|gal10-clim-cosp-hi|gal10-clim-cosp-long)   # gal10-clim with the 16 cosp__* diagnostics (the suite's file_def_diags_gal_clim_chem.xml COSP group:
                       # average, freq_op 1ts) in an XIOS file written at the end of the 4 steps, so that cosp_diags_this_tstep is
                       # true at every step and the Fortran runs cosp_alg (and rad_cloud_alg on its radiation-free steps 2 and 4).
                       # gal10-clim-cosp-hi: the same with 11 steps instead of 4, for the CALIPSO branches that the first 4 steps
                       # never reach (cloud and ice aloft, ice below 273.15 K, the phase of levels 1-23): from step 5 on there is mid/high cloud
                       # and ice. 11 is the longest the port runs (step 12 meets an unported UKCA boundary-layer nucleation branch).
      n=4; [ $t = gal10-clim-cosp-hi ] && n=11; [ $t = gal10-clim-cosp-long ] && n=24   # -long: 24 steps, past step 12 (the UKCA nucleation branches)
      ATM_EXTRA_OPTS=l70_40km mk $t clim_gal10-C12 $n
      $P "$R/atm/glob-$t/configuration.nml" \
        orography.orog_init_option="'none'" aerosol.l_radaer=.false. aerosol.easyaerosol_lw=.false. aerosol.easyaerosol_sw=.false. \
        cosp.l_cosp=.true. energy_correction.reset_hours=1 \
        ideal_surface.surf_tile_fracs=0.1,0.1,0.1,0.05,0.05,0.0,0.0,0.1,0.0,0.5,0.0 \
        ideal_surface.surf_tile_temps=290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,300.0,265.0
      python3 -I - "$R/atm/glob-$t/iodef.xml" $n <<'PY'
import sys
p = sys.argv[1]
n = sys.argv[2]
s = open(p).read()
ids = "sunlit_mask isccp_ctp_tau calipso_total_backscatter calipso_low_cloud calipso_low_cloud_mask calipso_mid_cloud calipso_mid_cloud_mask calipso_high_cloud calipso_high_cloud_mask calipso_cfad_sr_40_lvls calipso_cf_40_lvls_liq calipso_cf_40_lvls_ice calipso_cf_40_lvls_undet calipso_cf_40_lvls_mask cloud_thermal_absorptivity cloud_solar_extinction".split()
blk = '      <file id="lfric_cosp" name="lfric_cosp" output_freq="' + n + 'ts" convention="UGRID" enabled=".TRUE.">\n        <field_group operation="average" freq_op="1ts">\n'
blk += "".join(f'          <field field_ref="cosp__{i}" />\n' for i in ids)
blk += '        </field_group>\n      </file>\n\n'
m = '      <file id="lfric_averages"'
assert m in s and "lfric_cosp" not in s
open(p, "w").write(s.replace(m, blk + m, 1))
PY
      ;;
    gal10-clim-cosp-out|gal10-clim-cosp-out-mpi6|gal10-clim-cosp-isccp-out|gal10-clim-cosp-always-out|gal10-clim-cosp-long-out)   # gal10-clim-cosp with write_diag on and the lfric_cosp file the only active one: the 16 cosp__* fields are
                       # written by output_diags_for_cosp (cosp_diags_mod.f90) to lfric_cosp.nc at the end of the 4 steps (an average of the 4 steps' values), no initial output.
                       # The Fortran is install/lfric_atm.xios-par-notrap, ONLY for this case: the parallel-NetCDF XIOS writes the UGRID file (the serial one stops
                       # on it), and the build without -ffpe-trap lets XIOS average calipso_total_backscatter, whose level 0 is never set and then holds
                       # heap leftovers (UPSTREAM_ISSUES N35). -mpi6: the same on 6 ranks (one panel each). nc_bits_args.txt (committed) says how the
                       # test compares lfric_cosp.nc; it is not written here.
                       # -long-out: the 24 steps, without cosp__calipso_total_backscatter in the file (the Fortran cannot write it for 24 steps, N35). -isccp-out: the lfric_cosp file holds only the ISCCP simulator's two fields (sunlit_mask, isccp_ctp_tau), so the CALIPSO diagnostics are empty
                       # fields and the kernel runs the ISCCP simulator alone. -always-out: diag_always_on_sampling on, with the lfric_cosp file holding only
                       # isccp_ctp_tau and calipso_low_cloud, so all 16 fields are made and written (output_diags_for_cosp writes each non-empty field, the
                       # ones the file does not list reach XIOS with no field to receive them). -long-out: the 24 steps of gal10-clim-cosp-long.
      d=$R/atm/glob-$t; b=gal10-clim-cosp; [ "$t" = gal10-clim-cosp-long-out ] && b=gal10-clim-cosp-long; mkdir -p "$d"
      for f in configuration.nml iodef.xml mesh_C12.nc; do cp "$R/atm/glob-$b/$f" "$d/"; done
      cp -P "$R/atm/glob-$b/spec" "$d/"
      $P "$d/configuration.nml" io.write_diag=.true. io.diag_active_files="'lfric_cosp'" io.write_initial=.false.
      chg=""
      case $t in
        gal10-clim-cosp-isccp-out) keep="sunlit_mask isccp_ctp_tau"; chg="; the lfric_cosp file holds only cosp__sunlit_mask and cosp__isccp_ctp_tau (ISCCP simulator only)" ;;
        gal10-clim-cosp-always-out) keep="isccp_ctp_tau calipso_low_cloud"; chg="; io.diag_always_on_sampling=.true. with the lfric_cosp file holding only cosp__isccp_ctp_tau and cosp__calipso_low_cloud"
          $P "$d/configuration.nml" io.diag_always_on_sampling=.true.
          # every diagnostic is then initialised, including processed__pv_on_theta_levs, which asks XIOS for the user-defined axis theta_levels
          # (pv_surface_diags_alg_mod.x90 get_axis_dimension; like pressure_levels it is defined in the iodef, not in the metadata): without it the Fortran aborts
          sed -i 's|^      <axis id="pressure_levels_xi3"|      <axis id="theta_levels" name="theta_levels" n_glo="5" value="(0,4)[280 300 320 340 360]"/>\n&|' "$d/iodef.xml"
          chg="$chg; iodef.xml defines the axis theta_levels (5 values), which the always-on pv_on_theta_levs diagnostic needs" ;;
        gal10-clim-cosp-long-out) keep="sunlit_mask isccp_ctp_tau calipso_low_cloud calipso_low_cloud_mask calipso_mid_cloud calipso_mid_cloud_mask calipso_high_cloud calipso_high_cloud_mask calipso_cfad_sr_40_lvls calipso_cf_40_lvls_liq calipso_cf_40_lvls_ice calipso_cf_40_lvls_undet calipso_cf_40_lvls_mask cloud_thermal_absorptivity cloud_solar_extinction"
          sed -i -E 's/(<file id="lfric_(diag|averages)" [^>]*enabled=)".TRUE."/\1".FALSE."/' "$d/iodef.xml"
          chg="; lfric_diag and lfric_averages are disabled in the iodef (their 6 h and 12 h outputs, reached in 24 steps, hold physics diagnostics the port does not write); the lfric_cosp file lacks cosp__calipso_total_backscatter (the Fortran stops with 'NetCDF: Numeric conversion not representable' writing it after 23 steps: its never-set level 0 averages heap leftovers, UPSTREAM_ISSUES N35)" ;;
        *) keep="" ;;
      esac
      if [ -n "$keep" ]; then python3 -I - "$d/iodef.xml" $keep <<'PY'
import re, sys
p = sys.argv[1]; keep = set(sys.argv[2:])
s = open(p).read()
i = s.index('<file id="lfric_cosp"'); j = s.index('</file>', i)
blk = s[i:j]
blk = re.sub(r'\n\s*<field field_ref="cosp__(\w+)" />', lambda m: m.group(0) if m.group(1) in keep else '', blk)
open(p, 'w').write(s[:i] + blk + s[j:])
PY
      fi
      r=1; [ "$t" = gal10-clim-cosp-out-mpi6 ] && r=6
      { echo "glob-$b with the COSP fields written: $(head -1 "$R/atm/glob-$b/case_info.txt")"
        echo "reference made with install/lfric_atm.xios-par-notrap, $r rank(s): run_atm.sh glob-$t reference/install/lfric_atm.xios-par-notrap $r"
        echo "changes from glob-$b: io.write_diag=.true. (the 16 cosp__* fields are written by output_diags_for_cosp), io.diag_active_files='lfric_cosp' (the iodef.xml's lfric_cosp file: average, freq_op 1ts, written at the end of the 4 steps, so COSP runs on all 4), io.write_initial=.false.$chg"
        if [ -n "$keep" ]; then echo "note: the file holds no calipso_total_backscatter, so the level-0 exemption of the other -out cases is not needed (nc_bits_args.txt: --skip Mesh2d only); every value is compared bit for bit."
        else echo "note: calipso_total_backscatter's level 0 is never set in the Fortran (UPSTREAM_ISSUES N35). The -ffpe-trap build stops on it in XIOS's average (LFRic gives the field the snan only with IEEE halting on); the notrap build leaves the field uninitialised, so level 0 of the file is heap leftovers (zeros, small values and some NaN, depending on the rank count), not reproducible. nc_bits_args.txt leaves that one level out of the bitwise comparison and requires NaN there in the port's file; the other 15 fields and levels 1-70 are compared bit for bit."; fi; } > "$d/case_info.txt" ;;
    gal10-dump-ancil-murk-vis-out|gal10-dump-ancil-murk-casim-vis-out)   # glob-gal10-dump-ancil-murk[-casim] with write_diag on and a lfric_vis file: the murk visibility diagnostics
                       # (output_diags_for_bl_extra, bl_extra_diags_kernel_mod.F90: visibility with and without precipitation, with dust, over land and sea, fog fractions,
                       # dew points, wind gusts, thermal speed) averaged over the 4 steps and written to lfric_vis.nc. The Fortran is install/lfric_atm.xios-par-notrap
                       # (the parallel-NetCDF XIOS writes the UGRID file), as for the COSP output cases.
      b=${t%-vis-out}; d=$R/atm/glob-$t; mkdir -p "$d"
      for f in configuration.nml iodef.xml mesh_C12.nc case_info.txt; do cp "$R/atm/glob-$b/$f" "$d/"; done
      for l in spec lut precalc dump ancil; do [ -e "$R/atm/glob-$b/$l" ] && cp -P "$R/atm/glob-$b/$l" "$d/"; done
      $P "$d/configuration.nml" io.write_diag=.true. io.diag_active_files="'lfric_vis'" io.write_initial=.false.
      python3 -I - "$d/iodef.xml" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
ids = ["visibility_no_precip", "visibility_with_precip", "visibility_with_precip_land", "visibility_with_precip_ssi", "visibility_with_dust",
       "visibility_with_precip_dust", "fog_fraction", "fog_fraction_ssi", "fog_fraction_land", "vis_prob_5km", "dew_point", "dew_point_ssi", "dew_point_land",
       "wind_gust", "scale_dep_wind_gust"]
blk = '      <file id="lfric_vis" name="lfric_vis" output_freq="4ts" convention="UGRID" enabled=".TRUE.">\n        <field_group operation="average" freq_op="1ts">\n'
blk += "".join('          <field field_ref="surface__%s" />\n' % i for i in ids)
blk += '          <field field_ref="turbulence__thermal_speed" />\n        </field_group>\n      </file>\n\n'
k = s.index('      <file id="lfric_averages"')
open(p, 'w').write(s[:k] + blk + s[k:])
PY
      { echo "glob-$b with the murk visibility diagnostics written: $(head -1 "$R/atm/glob-$b/case_info.txt")"
        echo "reference made with install/lfric_atm.xios-par-notrap, 1 rank: run_atm.sh glob-$t reference/install/lfric_atm.xios-par-notrap 1"
        echo "changes from glob-$b: io.write_diag=.true., io.diag_active_files='lfric_vis' (new in iodef.xml: 4ts average of 1ts values of the bl_extra diagnostics), io.write_initial=.false."; } >> "$d/case_info.txt"
      echo "# Files compared bit for bit by tests/run_regression.cmake (FILE then the arguments of tests/compare_nc_bits).
lfric_vis.nc --skip Mesh2d" > "$d/nc_bits_args.txt" ;;
    gal10-dump-ancil-fields-out|gal10-dump-ancil-clim-fields-out|gal10-dump-strattrop-fields-out)
                       # the fields of the suite's diagnostic files that the port writes as it holds them (diagnostic_table.inc), in a lfric_fields file of 4ts averages
                       # of 1ts values: those of file_def_diags_gal_nwp.xml on glob-gal10-dump-ancil, gal_clim on -clim, gal_clim_chem (the chemistry) on
                       # gal10-dump-strattrop. Not the optical depths (radiation steps only: -aero-out) nor COSP (its own cases). Make the base case first.
                       # Fortran install/lfric_atm.xios-par-notrap (the parallel-NetCDF XIOS writes the UGRID file).
      b=${t%-fields-out}; d=$R/atm/glob-$t; mkdir -p "$d"
      case $t in gal10-dump-ancil-fields-out) sf=gal_nwp ;; gal10-dump-ancil-clim-fields-out) sf=gal_clim ;; *) sf=gal_clim_chem ;; esac
      for f in configuration.nml iodef.xml mesh_C12.nc case_info.txt; do cp "$R/atm/glob-$b/$f" "$d/"; done
      for l in spec lut precalc dump fastj; do [ -L "$R/atm/glob-$b/$l" ] && cp -P "$R/atm/glob-$b/$l" "$d/"; done
      ln -sfn ../glob-$b/ancil "$d/ancil"
      $P "$d/configuration.nml" io.write_diag=.true. io.diag_active_files="'lfric_fields'" io.write_initial=.false. io.checkpoint_write=.false.
      python3 -B "$R/../tools/diagnostic_audit.py" "$R/src/lfric_apps" --suite-file $sf | grep -v 'aod_ukca\|^cosp__\|^init_' |
        grep -vxF -f <(grep '^\(rad\|conv\|surface\|drag\|column\|refl\|pmsl\|plev\|plevclim\|pv\) ' "$R/scripts/optional_diags.txt" | cut -d' ' -f2) > "$d/fields.txt"   # (-opt-out has these)
      python3 -I - "$d/iodef.xml" "$d/fields.txt" <<'PY'
import sys
p, f = sys.argv[1:3]
s = open(p).read()
blk = '      <file id="lfric_fields" name="lfric_fields" output_freq="4ts" convention="UGRID" enabled=".TRUE.">\n        <field_group operation="average" freq_op="1ts">\n'
blk += "".join('          <field field_ref="%s" />\n' % i for i in open(f).read().split()) + '        </field_group>\n      </file>\n\n'
k = s.index('      <file id="lfric_averages"')
s = s[:k] + blk + s[k:]
if "grid_def_radaer" not in s:  # (var_face, the tropopause level's grid)
    g = '<grid_definition src="../metadata/grid_def_main.xml"/>'
    assert g in s
    s = s.replace(g, g + '\n    <grid_definition src="../metadata/grid_def_radaer_ctl.xml"/>')
open(p, "w").write(s)
PY
      rm "$d/fields.txt"
      echo "glob-$b with the suite's $sf diagnostics that the port writes, in lfric_fields.nc (4ts averages): see make_glob_cases.sh. Reference: run_atm.sh glob-$t reference/install/lfric_atm.xios-par-notrap 1" >> "$d/case_info.txt"
      echo "# Files compared bit for bit by tests/run_regression.cmake (FILE then the arguments of tests/compare_nc_bits).
lfric_fields.nc --skip Mesh2d" > "$d/nc_bits_args.txt" ;;
    gal10-dump-ancil-opt-out|gal10-dump-ancil-plev-opt-out|gal10-dump-ancil-plevclim-opt-out|gal10-dump-ancil-murk-casim-opt-out|coma9-opt-out|scm-llcs-opt-out|3dte-seuk-opt-out)
                       # the optional outputs of the physics kernels and what is made from the fields of the end of the step (optional_diags.txt), each group in a file of
                       # its own, lfric_<group>.nc: averages over the first four steps, of 1ts values, or for the group rad of the radiation steps' values (the Fortran leaves
                       # those fields unset on the others). On glob-gal10-dump-ancil everything that Gregory-Rowntree convection and the UM microphysics give; on -murk-casim
                       # CASIM's reflectivity; on glob-coma9 CoMorph's diagnostics, scm-llcs Lambert-Lewis's, lam-3dte-seuk the HoC boundary layer's. Make the base case first.
                       # On glob-gal10-dump-ancil also -plev-opt-out, the mean sea level pressure, pressure levels and potential vorticity, and -plevclim-opt-out, the
                       # pressure levels as the climate files take them, with the others in the same step, which the Fortran then makes from the zeroed fields (N59).
                       # Fortran install/lfric_atm.xios-par-notrap (the parallel-NetCDF XIOS writes the UGRID files).
      case $t in
        gal10-dump-ancil-opt-out) c=glob-$t; groups="rad conv surface drag column refl" ;;
        gal10-dump-ancil-plev-opt-out) c=glob-$t; groups="pmsl plev pv" ;;
        gal10-dump-ancil-plevclim-opt-out) c=glob-$t; groups="plevclim plev" ;;
        gal10-dump-ancil-murk-casim-opt-out) c=glob-$t; groups="refl column" ;;
        coma9-opt-out) c=glob-$t; groups="comorph rad surface drag column refl" ;;
        scm-llcs-opt-out) c=$t; groups="llcs" ;;
        3dte-seuk-opt-out) c=lam-$t; groups="hoc column refl pmsl plev pv" ;;
      esac
      b=${c%-opt-out}; b=${b%-plev}; b=${b%-plevclim}; d=$R/atm/$c; mkdir -p "$d"
      for f in "$R/atm/$b"/mesh_*.nc "$R/atm/$b"/{configuration.nml,iodef.xml,case_info.txt}; do cp "$f" "$d/"; done
      for l in spec lut precalc dump fastj; do [ -L "$R/atm/$b/$l" ] && cp -P "$R/atm/$b/$l" "$d/"; done
      [ -e "$R/atm/$b/ancil" ] && ln -sfn "../$b/ancil" "$d/ancil"
      active=$(for g in $groups; do echo -n "'lfric_$g',"; done)
      $P "$d/configuration.nml" io.write_diag=.true. io.diag_active_files="${active%,}" io.write_initial=.false. io.checkpoint_write=.false. time.timestep_end="'4'"
      python3 -I - "$d" "$R/scripts/optional_diags.txt" "$R/src/lfric_apps/rose-stem/app/lfric_atm/file/axis_def_plev.xml" $groups <<'PY'
import re, sys
d, ids, plev, groups = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4:]
have = {}
for line in open(ids):
    if not line.startswith("#"):
        g, i = line.split()
        have.setdefault(g, []).append(i)
m = re.search(r"^\s*n_radstep\s*=\s*(\d+)", open(d + "/configuration.nml").read(), re.M)
n_radstep = int(m.group(1)) if m else 1
blk = ""
for g in groups:
    sample = 'freq_op="%dts" freq_offset="0ts"' % n_radstep if g == "rad" else 'freq_op="1ts"'
    blk += '      <file id="lfric_%s" name="lfric_%s" output_freq="4ts" convention="UGRID" enabled=".TRUE.">\n        <field_group operation="average" %s>\n' % (g, g, sample)
    seen = set()  # two fields of a file may not share a name (processed__sw_aer_optical_depth_rts and radiation__'s do): the second takes its id
    for i in have[g]:
        short = i.split("__")[1]
        blk += '          <field field_ref="%s"%s />\n' % (i, ' name="%s"' % i if short in seen else "")
        seen.add(short)
    blk += "        </field_group>\n      </file>\n\n"
s = open(d + "/iodef.xml").read()
k = s.index('      <file id="lfric_averages"')
s = s[:k] + blk + s[k:]
if {"plev", "plevclim", "pv"} & set(groups):  # the levels' axes that the base case's file does not have
    axes = re.findall(r'<axis id="(theta_levels|pressure_levels|pressure_levels_xi3)"[^>]*/>', open(plev).read())
    text = {a: re.search(r'<axis id="%s"[^>]*/>' % a, open(plev).read()).group(0) for a in axes}
    new = "".join("      %s\n" % t for a, t in text.items() if '<axis id="%s"' % a not in s)
    main = '<axis_definition src="../metadata/axis_def_main.xml"/>\n'
    assert len(text) == 3 and main in s
    if new:
        s = s.replace(main, main + "    <axis_definition>\n" + new + "    </axis_definition>\n", 1)
open(d + "/iodef.xml", "w").write(s)
with open(d + "/nc_bits_args.txt", "w") as f:
    f.write("# Files compared bit for bit by tests/run_regression.cmake (FILE then the arguments of tests/compare_nc_bits).\n")
    f.writelines("lfric_%s.nc --skip Mesh2d\n" % g for g in groups)
PY
      { echo "$b with optional diagnostics (groups $groups of optional_diags.txt), 4 steps, steps=4: see make_glob_cases.sh. Reference: run_atm.sh $c reference/install/lfric_atm.xios-par-notrap 1"
        echo "(the port needs LFRIC_UNVERIFIED=1 for these until they have been compared: unverified_diagnostics.inc)"; } >> "$d/case_info.txt" ;;
    gal10-dump-ancil-aero-out|gal10-dump-ancil-clim-aero-out|gal10-dump-ancil-caero-aero-out|gal10-dump-ancil-caero-nodust-aero-out|gal10-dump-ancil-nodust-aero-out)
                       # the GLOMAP and RADAER diagnostics in a lfric_aero file, on glob-gal10-dump-ancil (dust_and_clim: glomap_aerosol_alg and, a second time in
                       # the step, aerosol_ukca_alg), -clim (ukca; with the nucleation mode) and -caero, -caero-nodust (the aerosol mesh; make those cases first).
                       # 4ts averages of 1ts values (XIOS keeps the first send of a field in a step): every aerosol__ field the two algorithms write that the configuration has, the
                       # condensation nuclei and dust concentrations (not with the aerosol mesh: their grid is the prime mesh's; nor, on it, the climatology's
                       # fields) and the tropopause level; and, in an averaged group with freq_op 2ts and freq_offset 0ts (steps 1 and 3) as they are made on radiation steps only (n_radstep 2), the
                       # twelve modal optical depths. Fortran install/lfric_atm.xios-par-notrap (the parallel-NetCDF XIOS writes the UGRID file).
      b=${t%-aero-out}; d=$R/atm/glob-$t; mkdir -p "$d"
      for f in configuration.nml iodef.xml mesh_C12.nc mesh_C12_MG_l2.nc case_info.txt; do [ -f "$R/atm/glob-$b/$f" ] && cp "$R/atm/glob-$b/$f" "$d/"; done
      for l in spec lut precalc dump fastj; do [ -L "$R/atm/glob-$b/$l" ] && cp -P "$R/atm/glob-$b/$l" "$d/"; done
      ln -sfn ../glob-$b/ancil "$d/ancil"
      $P "$d/configuration.nml" io.write_diag=.true. io.diag_active_files="'lfric_aero'" io.write_initial=.false. io.checkpoint_write=.false.
      python3 -I - "$d/iodef.xml" $b <<'PY'
import sys
p, base = sys.argv[1:3]
s = open(p).read()
coarse, ukca = "-caero" in base, base.endswith("-clim")
clim = ["n_ait_sol", "ait_sol_su", "ait_sol_bc", "ait_sol_om", "n_acc_sol", "acc_sol_su", "acc_sol_bc", "acc_sol_om", "acc_sol_ss", "n_cor_sol",
        "cor_sol_su", "cor_sol_bc", "cor_sol_om", "cor_sol_ss", "n_ait_ins", "ait_ins_bc", "ait_ins_om"]
dust = ["n_acc_ins", "acc_ins_du", "n_cor_ins", "cor_ins_du"]
modes = ["ait_sol", "acc_sol", "cor_sol", "ait_ins", "acc_ins", "cor_ins"]
derived = ["%s_%s" % (q, m) for q in ("drydp", "rhopar") for m in modes] + ["wetdp_" + m for m in modes[:3]]
derived += ["pvol_" + v for v in ("wat_ait_sol", "wat_acc_sol", "wat_cor_sol", "su_ait_sol", "bc_ait_sol", "om_ait_sol", "su_acc_sol", "bc_acc_sol", "om_acc_sol",
                                  "ss_acc_sol", "su_cor_sol", "bc_cor_sol", "om_cor_sol", "ss_cor_sol", "bc_ait_ins", "om_ait_ins", "du_acc_ins", "du_cor_ins")]
ccn = ["ccn_number_conc_3nm", "ccn_number_conc_30nm", "ccn_number_conc_50nm", "mconc_du_acc_ins", "mconc_du_cor_ins"]
ids = dust + ["cloud_drop_no_conc"]
if not coarse:
    ids += clim + derived + ccn
if ukca:
    ids += ["n_nuc_sol", "nuc_sol_su", "nuc_sol_om"]
depths = ["%s_ukca_%s" % (q, m) for m in modes for q in ("aod", "aaod")]
f = '          <field field_ref="%s" />\n'
blk = '      <file id="lfric_aero" name="lfric_aero" output_freq="4ts" convention="UGRID" enabled=".TRUE.">\n        <field_group operation="average" freq_op="1ts">\n'
blk += "".join(f % ("aerosol__" + i) for i in ids) + f % "processed__trop_level"
blk += '        </field_group>\n        <field_group operation="average" freq_op="2ts" freq_offset="0ts">\n'
blk += "".join(f % ("aerosol__" + i) for i in depths) + '        </field_group>\n      </file>\n\n'
k = s.index('      <file id="lfric_averages"')
s = s[:k] + blk + s[k:]
# the grids of the optical depths and the tropopause level (var_face, var_face_aod_wavel); the aerosol mesh's cases have theirs
if "grid_def_radaer" not in s:
    g = '<grid_definition src="../metadata/grid_def_main.xml"/>'
    assert g in s
    s = s.replace(g, g + '\n    <grid_definition src="../metadata/grid_def_radaer_ctl.xml"/>')
open(p, "w").write(s)
PY
      echo "glob-$b with the GLOMAP and RADAER diagnostics written to lfric_aero.nc (4ts averages): see make_glob_cases.sh. Reference: run_atm.sh glob-$t reference/install/lfric_atm.xios-par-notrap 1" >> "$d/case_info.txt"
      echo "# Files compared bit for bit by tests/run_regression.cmake (FILE then the arguments of tests/compare_nc_bits).
lfric_aero.nc --skip Mesh2d --skip multigrid_l2" > "$d/nc_bits_args.txt" ;;
    gal10-dump-ancil-murk-3d-out)   # glob-gal10-dump-ancil-murk with write_diag on and the murk itself (aerosol__murk, a 3D field) in a lfric_murk file:
                       # output_diags_for_bl_extra writes the whole murk when it is sampled; 4ts average, written to lfric_murk.nc. Fortran install/lfric_atm.xios-par-notrap.
      b=gal10-dump-ancil-murk; d=$R/atm/glob-$t; mkdir -p "$d"
      for f in configuration.nml iodef.xml mesh_C12.nc case_info.txt; do cp "$R/atm/glob-$b/$f" "$d/"; done
      for l in spec lut precalc dump ancil; do [ -e "$R/atm/glob-$b/$l" ] && cp -P "$R/atm/glob-$b/$l" "$d/"; done
      $P "$d/configuration.nml" io.write_diag=.true. io.diag_active_files="'lfric_murk'" io.write_initial=.false.
      python3 -I - "$d/iodef.xml" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
blk = '      <file id="lfric_murk" name="lfric_murk" output_freq="4ts" convention="UGRID" enabled=".TRUE.">\n        <field_group operation="average" freq_op="1ts">\n'
blk += '          <field field_ref="aerosol__murk" />\n        </field_group>\n      </file>\n\n'
k = s.index('      <file id="lfric_averages"')
open(p, 'w').write(s[:k] + blk + s[k:])
PY
      { echo "glob-$b with the 3D murk written: $(head -1 "$R/atm/glob-$b/case_info.txt")"
        echo "reference made with install/lfric_atm.xios-par-notrap, 1 rank: run_atm.sh glob-$t reference/install/lfric_atm.xios-par-notrap 1"
        echo "changes from glob-$b: io.write_diag=.true., io.diag_active_files='lfric_murk' (new in iodef.xml: 4ts average of aerosol__murk), io.write_initial=.false."; } >> "$d/case_info.txt"
      echo "# Files compared bit for bit by tests/run_regression.cmake (FILE then the arguments of tests/compare_nc_bits).
lfric_murk.nc --skip Mesh2d" > "$d/nc_bits_args.txt" ;;
    gal10-stph)   # as gal10 with the climate configurations' stochastic physics (SKEB and SPT, lowres_stp opt), ensemble member 0
      ATM_EXTRA_OPTS=l70_40km,no_aerosol,lowres_stp mk gal10-stph nwp_gal10-C12 4
      $P "$R/atm/glob-gal10-stph/configuration.nml" \
        orography.orog_init_option="'none'" \
        ideal_surface.surf_tile_fracs=0.1,0.1,0.1,0.05,0.05,0.0,0.0,0.1,0.0,0.5,0.0 \
        ideal_surface.surf_tile_temps=290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,300.0,265.0 \
        section_choice.stochastic_physics="'um'" physics.stochastic_physics_placement="'fast'" \
        stochastic_physics.ens_memb=0 stochastic_physics.use_skeb=.true. stochastic_physics.use_spt=.true. \
        stochastic_physics.skeb_add_increments=.true. stochastic_physics.skeb_br=0.03 \
        stochastic_physics.skeb_convective_dissipation=.true. stochastic_physics.skeb_convective_dissipation_factor=1.0 \
        stochastic_physics.skeb_convective_dissipation_modulation=.true. stochastic_physics.skeb_decorrelation_time=2.00e+4 \
        stochastic_physics.skeb_div_du="'fd'" stochastic_physics.skeb_level_bottom=2 stochastic_physics.skeb_level_bottom_cap=2 \
        stochastic_physics.skeb_level_top=50 stochastic_physics.skeb_n_smoothing_iters=3 \
        stochastic_physics.skeb_numerical_dissipation="'fd'" stochastic_physics.skeb_numerical_dissipation_factor=2.0 \
        stochastic_physics.skeb_rot_du="'fd'" stochastic_physics.skeb_total_backscatter=1.00e-4 \
        stochastic_physics.spt_add_increments=.true. stochastic_physics.spt_convection_cfl_limit=.true. \
        stochastic_physics.spt_decorrelation_time=2.00e+4 stochastic_physics.spt_level_begin_tapering_bottom=15 \
        stochastic_physics.spt_level_begin_tapering_top=41 stochastic_physics.spt_level_bottom=9 \
        stochastic_physics.spt_level_top=45 stochastic_physics.spt_moisture_conservation=.true. \
        stochastic_physics.spt_mse_conservation=.true. stochastic_physics.spt_n_smoothing_iters=3 \
        stochastic_physics.spt_orog_forcing_pattern_thresh=0.5 stochastic_physics.spt_stddev_convection=1.73 \
        stochastic_physics.spt_stddev_microphysics=1.73 stochastic_physics.spt_stddev_orog_thres=500. \
        stochastic_physics.spt_stddev_radiation=1.73 stochastic_physics.spt_use_convection=.true. \
        stochastic_physics.spt_use_microphysics=.true. stochastic_physics.spt_use_radiation=.true. ;;
    gal10-ckpt-w4|gal10-ckpt-w5|gal10-ckpt-r4|gal10-ckpt-r5|gal10-ckpt-w4-mpi6|gal10-ckpt-w5-mpi6|gal10-ckpt-r4-mpi6|gal10-ckpt-r5-mpi6)   # checkpoint and restart of glob-gal10 (same configuration.nml and iodef.xml, mesh and
                   # spectra): -w4 and -w5 write a checkpoint at the end of step 4 / 5 (checkpoint_write, stem restart_gal10; step 5 also carries the
                   # reference-state and *_rts fields, which depend on the run's first/last step), compared bit for bit with the Fortran's file
                   # (nc_bits_args.txt). -r4 and -r5 restart from the Fortran's checkpoint of step 4 / 5 (checkpoint_read, timestep_start 5 / 6,
                   # timestep_end 8): the log and checksums must equal the Fortran restart's (which equals the Fortran straight run's: verified
                   # to 8 steps). The checkpoint (restart_gal10_*.nc, git-ignored) is the Fortran's -w file, listed in restart_in.txt; a test whose
                   # checkpoint is absent is skipped. Fortran: run_atm.sh glob-<case>, then copy the -w4 / -w5 checkpoint into -r4 / -r5 and run those.
      d=$R/atm/glob-$t; mkdir -p "$d"
      for f in iodef.xml mesh_C12.nc configuration.nml; do cp "$R/atm/glob-gal10/$f" "$d/"; done
      cp -P "$R/atm/glob-gal10/spec" "$d/"
      # -mpi6: the same on 6 ranks (one panel each), Fortran lfric_atm.xios-par-notrap (the parallel-NetCDF XIOS; the trapping build
      # dies writing an axis in a read-then-write run): run_atm.sh glob-<case> reference/install/lfric_atm.xios-par-notrap 6. The
      # checkpoint is one file, as on 1 rank; its comparison is the same. -r*-mpi6 restart from the Fortran's -w*-mpi6 file.
      case $t in
        gal10-ckpt-w4*) st=4; ts=1; $P "$d/configuration.nml" files.checkpoint_stem_name="'restart_gal10'" io.checkpoint_write=.true. time.timestep_end="'4'"
                       echo "restart_gal10_0000000004.nc" > "$d/nc_bits_args.txt" ;;
        gal10-ckpt-w5*) st=5; ts=1; $P "$d/configuration.nml" files.checkpoint_stem_name="'restart_gal10'" io.checkpoint_write=.true. time.timestep_end="'5'"
                       echo "restart_gal10_0000000005.nc" > "$d/nc_bits_args.txt" ;;
        gal10-ckpt-r4*) st=4; $P "$d/configuration.nml" files.checkpoint_stem_name="'restart_gal10'" io.checkpoint_read=.true. time.timestep_start="'5'" time.timestep_end="'8'"
                       echo "restart_gal10_0000000004.nc" > "$d/restart_in.txt" ;;
        gal10-ckpt-r5*) st=5; $P "$d/configuration.nml" files.checkpoint_stem_name="'restart_gal10'" io.checkpoint_read=.true. time.timestep_start="'6'" time.timestep_end="'8'"
                       echo "restart_gal10_0000000005.nc" > "$d/restart_in.txt" ;;
      esac
      case $t in
        *-mpi6) echo "glob-gal10 with checkpoint/restart (step $st) on 6 ranks: see make_glob_cases.sh. run_atm.sh glob-$t reference/install/lfric_atm.xios-par-notrap 6" > "$d/case_info.txt" ;;
        *)      echo "glob-gal10 with checkpoint/restart (step $st): see make_glob_cases.sh. 1 rank, run_atm.sh glob-$t" > "$d/case_info.txt" ;;
      esac ;;
    gal10-dump-fields-ckpt-w2|gal10-dump-fields-ckpt-r2|gal10-dump-ancil-nodust-ckpt-w2|gal10-dump-ancil-nodust-ckpt-w3|gal10-dump-ancil-nodust-ckpt-r2|gal10-dump-ancil-nodust-ckpt-r3|gal10-stph-ckpt-w2|gal10-stph-ckpt-w3|gal10-stph-ckpt-r2|gal10-stph-ckpt-r3|gal10-clim-ckpt-w2|gal10-clim-ckpt-w3|gal10-clim-ckpt-r2|gal10-clim-ckpt-r3|gal10-ageenc-ckpt-w2|gal10-ageenc-ckpt-w3|gal10-ageenc-ckpt-r2|gal10-ageenc-ckpt-r3|gal10-dump-ancil-ckpt-w2|gal10-dump-ancil-ckpt-w3|gal10-dump-ancil-ckpt-r2|gal10-dump-ancil-ckpt-r3|gal10-dump-ancil-murk-upd-ckpt-w2|gal10-dump-ancil-murk-upd-ckpt-w3|gal10-dump-ancil-murk-upd-ckpt-r2|gal10-dump-ancil-murk-upd-ckpt-r3|gal10-casim-ukca-ckpt-w2|gal10-casim-ukca-ckpt-w3|gal10-casim-ukca-ckpt-r2|gal10-casim-ukca-ckpt-r3|gal10-dump-strattrop-ckpt-w4|gal10-dump-strattrop-ckpt-w5|gal10-dump-strattrop-ckpt-r4|gal10-dump-strattrop-ckpt-r5|gal10-dump-strattrop-ckpt-w6|gal10-clim-cosp-ckpt-w2|gal10-clim-cosp-ckpt-w3|gal10-clim-cosp-ckpt-r2|gal10-clim-cosp-ckpt-r3)   # checkpoint and restart of glob-gal10-stph (SPT and SKEB, ensemble member 0)
                   # and of glob-gal10-clim (climate: stochastic physics, energy correction, age of air, GLOMAP climatology), and of
                   # glob-gal10-ageenc (glob-gal10 with the age-of-air tracer and the energy correction (apply, reset every hour) on):
                   # as gal10-ckpt-*, but the checkpoint (stem restart_gal10_stph) is written at the end of step 2 / 3 and holds the random seed
                   # and the SPT and SKEB spectral arrays; -r2 / -r3 restart from the Fortran's file to step 4. (reference_reset_time is two steps,
                   # so step 3 also carries the reference-state fields.)
      b=${t%%-ckpt*}; bb=$b; [ "$b" = gal10-ageenc ] && bb=gal10; d=$R/atm/glob-$t; mkdir -p "$d"
      for f in iodef.xml mesh_C12.nc configuration.nml; do cp "$R/atm/glob-$bb/$f" "$d/"; done
      for l in spec lut precalc; do [ -L "$R/atm/glob-$bb/$l" ] && cp -P "$R/atm/glob-$bb/$l" "$d/"; done
      if [ "$b" = gal10-dump-ancil ] || [ "$b" = gal10-dump-ancil-nodust ] || [ "$b" = gal10-dump-fields ] || [ "$b" = gal10-dump-strattrop ] || [ "$b" = gal10-dump-ancil-murk-upd ]; then
        # the start dump (init_option fd_start_dump) with the stand-in ancillaries (ancil_option fixed): the -w case reads both; a restart
        # (checkpoint_read) takes the prognostics from the checkpoint, reads no dump and, with ancil_option fixed, no ancillaries
        # (gungho_init_fields_mod.X90 396-408), but the links stay so that the case is the same configuration
        ln -sfn ../glob-$b/ancil "$d/ancil"; cp -P "$R/atm/glob-$b/dump" "$d/"; [ -L "$R/atm/glob-$b/fastj" ] && cp -P "$R/atm/glob-$b/fastj" "$d/"
        # the aerosol checkpoint fields' "_cf" grids (var_full_face_grid_cf) come from grid_def_radaer_ctl.xml, which the NWP iodef lacks
        sed -i 's|^\( *\)<grid_definition src="../metadata/grid_def_main.xml"/>|&\n\1<grid_definition src="../metadata/grid_def_radaer_ctl.xml"/>|' "$d/iodef.xml"
      fi
      [ "$b" = gal10-ageenc ] && $P "$d/configuration.nml" transport.transport_ageofair=.true. energy_correction.encorr_usage="'apply'" energy_correction.reset_hours=1
      if [ "$b" = gal10-casim-ukca ] || [ "$b" = gal10-clim-cosp ]; then   # (glob-gal10-casim-ukca: the climate configuration with CASIM; glob-gal10-clim-cosp: with COSP and its lfric_cosp file; the same iodef change as gal10-clim)
        sed -i 's|^\( *\)<grid_definition src="../metadata/grid_def_main.xml"/>|&\n\1<grid_definition src="../metadata/grid_def_radaer_ctl.xml"/>|' "$d/iodef.xml"
      fi
      if [ "$b" = gal10-clim ]; then
        # the climate suites' iodef includes grid_def_radaer_ctl.xml, which defines the "_cf" grids of the aerosol fields (var_full_face_grid_cf) the
        # checkpoint needs; the shared glob-gal10-clim/iodef.xml (the nwp one) lacks it. COSP is off (its fields are not checkpointed by the port).
        cp -L "$R/atm/glob-gal10-clim/iodef.xml" "$d/iodef.xml"
        sed -i 's|^\( *\)<grid_definition src="../metadata/grid_def_main.xml"/>|&\n\1<grid_definition src="../metadata/grid_def_radaer_ctl.xml"/>|' "$d/iodef.xml"
        $P "$d/configuration.nml" cosp.l_cosp=.false.
      fi
      n=${t: -1}; stem=restart_${b//-/_}; w=${stem}_$(printf %010d $n).nc
      case $t in
        *-w*) $P "$d/configuration.nml" files.checkpoint_stem_name="'$stem'" io.checkpoint_write=.true. time.timestep_end="'$n'"
              echo "$w" > "$d/nc_bits_args.txt" ;;
        *-r*) $P "$d/configuration.nml" files.checkpoint_stem_name="'$stem'" io.checkpoint_read=.true. time.timestep_start="'$((n+1))'" time.timestep_end="'$(case $b in gal10-dump-strattrop|gal10-dump-ancil-murk-upd) echo 8 ;; *) echo 4 ;; esac)'"
              echo "$w" > "$d/restart_in.txt" ;;
      esac
      echo "glob-$b with checkpoint/restart (step $n): see make_glob_cases.sh. 1 rank, run_atm.sh glob-$t (Fortran lfric_atm.fast-debug; the -r case reads the -w case's checkpoint, copied in)" > "$d/case_info.txt" ;;
    gal10-dump-fields-ckpt-w2-mpi6|gal10-dump-fields-ckpt-r2-mpi6|gal10-dump-ancil-nodust-ckpt-w2-mpi6|gal10-dump-ancil-nodust-ckpt-w3-mpi6|gal10-dump-ancil-nodust-ckpt-r2-mpi6|gal10-dump-ancil-nodust-ckpt-r3-mpi6|gal10-dump-ancil-ckpt-w2-mpi6|gal10-dump-ancil-ckpt-w3-mpi6|gal10-dump-ancil-ckpt-r2-mpi6|gal10-dump-ancil-ckpt-r3-mpi6|gal10-casim-ukca-ckpt-w2-mpi6|gal10-casim-ukca-ckpt-w3-mpi6|gal10-casim-ukca-ckpt-r2-mpi6|gal10-casim-ukca-ckpt-r3-mpi6|gal10-clim-cosp-ckpt-w2-mpi6|gal10-clim-cosp-ckpt-w3-mpi6|gal10-clim-cosp-ckpt-r2-mpi6|gal10-clim-cosp-ckpt-r3-mpi6|gal10-dump-strattrop-ckpt-w4-mpi6|gal10-dump-strattrop-ckpt-w5-mpi6|gal10-dump-strattrop-ckpt-r4-mpi6|gal10-dump-strattrop-ckpt-r5-mpi6)   # the start-dump + ancillaries
                   # checkpoint/restart cases on 6 ranks (one panel each): the 1-rank case's configuration, iodef.xml, mesh, links and checkpoint
                   # lists, with the 6-rank ancil/ (NetCDF-4 copies, glob-gal10-dump-ancil-mpi6). Fortran lfric_atm.xios-par-notrap on 6 ranks:
                   # run_atm.sh glob-<case> reference/install/lfric_atm.xios-par-notrap 6; the -r cases read the -w case's checkpoint (copied in).
      b=${t%-mpi6}; d=$R/atm/glob-$t; mkdir -p "$d"
      for f in configuration.nml iodef.xml mesh_C12.nc nc_bits_args.txt restart_in.txt; do [ -f "$R/atm/glob-$b/$f" ] && cp "$R/atm/glob-$b/$f" "$d/"; done
      for l in lut precalc spec dump fastj; do [ -L "$R/atm/glob-$b/$l" ] && cp -P "$R/atm/glob-$b/$l" "$d/"; done
      [ -e "$R/atm/glob-$b/ancil" ] && ln -sfn ../glob-${b%%-ckpt*}-mpi6/ancil "$d/ancil"   # (gal10-dump-ancil, gal10-dump-strattrop: the 6-rank cases' NetCDF-4 ancil/)
      echo "glob-${b%%-ckpt*} with checkpoint/restart on 6 ranks: see make_glob_cases.sh. run_atm.sh glob-$t reference/install/lfric_atm.xios-par-notrap 6 (the -r case reads the -w case's checkpoint, copied in)" > "$d/case_info.txt" ;;
    gal10-stph-fe-nd|gal10-stph-fe-rot|gal10-stph-fe-div|gal10-stph-fe-all|gal10-stph-fe-all-np6)   # glob-gal10-stph with the finite-element SKEB options:
                   # numerical dissipation 'fe' (nd), rotational increments 'fe' (rot), divergent increments 'fe' (div), all three (all;
                   # -np6: all three on 6 ranks, one panel each). Same mesh and iodef as the finite-difference case.
      d=$R/atm/glob-$t; mkdir -p "$d"
      for f in iodef.xml mesh_C12.nc configuration.nml; do cp "$R/atm/glob-gal10-stph/$f" "$d/"; done
      cp -P "$R/atm/glob-gal10-stph/spec" "$d/"
      case $t in
        gal10-stph-fe-nd)  fe="numerical_dissipation" ;;
        gal10-stph-fe-rot) fe="rot_du" ;;
        gal10-stph-fe-div) fe="div_du" ;;
        *)                 fe="numerical_dissipation rot_du div_du" ;;
      esac
      args=(); for o in $fe; do args+=("stochastic_physics.skeb_$o='fe'"); done
      $P "$d/configuration.nml" "${args[@]}"
      echo "glob-gal10-stph with the finite-element SKEB option(s): $fe (skeb_main_alg_mod.x90: skeb_ndisp_alg; the projection to W1V and strong curl; the weak gradient and a mass-matrix solve, in place of the finite-difference ones)" > "$d/case_info.txt"
      r=1; [ "$t" = gal10-stph-fe-all-np6 ] && r=6
      { echo "same as glob-gal10-stph (nwp_gal10 C12 L70, analytic start, no aerosol, 4 steps of 1800 s, SPT and SKEB with the climate suites' lowres_stp settings, ensemble member 0) except skeb_$(echo $fe | sed 's/ /, skeb_/g') = 'fe'"
        echo "reference made with install/lfric_atm.fast-debug on $r rank(s): run_atm.sh glob-$t <reference>/install/lfric_atm.fast-debug $r"
        [ $r = 6 ] && echo "note: the 1-rank and 6-rank Fortran runs differ from each other (UPSTREAM_ISSUES N14), so this case has its own 6-rank reference (PET0.lfric_atm.Log is committed)"; } >> "$d/case_info.txt" ;;
    ral4-seuk|ral4_ens-seuk|ral4_mixmol-seuk|ral4-tr_bdf2-seuk|ral_dev-seuk|3dte-seuk)
                 # the rose-stem tasks on the seuk_MG rotated spherical LAM (onion-layer boundaries), analytic start and
                 # LBCs, no aerosol, flat orography and radiation (the dump, ancils and horizon angles are Met Office
                 # data); as lam-<task>
      CASE_PREFIX=lam ATM_EXTRA_OPTS=no_aerosol mk "$t" "${t}_MG" 4
      $P "$R/atm/lam-$t/configuration.nml" \
        orography.orog_init_option="'none'" radiation.topography="'flat'" \
        initialization.lbc_option="'analytic'" boundaries.output_lbcs=.false. initial_wind.u0=5.0 initial_wind.v0=2.0 \
        ideal_surface.surf_tile_fracs=0.1,0.1,0.1,0.05,0.05,0.0,0.0,0.1,0.0,0.5,0.0 \
        ideal_surface.surf_tile_temps=290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,300.0,265.0
      ;;
    ral4-murk-seuk)  # lam-ral4-seuk with the suite's `murk` opt (the ral4-uk_MG task: murk_prognostic, murk_visibility, murk_source_scaling 1) and the
                     # aerosol the opt needs: aerosol 'um' (ral4's glomap_mode 'climatology' with RADAER), since the Fortran initialises murk only inside
                     # its aerosol_um branch (UPSTREAM_ISSUES N23). The murk emission and the aerosol climatology are ancillaries, so ancil_option is the
                     # suite's 'fixed' (read once at the start, interpolated to the start date; the start dump's static fields are not read with
                     # init_option 'analytic'): stand-ins from make_standin_ancils.py on the seuk_MG mesh (ours, synthetic; git-ignored ancil/).
                     # Everything else as lam-ral4-seuk: analytic start and LBCs, flat orography and radiation.
                     # NOT RUNNABLE in the Fortran: with init_option 'analytic' the ancillaries cannot be read ("No 64-bit field [tstar_sea] in field
                     # collection fd_fields"), and with ancil_option 'none' murk_source is unset (SIGFPE, UPSTREAM_ISSUES N39). Kept as the recipe for a
                     # limited-area murk case once a seuk start dump is available; the global gal10-dump-ancil-murk cases are the ported checks.
      CASE_PREFIX=lam ATM_EXTRA_OPTS=murk mk ral4-murk-seuk ral4-seuk_MG ${MURK_STEPS:-4}
      d=$R/atm/lam-ral4-murk-seuk
      $P "$d/configuration.nml" \
        orography.orog_init_option="'none'" radiation.topography="'flat'" \
        initialization.lbc_option="'analytic'" boundaries.output_lbcs=.false. initial_wind.u0=5.0 initial_wind.v0=2.0 \
        ideal_surface.surf_tile_fracs=0.1,0.1,0.1,0.05,0.05,0.0,0.0,0.1,0.0,0.5,0.0 \
        ideal_surface.surf_tile_temps=290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,290.0,300.0,265.0 \
        initialization.ancil_option="'fixed'" files.ancil_directory="'ancil'" \
        files.aerosols_ancil_path="'aerosol_clims/glomap/qrclim.aerosols70.fixed'" files.ozone_ancil_path="'ozone/sparc/1994-2005/qrclim.ozone_L70_O70'" \
        files.plant_func_ancil_path="'vegetation/func_type_modis/qrparm.veg.func.fixed'" files.sea_ancil_path="'general_sea/GlobColour/qrclim.sea'" \
        files.sea_ice_ancil_path="'sstice/hadisst_6190/qrclim.sstice_ice'" files.sst_ancil_path="'sstice/hadisst_6190/qrclim.sstice_sst'"
      python3 -I - "$d/iodef.xml" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
f = "../../src/lfric_apps/rose-stem/app/lfric_atm/file/"
g = '<grid_definition src="../metadata/grid_def_main.xml"/>'
assert g in s
s = s.replace(g, g + '\n    <grid_definition src="../metadata/grid_def_aero_ctl.xml"/>')
fd = '<field_definition src="../metadata/field_def_initial_diags.xml"/>'
assert fd in s
s = s.replace(fd, fd + "".join('\n    <file_definition src="%s%s"/>' % (f, n) for n in
              ("file_def_ancil_main.xml", "file_def_ancil_gal.xml", "file_def_ancil_hadisst.xml")))
open(p, "w").write(s)
PY
      python3 -I "$R/scripts/make_standin_ancils.py" "$d" "$d/mesh_seuk_MG.nc" --murk
      radaer_data lam-ral4-murk-seuk ;;
    ral4-var_seuk)  # lam-ral4-seuk on the stretched ("inflation") 64x64 variable-resolution mesh of rose-stem's var_seuk.
                    # The mesh is make_rose_stem_mesh.sh var_seuk with the seuk_MG multigrid chain (dynamics:multigrid_l1..l3,
                    # 32/16/8 cells) and the LBC mesh (rim depth 4) added to mesh-var_seuk/mesh_generation.nml, which the
                    # stock var_seuk (a single mesh, made for um2lfric) lacks; see mesh-var_seuk/mesh_generation_single.nml
      d=$R/atm/lam-ral4-var_seuk; mkdir -p "$d"
      cp "$R"/atm/lam-ral4-seuk/{case_info.txt,configuration.nml,iodef.xml} "$R"/mesh-var_seuk/mesh_var_seuk.nc "$d/"
      ln -sfn ../../src/socrates/data/spectra/ga9 "$d/spec"
      sed -i 's/mesh_seuk_MG/mesh_var_seuk/g; s/opts=seuk_MG/opts=var_seuk/' "$d/case_info.txt"
      $P "$d/configuration.nml" base_mesh.file_prefix="'mesh_var_seuk'" ;;
    ral4-lbcfile-seuk)  # lam-ral4-seuk with the LBCs read from a file (lbc_option 'um2lfric_file', the rose-stem seuk_MG setting) instead of
                        # analytic: our stand-in file (make_standin_lbcs.py: the suite's file layout, synthetic values), 5 records 150 s apart
                        # from the start, 8 steps of 60 s, and the file's output_freq 4mi (the window of records is re-read at 240 and 480 s)
      d=$R/atm/lam-ral4-lbcfile-seuk; mkdir -p "$d"
      cp "$R"/atm/lam-ral4-seuk/{case_info.txt,configuration.nml,iodef.xml,mesh_seuk_MG.nc} "$d/"
      ln -sfn ../../src/socrates/data/spectra/ga9 "$d/spec"
      sed -i 's/steps=4/steps=8/' "$d/case_info.txt"
      $P "$d/configuration.nml" initialization.lbc_option="'um2lfric_file'" files.lbc_directory="'lbc'" files.lbc_filename="'alabc_lfric'" \
        time.timestep_end="'8'" aerosol.murk_lbc=.false.   # (the semi-implicit step reads aerosol.murk_lbc with um2lfric LBCs, and the no_aerosol opt leaves out the namelist)
      sed 's/output_freq="1h"/output_freq="4mi"/' "$R/src/lfric_apps/rose-stem/app/lfric_atm/file/file_def_lbcs.xml" > "$d/file_def_lbcs.xml"
      python3 -I - "$d/iodef.xml" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
fd = '<field_definition src="../metadata/field_def_lbc_diags.xml"/>'
assert fd in s
open(p, "w").write(s.replace(fd, fd + '\n    <file_definition src="file_def_lbcs.xml"/>'))
PY
      python3 -I "$R/scripts/make_standin_lbcs.py" "$d" "$d/mesh_seuk_MG.nc" ;;
    3dte-seuk-ckpt-w3|3dte-seuk-ckpt-r3|ral4_ens-seuk-ckpt-w3|ral4_ens-seuk-ckpt-r3|ral4-lbcfile-seuk-ckpt-w3|ral4-lbcfile-seuk-ckpt-w4|ral4-lbcfile-seuk-ckpt-r3|ral4-lbcfile-seuk-ckpt-r4|ral4-seuk-ckpt-w3|ral4-seuk-ckpt-w4|ral4-seuk-ckpt-r3|ral4-seuk-ckpt-r4)
                   # (3dte: the HoC boundary layer's fields; ral4_ens: the seed of a run with random parameters, which a restart makes again)
                   # checkpoint and restart of the seuk_MG LAM: lam-ral4-lbcfile-seuk (LBCs from the stand-in file: no LBC field is checkpointed, a restart
                   # reads the file at the restart date) and lam-ral4-seuk (analytic LBCs: the lbc_* and boundary_* fields are checkpointed, 8 steps of 60 s).
                   # -w3 / -w4 write a checkpoint at the end of step 3 / 4 (stem restart_lam_<case>), -r3 / -r4 restart from the Fortran's file to step 8.
      b=lam-${t%%-ckpt*}; n=${t: -1}; d=$R/atm/lam-$t; mkdir -p "$d"
      for f in case_info.txt configuration.nml iodef.xml mesh_seuk_MG.nc file_def_lbcs.xml; do [ -f "$R/atm/$b/$f" ] && cp "$R/atm/$b/$f" "$d/"; done
      cp -P "$R/atm/$b/spec" "$d/"
      if [ -d "$R/atm/$b/lbc" ]; then mkdir -p "$d/lbc"; ln -sfn ../../$b/lbc/alabc_lfric.nc "$d/lbc/alabc_lfric.nc"; fi
      stem=restart_${b//-/_}; w=${stem}_$(printf %010d $n).nc
      case $t in
        *-w*) $P "$d/configuration.nml" files.checkpoint_stem_name="'$stem'" io.checkpoint_write=.true. time.timestep_end="'$n'"
              echo "$w" > "$d/nc_bits_args.txt" ;;
        *-r*) $P "$d/configuration.nml" files.checkpoint_stem_name="'$stem'" io.checkpoint_read=.true. time.timestep_start="'$((n+1))'" time.timestep_end="'8'"
              echo "$w" > "$d/restart_in.txt" ;;
      esac
      echo "$b with checkpoint/restart (step $n): see make_glob_cases.sh. 1 rank, run_atm.sh lam-$t (Fortran lfric_atm.fast-debug; the -r case reads the -w case's checkpoint, copied in)" >> "$d/case_info.txt" ;;
    ral4-lbcfile-seuk-ckpt-w3-mpi6|ral4-lbcfile-seuk-ckpt-w4-mpi6|ral4-lbcfile-seuk-ckpt-r3-mpi6|ral4-lbcfile-seuk-ckpt-r4-mpi6|ral4-seuk-ckpt-w3-mpi6|ral4-seuk-ckpt-w4-mpi6|ral4-seuk-ckpt-r3-mpi6|ral4-seuk-ckpt-r4-mpi6)
                   # NOT RUNNABLE: the Fortran cannot partition the 64x64 seuk_MG mesh on 6 ranks (UPSTREAM_ISSUES N46); kept to reproduce that failure.
                   # the seuk_MG limited-area checkpoint and restart cases on 6 ranks (planar partitioner, panel_decomposition 'auto'): the 1-rank case's
                   # files (configuration.nml, iodef.xml, mesh, file_def_lbcs.xml), the LBC file converted to NetCDF-4 (nccopy -k 4, for the parallel-NetCDF XIOS).
                   # Fortran reference/install/lfric_atm.xios-par-notrap, 6 ranks: run_atm.sh lam-<case> <absolute path of the binary> 6. The -r cases read the
                   # -w case's checkpoint (6-rank run, one file), copied in.
      b=${t%-mpi6}; d=$R/atm/lam-$t; mkdir -p "$d"
      for f in case_info.txt configuration.nml iodef.xml mesh_seuk_MG.nc file_def_lbcs.xml nc_bits_args.txt restart_in.txt; do [ -f "$R/atm/lam-$b/$f" ] && cp "$R/atm/lam-$b/$f" "$d/"; done
      cp -P "$R/atm/lam-$b/spec" "$d/"
      if [ -d "$R/atm/lam-$b/lbc" ]; then mkdir -p "$d/lbc"; nccopy -k 4 "$R/atm/lam-$b/lbc/alabc_lfric.nc" "$d/lbc/alabc_lfric.nc" || exit 1; fi
      echo "lam-$b on 6 ranks: see make_glob_cases.sh. run_atm.sh lam-$t reference/install/lfric_atm.xios-par-notrap 6 (the -r case reads the -w case's checkpoint, copied in; lbc/ is the 1-rank case's file in NetCDF-4)" >> "$d/case_info.txt" ;;
    ral4-lbcfile-2T-seuk)  # ral4-lbcfile-seuk on 8 ranks (as lam-ral4-2T-seuk: 8 ranks, 2 threads; the same partitioning namelist): the 1-rank case's
                           # configuration.nml, iodef.xml, file_def_lbcs.xml and mesh, its LBC file converted to NetCDF-4 (nccopy -k 4: the parallel-NetCDF
                           # XIOS opens a file on several ranks with nc_open_par, which refuses NetCDF classic). The Fortran must be
                           # reference/install/lfric_atm.xios-par: run_atm.sh lam-ral4-lbcfile-2T-seuk reference/install/lfric_atm.xios-par 8 (OMP_NUM_THREADS=2).
      b=$R/atm/lam-ral4-lbcfile-seuk; d=$R/atm/lam-ral4-lbcfile-2T-seuk; mkdir -p "$d/lbc"
      cp "$b"/{case_info.txt,configuration.nml,iodef.xml,file_def_lbcs.xml,mesh_seuk_MG.nc} "$d/"
      cp -P "$b/spec" "$d/"
      nccopy -k 4 "$b/lbc/alabc_lfric.nc" "$d/lbc/alabc_lfric.nc" || exit 1
      printf '%s\n' "ral4-lbcfile-2T-seuk: lam-ral4-lbcfile-seuk (same configuration.nml, iodef.xml, file_def_lbcs.xml, mesh) on 8 ranks with 2 threads, 8 steps of 60 s" \
        "Fortran binary: reference/install/lfric_atm.xios-par (parallel-NetCDF XIOS; run_atm.sh lam-ral4-lbcfile-2T-seuk \"\" 8, OMP_NUM_THREADS=2)" \
        "change from the 1-rank case: lbc/alabc_lfric.nc is the same stand-in file converted with nccopy -k 4 (NetCDF-4: nc_open_par refuses classic); git-ignored" >> "$d/case_info.txt" ;;
    gal10-nudge-newtonian-mpi6|gal10-nudge-spectral-mpi6|gal10-nudge-newtonian-coarse-mpi6|gal10-nudge-spectral-coarse-mpi6|gal10-nudge-newtonian-coarse-r3-mpi6|gal10-nudge-newtonian-coarse-r2-mpi6|gal10-nudge-newtonian-coarse-orog-mpi6|gal10-nudge-spectral-coarse-r3-mpi6|gal10-nudge-spectral-coarse-r2-mpi6|gal10-nudge-spectral-coarse-orog-mpi6)   # a nudging case on 6 ranks (one cubed-sphere
                   # panel each): the 1-rank case's configuration.nml, iodef.xml, file_def_nudging.xml and mesh, its reference file converted to NetCDF-4
                   # (nccopy -k 4: the parallel-NetCDF XIOS opens a file on several ranks with nc_open_par, which refuses NetCDF classic). The Fortran must be
                   # reference/install/lfric_atm.xios-par: run_atm.sh glob-<case> reference/install/lfric_atm.xios-par 6. (-coarse-{r3,r2,orog}-mpi6: the coarse variants, same on 6 ranks.)
      b=${t%-mpi6}; d=$R/atm/glob-$t; mkdir -p "$d/nudging"
      for f in configuration.nml iodef.xml file_def_nudging.xml case_info.txt; do cp "$R/atm/glob-$b/$f" "$d/"; done
      cp "$R"/atm/glob-$b/mesh_*.nc "$d/"; cp -P "$R/atm/glob-$b/spec" "$d/"
      nccopy -k 4 "$R/atm/glob-$b/nudging/nudging.nc" "$d/nudging/nudging.nc" || exit 1
      printf '%s\n' "$t: glob-$b (same configuration.nml, iodef.xml, file_def_nudging.xml, mesh) on 6 ranks (one cubed-sphere panel each), 8 steps of 1800 s" \
        "Fortran binary: reference/install/lfric_atm.xios-par (parallel-NetCDF XIOS; run_atm.sh glob-$t <reference>/install/lfric_atm.xios-par 6 with the binary as an absolute path: run_atm.sh changes directory, and an empty binary argument means the serial-XIOS default)" \
        "change from the 1-rank case: nudging/nudging.nc is the same stand-in file converted with nccopy -k 4 (NetCDF-4: nc_open_par refuses classic); git-ignored" >> "$d/case_info.txt" ;;
    gal10-iau|gal10-iau-inst|gal10-iau-da|gal10-iau-mixed|gal10-iau-eda)  # glob-gal10 (analytic start, 8 steps of 1800 s) with the incremental analysis update (section_choice iau) reading a
                  # stand-in increment file (make_standin_iau.py: the suite's file_def_iau.xml layout, synthetic values; iau_path 'iau/iau_inc').
                  # gal10-iau: iau_mode 'time_window', the increments added at steps 1 to 4 (iau_ts_start 1, iau_window_length 5400 s: four
                  # steps, weight 1/4) as the suite's eda opt does, with PC2 assimilation (iau_pc2) and wet-density increments
                  # (iau_wet_density), the increments dropped at step 5 (iau_ts_start must be 1: UPSTREAM_ISSUES N27). gal10-iau-inst: iau_mode 'instantaneous' (the suite's da opt): the
                  # increments (weight 1) are added once, to the initial state, without PC2.
                  # The other three are the suite's cycling opts (rose-app-da.conf, -eda.conf and -eda_jada.conf) with the windows and file times
                  # scaled to the 8 steps (the suite's are 6 h windows with the files at 2 h, 5 h, 6.5 h and 12.5 h):
                  # gal10-iau-da: 'instantaneous' with additive inflation and bias correction (tendencies, weight dt, applied every step; multifile_io: the
                  # start files read at the initialisation, the others by contexts opened at steps 3 and 5 (addinf) and 4 (bcorr)) and PC2
                  # gal10-iau-mixed: 'time_mixed' (the analysis increments instantaneous, the control-pert increments over the window as tendencies),
                  # level-one temperature (the land temperatures follow the lowest air temperature's increment, with snow on four tiles; the snow arrays of the namelist are layer by layer, the nine land tiles fastest) and dry-density increments
                  # gal10-iau-eda: 'time_window' with the analysis increments in several files (iau_ainc_multifile: the file read at the start replaced at steps 2 and 3),
                  # pert increments, additive inflation and bias correction, level-one temperature, land-surface and SST increments
      d=$R/atm/glob-$t; mkdir -p "$d"
      if [ $t = gal10-iau-eda ]; then   # the land-surface and soil-moisture increments need a land surface: the start dump with the stand-in ancillaries (glob-gal10-dump-ancil, made first)
        b=$R/atm/glob-gal10-dump-ancil
        cp -a "$b"/{case_info.txt,configuration.nml,iodef.xml,mesh_C12.nc,spec,dump,lut,precalc} "$d/"
        ln -sfn ../glob-gal10-dump-ancil/ancil "$d/ancil"
        sed -i 's/steps=4/steps=8/' "$d/case_info.txt"
      else
        cp "$R"/atm/glob-gal10/{case_info.txt,configuration.nml,iodef.xml,mesh_C12.nc} "$d/"
        ln -sfn ../../src/socrates/data/spectra/ga9 "$d/spec"
        sed -i 's/steps=24/steps=8/' "$d/case_info.txt"
      fi
      $P "$d/configuration.nml" time.timestep_end="'8'" section_choice.iau=.true. files.iau_path="'iau/iau_inc'" iau.iau_wet_density=.true. \
        $([ $t = gal10-iau ] && echo "iau.iau_mode='time_window' iau.iau_ts_start=1 iau.iau_window_length=5400 iau.iau_pc2=.true.") \
        $([ $t = gal10-iau-inst ] && echo "iau.iau_mode='instantaneous' iau.iau_pc2=.false.")
      iau_extra=
      case $t in
        gal10-iau-da)
          $P "$d/configuration.nml" iau.iau_mode="'instantaneous'" iau.iau_pc2=.true. io.multifile_io=.true. \
            iau.iau_use_addinf=.true. iau.iau_tendency_addinf=.true. iau.iau_use_bcorr=.true. iau.iau_tendency_bcorr=.true. iau.iau_use_level_one_temp=.false. \
            files.iau_addinf_path="'iau/iau_addinf_start'" files.iau_bcorr_path="'iau/iau_bcorr_start'"
          iau_extra="--addinf --bcorr" ;;
        gal10-iau-mixed)
          $P "$d/configuration.nml" iau.iau_mode="'time_mixed'" iau.iau_ts_start=1 iau.iau_window_length=5400 iau.iau_pc2=.true. iau.iau_wet_density=.false. \
            iau.iau_use_pertinc=.true. iau.iau_tendency_pertinc=.true. iau.iau_use_level_one_temp=.true. files.iau_pert_path="'iau/iau_pert'" \
            ideal_surface.n_snow_layers=0,1,2,0,3,0,0,1,0,0,0 ideal_surface.snow_depth=0.0,0.02,0.2,0.0,0.6,0.0,0.0,0.01,0.0,0.0,0.0 \
            ideal_surface.surf_tile_temps=290.0,271.0,272.0,290.0,270.0,290.0,290.0,273.0,290.0,300.0,265.0 \
            ideal_surface.snow_layer_temp=273.0,270.5,271.0,273.0,270.0,273.0,273.0,273.0,273.0,273.0,273.0,272.0,273.0,271.5,273.0,273.0,273.0,273.0,273.0,273.0,273.0,273.0,272.5,273.0,273.0,273.0,273.0 \
            ideal_surface.snow_layer_thickness=0.0,0.02,0.05,0.0,0.1,0.0,0.0,0.01,0.0,0.0,0.0,0.15,0.0,0.2,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.3,0.0,0.0,0.0,0.0 \
            ideal_surface.snow_layer_ice_mass=0.0,10.0,25.0,0.0,30.0,0.0,0.0,4.5,0.0,0.0,0.0,75.0,0.0,60.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,90.0,0.0,0.0,0.0,0.0 \
            ideal_surface.tile_snow_mass=0.0,10.0,100.0,0.0,180.0,0.0,0.0,4.5,0.0,0.0,0.0
          iau_extra="--pert --tendency-pert --dry-rho" ;;
        gal10-iau-eda)
          $P "$d/configuration.nml" iau.iau_mode="'time_window'" iau.iau_ts_start=1 iau.iau_window_length=5400 iau.iau_pc2=.true. io.multifile_io=.true. \
            iau.iau_ainc_multifile=.true. iau.iau_use_pertinc=.true. iau.iau_tendency_pertinc=.true. \
            iau.iau_use_addinf=.true. iau.iau_tendency_addinf=.true. iau.iau_use_bcorr=.true. iau.iau_tendency_bcorr=.true. iau.iau_use_level_one_temp=.true. \
            section_choice.iau_surf=.true. section_choice.iau_sst=.true. \
            files.iau_pert_path="'iau/iau_pert'" files.iau_surf_path="'iau/iau_surf'" files.iau_sst_path="'iau/iau_sst'" \
            files.iau_addinf_path="'iau/iau_addinf_start'" files.iau_bcorr_path="'iau/iau_bcorr_start'"
          iau_extra="--pert --tendency-pert --addinf --bcorr --ainc-multi --surf --sst" ;;
      esac
      # the multifile namelists: the instances (iau_addinf_io, iau_ainc_io, iau_bcorr_io: name, file and the start time, in seconds from the run's start)
      python3 -I - "$d/configuration.nml" $t <<'PY'
import re, sys
p, t = sys.argv[1:3]
s = open(p).read()
inst = {"iau_addinf_io": [("iau_addinf_01", 3600), ("iau_addinf_02", 7200)], "iau_bcorr_io": [("iau_bcorr_01", 5400)],
        "iau_ainc_io": [("iau_ainc_01", 1800), ("iau_ainc_02", 3600)]}
use = {"gal10-iau-da": ("iau_addinf_io", "iau_bcorr_io"), "gal10-iau-eda": ("iau_addinf_io", "iau_bcorr_io", "iau_ainc_io")}.get(t, ())
for g, items in inst.items():
    blocks = re.findall(r"&%s\n/\n" % g, s)
    assert g in use or True
    if g not in use:
        continue
    assert len(blocks) >= len(items), g
    for name, start in items:
        s = s.replace("&%s\n/\n" % g, "&%s\nfilename='iau/%s'\nname='%s'\nstart_time=%d\n/\n" % (g, name, name, start), 1)
open(p, "w").write(s)
PY
      cp "$R/src/lfric_apps/rose-stem/app/lfric_atm/file/file_def_iau.xml" "$d/file_def_iau.xml"
      if [ $t = gal10-iau-mixed ]; then   # dry-density increments: the suite's file definition has no such field, so the case's copy gets one
        python3 -I - "$d/file_def_iau.xml" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
for ref, new in (('<field id="theta_inc" ', '<field id="rho_inc" name="rho" long_name="density_inc" unit="kg m-3" grid_ref="half_level_face_grid" operation="once"/>\n      '),
                 ('<field id="theta_pert_inc" ', '<field id="rho_pert_inc" name="rho_inc" long_name="density_inc" unit="kg m-3" grid_ref="half_level_face_grid" operation="once"/>\n      ')):
    assert s.count(ref) == 1
    s = s.replace(ref, new + ref)
open(p, "w").write(s)
PY
      fi
      python3 -I - "$d/iodef.xml" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
fd = '<field_definition src="../metadata/field_def_lbc_diags.xml"/>'
assert fd in s and "file_def_iau" not in s
open(p, "w").write(s.replace(fd, fd + '\n    <file_definition src="file_def_iau.xml"/>'))
PY
      python3 -I "$R/scripts/make_standin_iau.py" "$d" "$d/mesh_C12.nc" $iau_extra ;;
    gal10-nudge-newtonian|gal10-nudge-spectral|gal10-nudge-newtonian-coarse|gal10-nudge-spectral-coarse)  # glob-gal10 (analytic start, 8 steps of 1800 s) with nudging of theta and the wind towards a reference
                  # file (section_choice external_forcing; theta_forcing and wind_forcing 'nudging'; the suite's nudging-newtonian and
                  # nudging-spectral opts, use_multires_coupling on with the one mesh, nudging_mesh 'dynamics') reading a stand-in
                  # reference file (make_standin_nudging.py: the suite's file_def_nudging.xml layout, synthetic values; files
                  # nudging_directory 'nudging'). The reference file has hourly records and file_def_nudging.xml's output_freq is 1h
                  # (the suite's 6-hourly records and 6h), so the window of records is re-read and shifted every second step, and the
                  # model date is between two records on the steps in between. (The window holds three records: with a longer update
                  # frequency than twice the record spacing the Fortran's interpolation reads the wrong slots of its data.)
                  # The spin-up (1 h to 2 h, the suite's) makes the nudging start at step 3 (weight 0.5 of the full) and reach full
                  # strength at step 4.
                  # The -coarse cases are the suite's nudging-newtonian-coarse / nudging-spectral-coarse (coarse_nudging, nudging_mesh
                  # 'multigrid_l2', multires_coupling_mesh_tags 'dynamics','multigrid_l2', iodef_gal_nwp_coarse_nudging.xml's
                  # grid_def_nudging_coarse.xml) on a C12 multigrid mesh (12,6,3 cells a panel edge: the nudging mesh is C3, a ratio of 4 as
                  # the suite's C48_MG to its multigrid_l2), made here by gen_mesh_c12_mg_l2 with the direct dynamics:multigrid_l2 map the
                  # suite's C48_MG has and its C12_MG lacks. The stand-in file is on the coarse mesh's faces (--prefix multigrid_l2).
      coarse=; [ "${t%-coarse}" != "$t" ] && coarse=1
      d=$R/atm/glob-$t; mkdir -p "$d"
      cp "$R"/atm/glob-gal10/{case_info.txt,configuration.nml,iodef.xml} "$d/"
      if [ -n "$coarse" ]; then
        gen_mesh_c12_mg_l2; cp "$R/mesh-C12_MG_l2/mesh_C12_MG_l2.nc" "$d/"; sed -i 's/mesh_C12/mesh_C12_MG_l2/g' "$d/case_info.txt"
      else
        cp "$R/atm/glob-gal10/mesh_C12.nc" "$d/"
      fi
      ln -sfn ../../src/socrates/data/spectra/ga9 "$d/spec"
      sed -i 's/steps=24/steps=8/' "$d/case_info.txt"
      $P "$d/configuration.nml" time.timestep_end="'8'" section_choice.external_forcing=.true. formulation.use_multires_coupling=.true. \
        external_forcing.geostrophic_forcing=.false. external_forcing.pc2_force_response=.false. external_forcing.theta_forcing="'nudging'" \
        external_forcing.theta_relaxation=.false. external_forcing.vapour_forcing="'none'" external_forcing.vapour_relaxation=.false. \
        external_forcing.vertadvect_forcing=.false. external_forcing.wind_forcing="'nudging'" external_forcing.wind_relaxation=.false. \
        files.nudging_directory="'nudging'" files.nudging_filename="'nudging'" \
        multires_coupling.aerosol_mesh_name="'dynamics'" multires_coupling.coarse_aerosol_transport=.false. multires_coupling.coarse_nudging=.false. \
        multires_coupling.coarse_rad_aerosol=.false. multires_coupling.dynamics_mesh_name="'dynamics'" multires_coupling.lowest_order_aero_flag=.false. \
        multires_coupling.multires_coupling_mesh_tags="'dynamics'" multires_coupling.multires_coupling_mode="'test'" \
        multires_coupling.negative_correction="'none'" multires_coupling.nudging_mesh_name="'dynamics'" multires_coupling.physics_mesh_name="'dynamics'" \
        multires_coupling.reconstruction="'simple'" multires_coupling.recovery_order="'linear'" multires_coupling.orography_mesh_name="'dynamics'" \
        nudging.nudging_level_bottom=6 nudging.nudging_level_taper_bottom=5 nudging.nudging_level_taper_top=52 nudging.nudging_level_top=52 \
        nudging.nudging_min_tropopause_level=48 nudging.nudging_relax_time_theta=1.0 nudging.nudging_relax_time_u=1.0 nudging.nudging_relax_time_v=1.0 \
        nudging.nudging_source="'ecmwf'" nudging.nudging_spinup_end=2.0 nudging.nudging_spinup_start=1.0 nudging.nudging_stop_time=10000.0 \
        nudging.num_ref_data_levels=137 \
        $([ ${t%-coarse} = gal10-nudge-newtonian ] && echo "nudging.nudging_method='newtonian'" || echo "nudging.nudging_method='convolution' nudging.spectral_envelope_width=0.1 nudging.spectral_kmax=20 nudging.spectral_kmin=2 nudging.spectral_stencil_extent=$([ -n "$coarse" ] && echo 4 || echo 6)")
      [ -n "$coarse" ] && $P "$d/configuration.nml" base_mesh.file_prefix="'mesh_C12_MG_l2'" multires_coupling.coarse_nudging=.true. \
        multires_coupling.nudging_mesh_name="'multigrid_l2'" multires_coupling.multires_coupling_mesh_tags="'dynamics','multigrid_l2'"
      sed 's/output_freq="6h"/output_freq="1h"/' "$R/src/lfric_apps/rose-stem/app/lfric_atm/file/file_def_nudging.xml" > "$d/file_def_nudging.xml"
      python3 -I - "$d/iodef.xml" "${coarse:+_coarse}" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
gd = '<grid_definition src="../metadata/grid_def_main.xml"/>'
fd = '<field_definition src="../metadata/field_def_lbc_diags.xml"/>'
assert gd in s and fd in s and "file_def_nudging" not in s
s = s.replace(gd, gd + '\n    <grid_definition src="../metadata/grid_def_nudging%s.xml"/>' % sys.argv[2])
open(p, "w").write(s.replace(fd, fd + '\n    <file_definition src="file_def_nudging.xml"/>'))
PY
      if [ -n "$coarse" ]; then python3 -I "$R/scripts/make_standin_nudging.py" "$d" "$d/mesh_C12_MG_l2.nc" --prefix multigrid_l2
      else python3 -I "$R/scripts/make_standin_nudging.py" "$d" "$d/mesh_C12.nc"; fi ;;
    gal10-nudge-newtonian-coarse-orog|gal10-nudge-spectral-coarse-orog|gal10-nudge-newtonian-coarse-r3|gal10-nudge-spectral-coarse-r3|gal10-nudge-newtonian-coarse-r2|gal10-nudge-spectral-coarse-r2|gal10-nudge-newtonian-coarse-prime|gal10-nudge-spectral-coarse-prime)
                  # variants of the coarse nudging cases (copies of glob-gal10-nudge-{newtonian,spectral}-coarse; case_info.txt says what changes):
                  # -orog: analytic orography (dcmip200 mountain), so the nudging mesh has heights of its own (tropopause search);
                  # -r3 / -r2: the nudging mesh is C4 / C6 (a ratio of 3, odd, or 2, with C12 fine cells), the mesh made by gen_mesh_mg2;
                  # -prime: coarse_nudging on with the nudging mesh the prime mesh itself ('dynamics', ratio 1).
      base=${t%-*}; var=${t##*-}; m=${base%-coarse}; m=${m#gal10-nudge-}
      src=$R/atm/glob-$base; d=$R/atm/glob-$t; mkdir -p "$d"
      cp "$src"/{case_info.txt,configuration.nml,iodef.xml,file_def_nudging.xml} "$d/"
      ln -sfn ../../src/socrates/data/spectra/ga9 "$d/spec"
      mesh=mesh_C12_MG_l2; chg=""
      case $var in
        r3) gen_mesh_mg2 C12_n4 4; mesh=mesh_C12_n4; chg="nudging mesh C4 (ratio 3) from a two-mesh C12 file (gen_mesh_mg2)" ;;
        r2) gen_mesh_mg2 C12_n6 6; mesh=mesh_C12_n6; chg="nudging mesh C6 (ratio 2) from a two-mesh C12 file (gen_mesh_mg2)" ;;
        prime) chg="coarse_nudging with nudging_mesh_name 'dynamics' (the prime mesh itself) and multires_coupling_mesh_tags 'dynamics'" ;;
        orog) chg="orography.orog_init_option 'analytic', profile 'dcmip200' (the gungho_model tests' mountain, 2000 m), orography_mesh_name 'dynamics'; nudging_min_tropopause_level 20 (the cases' 48 is above the tropopause the search finds, so the nudging mesh's heights would not matter)" ;;
      esac
      if [ $mesh != mesh_C12_MG_l2 ]; then
        cp "$R/mesh-${mesh#mesh_}/$mesh.nc" "$d/"
        $P "$d/configuration.nml" base_mesh.file_prefix="'$mesh'"
      else
        cp "$R/mesh-C12_MG_l2/mesh_C12_MG_l2.nc" "$d/"
      fi
      sed -i "s/mesh_C12_MG_l2/$mesh/g" "$d/case_info.txt"
      [ $var = prime ] && sed -i 's/grid_def_nudging_coarse.xml/grid_def_nudging.xml/' "$d/iodef.xml"
      [ $var = prime ] && $P "$d/configuration.nml" multires_coupling.nudging_mesh_name="'dynamics'" multires_coupling.multires_coupling_mesh_tags="'dynamics'"
      [ $var = orog ] && $P "$d/configuration.nml" orography.orog_init_option="'analytic'" orography.profile="'dcmip200'" \
        orography_dcmip200_spherical.lambda_centre_dec=1.5 orography_dcmip200_spherical.mountain_height=2000.0 orography_dcmip200_spherical.osc_half_width_dec=0.0625 \
        orography_dcmip200_spherical.phi_centre_dec=0.0 orography_dcmip200_spherical.radius_dec=0.75 nudging.nudging_min_tropopause_level=20
      if [ $var = r3 ] || [ $var = r2 ]; then
        python3 -I "$R/scripts/make_standin_nudging.py" "$d" "$d/$mesh.nc" --prefix multigrid_l2
      elif [ $var = prime ]; then
        python3 -I "$R/scripts/make_standin_nudging.py" "$d" "$d/$mesh.nc"
      else
        cp -r "$src/nudging" "$d/"
      fi
      echo "changes from glob-$base: $chg" >> "$d/case_info.txt" ;;
    gal10-nudge-newtonian-coarse-aorog|gal10-nudge-spectral-coarse-aorog)
                  # coarse nudging with ancillary orography (orog_init_option 'ancil'): glob-gal10-dump-ancil (start dump, fixed stand-in ancillaries incl.
                  # the orography one, 8 steps of 1800 s) with the nudging-{newtonian,spectral}-coarse settings of glob-gal10-nudge-*-coarse (the C12 multigrid
                  # mesh, nudging mesh C3 = multigrid_l2, the stand-in reference file on its faces). The Fortran gives the nudging mesh its own heights by mapping
                  # the surface altitude down from the prime mesh (setup_orography_alg_mod: map_scalar_intermesh, surface_altitude_alg, assign_orography_field);
                  # nudging_min_tropopause_level 20 so that the tropopause search on those heights matters (as in the -orog cases), and extrusion.stretching_height
                  # 80000 (the whole depth: the smooth stretching then lowers every level, not only those below the suite's 17.5 km, above which the tropopause levels 32-50 lie).
      m=${t#gal10-nudge-}; m=${m%%-*}; d=$R/atm/glob-$t; mkdir -p "$d"
      b=$R/atm/glob-gal10-dump-ancil
      cp "$b"/{case_info.txt,configuration.nml,iodef.xml} "$d/"
      cp -P "$b/spec" "$b/dump" "$d/"; for l in lut precalc; do [ -L "$b/$l" ] && cp -P "$b/$l" "$d/"; done
      ln -sfn ../glob-gal10-dump-ancil/ancil "$d/ancil"
      gen_mesh_c12_mg_l2; cp "$R/mesh-C12_MG_l2/mesh_C12_MG_l2.nc" "$d/"
      sed -i 's/mesh_C12/mesh_C12_MG_l2/g; s/steps=4/steps=8/' "$d/case_info.txt"
      $P "$d/configuration.nml" time.timestep_end="'8'" section_choice.external_forcing=.true. formulation.use_multires_coupling=.true. \
        external_forcing.geostrophic_forcing=.false. external_forcing.pc2_force_response=.false. external_forcing.theta_forcing="'nudging'" \
        external_forcing.theta_relaxation=.false. external_forcing.vapour_forcing="'none'" external_forcing.vapour_relaxation=.false. \
        external_forcing.vertadvect_forcing=.false. external_forcing.wind_forcing="'nudging'" external_forcing.wind_relaxation=.false. \
        files.nudging_directory="'nudging'" files.nudging_filename="'nudging'" \
        multires_coupling.aerosol_mesh_name="'dynamics'" multires_coupling.coarse_aerosol_transport=.false. multires_coupling.coarse_nudging=.true. \
        multires_coupling.coarse_rad_aerosol=.false. multires_coupling.dynamics_mesh_name="'dynamics'" multires_coupling.lowest_order_aero_flag=.false. \
        multires_coupling.multires_coupling_mesh_tags="'dynamics','multigrid_l2'" multires_coupling.multires_coupling_mode="'test'" \
        multires_coupling.negative_correction="'none'" multires_coupling.nudging_mesh_name="'multigrid_l2'" multires_coupling.physics_mesh_name="'dynamics'" \
        multires_coupling.reconstruction="'simple'" multires_coupling.recovery_order="'linear'" multires_coupling.orography_mesh_name="'dynamics'" \
        base_mesh.file_prefix="'mesh_C12_MG_l2'" extrusion.stretching_height=80000.0 \
        nudging.nudging_level_bottom=6 nudging.nudging_level_taper_bottom=5 nudging.nudging_level_taper_top=52 nudging.nudging_level_top=52 \
        nudging.nudging_min_tropopause_level=20 nudging.nudging_relax_time_theta=1.0 nudging.nudging_relax_time_u=1.0 nudging.nudging_relax_time_v=1.0 \
        nudging.nudging_source="'ecmwf'" nudging.nudging_spinup_end=2.0 nudging.nudging_spinup_start=1.0 nudging.nudging_stop_time=10000.0 \
        nudging.num_ref_data_levels=137 \
        $([ $m = newtonian ] && echo "nudging.nudging_method='newtonian'" || echo "nudging.nudging_method='convolution' nudging.spectral_envelope_width=0.1 nudging.spectral_kmax=20 nudging.spectral_kmin=2 nudging.spectral_stencil_extent=4")
      sed 's/output_freq="6h"/output_freq="1h"/' "$R/src/lfric_apps/rose-stem/app/lfric_atm/file/file_def_nudging.xml" > "$d/file_def_nudging.xml"
      python3 -I - "$d/iodef.xml" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
gd = '<grid_definition src="../metadata/grid_def_main.xml"/>'
fd = '<field_definition src="../metadata/field_def_lbc_diags.xml"/>'
assert gd in s and "file_def_nudging" not in s
s = s.replace(gd, gd + '\n    <grid_definition src="../metadata/grid_def_nudging_coarse.xml"/>')
if fd not in s: fd = '<field_definition src="../metadata/field_def_initial_diags.xml"/>'
assert fd in s
open(p, "w").write(s.replace(fd, fd + '\n    <file_definition src="file_def_nudging.xml"/>'))
PY
      python3 -I "$R/scripts/make_standin_nudging.py" "$d" "$d/mesh_C12_MG_l2.nc" --prefix multigrid_l2 --profile-from "$R/atm/glob-gal10/configuration.nml"
      echo "coarse nudging with ancillary orography: glob-gal10-dump-ancil (start dump, fixed stand-in ancillaries, orog_init_option 'ancil') + the nudging-$m-coarse settings (C12 multigrid mesh, nudging mesh C3, nudging_min_tropopause_level 20); 1 rank, run_atm.sh glob-$t" >> "$d/case_info.txt" ;;
    gal10-iau-outer|gal10-iau-inst-outer|gal10-iau-mixed-outer|gal10-iau-da-outer)
                  # a DA outer loop application (iau_outerloop .true.): the corresponding glob-gal10-iau case (the files and the namelist the same) with iau_outerloop
                  # on. gungho_init_fields does not read the iau_fields collection at initialise and the driver neither adds the instantaneous increments to the
                  # initial state nor drops the collection (it stays in the depository); the increments are for the outer loop's caller to put in
      b=${t%-outer}; d=$R/atm/glob-$t; mkdir -p "$d"
      for f in case_info.txt configuration.nml iodef.xml mesh_C12.nc file_def_iau.xml; do [ -e "$R/atm/glob-$b/$f" ] && cp "$R/atm/glob-$b/$f" "$d/"; done
      cp -P "$R/atm/glob-$b/spec" "$d/"
      for l in iau; do [ -e "$R/atm/glob-$b/$l" ] && ln -sfn ../glob-$b/$l "$d/$l"; done
      [ -e "$R/atm/glob-$b/ancil" ] && ln -sfn ../glob-$b/ancil "$d/ancil"
      $P "$d/configuration.nml" iau.iau_outerloop=.true.
      echo "glob-$b with iau_outerloop .true. (see make_glob_cases.sh); 1 rank, run_atm.sh glob-$t" >> "$d/case_info.txt" ;;
    ral4-seuk-nobl)  # lam-ral4-seuk without stochastic physics (so without the boundary-layer perturbations)
      d=$R/atm/lam-ral4-seuk-nobl; mkdir -p "$d"
      cp "$R"/atm/lam-ral4-seuk/{case_info.txt,configuration.nml,iodef.xml,mesh_seuk_MG.nc} "$d/"
      ln -sfn ../../src/socrates/data/spectra/ga9 "$d/spec"
      $P "$d/configuration.nml" section_choice.stochastic_physics="'none'" ;;
    ral4-seuk-ovall)  # lam-ral4-seuk with the transport blending-zone overwrite at every transport step
                      # (transport_overwrite_freq 'all': also the half-step fields of the horizontal FFSL, and the x/y reference masses)
      d=$R/atm/lam-ral4-seuk-ovall; mkdir -p "$d"
      cp "$R"/atm/lam-ral4-seuk/{case_info.txt,configuration.nml,iodef.xml,mesh_seuk_MG.nc} "$d/"
      ln -sfn ../../src/socrates/data/spectra/ga9 "$d/spec"
      $P "$d/configuration.nml" boundaries.transport_overwrite_freq="'all'" ;;
    ral4-seuk-blpert)  # lam-ral4-seuk with the surface warmer than the air (an upward heat flux) and every column
                       # allowed, so that the boundary-layer perturbations are made near the edge
      d=$R/atm/lam-ral4-seuk-blpert; mkdir -p "$d"
      cp "$R"/atm/lam-ral4-seuk/{case_info.txt,configuration.nml,iodef.xml,mesh_seuk_MG.nc} "$d/"
      ln -sfn ../../src/socrates/data/spectra/ga9 "$d/spec"
      $P "$d/configuration.nml" stochastic_physics.blpert_noncumulus_points=.true. \
        ideal_surface.surf_tile_temps=306.0,306.0,306.0,306.0,306.0,306.0,306.0,306.0,306.0,308.0,265.0 ;;
    thai-isot)   # rose-stem thai_ben1-C48_MG (l38_40km, thai, dry_atm opts; the isot_dry_atm test, TRAPPIST-1e constants and orbit),
                 # 4 steps. Differs from the task only in the spectral files: the TRAPPIST-1e ones (socrates-spectral thai) are not
                 # available here, so the radiation uses the ga9 files, and in running 4 steps rather than 72. Mesh: the task's C48_MG.
      d=$R/atm/glob-thai-isot; mkdir -p "$d"
      python3 -I "$R/scripts/make_rose_stem_atm_case.py" thai_ben1-C48_MG "$d" 4 > "$d/case_info.txt"
      mesh=$(grep -o "file_prefix='[^']*'" "$d/configuration.nml" | head -1 | cut -d"'" -f2)
      [ -f "$R/mesh-${mesh#mesh_}/$mesh.nc" ] || bash "$R/scripts/make_rose_stem_mesh.sh" "${mesh#mesh_}" > /dev/null
      cp "$R/mesh-${mesh#mesh_}/$mesh.nc" "$d/"
      cp "$R/atm/scm-bomex/iodef.xml" "$d/"
      sed -i 's/^write_diag=.true.,/write_diag=.false.,/' "$d/configuration.nml"
      ln -sfn ../../src/socrates/data/spectra/ga9 "$d/spec"
      $P "$d/configuration.nml" radiation.spectral_file_lw="'spec/sp_lw_ga9'" radiation.spectral_file_sw="'spec/sp_sw_ga9'"
      echo "thai-isot: $(head -1 $d/case_info.txt)" ;;
    hd209458b)   # rose-stem hd209458b-C24 (l66_9000km, hd209458b opts: HD 209458b, a dry hot Jupiter 9000 km deep, flexchem Burrows and Sharp
                 # gas abundances read by the radiation), 6 ranks and the task's 120 steps (dt 30). Differs from the task in the
                 # spectral files (socrates-spectral hd209458b is not available here: the ga9 files, as thai-isot does) and the output
                 # (see scm-hd209458b in make_scm_survey_cases.sh: write_diag stays on and no diagnostic file is active; the initial output
                 # is off too, as the reference's XIOS cannot write its UGRID file)
      d=$R/atm/glob-hd209458b; mkdir -p "$d"
      python3 -I "$R/scripts/make_rose_stem_atm_case.py" hd209458b-C24 "$d" 120 > "$d/case_info.txt"
      mesh=$(grep -o "file_prefix='[^']*'" "$d/configuration.nml" | head -1 | cut -d"'" -f2)
      [ -f "$R/mesh-${mesh#mesh_}/$mesh.nc" ] || bash "$R/scripts/make_rose_stem_mesh.sh" "${mesh#mesh_}" > /dev/null
      cp "$R/mesh-${mesh#mesh_}/$mesh.nc" "$d/"
      rm -f "$d/iodef.xml"
      sed -E 's#(<file id="lfric_(diag|averages|initial)" .*)enabled=".TRUE."#\1enabled=".FALSE."#' "$R/atm/scm-bomex/iodef.xml" > "$d/iodef.xml"
      ln -sfn ../../src/socrates/data/spectra/ga9 "$d/spec"
      $P "$d/configuration.nml" radiation.spectral_file_lw="'spec/sp_lw_ga9'" radiation.spectral_file_sw="'spec/sp_sw_ga9'" io.diag_active_files= io.write_initial=.false.
      printf '%s\n' "note: the task's spectral files (socrates-spectral hd209458b) are not available: radiation uses the ga9 spectra (sp_lw_ga9, sp_sw_ga9), in the Fortran reference and the port alike" "note: write_diag stays on (the flexchem write_field calls need it) with no diagnostic file active and no initial output, because the reference's XIOS cannot write UGRID files" "note: all 120 steps of the task, on 6 ranks as the task (run_atm.sh glob-hd209458b \"\" 6)" >> "$d/case_info.txt"
      echo "hd209458b: $(head -1 $d/case_info.txt)" ;;
    gal10-dump-strattrop-pseudo|gal10-dump-strattrop-solcyc|gal10-dump-strattrop-solcyc-avg|gal10-dump-strattrop-nopc2)   # glob-gal10-dump-strattrop with one option changed (the same
                   # start dump, stand-in ancillaries and iodef: only configuration.nml differs; ancil/ is linked from the base case):
                   # -pseudo: the prescribed photolysis (chemistry.photol_scheme 'prescribed': pseudo_photol and map_pseudophotol kernels, no FastJX);
                   # -solcyc: FastJX with the observed solar cycle (fjx_solcyc_type 1, the suite's FJX_solcyc_May17.dat, 1476 months);
                   # -solcyc-avg: the repeated average cycle (fjx_solcyc_type 2);
                   # -nopc2: the bimodal cloud scheme in place of PC2 (the convective cloud amount and water path are then photolysis inputs).
      b=gal10-dump-strattrop; d=$R/atm/glob-$t; mkdir -p "$d"
      for f in iodef.xml mesh_C12.nc configuration.nml case_info.txt; do cp "$R/atm/glob-$b/$f" "$d/"; done
      for l in spec lut precalc dump fastj; do [ -L "$R/atm/glob-$b/$l" ] && cp -P "$R/atm/glob-$b/$l" "$d/"; done
      ln -sfn ../glob-$b/ancil "$d/ancil"
      case $t in
        gal10-dump-strattrop-pseudo) $P "$d/configuration.nml" chemistry.photol_scheme="'prescribed'" ;;
        gal10-dump-strattrop-solcyc) $P "$d/configuration.nml" chemistry.fjx_solcyc_type=1 chemistry.fjx_solar_file="'FJX_solcyc_May17.dat'" chemistry.fjx_solcyc_months=1476 ;;
        gal10-dump-strattrop-solcyc-avg) $P "$d/configuration.nml" chemistry.fjx_solcyc_type=2 chemistry.fjx_solar_file="'FJX_solcyc_May17.dat'" chemistry.fjx_solcyc_months=1476 ;;
        gal10-dump-strattrop-nopc2) $P "$d/configuration.nml" cloud.scheme="'bimodal'" ;;
      esac
      # (each variant also writes a checkpoint at the end of the run, 8 steps, which the port's run is compared with, so that the chemistry tracers and
      # the aerosol, which the log and checksums of the dynamics barely see, are checked too; the iodef gets the aerosol checkpoint fields' "_cf" grids)
      stem=restart_${t//-/_}
      $P "$d/configuration.nml" files.checkpoint_stem_name="'$stem'" io.checkpoint_write=.true.
      echo "${stem}_0000000008.nc" > "$d/nc_bits_args.txt"
      sed -i 's|^\( *\)<grid_definition src="../metadata/grid_def_main.xml"/>|&\n\1<grid_definition src="../metadata/grid_def_radaer_ctl.xml"/>|' "$d/iodef.xml"
      echo "glob-$b with an option changed ($t): see make_glob_cases.sh. 1 rank, 8 steps, run_atm.sh glob-$t" >> "$d/case_info.txt" ;;
    gal10-dump-ancil-clim-cdnc|gal10-dump-ancil-clim-gc3)   # glob-gal10-dump-ancil-clim with one more ancillary option (own ancil/: the clim set of stand-ins plus the new files)
                   # -cdnc: easyaerosol_cdnc (the cloud droplet number concentration read from a climatology every five days; UKCA's activation is then off);
                   # -gc3: the GC3 emission set (aerosol.emissions 'GC3': so2_high and the 3D biomass-burning BC and OC in place of the _high/_low biomass series)
      b=gal10-dump-ancil-clim; d=$R/atm/glob-$t; mkdir -p "$d"
      for f in iodef.xml mesh_C12.nc configuration.nml case_info.txt; do cp "$R/atm/glob-$b/$f" "$d/"; done
      for l in spec lut precalc dump fastj; do [ -L "$R/atm/glob-$b/$l" ] && cp -P "$R/atm/glob-$b/$l" "$d/"; done
      case $t in
        gal10-dump-ancil-clim-cdnc)
          $P "$d/configuration.nml" aerosol.easyaerosol_cdnc=.true. files.cloud_drop_no_conc_ancil_path="'easy/standin/n96e_PI_clim_easy_cdnc'"
          sed -i 's|<file id="easy_asymmetry_sw_ancil" output_freq="3h"/>|<file id="cloud_drop_no_conc_ancil" output_freq="3h"/>&|' "$d/iodef.xml"
          python3 -I "$R/scripts/make_standin_ancils.py" "$d" "$d/mesh_C12.nc" --glomap-emissions --albedo --oxidants --easy-aerosol --cdnc --calendar-start=2021-04-15T21:00:00 ;;
        gal10-dump-ancil-clim-gc3)
          $P "$d/configuration.nml" aerosol.emissions="'GC3'" \
            files.emiss_so2_high_ancil_path="'ukca_emiss/cmip6/clim/SO2_high_clim'" \
            files.emiss_bc_biomass_ancil_path="'ukca_emiss/cmip6/clim/BC_biomass_clim_3d'" \
            files.emiss_om_biomass_ancil_path="'ukca_emiss/cmip6/clim/OC_biomass_clim_3d'"
          sed -i 's|<file id="easy_asymmetry_sw_ancil" output_freq="3h"/>|<file id="emiss_so2_high_ancil" output_freq="3h"/><file id="emiss_bc_biomass_ancil" output_freq="3h"/><file id="emiss_om_biomass_ancil" output_freq="3h"/>&|' "$d/iodef.xml"
          python3 -I "$R/scripts/make_standin_ancils.py" "$d" "$d/mesh_C12.nc" --glomap-emissions --gc3-emissions --albedo --oxidants --easy-aerosol --calendar-start=2021-04-15T21:00:00 ;;
      esac
      # (each variant also writes a checkpoint at the end of the run, 8 steps, which the port's run is compared with, so that the chemistry tracers and
      # the aerosol, which the log and checksums of the dynamics barely see, are checked too; the iodef gets the aerosol checkpoint fields' "_cf" grids)
      stem=restart_${t//-/_}
      $P "$d/configuration.nml" files.checkpoint_stem_name="'$stem'" io.checkpoint_write=.true.
      echo "${stem}_0000000008.nc" > "$d/nc_bits_args.txt"
      sed -i 's|^\( *\)<grid_definition src="../metadata/grid_def_main.xml"/>|&\n\1<grid_definition src="../metadata/grid_def_radaer_ctl.xml"/>|' "$d/iodef.xml"
      echo "glob-$b with an ancillary option ($t): see make_glob_cases.sh. 1 rank, 8 steps, run_atm.sh glob-$t" >> "$d/case_info.txt" ;;
    gal10-dump-ancil-nodust|gal10-dump-ancil-nodust-upd|gal10-dump-ancil-nodust-casim)   # glomap_mode 'climatology' on the model's own mesh: every GLOMAP mode from the
                  # aerosol ancillary, no prognostic dust (zero, not transported; no soil_dust file, no dust in the dump), no UKCA step. On glob-gal10-dump-ancil,
                  # with the no_dust opt of the suite (nwp_gc6; prog_tnuc off, as its nucleation temperature comes from the dust); -upd: ancil_option
                  # 'updating' (on -upd); -casim: the RAL tasks' aerosol settings (activation_scheme 'off', CASIM with a fixed droplet number, RADAER on; on
                  # -murk-casim). Make the base case first.
      case $t in gal10-dump-ancil-nodust) b=gal10-dump-ancil ;; gal10-dump-ancil-nodust-upd) b=gal10-dump-ancil-upd ;; *) b=gal10-dump-ancil-murk-casim ;; esac
      d=$R/atm/glob-$t; mkdir -p "$d"
      for f in configuration.nml iodef.xml mesh_C12.nc case_info.txt; do cp "$R/atm/glob-$b/$f" "$d/"; done
      for l in spec lut precalc dump; do [ -L "$R/atm/glob-$b/$l" ] && cp -P "$R/atm/glob-$b/$l" "$d/"; done
      rm -rf "${d:?}/ancil"; cp -rL "$R/atm/glob-$b/ancil" "$d/ancil"
      $P "$d/configuration.nml" aerosol.glomap_mode="'climatology'" aerosol.horiz_d=- aerosol.us_am=- microphysics.prog_tnuc=.false.
      [ $t = gal10-dump-ancil-nodust-casim ] && $P "$d/configuration.nml" aerosol.activation_scheme="'off'"
      echo "glob-$b with glomap_mode 'climatology' ($t): see make_glob_cases.sh. 1 rank, run_atm.sh glob-$t" >> "$d/case_info.txt" ;;
    gal10-dump-ancil-caero|gal10-dump-ancil-caero-nodust|gal10-dump-ancil-caero-upd|gal10-dump-ancil-caero-mg)
                  # the suite's coarse_aero opt (nwp_gal10_coarse_aero, nwp_gal10_coarse_aero_threaded): coarse_rad_aerosol, with coarse_aerosol_ancil and
                  # coarse_ozone_ancil, on the start-dump case with stand-in ancillaries (make that case first: gal10-dump-ancil, or gal10-dump-ancil-upd for
                  # -upd). The aerosol mesh is multigrid_l2, C3 of the C12 multigrid mesh (a ratio of 4, as the suite's C48 to C12), whose stand-in ozone
                  # and aerosol files are in ancil/coarse.
                  # -nodust: glomap_mode 'climatology' and the physics segments, the no_dust and physics_segmentation opts of the threaded task;
                  # -upd: ancil_option 'updating' (the coarse files re-read and mapped again in the run) with lowest_order_aero_flag on (the start-up
                  # mapping of the ancillaries is linear all the same, the updates and the aerosol chain's are constant);
                  # -mg: a multigrid chain (dynamics, multigrid_l1) with the ancillary orography mapped to it, as the suite's C48_MG has. (The mesh has no
                  # multigrid_l1:multigrid_l2 map, so the chain is two meshes long.)
                  # Each writes a checkpoint at the end, compared bit by bit: the aerosol climatology fields in it are on the aerosol mesh.
      b=gal10-dump-ancil; [ $t = gal10-dump-ancil-caero-upd ] && b=gal10-dump-ancil-upd
      d=$R/atm/glob-$t; mkdir -p "$d"
      cp "$R"/atm/glob-$b/{case_info.txt,configuration.nml,iodef.xml} "$d/"
      for l in spec dump lut precalc; do [ -L "$R/atm/glob-$b/$l" ] && cp -P "$R/atm/glob-$b/$l" "$d/"; done
      gen_mesh_c12_mg_l2; cp "$R/mesh-C12_MG_l2/mesh_C12_MG_l2.nc" "$d/"
      sed -i 's/mesh_C12/mesh_C12_MG_l2/g' "$d/case_info.txt"
      stem=restart_${t//-/_}
      steps=$(grep -o 'steps=[0-9]*' "$d/case_info.txt" | head -1 | cut -d= -f2)
      $P "$d/configuration.nml" base_mesh.file_prefix="'mesh_C12_MG_l2'" formulation.use_multires_coupling=.true. \
        files.coarse_ancil_directory="'ancil/coarse'" initialization.coarse_aerosol_ancil=.true. initialization.coarse_ozone_ancil=.true. \
        multires_coupling.aerosol_mesh_name="'multigrid_l2'" multires_coupling.coarse_aerosol_transport=.false. multires_coupling.coarse_nudging=.false. \
        multires_coupling.coarse_rad_aerosol=.true. multires_coupling.dynamics_mesh_name="'dynamics'" \
        multires_coupling.lowest_order_aero_flag=$([ $t = gal10-dump-ancil-caero-upd ] && echo .true. || echo .false.) \
        multires_coupling.multires_coupling_mesh_tags="'dynamics','multigrid_l2'" multires_coupling.multires_coupling_mode="'test'" \
        multires_coupling.negative_correction="'none'" multires_coupling.nudging_mesh_name="'dynamics'" multires_coupling.orography_mesh_name="'dynamics'" \
        multires_coupling.physics_mesh_name="'dynamics'" multires_coupling.reconstruction="'simple'" multires_coupling.recovery_order="'linear'" \
        files.checkpoint_stem_name="'$stem'" io.checkpoint_write=.true.
      printf '%s_%010d.nc\n' "$stem" "$steps" > "$d/nc_bits_args.txt"
      case $t in
        gal10-dump-ancil-caero-nodust) $P "$d/configuration.nml" aerosol.glomap_mode="'climatology'" aerosol.horiz_d=- aerosol.us_am=- \
          microphysics.prog_tnuc=.false. physics.gw_segment=32 physics.ls_ppn_segment=32 physics.ussp_segment=4 ;;
        gal10-dump-ancil-caero-mg) $P "$d/configuration.nml" formulation.l_multigrid=.true. helmholtz_solver.preconditioner="'multigrid'" \
          multigrid.chain_mesh_tags="'dynamics','multigrid_l1'" multigrid.coarsen_multigrid_tiles=.false. multigrid.multigrid_chain_nitems=2 \
          multigrid.n_coarsesmooth=4 multigrid.n_postsmooth=2 multigrid.n_presmooth=2 multigrid.smooth_relaxation=0.8 ;;
      esac
      python3 -I - "$d/iodef.xml" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
old = '<grid_definition src="../metadata/grid_def_aero_ctl.xml"/>'
assert s.count(old) == 1 and "grid_def_radaer" not in s
open(p, "w").write(s.replace(old, '<grid_definition src="../metadata/grid_def_aero_coarse.xml"/>\n    <grid_definition src="../metadata/grid_def_radaer_coarse.xml"/>'))
PY
      python3 -I "$R/scripts/make_standin_ancils.py" "$d" "$d/mesh_C12_MG_l2.nc"
      python3 -I "$R/scripts/make_standin_ancils.py" "$d" "$d/mesh_C12_MG_l2.nc" --coarse=multigrid_l2
      echo "glob-$b with the suite's coarse_aero opt ($t): see make_glob_cases.sh. 1 rank, run_atm.sh glob-$t" >> "$d/case_info.txt" ;;
    camembert|camembert-nonuni)   # rose-stem camembert_case3_gj1214b-C12 (the sub-Neptune GJ 1214b, 66 levels to 4000 km, dry, no surface scheme): the grey
                 # surface warmed by the internal flux (surf_temp_forcing 'int_flux') and the radiatively active gases from a file (ancil_option
                 # 'idealised'), the task's 24 steps. Differs from the task in the spectral files (socrates-spectral gj1214b is not available here: the ga9
                 # files, as thai-isot does), the gas file (a stand-in, make_standin_option_inputs.py) and the output (write_diag off). 1 rank.
                 # -nonuni: the internal flux from a stand-in file too (internal_flux_method 'non_uniform').
      d=$R/atm/glob-$t; mkdir -p "$d"
      python3 -I "$R/scripts/make_rose_stem_atm_case.py" camembert_case3_gj1214b-C12 "$d" 24 > "$d/case_info.txt"
      cp "$R/mesh-C12/mesh_C12.nc" "$d/"
      cp "$R/atm/scm-bomex/iodef.xml" "$d/"
      sed -i 's/^write_diag=.true.,/write_diag=.false.,/' "$d/configuration.nml"
      ln -sfn ../../src/socrates/data/spectra/ga9 "$d/spec"
      $P "$d/configuration.nml" radiation.spectral_file_lw="'spec/sp_lw_ga9'" radiation.spectral_file_sw="'spec/sp_sw_ga9'" \
        files.ancil_directory="'ancil'" files.gas_mmr_ancil_path="'gas_mmr'"
      [ $t = camembert-nonuni ] && $P "$d/configuration.nml" specified_surface.internal_flux_method="'non_uniform'" files.internal_flux_ancil_path="'internal_flux'"
      python3 -I "$R/scripts/make_standin_option_inputs.py" idealised "$d" "$d/mesh_C12.nc" 67
      python3 -I - "$d/iodef.xml" <<'PY'
import sys
p = sys.argv[1]
s = open(p).read()
fd = '<field_definition src="../metadata/field_def_initial_diags.xml"/>'
assert fd in s
s = s.replace(fd, fd + '\n    <file_definition src="../../src/lfric_apps/rose-stem/app/lfric_atm/file/file_def_ancil_idealised.xml"/>')
open(p, "w").write(s)
PY
      printf '%s\n' "note: ga9 spectra in place of the task's, stand-in gas (and internal flux) files; see make_glob_cases.sh. 1 rank, run_atm.sh glob-$t" >> "$d/case_info.txt" ;;
    gal10-ckptdump|gal10-ckptdump-anc)   # a new run whose start dump is a checkpoint file (init_option 'checkpoint_dump', as the suite's da, eda and eda_jada
                 # opts), 4 steps: the checkpoint of step 2 of glob-gal10-dump-ancil-ckpt-w2 (made and run first), orography from the ancillary,
                 # ancil_option 'fixed', the vertical wind kept (zero_w2v_wind .false.).
                 # gal10-ckptdump: the sea surface temperature, sea ice and snow from analyses (the sources 'surf', the suite's file_def_ancil_surf.xml;
                 # stand-ins of one record, make_standin_option_inputs.py). -anc: the sea surface temperature and sea ice from the climatologies
                 # (sources 'ancillary'), the snow from the checkpoint. (No IAU: the glob-gal10-iau-* cases have it.)
      b=gal10-dump-ancil-ckpt-w2; f=restart_gal10_dump_ancil_0000000002; d=$R/atm/glob-$t; mkdir -p "$d"
      for x in iodef.xml mesh_C12.nc configuration.nml; do cp "$R/atm/glob-$b/$x" "$d/"; done
      for l in spec lut precalc; do [ -L "$R/atm/glob-$b/$l" ] && cp -P "$R/atm/glob-$b/$l" "$d/"; done
      [ $t = gal10-ckptdump-anc ] && ln -sfn ../glob-gal10-dump-ancil/ancil "$d/ancil"
      [ -f "$R/atm/glob-$b/$f.nc" ] && cp "$R/atm/glob-$b/$f.nc" "$d/"
      echo "$f.nc" > "$d/restart_in.txt"
      $P "$d/configuration.nml" io.checkpoint_write=.false. time.timestep_end="'4'" \
        initialization.init_option="'checkpoint_dump'" files.start_dump_directory="'.'" files.start_dump_filename="'$f'" initialization.zero_w2v_wind=.false.
      if [ $t = gal10-ckptdump ]; then
        link_ancils gal10-dump-ancil $t
        python3 -I "$R/scripts/make_standin_option_inputs.py" surf "$d" "$d/mesh_C12.nc" "2021-03-23 12:00"
        $P "$d/configuration.nml" initialization.sst_source="'surf'" initialization.sea_ice_source="'surf'" initialization.snow_source="'surf'" \
          files.sst_ancil_path="'surf/sst'" files.sea_ice_ancil_path="'surf/sea_ice'" \
          files.snow_analysis_ancil_path="'surf/snow'"
        grep -q file_def_ancil_hadisst.xml "$d/iodef.xml" || { echo "no file_def_ancil_hadisst.xml in $d/iodef.xml"; exit 1; }
        sed -i 's/file_def_ancil_hadisst.xml/file_def_ancil_surf.xml/' "$d/iodef.xml"
      fi
      echo "glob-$t: a new run from the checkpoint of glob-$b; see make_glob_cases.sh. 1 rank, 4 steps, run_atm.sh glob-$t" > "$d/case_info.txt" ;;
    gal10-dump-ancil-upd-reynolds)   # glob-gal10-dump-ancil-upd with the sea surface temperature and sea ice from daily series of real dates (the climate
                 # tasks' reynolds opt: file_def_ancil_reynolds.xml) and amip_ice_thick, as those tasks: the axes are not yearly, and the model date
                 # passes a record at midnight, step 6. Stand-in series (make_standin_option_inputs.py), each day different.
      b=gal10-dump-ancil-upd; d=$R/atm/glob-$t; mkdir -p "$d"
      for x in iodef.xml mesh_C12.nc configuration.nml; do cp "$R/atm/glob-$b/$x" "$d/"; done
      for l in spec lut precalc dump; do [ -L "$R/atm/glob-$b/$l" ] && cp -P "$R/atm/glob-$b/$l" "$d/"; done
      link_ancils $b $t
      python3 -I "$R/scripts/make_standin_option_inputs.py" reynolds "$d" "$d/mesh_C12.nc" 2021-04-10 11
      $P "$d/configuration.nml" files.sst_ancil_path="'reynolds/sst'" files.sea_ice_ancil_path="'reynolds/sea_ice'" \
        jules_sea_seaice.amip_ice_thick=.true.
      grep -q file_def_ancil_hadisst.xml "$d/iodef.xml" || { echo "no file_def_ancil_hadisst.xml in $d/iodef.xml"; exit 1; }
      sed -i 's/file_def_ancil_hadisst.xml/file_def_ancil_reynolds.xml/' "$d/iodef.xml"
      echo "glob-$t: see make_glob_cases.sh. 1 rank, 8 steps, run_atm.sh glob-$t" > "$d/case_info.txt" ;;
    gal10-dump-fields|gal10-dump-fields-co1|gal10-dump-fields-mg)   # what the regional tasks take from their start dump and the global ones do not: the wind on
                  # the cell faces (read_w2h_wind), the Exner pressure (init_exner_method 'dump'), the surface altitude (orog_init_option 'start_dump')
                  # and the sea surface temperature (sst_source 'start_dump'). On glob-gal10-dump-ancil (make that case first). The global dump has none of
                  # the four, so they are in a file of their own, ancil/dump_fields (make_standin_option_inputs.py: made from the dump's own wind,
                  # density and temperature, and from the stand-in ancillaries with other values, so that a field read from the wrong file shows). It has
                  # the XIOS field ids of the suite's iodef_ral.xml, so the Fortran reads it as it would the dump. No orography_mean_ancil or sst file is read.
                  # -co1: coord_order 1 (ral4_mixmol-uk_MG). -mg: the surface altitude mapped to a multigrid chain, as every regional task does.
      b=gal10-dump-ancil; d=$R/atm/glob-$t; mkdir -p "$d"
      cp "$R"/atm/glob-$b/{case_info.txt,configuration.nml,iodef.xml,mesh_C12.nc} "$d/"
      for l in spec dump lut precalc; do [ -L "$R/atm/glob-$b/$l" ] && cp -P "$R/atm/glob-$b/$l" "$d/"; done
      link_ancils $b $t
      python3 -I "$R/scripts/make_standin_option_inputs.py" dump_fields "$d" "$d/mesh_C12.nc" "$(ls "$d"/dump/nwp-gal9_N320L70_C12L70.nc)" || exit 1
      $P "$d/configuration.nml" initialization.read_w2h_wind=.true. initialization.init_exner_method="'dump'" initialization.init_sort_theta=.false. \
        initialization.sst_source="'start_dump'" orography.orog_init_option="'start_dump'" orography.n_orog_smooth=0
      case $t in
        gal10-dump-fields-co1) $P "$d/configuration.nml" finite_element.coord_order=1 ;;
        gal10-dump-fields-mg)
          gen_mesh_c12_mg_l2; rm -f "$d/mesh_C12.nc"; cp "$R/mesh-C12_MG_l2/mesh_C12_MG_l2.nc" "$d/"
          sed -i 's/mesh_C12/mesh_C12_MG_l2/g' "$d/case_info.txt"
          $P "$d/configuration.nml" base_mesh.file_prefix="'mesh_C12_MG_l2'" formulation.l_multigrid=.true. helmholtz_solver.preconditioner="'multigrid'" \
            multigrid.chain_mesh_tags="'dynamics','multigrid_l1'" multigrid.coarsen_multigrid_tiles=.false. multigrid.multigrid_chain_nitems=2 \
            multigrid.n_coarsesmooth=4 multigrid.n_postsmooth=2 multigrid.n_presmooth=2 multigrid.smooth_relaxation=0.8 ;;
      esac
      python3 -I - "$d/iodef.xml" "$R/src/lfric_apps/rose-stem/app/lfric_atm/file/iodef_ral.xml" <<'PY'
import re, sys
p, suite = sys.argv[1:3]
s, t = open(p).read(), open(suite).read()
fields = [re.search(r'<field id="%s" [^>]*/>' % i, t).group(0) for i in ("read_h_wind", "read_exner_in_w3", "surface_altitude", "read_tstar_sea")]
m = re.search(r'(<file id="read_lfric_fd_dump".*?</file>)', s, re.S)
new = ('\n      <file id="read_dump_fields" name="ancil/dump_fields/dump_fields" mode="read" output_freq="1ts" convention="UGRID" cyclic="false" enabled=".TRUE.">\n'
       '       <field_group id="read_dump_fields_field_group" >\n' + "".join("        " + f + "\n" for f in fields) + '       </field_group>\n      </file>\n')
open(p, "w").write(s[:m.end()] + new + s[m.end():])
PY
      echo "glob-$b with the start dump's face winds, Exner pressure, surface altitude and sea surface temperature ($t): see make_glob_cases.sh. 1 rank, run_atm.sh glob-$t" >> "$d/case_info.txt" ;;
    ral4-dump-seuk)  # the suite's ral4-seuk_MG as it is, but for its input data and its diagnostic files (write_diag and output_lbcs off): start dump, ancillaries (with
                     # topography 'horizon'), boundary file, GLOMAP climatology and RADAER, 8 steps of 60 s. The dump, the ancillaries and the boundary file are
                     # stand-ins (make_standin_lbcs.py --start-dump, make_standin_ancils.py --regional), with one another's patterns: a round island in the area.
      CASE_PREFIX=lam mk ral4-dump-seuk ral4-seuk_MG 8   # (mk's analytic profiles are what make_standin_lbcs.py builds the atmosphere from)
      d=$R/atm/lam-ral4-dump-seuk
      $P "$d/configuration.nml" initialization.ancil_option="'fixed'" initialization.init_option="'fd_start_dump'" idealised.test="'none'" \
        initial_wind.u0=5.0 initial_wind.v0=2.0 boundaries.output_lbcs=.false. \
        files.start_dump_directory="'dump'" files.lbc_directory="'lbc'" files.ancil_directory="'ancil'" \
        files.aerosols_ancil_path="'aerosol_clims/glomap/qrclim.aerosols70.fixed'" files.ozone_ancil_path="'ozone/sparc/1994-2005/qrclim.ozone_L70_O70'" \
        files.plant_func_ancil_path="'vegetation/func_type_modis/qrparm.veg.func.fixed'" files.sea_ancil_path="'general_sea/GlobColour/qrclim.sea'" \
        files.sea_ice_ancil_path="'sstice/hadisst_6190/qrclim.sstice_ice'" files.sst_ancil_path="'sstice/hadisst_6190/qrclim.sstice_sst'" \
        files.hydtop_ancil_path="'hydrol_lsh/hydrosheds/qrparm.hydtop'" files.land_area_ancil_path="'land_sea_mask/etop01/qrparm.landfrac'" \
        files.orography_subgrid_ancil_path="'orography/gmted_ramp2/qrparm.orog'" files.soil_ancil_path="'soil_parameters/hwsd_vg/qrparm.soil.fixed'" \
        files.surface_frac_ancil_path="'vegetation/fractions_cci/qrparm.veg.frac.fixed'"
      sed 's/output_freq="1h"/output_freq="4mi"/' "$R/src/lfric_apps/rose-stem/app/lfric_atm/file/file_def_lbcs.xml" > "$d/file_def_lbcs.xml"
      python3 -I - "$d/iodef.xml" "$R/src/lfric_apps/rose-stem/app/lfric_atm/file/iodef_ral.xml" <<'PY'
import re, sys
p, suite = sys.argv[1:3]
s = open(p).read()
f = "../../src/lfric_apps/rose-stem/app/lfric_atm/file/"
g = '<grid_definition src="../metadata/grid_def_main.xml"/>'
assert g in s
s = s.replace(g, g + '\n    <grid_definition src="../metadata/grid_def_aero_ctl.xml"/>')
fd = '<field_definition src="../metadata/field_def_lbc_diags.xml"/>'
assert fd in s
s = s.replace(fd, fd + "".join('\n    <file_definition src="%s"/>' % n for n in
              (f + "file_def_ancil_main.xml", f + "file_def_ancil_ral.xml", f + "file_def_ancil_hadisst.xml", "file_def_lbcs.xml")))
grp = re.search(r'<field_group id="read_lfric_fd_dump_field_group".*?</field_group>', open(suite).read(), re.S).group(0)
m = re.search(r'(<file id="read_lfric_fd_dump"[^>]*>)\s*(</file>)', s)
assert m and "read_lfric_fd_dump_field_group" not in s
open(p, "w").write(s[:m.end(1)] + "\n" + grp + "\n      " + s[m.start(2):])
PY
      python3 -I "$R/scripts/make_standin_lbcs.py" "$d" "$d/mesh_seuk_MG.nc" --start-dump
      python3 -I "$R/scripts/make_standin_ancils.py" "$d" "$d/mesh_seuk_MG.nc" --regional
      radaer_data lam-ral4-dump-seuk
      echo "ral4-seuk_MG with stand-in start dump, ancillaries and LBCs: see make_glob_cases.sh. 1 rank, 8 steps, run_atm.sh lam-ral4-dump-seuk" >> "$d/case_info.txt" ;;
    ral4-dump-2T-seuk)  # lam-ral4-dump-seuk (make it first) on 8 ranks with 2 threads, as ral4-2T-seuk_MG; its files converted to NetCDF-4 (nc_open_par refuses
                        # classic). Fortran reference/install/lfric_atm.xios-par: run_atm.sh lam-ral4-dump-2T-seuk <absolute path of the binary> 8 (OMP_NUM_THREADS=2).
      b=$R/atm/lam-ral4-dump-seuk; d=$R/atm/lam-$t; mkdir -p "$d"
      cp "$b"/{case_info.txt,configuration.nml,iodef.xml,file_def_lbcs.xml,mesh_seuk_MG.nc} "$d/"
      cp -P "$b"/{spec,lut,precalc} "$d/"
      (cd "$b" && find lbc dump ancil -type f -name '*.nc') | while read -r f; do
        mkdir -p "$d/$(dirname "$f")"; nccopy -k 4 "$b/$f" "$d/$f" || exit 1
      done
      echo "lam-ral4-dump-seuk on 8 ranks with 2 threads: see make_glob_cases.sh" >> "$d/case_info.txt" ;;
    scm-gal10_bomex-out)   # atm/<case>: the single column with its diagnostics, as the suite runs it (every other scm case has write_diag off): the fields of the suite's
                       # file_def_diags_idealised.xml that the port writes, in lfric_fields.nc (4ts averages of 1ts values), on a planar mesh, whose coordinates XIOS gets
                       # scaled and the model puts right in the closed file. diag_active_files names lfric_diag, which is not in the XML, as in every suite task.
                       # 8 steps. (Not on 4 ranks, one a column: the Fortran stops in its first halo exchange, YAXT's xt_xmap_intersection_ext.c.) Fortran install/lfric_atm.xios-par-notrap (the parallel-NetCDF XIOS writes the UGRID file).
      b=$R/atm/scm-gal10_bomex; d=$R/atm/$t; mkdir -p "$d"
      cp "$b"/{case_info.txt,configuration.nml,iodef.xml,mesh_BiP2x2-50000x50000.nc} "$d/"; cp -P "$b/spec" "$d/"
      $P "$d/configuration.nml" io.write_diag=.true. io.diag_active_files="'lfric_diag'" io.write_initial=.true. time.timestep_end="'8'"
      python3 -B "$R/../tools/diagnostic_audit.py" "$R/src/lfric_apps" --suite-file idealised | sort -u > "$d/fields.txt"
      python3 -I - "$d/iodef.xml" "$d/fields.txt" <<'PY'
import re, sys
p, f = sys.argv[1:3]
s = open(p).read()
blk = '      <file id="lfric_fields" name="lfric_fields" output_freq="4ts" convention="UGRID" enabled=".TRUE.">\n        <field_group operation="average" freq_op="1ts">\n'
blk += "".join('          <field field_ref="%s" />\n' % i for i in open(f).read().split()) + '        </field_group>\n      </file>\n'
s, n = re.subn(r'[ \t]*<file id="lfric_diag".*?</file>\n', lambda m: blk, s, count=1, flags=re.S)
assert n == 1
open(p, "w").write(s)
PY
      rm "$d/fields.txt"
      echo "scm-gal10_bomex with diagnostics on the planar mesh: see make_glob_cases.sh. 8 steps, run_atm.sh $t <reference>/install/lfric_atm.xios-par-notrap 1" >> "$d/case_info.txt"
      echo "# Files compared bit for bit by tests/run_regression.cmake (FILE then the arguments of tests/compare_nc_bits).
lfric_fields.nc --skip Mesh2d
lfric_initial.nc --skip Mesh2d" > "$d/nc_bits_args.txt" ;;
    gal10-dump-regrav|gal10-dump-regrav-off)   # glob-gal10-dump-ancil (make it first) in a deep atmosphere (formulation shallow .false.), with regrav_interp, as nwp_gal10_regrav-C12; -off without it
      b=gal10-dump-ancil; d=$R/atm/glob-$t; mkdir -p "$d"
      cp "$R"/atm/glob-$b/{case_info.txt,configuration.nml,iodef.xml,mesh_C12.nc} "$d/"
      for l in spec dump lut precalc; do [ -L "$R/atm/glob-$b/$l" ] && cp -P "$R/atm/glob-$b/$l" "$d/"; done
      ln -sfn ../glob-$b/ancil "$d/ancil"
      $P "$d/configuration.nml" formulation.shallow=.false. initialization.regrav_interp=$([ $t = gal10-dump-regrav ] && echo .true. || echo .false.)
      echo "glob-$b in a deep atmosphere ($t): see make_glob_cases.sh. 1 rank, run_atm.sh glob-$t" >> "$d/case_info.txt" ;;
    gal10-dump-sd)   # glob-gal10-dump (make it first) with ancil_option 'start_dump', as aquaplanet-C12: the ozone and the sea surface temperature are fields of the
                     # dump, which this one lacks: in a file beside it (make_standin_option_inputs.py dump_fields) under the suite's ids (iodef_idealised.xml)
      b=gal10-dump; d=$R/atm/glob-$t; mkdir -p "$d"
      cp "$R"/atm/glob-$b/{case_info.txt,configuration.nml,iodef.xml,mesh_C12.nc} "$d/"
      for l in spec dump lut precalc; do [ -L "$R/atm/glob-$b/$l" ] && cp -P "$R/atm/glob-$b/$l" "$d/"; done
      python3 -I "$R/scripts/make_standin_option_inputs.py" dump_fields "$d" "$d/mesh_C12.nc" "$d/dump/nwp-gal9_N320L70_C12L70.nc" || exit 1
      $P "$d/configuration.nml" initialization.ancil_option="'start_dump'"
      python3 -I - "$d/iodef.xml" "$R/src/lfric_apps/rose-stem/app/lfric_atm/file/iodef_idealised.xml" <<'PY'
import re, sys
p, suite = sys.argv[1:3]
s, t = open(p).read(), open(suite).read()
fields = [re.search(r'<field id="%s" [^>]*/>' % i, t).group(0) for i in ("read_tstar", "read_ozone")]
m = re.search(r'(<file id="read_lfric_fd_dump".*?</file>)', s, re.S)
new = ('\n      <file id="read_dump_fields" name="ancil/dump_fields/dump_fields" mode="read" output_freq="1ts" convention="UGRID" cyclic="false" enabled=".TRUE.">\n'
       '       <field_group id="read_dump_fields_field_group" >\n' + "".join("        " + f + "\n" for f in fields) + '       </field_group>\n      </file>\n')
open(p, "w").write(s[:m.end()] + new + s[m.end():])
PY
      echo "glob-$b with ancil_option 'start_dump': see make_glob_cases.sh. 1 rank, run_atm.sh glob-$t" >> "$d/case_info.txt" ;;
    gal10-nonuniform-np30)   # glob-gal10, 4 steps, on 30 ranks (five a panel: columns of three and two) with panel_decomposition 'auto_nonuniform', as nwp_gal10_ragged-C48_MG
      d=$R/atm/glob-$t; mkdir -p "$d"
      cp "$R"/atm/glob-gal10/{configuration.nml,iodef.xml,mesh_C12.nc} "$d/"; cp -P "$R/atm/glob-gal10/spec" "$d/"
      $P "$d/configuration.nml" partitioning.panel_decomposition="'auto_nonuniform'" time.timestep_end="'4'"
      echo "glob-gal10 with panel_decomposition 'auto_nonuniform': 4 steps, run_atm.sh glob-$t \"\" 30" > "$d/case_info.txt" ;;
    scm-hd209458b-ckpt-w3|scm-hd209458b-ckpt-r3)   # atm/<case>: checkpoint and restart of a run with radiatively active gases from the chemistry scheme (hd209458b-C24 is run in two pieces)
      b=$R/atm/scm-hd209458b; d=$R/atm/$t; mkdir -p "$d"; w=restart_scm_hd209458b_0000000003.nc
      cp "$b"/{case_info.txt,configuration.nml,iodef.xml,mesh_BiP2x2-50000x50000.nc} "$d/"; cp -P "$b/spec" "$d/"
      case $t in
        *-w3) $P "$d/configuration.nml" files.checkpoint_stem_name="'restart_scm_hd209458b'" io.checkpoint_write=.true. time.timestep_end="'3'"
              echo "$w" > "$d/nc_bits_args.txt" ;;
        *-r3) $P "$d/configuration.nml" files.checkpoint_stem_name="'restart_scm_hd209458b'" io.checkpoint_read=.true. time.timestep_start="'4'" time.timestep_end="'8'"
              echo "$w" > "$d/restart_in.txt" ;;
      esac
      echo "scm-hd209458b with checkpoint/restart at step 3: see make_glob_cases.sh. 1 rank, run_atm.sh $t (the -r case reads the -w case's checkpoint, copied in)" >> "$d/case_info.txt" ;;
    *) echo "unknown case $t"; exit 1 ;;
  esac
done
