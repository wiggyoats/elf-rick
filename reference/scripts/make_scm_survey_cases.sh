#!/bin/bash
# Makes reference/atm/scm-<test> for the Met Office single-column lfric_atm tests
# (group lfric_atm_scm_azspice_developer) from the rose-stem task list.
#   make_scm_survey_cases.sh [test...]     (default: all)
source "$(dirname "$0")/env.sh"
P="python3 -I $R/scripts/nml_patch.py"
tests=${@:-gal10_bomex coma9_bomex comorph_dev_bomex gal10_cbl_dry gal10_comp_tran_ref gal10_dice2 gal10_gabls4 gal10_sahara gal10_seaice gal10_snow gal10_toga coma9_toga comorph_dev_toga llcs rad_gas ral4_constrain ral4_moruses ral4_urban2t ukca_land ukca_sea hd209458b}
for t in $tests; do
  d=$R/atm/scm-$t; mkdir -p "$d"
  python3 -I "$R/scripts/make_rose_stem_atm_case.py" scm_$t-BiP2x2-50000x50000 "$d" > "$d/case_info.txt"
  cp "$R"/atm/scm-bomex/{iodef.xml,mesh_BiP2x2-50000x50000.nc} "$d/"
  sed -i 's/^write_diag=.true.,/write_diag=.false.,/' "$d/configuration.nml"
  # SOCRATES spectral files (rose "spec" = socrates/data/spectra/ga9, in the socrates repo at 2026.07.1)
  ln -sfn ../../src/socrates/data/spectra/ga9 "$d/spec"
  # RADAER's look-up tables (rose "lut" = um_aux/UKCA/radaer/ga7_1) and precalculated data ("precalc" = um_aux/spectral/ga7_1):
  # Met Office data in the main checkout's reference/data-incoming, linked and never copied (the UKCA single columns keep l_radaer on)
  case $t in ukca_*)
    ln -sfn ../../../../lfric-kokkos/reference/data-incoming/um_aux/um_aux/UKCA/radaer/ga7_1 "$d/lut"
    ln -sfn ../../../../lfric-kokkos/reference/data-incoming/um_aux/um_aux/spectral/ga7_1 "$d/precalc" ;;
  esac
  case $t in hd209458b)
    # The task's spectral files (socrates-spectral hd209458b) are not available here, so radiation uses the ga9 spectra (as glob-thai-isot does).
    $P "$d/configuration.nml" radiation.spectral_file_lw="'spec/sp_lw_ga9'" radiation.spectral_file_sw="'spec/sp_sw_ga9'" io.diag_active_files=
    # The flexchem scheme's write_field calls stop the Fortran when write_diag is false ("write_method not set up"), so write_diag stays true
    # as in the task. The reference's XIOS has no parallel netCDF, so it cannot write a UGRID file ("multiple_file is not yet implemented for
    # UGRID files"); the case's iodef is the survey one with its one output file disabled, so every field is written to no file.
    sed -i 's/^write_diag=.false.,/write_diag=.true.,/' "$d/configuration.nml"
    printf '%s\n' "note: the task's spectral files (socrates-spectral hd209458b) are not available: radiation uses the ga9 spectra (sp_lw_ga9, sp_sw_ga9), in the Fortran reference and the port alike" "note: write_diag stays on (the flexchem write_field calls need it) with no diagnostic file active, because the reference's XIOS cannot write UGRID files" >> "$d/case_info.txt"
    rm -f "$d/iodef.xml" "$d/file_def_diags_flexchem.xml"
    sed -E 's#(<file id="lfric_(diag|averages|initial)" .*)enabled=".TRUE."#\1enabled=".FALSE."#' "$R/atm/scm-bomex/iodef.xml" > "$d/iodef.xml"
    grep -q 'name="lfric_diag" output_freq="6h" convention="UGRID" enabled=".FALSE."' "$d/iodef.xml" || { echo "iodef edit failed"; exit 1; } ;;
  esac
  echo "$t: $(head -1 $d/case_info.txt)"
done
