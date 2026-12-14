#!/bin/bash
# Makes reference/atm/scm-<test> for the Met Office single-column lfric_atm tests
# (group lfric_atm_scm_azspice_developer) from the rose-stem task list.
#   make_scm_survey_cases.sh [test...]     (default: all)
source "$(dirname "$0")/env.sh"
tests=${@:-gal10_bomex coma9_bomex comorph_dev_bomex gal10_cbl_dry gal10_comp_tran_ref gal10_dice2 gal10_gabls4 gal10_sahara gal10_seaice gal10_snow gal10_toga coma9_toga comorph_dev_toga llcs rad_gas ral4_constrain ral4_moruses ral4_urban2t ukca_land ukca_sea}
for t in $tests; do
  d=$R/atm/scm-$t; mkdir -p "$d"
  python3 -I "$R/scripts/make_rose_stem_atm_case.py" scm_$t-BiP2x2-50000x50000 "$d" > "$d/case_info.txt"
  cp "$R"/atm/scm-bomex/{iodef.xml,mesh_BiP2x2-50000x50000.nc} "$d/"
  sed -i 's/^write_diag=.true.,/write_diag=.false.,/' "$d/configuration.nml"
  # SOCRATES spectral files (rose "spec" = socrates/data/spectra/ga9, in the socrates repo at 2026.07.1)
  ln -sfn ../../src/socrates/data/spectra/ga9 "$d/spec"
  # RADAER's look-up tables (lut, precalc) are Met Office data: the UKCA single columns run with it off
  case $t in ukca_*) python3 -I "$R/scripts/nml_patch.py" "$d/configuration.nml" aerosol.l_radaer=.false. > /dev/null ;; esac
  echo "$t: $(head -1 $d/case_info.txt)"
done
