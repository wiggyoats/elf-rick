#!/bin/bash
# Make a suite lfric_atm task's configuration with an analytic start in place of the Met Office start dump and
# ancillaries (as make_glob_cases.sh does), for surveying what the port refuses beyond the data:
#   make_analytic_atm_case.sh <task, e.g. nwp_gal10-C12> <out dir> [timesteps]
# Adds the no_aerosol opt (the aerosol climatologies are ancillaries). The temperature profile is the US
# Standard Atmosphere as potential temperature up to 90 km, so that tops at 80 or 85 km keep a positive pressure
# (the 40 km profile of make_glob_cases.sh does not).
R=$(cd "$(dirname "$0")/.." && pwd)
task=$1; d=$2; mkdir -p "$d"
ATM_EXTRA_OPTS=no_aerosol python3 -I "$R/scripts/make_rose_stem_atm_case.py" "$task" "$d" "${3:-1}" > "$d/case_info.txt" ||
  python3 -I "$R/scripts/make_rose_stem_atm_case.py" "$task" "$d" "${3:-1}" > "$d/case_info.txt"
python3 -I "$R/scripts/nml_patch.py" "$d/configuration.nml" \
  initialization.ancil_option="'none'" initialization.init_option="'analytic'" idealised.test="'specified_profiles'" \
  initial_wind.profile="'constant_uv'" initial_wind.smp_init_wind=.false. initial_wind.u0=0.0 initial_wind.v0=0.0 \
  initial_temperature.profile_variable="'potential'" initial_temperature.profile_size=15 \
  initial_temperature.profile_heights=0.0,800.0,1200.0,3500.0,8200.0,12500.0,13500.0,20000.0,30000.0,40000.0,50000.0,60000.0,70000.0,80000.0,90000.0 \
  initial_temperature.profile_data=300.0,300.0,302.0,309.0,321.0,342.0,352.0,496.0,802.0,1336.0,2108.0,2742.0,3690.0,5240.0,8150.0 \
  initial_vapour.profile_variable="'mr'" initial_vapour.profile_size=7 \
  initial_vapour.profile_heights=0.0,680.0,1300.0,3500.0,5200.0,7000.0,12000.0 \
  initial_vapour.profile_data=17.0e-3,13.0e-3,8.5e-3,4.3e-3,1.5e-3,1.0e-4,1.0e-6 \
  orography.orog_init_option="'none'" > /dev/null
