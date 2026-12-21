#!/bin/bash
A=$(cd "$(dirname "$0")/.." && pwd)   # lfric_apps
X=$(cd "$A/.." && pwd)                 # the directory holding the clones (jules/, ukca/, ...)
JU=${LFRIC_JULES_DIR:-$X/jules}/jules  # translated JULES
UM=$A/science/physics_schemes/um       # translated UM
"$A/tools/kcap_check.sh" mphys $UM/ls_ppn.cpp $UM/ls_ppnc.cpp "$UM/lsp_ice-lspice3d.cpp" $UM/lsp_init.cpp $UM/lsp_settle.cpp $UM/lsp_fall.cpp $UM/lsp_sedim_eulexp.cpp $UM/lsp_subgrid.cpp $UM/lsp_nucleation.cpp $UM/lsp_deposition.cpp $UM/lsp_riming.cpp $UM/lsp_orogwater.cpp $UM/lsp_capture.cpp $UM/lsp_evap_snow.cpp $UM/lsp_melting.cpp $UM/lsp_evap.cpp $UM/lsp_accretion.cpp $UM/lsp_autoc.cpp $UM/lsp_tidy.cpp $UM/lsp_froude_moist.cpp $UM/lsp_taper_ndrop.cpp $UM/mphys_air_density_mod.cpp $UM/lspcon-lspcon3c.cpp $UM/gammaf-lspcon3c.cpp $UM/lsp_moments.cpp $UM/lsp_combine_precfrac.cpp $UM/lsp_graup_autoc.cpp $UM/lsp_evap_precfrac.cpp $UM/lsp_fall_precfrac.cpp $UM/lsp_update_precfrac.cpp $UM/qsat_mod.cpp 2>&1
