#!/bin/bash
cd ~/game-opt/lfric-kokkos/port
U=src/physics/um
tools/kcap_check.sh mphys $U/ls_ppn.cpp $U/ls_ppnc.cpp "$U/lsp_ice-lspice3d.cpp" $U/lsp_init.cpp $U/lsp_settle.cpp $U/lsp_fall.cpp $U/lsp_sedim_eulexp.cpp $U/lsp_subgrid.cpp $U/lsp_nucleation.cpp $U/lsp_deposition.cpp $U/lsp_riming.cpp $U/lsp_orogwater.cpp $U/lsp_capture.cpp $U/lsp_evap_snow.cpp $U/lsp_melting.cpp $U/lsp_evap.cpp $U/lsp_accretion.cpp $U/lsp_autoc.cpp $U/lsp_tidy.cpp $U/lsp_froude_moist.cpp $U/lsp_taper_ndrop.cpp $U/mphys_air_density_mod.cpp $U/lspcon-lspcon3c.cpp $U/gammaf-lspcon3c.cpp $U/lsp_moments.cpp $U/lsp_combine_precfrac.cpp $U/lsp_graup_autoc.cpp $U/lsp_evap_precfrac.cpp $U/lsp_fall_precfrac.cpp $U/lsp_update_precfrac.cpp $U/qsat_mod.cpp 2>&1
