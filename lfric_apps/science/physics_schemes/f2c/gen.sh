#!/bin/bash
# regenerate the conv_gr UM routines from the Fortran into science/physics_schemes/um
# Needs the Fortran sources and coverage under lfric_apps/reference (untracked; see reference/scripts).
# Environment: F2C_CAT / COVCASE choose the coverage (see f2c.py), LFRIC_APPS_DIR the lfric_apps clone when this
# script is run from elsewhere, F2C_CACHE where the Fortran index is cached (default: the temp directory), and
# F2C_KERNEL_DIR where the conv_gr kernel wrapper draft goes (default: a scratch directory, because
# interfaces/physics_schemes_interface/kernel/conv_gr.cpp was edited by hand after it was generated).
# The routines in um/ were also edited by hand and filled from other cases' coverage (tools/splice_stubs.py), so
# the default (BOMEX) coverage regenerates 17 of the 40 listed files unchanged and stubs lines in the other 23.
cd "$(dirname "$0")"
python3 f2c.py ../um conv_gr_code "$@"
