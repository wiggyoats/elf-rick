#!/bin/bash
# regenerate the conv_gr UM routines from the Fortran into src/physics/um
cd "$(dirname "$0")"
python3 f2c.py ../um conv_gr_code "$@"
