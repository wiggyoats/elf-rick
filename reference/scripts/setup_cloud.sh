#!/bin/bash
# Sets up a fresh Ubuntu 24.04 machine (such as a Claude Code cloud session) to build and test the port
# against the committed reference logs, without the gitignored trees of the original machine.
#   reference/scripts/setup_cloud.sh
# What it fetches (into gitignored places):
#   - system packages: gfortran, OpenMPI, NetCDF (serial and MPI), HDF5 (OpenMPI), netcdf-fortran, Perl URI
#   - Kokkos 5.3.0 and Catch2 3.8.1 by git into ../deps (GitHub release tarballs may be blocked by a proxy;
#     pass them to CMake as FETCHCONTENT_SOURCE_DIR_KOKKOS / _CATCH2)
#   - reference/src: lfric_core and lfric_apps at the port's commits (XML metadata and the Fortran sources),
#     SOCRATES 2026.07.1 (the ga9 spectral files the radiation cases link as spec/), JULES at lfric_apps's ref,
#     and XIOS2 built with parallel NetCDF as reference/src/xios-par
#   - iodef.xml in every reference/atm case (lfric_atm's example, using_server false), as make_atm_case.sh does
# The Fortran lfric_atm (the UM physics is in lfric_apps; the private UM repository is not needed) is built
# separately by build_lfric_atm_cloud.sh, after installing, as tested on Ubuntu 24.04:
#   - YAXT 0.11.5.2 into install/yaxt: https://swprojects.dkrz.de/redmine/attachments/download/552/yaxt-0.11.5.2.tar.gz,
#     configured FC=mpif90 CC=mpicc --with-idxtype=long (8-byte indices: LFRic needs them) and, as root,
#     --without-regard-for-quality (configure's MPI launch test fails as root)
#   - shumlib (github.com/MetOffice/shumlib) into install/shumlib, built serially
#   - venv: psyclone==3.3.1, pyyaml, jinja2, rose_picker (github.com/MetOffice/rose_picker, 2026.07.1)
#   - apt: rsync, time
# Built so, with gfortran 13 on an Intel Xeon, it reproduces glob-gal10 and glob-aqua bit for bit.
# The kernel captures (reference/atm/*/kcap) are not remade here; the kcap tests are not registered without them.
# Note: a different CPU gives the Fortran different last bits (gfortran's MATMUL picks a kernel per CPU, e.g.
# AVX-512 on Intel); compare new Fortran runs with that in mind. The committed logs come from an AMD Ryzen.
set -e
R="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
TOP="$(cd "$R/.." && pwd)"
DEPS="${DEPS:-$(cd "$TOP/.." && pwd)/deps}"

export DEBIAN_FRONTEND=noninteractive
apt-get update -qq
apt-get install -y -qq gfortran libopenmpi-dev openmpi-bin libnetcdf-dev libnetcdf-mpi-dev libnetcdff-dev \
  libhdf5-openmpi-dev netcdf-bin libcurl4-openssl-dev liburi-perl ninja-build cmake > /dev/null

clone_tag() {  # url tag dir
  [ -d "$3" ] || git clone -q --depth 1 --branch "$2" "$1" "$3"
}
clone_sha() {  # url sha dir
  [ -d "$3" ] && return
  git init -q "$3"
  git -C "$3" remote add origin "$1"
  git -C "$3" fetch -q --depth 1 origin "$2"
  git -C "$3" checkout -q FETCH_HEAD
}

mkdir -p "$DEPS" "$R/src"
clone_tag https://github.com/kokkos/kokkos.git 5.3.0 "$DEPS/kokkos-src"
clone_tag https://github.com/catchorg/Catch2.git v3.8.1 "$DEPS/catch2-src"
clone_sha https://github.com/MetOffice/lfric_core 09be4966f7b383b80fd57ab705e015805216c19a "$R/src/lfric_core"
clone_sha https://github.com/MetOffice/lfric_apps 614dccfdccbef465f009b59bc2f7a64ee88bf2ce "$R/src/lfric_apps"
clone_tag https://github.com/MetOffice/socrates.git 2026.07.1 "$R/src/socrates"
clone_sha https://github.com/MetOffice/jules 056beaf218777c4480450dfc2177d62b627e7c23 "$R/src/jules"

# reference/atm/metadata is a link to ../metadata (the original machine's link to lfric_atm's XIOS metadata)
[ -e "$R/metadata" ] || ln -sfn src/lfric_apps/applications/lfric_atm/metadata "$R/metadata"

# lfric_atm's example iodef in every atm case directory
E="$R/src/lfric_apps/applications/lfric_atm/example/iodef.xml"
for d in "$R"/atm/*/; do
  if [ -f "$d/configuration.nml" ] && [ ! -f "$d/iodef.xml" ]; then
    cp "$E" "$d/"
    sed -i 's#"using_server" type = "bool" >true<#"using_server" type = "bool" >false<#' "$d/iodef.xml"
  fi
done

# gungho_model's example XML in every gungho_model case directory (its metadata paths pointed at ./metadata, a
# link to lfric_atm's metadata, which the test runner copies into the work directory)
E="$R/src/lfric_apps/applications/gungho_model/example"
M="$R/src/lfric_apps/applications/lfric_atm/metadata"
for d in "$R"/gm-*/; do
  if [ -f "$d/configuration.nml" ] && [ ! -f "$d/iodef.xml" ]; then
    cp "$E/iodef.xml" "$E"/file_def_*.xml "$d/"
    sed -i 's#\.\./\.\./lfric_atm/metadata/#./metadata/#g; s#"using_server" type = "bool" >true<#"using_server" type = "bool" >false<#' \
      "$d/iodef.xml"
    ln -sfn "$M" "$d/metadata"
  fi
done

# XIOS2 against the MPI NetCDF and HDF5 (the port's release preset links reference/src/xios-par)
X="$R/src/xios-par"
clone_tag https://gitlab.in2p3.fr/ipsl/projets/xios-projects/xios.git XIOS2 "$X"
if [ ! -f "$X/lib/libxios.a" ]; then
  sed -e 's/^%MAKE .*/%MAKE           make/' "$X/arch/arch-GCC_LINUX.fcm" > "$X/arch/arch-LFRIC_PAR.fcm"
  cat > "$X/arch/arch-LFRIC_PAR.path" <<'EOF'
NETCDF_INCDIR="-I/usr/lib/x86_64-linux-gnu/netcdf/mpi/include -I/usr/include"
NETCDF_LIBDIR="-L/usr/lib/x86_64-linux-gnu/netcdf/mpi -L/usr/lib/x86_64-linux-gnu"
NETCDF_LIB="-lnetcdff -lnetcdf"
MPI_INCDIR=""
MPI_LIBDIR=""
MPI_LIB="-lcurl"
HDF5_INCDIR="-I/usr/lib/x86_64-linux-gnu/hdf5/openmpi/include"
HDF5_LIBDIR="-L/usr/lib/x86_64-linux-gnu/hdf5/openmpi"
HDF5_LIB="-lhdf5_hl -lhdf5 -lz"
BOOST_INCDIR=""
BOOST_LIBDIR=""
BOOST_LIB=""
OASIS_INCDIR=""
OASIS_LIBDIR=""
OASIS_LIB=""
EOF
  : > "$X/arch/arch-LFRIC_PAR.env"
  (cd "$X" && ./make_xios --prod --arch LFRIC_PAR --job "$(nproc)")
fi

# The tests run up to 24 ranks; on a small machine OpenMPI must be allowed to oversubscribe (and, as root, to run).
echo "export OMPI_MCA_rmaps_base_oversubscribe=1 OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1"
echo "Now: cd $TOP/port && cmake --preset release -DFETCHCONTENT_SOURCE_DIR_KOKKOS=$DEPS/kokkos-src" \
     "-DFETCHCONTENT_SOURCE_DIR_CATCH2=$DEPS/catch2-src && cmake --build --preset release && ctest --preset release"
