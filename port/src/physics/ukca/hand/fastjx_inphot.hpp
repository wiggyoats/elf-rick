// fastjx_inphot (fastjx_inphot_mod.f90): reads the FastJX spectral and scattering files (fastjx_dir, fjx_spec_file,
// fjx_scat_file) into ukca_init's cross-section / Mie arrays, which photol_setup then stores for photol_kernel.
// FastJX is roadmap item 5 and not ported: the files are not read here (the arrays stay empty), and the port stops
// "photol_kernel (FastJX) not ported" where the Fortran first runs it (the chemistry timestep of aerosol_ukca_alg).
#pragma once

namespace lfric::physics::uk {

template <class... A>
inline void fastjx_inphot(A&&...) {}

}  // namespace lfric::physics::uk
