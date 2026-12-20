// fog_fr (UM atmosphere_service/fog_fr.f90): the probability of visibility below each threshold.
#pragma once

namespace lfric::physics {

// fog_fr_mod: fog_fr. Column-major as the Fortran: p_layer, q, qcl, t, aerosol (pfield, levels); rhcrit(levels), 1-based
// (rhcrit[k-1] is the Fortran rhcrit(k)); vis and ff (pfield, levels, nvis).
void fog_fr(const double* p_layer, const double* rhcrit, int levels, int pfield, const double* t, const double* aerosol, bool l_murk,
            const double* q, const double* qcl, const double* vis, double* ff, int nvis);

}  // namespace lfric::physics
