// visbty (UM atmosphere_service/visbty.f90): visibility from the temperature, humidity, cloud water and aerosol.
#pragma once

namespace lfric::physics {

// visbty_mod: visbty. p_layer, t, q, qcl, aerosol and visibility have p_field points; rhcrit and prob are scalars.
void visbty(const double* p_layer, const double* t, const double* q, const double* qcl, const double* aerosol, double prob,
            double rhcrit, bool l_murk, int p_field, double* visibility);

// vistoqt_mod: vistoqt (atmosphere_service/vistoqt.f90): the total water that gives a visibility.
void vistoqt(const double* visibility, const double* qs, const double* aerosol, bool l_murk, int npoints, double* qt);

}  // namespace lfric::physics
