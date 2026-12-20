// fastjx_miesct (UKCA)
#pragma once

#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"

namespace lfric::physics::uk {

void fastjx_miesct(double* fj_p, double* fjt_p, double* fjb_p, double* pomega_p, double* fz_p, double* ztau_p, double* zflux_p, double* rfl_p, double u0, int nd);
void legnd0(double x, double* pl_p, int n);
void blkslv(double* fj_p, double* pomega_p, double* fz_p, double* ztau_p, double* zflux_p, double* rfl_p, double* pm_p, double* pm0_p, double* fjtop_p, double* fjbot_p, int nd);
void gen_id(double* pomega_p, double* fz_p, double* ztau_p, double zflux, double rfl, double* pm_p, double* pm0_p, double* b_p, double* cc_p, double* aa_p, double* a_p, double* h_p, double* c_p, int nd);
void matinw(double* b_p, double* a_p);

}  // namespace lfric::physics::uk
