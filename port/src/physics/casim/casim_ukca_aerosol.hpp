// The GLOMAP-mode aerosol as CASIM sees it (full UKCA with casim_aerosol_option > 0):
//   casim_ukca_tracer_column (support/casim_ukca_tracer_mod.f90): one column of the 21 mode tracers, laid out as
//     the UM's tracer_ukca(0:nlayers, tr_ukca) in UKCA's tracer order;
//   examine_ukca_aerosol_column, activate_column_ukca (large_scale_precipitation/CASIM/
//     casim_activation_in_um_mod.f90): the CASIM mode properties from those tracers, and the Abdul-Razzak and Ghan
//     activation of the liquid cloud the fast physics has made.
#pragma once
#include "physics/casim/casim_common.hpp"

namespace lfric::physics::casim {

// tr[i]: the 21 tracer fields in the Fortran's argument order (n_ait_sol, ait_sol_su, ..., cor_ins_du); wb: the
// 0-based index of the column's level 0.
A2<double> casim_ukca_tracer_column(int nlayers, int wb, const double* const tr[21]);

void examine_ukca_aerosol_column(A2<double>& tracer_ukca, const A1<double>& t_col, const A1<double>& p_col,
                                 const A1<double>& rho_col);

void activate_column_ukca(const A1<double>& cloud_mass_post_qtbal, const A1<double>& cloud_mass_pre_ap2,
                          const A1<double>& rho_col, const A1<double>& t_col, const A1<double>& p_col,
                          const A1<double>& cf_liquid, const A1<double>& cf_liquid_pre_ap2, const A1<double>& w_tke,
                          A1<double>& cloudnumber_col, A2<double>& tracer_ukca_col);

}  // namespace lfric::physics::casim
