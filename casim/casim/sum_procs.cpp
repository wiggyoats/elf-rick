// Port of casim/sum_procs.f90 (module sum_process).
// size(iprocs) is V1::n (see report: farray.hpp V1 needs an element count).
#include "physics/casim/sum_procs.hpp"

#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_parameters.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"

namespace lfric::physics::casim {

// sum_aprocs (sum_procs.f90)
void sum_aprocs(double dst, int nz, V2<process_rate> procs, V2<double> tend, V1<process_name> iprocs) {
  using mphys_switches::ntotala;
  using mphys_parameters::ZERO_REAL_WP;
  using sum_process::aerosol_tend_temp;

  int iproc = uninit_value<int>();

  for (double& x : aerosol_tend_temp.v) x = ZERO_REAL_WP;

  const int nproc = iprocs.n;

  for (int i = 1; i <= nproc; ++i) {
    if (iprocs(i).on) {
      iproc = iprocs(i).id;
      for (int iq = 1; iq <= ntotala; ++iq) {
        for (int k = 1; k <= nz; ++k) {
          aerosol_tend_temp(k, iq) = aerosol_tend_temp(k, iq) + procs(iq, iproc).column_data(k) * dst;
        }
      }
    }
  }

  // Add on tendencies to those already passed in.
  const int n1 = aerosol_tend_temp.n1;
  const int n2 = n1 > 0 ? int(aerosol_tend_temp.v.size()) / n1 : 0;
  for (int j = 0; j < n2; ++j)
    for (int i = 0; i < n1; ++i)
      tend(tend.lo1 + i, tend.lo2 + j) = tend(tend.lo1 + i, tend.lo2 + j) + aerosol_tend_temp(aerosol_tend_temp.lo1 + i, aerosol_tend_temp.lo2 + j);
}

// sum_procs (sum_procs.f90)
void sum_procs(int ixy_inner, double dst, int nz, V2<process_rate> procs, V2<double> tend,
               V1<process_name> iprocs, const bool* l_thermalexchange, const int* i_thirdmoment,
               const V2<double>* qfields, const bool* l_passive) {
  using mphys_switches::i_th;
  using mphys_switches::i_ql;
  using mphys_switches::i_qr;
  using mphys_switches::i_qs;
  using mphys_switches::i_qi;
  using mphys_switches::i_qg;
  using mphys_switches::l_warm;
  using mphys_switches::ntotalq;
  using passive_fields::rexner;
  using mphys_constants::cp;
  using mphys_constants::Lv;
  using mphys_constants::Ls;
  using mphys_parameters::ZERO_REAL_WP;
  using sum_process::tend_temp;
  (void)i_thirdmoment;  // third-moment code is commented out in the Fortran
  (void)qfields;

  bool do_thermal = false;
  if (l_thermalexchange != nullptr) do_thermal = *l_thermalexchange;

  bool do_update = true;
  if (l_passive != nullptr) do_update = !*l_passive;

  for (double& x : tend_temp.v) x = ZERO_REAL_WP;

  const int nproc = iprocs.n;

  for (int i = 1; i <= nproc; ++i) {
    const int iproc = iprocs(i).id;
    for (int iq = 1; iq <= ntotalq; ++iq) {
      for (int k = 1; k <= nz; ++k) {
        tend_temp(k, iq) = tend_temp(k, iq) + procs(iq, iproc).column_data(k) * dst;
      }
    }
  }

  // Calculate the thermal exchange values
  // (this overwrites anything that was already stored in the theta tendency)
  if (do_thermal) {
    for (int k = 1; k <= nz; ++k) {
      tend_temp(k, i_th) = (tend_temp(k, i_ql) + tend_temp(k, i_qr)) * Lv / cp * rexner(k, ixy_inner);
    }
    if (!l_warm) {
      for (int k = 1; k <= nz; ++k) {
        tend_temp(k, i_th) = tend_temp(k, i_th) +
                             (tend_temp(k, i_qi) + tend_temp(k, i_qs) + tend_temp(k, i_qg)) * Ls / cp * rexner(k, ixy_inner);
      }
    }
  }

  if (do_update) {
    const int n1 = tend_temp.n1;
    const int n2 = n1 > 0 ? int(tend_temp.v.size()) / n1 : 0;
    for (int j = 0; j < n2; ++j)
      for (int i = 0; i < n1; ++i)
        tend(tend.lo1 + i, tend.lo2 + j) = tend(tend.lo1 + i, tend.lo2 + j) + tend_temp(tend_temp.lo1 + i, tend_temp.lo2 + j);
  }
}

}  // namespace lfric::physics::casim
