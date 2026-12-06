// Port of casim/mphys_tidy.f90 (module mphys_tidy), aerosol_option=0 configuration.
// size(iprocs) is V1::n (see report: farray.hpp V1 needs an element count).
#include "physics/casim/mphys_tidy.hpp"

#include <cmath>
#include <limits>

#include "physics/casim/mphys_constants.hpp"
#include "physics/casim/mphys_switches.hpp"
#include "physics/casim/passive_fields.hpp"
#include "physics/casim/qsat_casim_func.hpp"
#include "physics/casim/thresholds.hpp"

namespace lfric::physics::casim {

namespace {
// Fortran SPACING(x) for double (gfortran: 0 or tiny results give tiny(x)).
double fspacing(double x) {
  if (x == 0.0) return std::numeric_limits<double>::min();
  int e;
  std::frexp(x, &e);
  if (e - 53 < -1022) return std::numeric_limits<double>::min();
  return std::ldexp(1.0, e - 53);
}
constexpr double fepsilon = std::numeric_limits<double>::epsilon();
}  // namespace

// initialise_mphystidy (mphys_tidy.f90)
void initialise_mphystidy() {
  using mphys_switches::l_process;
  using thresholds::thresh_tidy;
  using namespace mphys_tidy;

  const int lo = thresh_tidy.lo;
  const int hi = thresh_tidy.lo + int(thresh_tidy.v.size()) - 1;
  thresh = A1<double>(lo, hi);
  qin_thresh = A1<double>(lo, hi);

  if (l_process) throw std::runtime_error("initialise_mphystidy: aerosol processing (l_process) not ported");

  current_l_negonly = true;
  recompute_constants(true);
  current_qin_l_negonly = true;
  recompute_qin_constants(true);
}

// recompute_qin_constants (mphys_tidy.f90)
void recompute_qin_constants(bool l_negonly) {
  using thresholds::thresh_tidy;
  using mphys_tidy::qin_thresh;

  for (std::size_t i = 0; i < qin_thresh.v.size(); ++i) qin_thresh.v[i] = thresh_tidy.v[i];
  if (l_negonly) {
    for (std::size_t i = 0; i < qin_thresh.v.size(); ++i) qin_thresh.v[i] = 0.0 * qin_thresh.v[i];
  }
}

// recompute_constants (mphys_tidy.f90)
void recompute_constants(bool l_negonly) {
  using thresholds::thresh_tidy;
  using mphys_tidy::thresh;

  if (l_negonly) {
    for (double& x : thresh.v) x = 0.0;
  } else {
    for (std::size_t i = 0; i < thresh.v.size(); ++i) thresh.v[i] = thresh_tidy.v[i];
  }
}

// finalise_mphystidy (mphys_tidy.f90)
void finalise_mphystidy() {
  using namespace mphys_tidy;
  athresh = A1<double>();
  thresh = A1<double>();
  qin_thresh = A1<double>();
}

// qtidy (mphys_tidy.f90). Aerosol branches (l_process) are not ported.
void qtidy(int ixy_inner, double dt, int nz, V2<double> qfields, V2<process_rate> procs, V2<double> aerofields,
           V1<aerosol_active> aeroact, V1<aerosol_active> dustact, V1<aerosol_active> aeroice,
           V1<aerosol_active> dustliq, V2<process_rate> aeroprocs, const process_name& i_proc,
           const process_name& i_aproc, const bool* l_negonly) {
  using mphys_switches::i_qv;
  using mphys_switches::i_ql;
  using mphys_switches::i_nl;
  using mphys_switches::i_qr;
  using mphys_switches::i_nr;
  using mphys_switches::i_m3r;
  using mphys_switches::i_th;
  using mphys_switches::i_qi;
  using mphys_switches::i_ni;
  using mphys_switches::i_qs;
  using mphys_switches::i_ns;
  using mphys_switches::i_m3s;
  using mphys_switches::i_qg;
  using mphys_switches::i_ng;
  using mphys_switches::i_m3g;
  using mphys_switches::l_2mc;
  using mphys_switches::l_2mr;
  using mphys_switches::l_2mi;
  using mphys_switches::l_2ms;
  using mphys_switches::l_2mg;
  using mphys_switches::l_warm;
  using mphys_switches::l_process;
  using mphys_switches::ntotalq;
  using mphys_switches::l_tidy_conserve_E;
  using mphys_switches::l_tidy_conserve_q;
  using mphys_constants::Lv;
  using mphys_constants::Ls;
  using mphys_constants::cp;
  using passive_fields::exner;
  using mphys_tidy::thresh;
  using mphys_tidy::current_l_negonly;

  (void)aerofields; (void)aeroact; (void)dustact; (void)aeroice; (void)dustliq; (void)aeroprocs; (void)i_aproc;
  if (l_process) throw std::runtime_error("qtidy: aerosol processing (l_process) not ported");

  bool nl_reset = false, ql_reset = false, nr_reset = false, qr_reset = false, m3r_reset = false;
  bool qi_reset = false, ni_reset = false, qs_reset = false, ns_reset = false, m3s_reset = false;
  bool qg_reset = false, ng_reset = false, m3g_reset = false;
  double dmass = uninit_value<double>(), dnumber = uninit_value<double>();
  bool l_qpos = false, l_qsmall = false;

  // l_qsig(0:ntotalq), l_qsneg(0:ntotalq)
  A1<lg> l_qsig(0, ntotalq, lg(0));
  A1<lg> l_qsneg(0, ntotalq, lg(0));

  for (int k = 1; k <= nz; ++k) {
    nr_reset = false;
    qr_reset = false;
    m3r_reset = false;
    nl_reset = false;
    ql_reset = false;
    ni_reset = false;
    qi_reset = false;
    qs_reset = false;
    ns_reset = false;
    m3s_reset = false;
    qg_reset = false;
    ng_reset = false;
    m3g_reset = false;

    if (l_negonly != nullptr) {
      if (*l_negonly != current_l_negonly) {
        current_l_negonly = *l_negonly;
        recompute_constants(*l_negonly);
      }
    } else if (current_l_negonly) {
      current_l_negonly = false;
      recompute_constants(false);
    }

    for (int iq = 1; iq <= ntotalq; ++iq) {
      l_qsig(iq) = qfields(k, iq) > thresh(iq);

      l_qpos = qfields(k, iq) > 0.0;

      l_qsmall = (!l_qsig(iq)) && l_qpos;

      l_qsneg(iq) = qfields(k, iq) < 0.0 || l_qsmall;
    }

    // What should be reset?
    ql_reset = l_qsneg(i_ql);
    if (l_2mc) {
      nl_reset = l_qsneg(i_nl) || (l_qsig(i_nl) && ql_reset);
      ql_reset = ql_reset || (l_qsig(i_ql) && nl_reset);
    }
    qr_reset = l_qsneg(i_qr);
    if (l_2mr) {
      nr_reset = l_qsneg(i_nr) || (l_qsig(i_nr) && qr_reset);
      qr_reset = qr_reset || (l_qsig(i_qr) && nr_reset);
    }

    if (!l_warm) {
      qi_reset = l_qsneg(i_qi);
      if (l_2mi) {
        ni_reset = l_qsneg(i_ni) || (l_qsig(i_ni) && qi_reset);
        qi_reset = qi_reset || (l_qsig(i_qi) && ni_reset);
      }

      qs_reset = l_qsneg(i_qs);
      if (l_2ms) {
        ns_reset = l_qsneg(i_ns) || (l_qsig(i_ns) && qs_reset);
        qs_reset = qs_reset || (l_qsig(i_qs) && ns_reset);
      }

      qg_reset = l_qsneg(i_qg);
      if (l_2mg) {
        ng_reset = l_qsneg(i_ng) || (l_qsig(i_ng) && qg_reset);
        qg_reset = qg_reset || (l_qsig(i_qg) && ng_reset);
      }
    }

    // Consistency following aerosol
    nl_reset = ql_reset && l_qsig(i_nl);
    nr_reset = nr_reset && l_qsig(i_nr);
    m3r_reset = m3r_reset && l_qsig(i_m3r);
    ni_reset = qi_reset && l_qsig(i_ni);
    ns_reset = ns_reset && l_qsig(i_ns);
    m3s_reset = m3s_reset && l_qsig(i_m3s);
    ng_reset = ng_reset && l_qsig(i_ng);
    m3g_reset = m3g_reset && l_qsig(i_m3g);

    // Now reset things...
    if (ql_reset || nl_reset) {
      dmass = qfields(k, i_ql) / dt;
      procs(i_ql, i_proc.id).column_data(k) = -dmass;
      if (l_tidy_conserve_q) procs(i_qv, i_proc.id).column_data(k) = dmass;
      if (l_tidy_conserve_E) procs(i_th, i_proc.id).column_data(k) = -Lv * dmass / cp / exner(k, ixy_inner);
      if (l_2mc) {
        dnumber = qfields(k, i_nl) / dt;
        procs(i_nl, i_proc.id).column_data(k) = -dnumber;
      }
    }

    if (qr_reset || nr_reset || m3r_reset) {
      dmass = qfields(k, i_qr) / dt;
      procs(i_qr, i_proc.id).column_data(k) = -dmass;
      if (l_tidy_conserve_q) procs(i_qv, i_proc.id).column_data(k) = procs(i_qv, i_proc.id).column_data(k) + dmass;
      if (l_tidy_conserve_E)
        procs(i_th, i_proc.id).column_data(k) = procs(i_th, i_proc.id).column_data(k) - Lv * dmass / cp / exner(k, ixy_inner);
      if (l_2mr) {
        dnumber = qfields(k, i_nr) / dt;
        procs(i_nr, i_proc.id).column_data(k) = -dnumber;
      }
    }

    if (!l_warm) {
      if (qi_reset || ni_reset) {
        dmass = qfields(k, i_qi) / dt;
        procs(i_qi, i_proc.id).column_data(k) = -dmass;
        if (l_tidy_conserve_q) procs(i_qv, i_proc.id).column_data(k) = procs(i_qv, i_proc.id).column_data(k) + dmass;
        if (l_tidy_conserve_E)
          procs(i_th, i_proc.id).column_data(k) = procs(i_th, i_proc.id).column_data(k) - Ls * dmass / cp / exner(k, ixy_inner);
        if (l_2mi) {
          dnumber = qfields(k, i_ni) / dt;
          procs(i_ni, i_proc.id).column_data(k) = -dnumber;
        }
      }

      if (qs_reset || ns_reset || m3s_reset) {
        dmass = qfields(k, i_qs) / dt;
        procs(i_qs, i_proc.id).column_data(k) = -dmass;
        if (l_tidy_conserve_q) procs(i_qv, i_proc.id).column_data(k) = procs(i_qv, i_proc.id).column_data(k) + dmass;
        if (l_tidy_conserve_E)
          procs(i_th, i_proc.id).column_data(k) = procs(i_th, i_proc.id).column_data(k) - Ls * dmass / cp / exner(k, ixy_inner);
        if (l_2ms) {
          dnumber = qfields(k, i_ns) / dt;
          procs(i_ns, i_proc.id).column_data(k) = -dnumber;
        }
      }

      if (qg_reset || ng_reset || m3g_reset) {
        dmass = qfields(k, i_qg) / dt;
        procs(i_qg, i_proc.id).column_data(k) = -dmass;
        if (l_tidy_conserve_q) procs(i_qv, i_proc.id).column_data(k) = procs(i_qv, i_proc.id).column_data(k) + dmass;
        if (l_tidy_conserve_E)
          procs(i_th, i_proc.id).column_data(k) = procs(i_th, i_proc.id).column_data(k) - Ls * dmass / cp / exner(k, ixy_inner);
        if (l_2mg) {
          dnumber = qfields(k, i_ng) / dt;
          procs(i_ng, i_proc.id).column_data(k) = -dnumber;
        }
      }
    }
    // Reset aerosol: only with l_process (not ported)
  }
}

// tidy_qin (mphys_tidy.f90)
void tidy_qin(int ixy_inner, V2<double> qfields, const bool* l_negonly) {
  using mphys_switches::i_qv;
  using mphys_switches::i_ql;
  using mphys_switches::i_nl;
  using mphys_switches::i_qr;
  using mphys_switches::i_nr;
  using mphys_switches::i_th;
  using mphys_switches::i_qi;
  using mphys_switches::i_ni;
  using mphys_switches::i_qs;
  using mphys_switches::i_ns;
  using mphys_switches::i_qg;
  using mphys_switches::i_ng;
  using mphys_switches::l_2mc;
  using mphys_switches::l_2mr;
  using mphys_switches::l_2mi;
  using mphys_switches::l_2ms;
  using mphys_switches::l_2mg;
  using mphys_switches::l_warm;
  using mphys_switches::l_tidy_conserve_E;
  using mphys_switches::l_tidy_conserve_q;
  using mphys_constants::Lv;
  using mphys_constants::Ls;
  using mphys_constants::cp;
  using passive_fields::exner;
  using mphys_tidy::qin_thresh;
  using mphys_tidy::current_qin_l_negonly;

  bool ql_reset = false, nl_reset = false, qr_reset = false, nr_reset = false, m3r_reset = false;
  bool qi_reset = false, ni_reset = false, qs_reset = false, ns_reset = false, m3s_reset = false;
  bool qg_reset = false, ng_reset = false, m3g_reset = false;

  if (l_negonly != nullptr) {
    if (*l_negonly != current_qin_l_negonly) {
      current_qin_l_negonly = *l_negonly;
      recompute_qin_constants(*l_negonly);
    }
  } else if (current_qin_l_negonly) {
    current_qin_l_negonly = false;
    recompute_qin_constants(false);
  }

  const int ubk = qfields.lo1 + qfields.n1 - 1;
  for (int k = 1; k <= ubk; ++k) {
    nl_reset = false;
    nr_reset = false;
    m3r_reset = false;
    qi_reset = false;
    ni_reset = false;
    qs_reset = false;
    ns_reset = false;
    m3s_reset = false;
    qg_reset = false;
    ng_reset = false;
    m3g_reset = false;

    ql_reset = qfields(k, i_ql) < 0.0 || (qfields(k, i_ql) < qin_thresh(i_ql) && qfields(k, i_ql) > 0);
    if (l_2mc) {
      nl_reset = qfields(k, i_nl) < 0.0 || (qfields(k, i_nl) < qin_thresh(i_nl) && qfields(k, i_nl) > 0) ||
                 (qfields(k, i_nl) > 0.0 && qfields(k, i_ql) <= 0.0);
      ql_reset = ql_reset || (qfields(k, i_ql) > 0.0 && qfields(k, i_nl) <= 0.0);
    }
    qr_reset = qfields(k, i_qr) < 0.0 || (qfields(k, i_qr) < qin_thresh(i_qr) && qfields(k, i_qr) > 0.0);

    if (l_2mr) {
      nr_reset = qfields(k, i_nr) < 0.0 || (qfields(k, i_nr) < qin_thresh(i_nr) && qfields(k, i_nr) > 0.0) ||
                 (qfields(k, i_nr) > 0.0 && qfields(k, i_qr) <= 0.0);
      qr_reset = qr_reset || (qfields(k, i_qr) > 0.0 && qfields(k, i_nr) <= 0.0);
    }

    if (!l_warm) {
      qi_reset = qfields(k, i_qi) < 0.0 || (qfields(k, i_qi) < qin_thresh(i_qi) && qfields(k, i_qi) > 0.0);
      if (l_2mi) {
        ni_reset = qfields(k, i_ni) < 0.0 || (qfields(k, i_ni) < qin_thresh(i_ni) && qfields(k, i_ni) > 0.0) ||
                   (qfields(k, i_ni) > 0.0 && qfields(k, i_qi) <= 0.0);
        qi_reset = qi_reset || (qfields(k, i_qi) > 0.0 && qfields(k, i_ni) <= 0.0);
      }

      qs_reset = qfields(k, i_qs) < 0.0 || (qfields(k, i_qs) < qin_thresh(i_qs) && qfields(k, i_qs) > 0.0);
      if (l_2ms) {
        ns_reset = qfields(k, i_ns) < 0.0 || (qfields(k, i_ns) < qin_thresh(i_ns) && qfields(k, i_ns) > 0.0) ||
                   (qfields(k, i_ns) > 0.0 && qfields(k, i_qs) <= 0.0);
        qs_reset = qs_reset || (qfields(k, i_qs) > 0.0 && qfields(k, i_ns) <= 0.0);
      }

      qg_reset = qfields(k, i_qg) < 0.0 || (qfields(k, i_qg) < qin_thresh(i_qg) && qfields(k, i_qg) > 0.0);
      if (l_2mg) {
        ng_reset = qfields(k, i_ng) < 0.0 || (qfields(k, i_ng) < qin_thresh(i_ng) && qfields(k, i_ng) > 0.0) ||
                   (qfields(k, i_ng) > 0.0 && qfields(k, i_qg) <= 0.0);
        qg_reset = qg_reset || (qfields(k, i_qg) > 0.0 && qfields(k, i_ng) <= 0.0);
      }
    }

    // Now reset things...
    if (ql_reset || nl_reset) {
      if (l_tidy_conserve_E) qfields(k, i_th) = qfields(k, i_th) - Lv / cp * qfields(k, i_ql) / exner(k, ixy_inner);
      if (l_tidy_conserve_q) qfields(k, i_qv) = qfields(k, i_qv) + qfields(k, i_ql);
      qfields(k, i_ql) = 0.0;
      if (l_2mc) qfields(k, i_nl) = 0.0;
    }

    if (qr_reset || nr_reset || m3r_reset) {
      if (l_tidy_conserve_E) qfields(k, i_th) = qfields(k, i_th) - Lv / cp * qfields(k, i_qr) / exner(k, ixy_inner);
      if (l_tidy_conserve_q) qfields(k, i_qv) = qfields(k, i_qv) + qfields(k, i_qr);
      qfields(k, i_qr) = 0.0;
      if (l_2mr) qfields(k, i_nr) = 0.0;
    }

    if (qi_reset || ni_reset) {
      if (l_tidy_conserve_E) qfields(k, i_th) = qfields(k, i_th) - Ls / cp * qfields(k, i_qi) / exner(k, ixy_inner);
      if (l_tidy_conserve_q) qfields(k, i_qv) = qfields(k, i_qv) + qfields(k, i_qi);
      qfields(k, i_qi) = 0.0;
      if (l_2mi) qfields(k, i_ni) = 0.0;
    }

    if (qs_reset || ns_reset || m3s_reset) {
      if (l_tidy_conserve_E) qfields(k, i_th) = qfields(k, i_th) - Ls / cp * qfields(k, i_qs) / exner(k, ixy_inner);
      if (l_tidy_conserve_q) qfields(k, i_qv) = qfields(k, i_qv) + qfields(k, i_qs);
      qfields(k, i_qs) = 0.0;
      if (l_2ms) qfields(k, i_ns) = 0.0;
    }

    if (qg_reset || ng_reset || m3g_reset) {
      if (l_tidy_conserve_E) qfields(k, i_th) = qfields(k, i_th) - Ls / cp * qfields(k, i_qg) / exner(k, ixy_inner);
      if (l_tidy_conserve_q) qfields(k, i_qv) = qfields(k, i_qv) + qfields(k, i_qg);
      qfields(k, i_qg) = 0.0;
      if (l_2mg) qfields(k, i_ng) = 0.0;
    }
  }
}

// tidy_ain (mphys_tidy.f90): aerosol, not ported
void tidy_ain(V2<double> qfields, V2<double> aerofields) {
  (void)qfields; (void)aerofields;
  throw std::runtime_error("tidy_ain: aerosol not ported");
}

// ensure_positive (mphys_tidy.f90). aeroprocs / iprocs_dependent* are unused in the Fortran body.
void ensure_positive(int nz, double dt, V2<double> qfields, V2<process_rate> procs, const hydro_params& params,
                     V1<process_name> iprocs_scalable, const V1<process_name>* iprocs_nonscalable,
                     const V2<process_rate>* aeroprocs, const V1<process_name>* iprocs_dependent,
                     const V1<process_name>* iprocs_dependent_ns) {
  using mphys_switches::i_qstart;
  using mphys_switches::i_nstart;
  using mphys_switches::i_m3start;
  using mphys_tidy::l_rescale_on_number;
  (void)aeroprocs; (void)iprocs_dependent; (void)iprocs_dependent_ns;

  int iproc = uninit_value<int>(), id = uninit_value<int>(), iq = uninit_value<int>();
  double delta_scalable = uninit_value<double>(), delta_nonscalable = uninit_value<double>();
  double ratio = uninit_value<double>(), maxratio = uninit_value<double>();
  int i_1m = uninit_value<int>(), i_2m = uninit_value<int>();
  bool l_rescaled = false;

  for (int k = 1; k <= nz; ++k) {
    i_1m = params.i_1m;
    if (params.l_2m) i_2m = params.i_2m;
    l_rescaled = false;

    if (qfields(k, i_1m) > 0.0) {
      // First calculate the unscaled increments
      delta_scalable = 0.0;
      delta_nonscalable = 0.0;
      for (iproc = 1; iproc <= iprocs_scalable.n; ++iproc) {
        if (iprocs_scalable(iproc).on) {
          id = iprocs_scalable(iproc).id;
          delta_scalable = delta_scalable + procs(i_1m, id).column_data(k);
        }
      }
      delta_scalable = delta_scalable * dt;
      if (iprocs_nonscalable != nullptr) {
        for (iproc = 1; iproc <= iprocs_nonscalable->n; ++iproc) {
          if ((*iprocs_nonscalable)(iproc).on) {
            id = (*iprocs_nonscalable)(iproc).id;
            delta_nonscalable = delta_nonscalable + procs(i_1m, id).column_data(k);
          }
        }
      }
      delta_nonscalable = delta_nonscalable * dt;

      // Test to see if we need to do anything
      if (delta_scalable + delta_nonscalable + qfields(k, i_1m) < fspacing(qfields(k, i_1m)) &&
          std::fabs(delta_scalable) > fepsilon) {
        ratio = -(qfields(k, i_1m) + delta_nonscalable) / delta_scalable;
        if (ratio > 1.0) {
          // Fortran: throw_mphys_error(bad_values, 'Problem with ratio > 1.0')
          throw std::runtime_error("ensure_positive: Problem with ratio > 1.0");
        }
        // Now rescale the scalable processes
        for (iproc = 1; iproc <= iprocs_scalable.n; ++iproc) {
          if (iprocs_scalable(iproc).on) {
            id = iprocs_scalable(iproc).id;
            for (iq = i_qstart; iq <= i_nstart - 1; ++iq) {
              procs(iq, id).column_data(k) = procs(iq, id).column_data(k) * ratio;
            }
          }
        }
        // Set flag to indicate a rescaling was performed
        l_rescaled = true;
      }

      // Now we need to rescale additional moments
      if (l_rescaled) {
        if (params.l_2m) {  // second moment
          delta_scalable = 0.0;
          delta_nonscalable = 0.0;
          for (iproc = 1; iproc <= iprocs_scalable.n; ++iproc) {
            if (iprocs_scalable(iproc).on) {
              id = iprocs_scalable(iproc).id;
              delta_scalable = delta_scalable + procs(i_2m, id).column_data(k);
            }
          }
          delta_scalable = delta_scalable * dt;
          if (std::fabs(delta_scalable) > fepsilon) {
            if (iprocs_nonscalable != nullptr) {
              for (iproc = 1; iproc <= iprocs_nonscalable->n; ++iproc) {
                if ((*iprocs_nonscalable)(iproc).on) {
                  id = (*iprocs_nonscalable)(iproc).id;
                  delta_nonscalable = delta_nonscalable + procs(i_2m, id).column_data(k);
                }
              }
            }
            delta_nonscalable = delta_nonscalable * dt;
            // ratio may now be greater than 1
            ratio = -(qfields(k, i_2m) + delta_nonscalable) / delta_scalable;
            // Now rescale the scalable processes
            for (iproc = 1; iproc <= iprocs_scalable.n; ++iproc) {
              if (iprocs_scalable(iproc).on) {
                id = iprocs_scalable(iproc).id;
                for (iq = i_nstart; iq <= i_m3start - 1; ++iq) {
                  procs(iq, id).column_data(k) = procs(iq, id).column_data(k) * ratio;
                }
              }
            }
          }
        }
      } else {  // What if we haven't rescaled mass, but number is now not conserved?
        if (l_rescale_on_number) {
          if (params.l_2m) {  // second moment
            delta_scalable = 0.0;
            delta_nonscalable = 0.0;
            for (iproc = 1; iproc <= iprocs_scalable.n; ++iproc) {
              if (iprocs_scalable(iproc).on) {
                id = iprocs_scalable(iproc).id;
                delta_scalable = delta_scalable + procs(i_2m, id).column_data(k);
              }
            }
            delta_scalable = delta_scalable * dt;
            if (iprocs_nonscalable != nullptr) {
              for (iproc = 1; iproc <= iprocs_nonscalable->n; ++iproc) {
                if ((*iprocs_nonscalable)(iproc).on) {
                  id = (*iprocs_nonscalable)(iproc).id;
                  delta_nonscalable = delta_nonscalable + procs(i_2m, id).column_data(k);
                }
              }
            }
            delta_nonscalable = delta_nonscalable * dt;
            if (delta_scalable + delta_nonscalable + qfields(k, i_2m) < fspacing(qfields(k, i_2m)) &&
                std::fabs(delta_scalable) > fepsilon) {
              maxratio = (1.0 - fspacing(delta_scalable));
              ratio = -(maxratio * qfields(k, i_2m) + delta_nonscalable) / delta_scalable;
              ratio = fmax2(ratio, 0.0);
              // (ratio < 0.95 only issues a warning in the Fortran)
              for (iproc = 1; iproc <= iprocs_scalable.n; ++iproc) {
                if (iprocs_scalable(iproc).on) {
                  id = iprocs_scalable(iproc).id;
                  if (i_2m > 0) {
                    for (iq = i_nstart; iq <= i_m3start - 1; ++iq) {
                      procs(iq, id).column_data(k) = procs(iq, id).column_data(k) * ratio;
                    }
                  }
                }
              }
              l_rescaled = true;
            }
          }
        }
      }
    }
  }
}

// ensure_positive_aerosol (mphys_tidy.f90)
void ensure_positive_aerosol(int nz, double dt, V2<double> aerofields, V2<process_rate> aerosol_procs,
                             V1<process_name> iprocs) {
  using mphys_switches::ntotala;

  double delta_scalable = uninit_value<double>(), ratio = uninit_value<double>();
  int id = uninit_value<int>();

  for (int k = 1; k <= nz; ++k) {
    for (int iq = 1; iq <= ntotala; ++iq) {
      delta_scalable = 0.0;
      for (int iproc = 1; iproc <= iprocs.n; ++iproc) {
        if (iprocs(iproc).on) {
          id = iprocs(iproc).id;
          delta_scalable = delta_scalable + aerosol_procs(iq, id).column_data(k);
        }
      }
      delta_scalable = delta_scalable * dt;
      if (delta_scalable + aerofields(k, iq) < fspacing(aerofields(k, iq)) &&
          std::fabs(delta_scalable) > fspacing(aerofields(k, iq))) {
        ratio = (fspacing(aerofields(k, iq)) - aerofields(k, iq)) / (delta_scalable);

        for (int iproc = 1; iproc <= iprocs.n; ++iproc) {
          if (iprocs(iproc).on) {
            id = iprocs(iproc).id;
            aerosol_procs(iq, id).column_data(k) = aerosol_procs(iq, id).column_data(k) * ratio;
          }
        }
      }
    }
  }
}

// ensure_saturated (mphys_tidy.f90)
void ensure_saturated(int ixy_inner, int nz, V1<lg> l_Tcold, double dt, V2<double> qfields, V2<process_rate> procs,
                      V1<process_name> iprocs_scalable) {
  using mphys_switches::i_qv;
  using mphys_switches::i_th;
  using mphys_switches::i_qstart;
  using mphys_switches::i_nstart;
  using passive_fields::exner;
  using passive_fields::pressure;

  int id = uninit_value<int>();
  double delta_scalable = uninit_value<double>(), ratio = uninit_value<double>(), delta_sat = uninit_value<double>();
  double th = uninit_value<double>(), qis = uninit_value<double>();

  for (int k = 1; k <= nz; ++k) {
    if (l_Tcold(k)) {
      delta_scalable = 0.0;
      for (int iproc = 1; iproc <= iprocs_scalable.n; ++iproc) {
        if (iprocs_scalable(iproc).on) {
          id = iprocs_scalable(iproc).id;
          delta_scalable = delta_scalable + procs(i_qv, id).column_data(k) * dt;
        }
      }

      delta_scalable = std::fabs(delta_scalable);

      if (delta_scalable > fspacing(delta_scalable)) {
        th = qfields(k, i_th);

        qis = qisaturation(th * exner(k, ixy_inner), pressure(k, ixy_inner) / 100.0);

        delta_sat = std::fabs(qis - qfields(k, i_qv));

        if (delta_scalable > delta_sat) {
          ratio = delta_sat / delta_scalable;
          for (int iproc = 1; iproc <= iprocs_scalable.n; ++iproc) {
            if (iprocs_scalable(iproc).on) {
              id = iprocs_scalable(iproc).id;
              for (int iq = i_qstart; iq <= i_nstart - 1; ++iq) {
                procs(iq, id).column_data(k) = procs(iq, id).column_data(k) * ratio;
              }
            }
          }
        }
      }
    }
  }
}

}  // namespace lfric::physics::casim
