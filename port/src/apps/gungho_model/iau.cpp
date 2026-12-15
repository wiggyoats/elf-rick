// The incremental analysis update: see iau.hpp.
//
// A port of iau_main_alg, update_iau_alg (calc_total_inc_alg, add_iau_inc, iau_humidity_inc, iau_pc2_assimilation,
// iau_humidity_checks and dry_rho) for the analysis increments of one file. The kernels of the iau directory are written
// here: q_limit_test, iau_pc2_cff, pc2_homog_iau, saturation_limit and tropopause_limits.
#include "apps/gungho_model/iau.hpp"

#include <Kokkos_Core.hpp>
#include <cmath>
#include <stdexcept>
#include <string>
#include <vector>

#include "apps/gungho_model/ancil.hpp"
#include "apps/gungho_model/atm_physics.hpp"
#include "apps/gungho_model/column_physics.hpp"
#include "apps/gungho_model/physics.hpp"
#include "apps/gungho_model/physics_kernels.hpp"
#include "infrastructure/fortran_format.hpp"
#include "infrastructure/invoke.hpp"
#include "infrastructure/log.hpp"
#include "infrastructure/namelist.hpp"
#include "infrastructure/parallel.hpp"
#include "physics/fortran.hpp"
#include "physics/kernels/locate_tropopause.hpp"
#include "physics/kernels/pc2_checks.hpp"
#include "physics/um/modules/cloud_inputs_mod.hpp"
#include "physics/um/modules/gen_phys_inputs_mod.hpp"
#include "physics/um/modules/pc2_checks_options_mod.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "physics/um/pc2_homog_plus_turb.hpp"
#include "physics/um/qsat_mod.hpp"
#include "science/algorithms.hpp"
#include "science/builtins.hpp"

namespace gungho_model {

using namespace lfric;
namespace anc = ancil;

// The fields of the "iau_fields" collection (create_iau_fields_mod): the increments, named for the file's variables.
struct IauState {
  Field u, v, q, qcl, qcf, theta, exner, rho_r2;  // u_in_w3_inc, v_in_w3_inc, q_inc, qcl_inc, qcf_inc, theta_inc, exner_inc, rho_r2_inc
  std::string path;
};

namespace {

double* P(const Field& f) { return f.data().data(); }
std::size_t N(const Field& f) { return f.data().extent(0); }

// A (levels, cells) variable of the file into a W3 or Wtheta field, by global cell id.
void fill_cells(const Field& f, const anc::Variable& v, const std::string& what) {
  const FunctionSpace& fs = f.fs();
  const Mesh& mesh = fs.mesh();
  const std::size_t nface = static_cast<std::size_t>(mesh.local_mesh().ncells_global);
  const std::size_t nlev = static_cast<std::size_t>(fs.kind() == FsKind::Wtheta ? mesh.nlayers() + 1 : mesh.nlayers());
  if (v.dims.size() != 2 || v.dims[0] != nlev || v.dims[1] != nface)
    throw std::runtime_error("iau file: " + what + " is not (" + std::to_string(nlev) + " levels, " + std::to_string(nface) + " cells)");
  double* d = P(f);
  for (std::size_t i = 0; i < N(f); ++i) d[i] = 0.0;
  for (int cell = 0; cell < mesh.ncells_2d(); ++cell) {
    const std::size_t gid = static_cast<std::size_t>(mesh.gid_from_lid(cell));
    const int base = fs.dofmap_host(cell, 0);
    for (std::size_t k = 0; k < nlev; ++k) d[base + k] = v.values[k * nface + gid];
  }
  f.set_dirty();
}

// log_field_minmax at INFO for the increments, in print_minmax_iau's order
void print_minmax_iau(const IauState& st) {
  log_field_minmax(LogLevel::Info, "theta_inc", st.theta);
  log_field_minmax(LogLevel::Info, "exner_inc", st.exner);
  log_field_minmax(LogLevel::Info, "u_in_w3_inc", st.u);
  log_field_minmax(LogLevel::Info, "v_in_w3_inc", st.v);
  log_field_minmax(LogLevel::Info, "q_inc", st.q);
  log_field_minmax(LogLevel::Info, "qcl_inc", st.qcl);
  log_field_minmax(LogLevel::Info, "qcf_inc", st.qcf);
  log_field_minmax(LogLevel::Info, "rho_r2_inc", st.rho_r2);
}

// calc_iau_weight
double iau_weight(const Model& model) {
  const Settings::Iau& iau = model.settings.iau;
  const double dt = model.settings.dt;
  if (iau.mode == "instantaneous" && !iau.tendency_ainc) return 1.0;
  if (iau.tendency_ainc) return dt;
  return 1.0 / double(physics::fnint(iau.window_length / dt) + 1);
}

// calc_iau_ts_end
int iau_ts_end(const Model& model) {
  const Settings::Iau& iau = model.settings.iau;
  return iau.ts_start + (physics::fnint(iau.window_length / model.settings.dt) + 1) - 1;
}

// q_limit_test_kernel
void q_limit_test(int nl, double* q, double* qcl, double* qcf, double* area, double* bulk, double* frozen, double* liquid) {
  constexpr double zero = 0.0, qmin = 1.0e-08, tol = 0.0;
  for (int k = 0; k <= nl; ++k) {
    if (q[k] < qmin) q[k] = qmin;
    if (qcl[k] <= zero) {
      qcl[k] = zero;
      liquid[k] = zero;
      if (qcf[k] <= tol) {
        area[k] = zero;
        bulk[k] = zero;
      }
    }
    if (qcf[k] <= zero) {
      qcf[k] = zero;
      frozen[k] = zero;
      if (qcl[k] <= tol) {
        area[k] = zero;
        bulk[k] = zero;
      }
    }
    if (liquid[k] == zero && frozen[k] == zero) {
      area[k] = zero;
      bulk[k] = zero;
    }
  }
}

// iau_pc2_cff_kernel
void iau_pc2_cff(int nl, const double* qcf, const double* del_qcf, double* bcf, double* cfl, double* cff) {
  constexpr double qcf0 = 1.0e-04;
  for (int k = 0; k <= nl; ++k) {
    if (del_qcf[k] != 0.0) {
      double del_cff = del_qcf[k] / (qcf[k] + (1.0 - cff[k]) * qcf0);
      del_cff = physics::fmax2(physics::fmin2(del_cff, 1.0 - cff[k]), -cff[k]);
      double bcf_correction;
      if (del_cff > 0.0 && cff[k] < 1.0) {
        bcf_correction = physics::fmin2(del_cff, 1.0 - bcf[k]);
      } else if (del_cff < 0.0 && cff[k] > 0.0) {
        bcf_correction = physics::fmax2(del_cff, cfl[k] - bcf[k]);
      } else {
        bcf_correction = 0.0;
      }
      bcf[k] = bcf[k] + bcf_correction;
      bcf[k] = physics::fmax2(physics::fmin2(bcf[k], 1.0), 0.0);
      cff[k] = cff[k] + del_cff;
      cff[k] = physics::fmax2(physics::fmin2(cff[k], 1.0), 0.0);
      cfl[k] = physics::fmax2(physics::fmin2(cfl[k], 1.0), 0.0);
    }
  }
}

// pc2_homog_iau_kernel: the arguments are the column's values (index k of the Fortran's map(1) + k), with the earlier
// theta in theta and the forcings the change the increments made.
void pc2_homog_iau(int nl, const double* mv, const double* ml, const double* cfl, const double* cff, const double* bcf,
                   const double* theta, const double* exner, const double* exner_earlier, const double* dtheta_forcing,
                   const double* dqv_forcing, const double* dqcl_forcing, double* dtheta_inc, double* dqv_inc,
                   double* dqcl_inc, double* dcfl_inc, double* dbcf_inc, double dt) {
  using physics::planet_constants_mod::kappa;
  using physics::planet_constants_mod::p_zero;
  const int model_levels = nl;
  std::vector<double> qv_work(nl), qcl_work(nl), cfl_work(nl), cff_work(nl), bcf_work(nl), theta_work(nl), pressure(nl),
      dtdt(nl), dqdt(nl), dldt(nl), dpdt(nl), t_earlier(nl), p_earlier(nl);
  for (int k = 1; k <= model_levels; ++k) {
    const int kk = k - 1;
    t_earlier[kk] = theta[k] * exner_earlier[k];
    const double t_work = (theta[k] + dtheta_forcing[k]) * exner[k];
    dtdt[kk] = t_work - t_earlier[kk];
    p_earlier[kk] = p_zero * physics::frpow(exner_earlier[k], 1.0 / kappa);
    pressure[kk] = p_zero * physics::frpow(exner[k], 1.0 / kappa);
    dpdt[kk] = pressure[kk] - p_earlier[kk];
    dqdt[kk] = dqv_forcing[k];
    dldt[kk] = dqcl_forcing[k];
    qv_work[kk] = mv[k];
    qcl_work[kk] = ml[k];
    cfl_work[kk] = cfl[k];
    cff_work[kk] = cff[k];
    bcf_work[kk] = bcf[k];
  }
  physics::pc2_homog_plus_turb(p_earlier.data(), model_levels, dt, t_earlier.data(), bcf_work.data(), cfl_work.data(),
                               cff_work.data(), qv_work.data(), qcl_work.data(), dtdt.data(), dqdt.data(), dldt.data(),
                               dpdt.data(), 0.0, 0.0, physics::gen_phys_inputs_mod::l_mr_physics);
  for (int k = 1; k <= model_levels; ++k) {
    const int kk = k - 1;
    theta_work[kk] = t_earlier[kk] / exner[k];
    dtheta_inc[k] = (theta_work[kk] - theta[k]) - (dtdt[kk] / exner[k]);
    dqv_inc[k] = (qv_work[kk] - mv[k]) - dqdt[kk];
    dqcl_inc[k] = (qcl_work[kk] - ml[k]) - dldt[kk];
    dcfl_inc[k] = cfl_work[kk] - cfl[k];
    dbcf_inc[k] = bcf_work[kk] - bcf[k];
  }
  dtheta_inc[0] = dtheta_inc[1];
  dqv_inc[0] = dqv_inc[1];
  dqcl_inc[0] = dqcl_inc[1];
  dcfl_inc[0] = dcfl_inc[1];
  dbcf_inc[0] = dbcf_inc[1];
}

// A copy of a field's values (copy_field_properties and setval_X)
Field copy_of(const Field& f, const std::string& name) {
  Field c(f.fs_ptr(), name);
  builtins::setval_X(c, f);
  return c;
}

// The Wtheta mixing ratio (or other) fields of one call, by name
struct Cloud {
  atm::Fld *area, *bulk, *frozen, *liquid;
};

Cloud cloud_fields(Model& model) {
  atm::Store& s = model.atm->store;
  return {&s["area_fraction"], &s["bulk_fraction"], &s["frozen_fraction"], &s["liquid_fraction"]};
}

// add_iau_inc, with the total weighted increments in tot (the same fields as IauState)
void add_iau_inc(Model& model, const IauState& tot) {
  const Settings& s = model.settings;
  const Settings::Iau& iau = s.iau;
  const auto wth = model.fs(FsKind::Wtheta);
  const auto w3 = model.fs(FsKind::W3);
  const int nl = model.fs(FsKind::W3)->nlayers();
  const int nc = w3->ncell();
  atm::Store& store = model.atm->store;
  const lfric::NamelistFile nml(model.config_path);
  physics::planet_constants_mod::init(nml);
  physics::pc2_checks_options_mod::init(nml);
  physics::cloud_inputs_mod::init_pc2_homog_g_method(nml);
  const Cloud cl = cloud_fields(model);

  // the earlier state
  const Field theta_earlier = copy_of(model.theta, "theta_earlier");
  const Field mv_earlier = copy_of(model.mr[imr_v], "mv_earlier"), mcl_earlier = copy_of(model.mr[imr_cl], "mcl_earlier"),
              mci_earlier = copy_of(model.mr[imr_ci], "mci_earlier"), mr_earlier = copy_of(model.mr[imr_r], "mr_earlier"),
              ms_earlier = copy_of(model.mr[imr_s], "ms_earlier"), mg_earlier = copy_of(model.mr[imr_g], "mg_earlier");
  (void)mr_earlier;
  (void)mg_earlier;
  const Field& exner_earlier_wth = model.physics->exner_in_wth;

  // theta and exner
  builtins::inc_X_plus_Y(model.theta, tot.theta);
  builtins::inc_X_plus_Y(model.exner, tot.exner);
  const Field exner_wth(wth, "exner_wth");
  sample_w3_to_wtheta(model, exner_wth, model.exner);

  // the wind
  const Field u_inc(model.fs(FsKind::W2), "u_inc");
  const Field upward_wind_tmp(wth, "upward_wind_tmp");
  builtins::setval_c(upward_wind_tmp, 0.0);
  set_wind(model, u_inc, tot.u, tot.v, upward_wind_tmp);
  psy::invoke(phys::set_any_dof_kernel{}, u_inc, 6, 0.0);
  builtins::inc_X_plus_Y(model.u, u_inc);

  // iau_humidity_inc
  const Field q_v(wth, "q_v"), q_cl(wth, "q_cl"), q_ci(wth, "q_ci"), q_r(wth, "q_r"), q_s(wth, "q_s"), q_g(wth, "q_g"),
      one_minus_qs(wth, "one_minus_qs");
  {
    const Field& tm = model.moist_dyn[total_mass];
    builtins::X_divideby_Y(q_v, model.mr[imr_v], tm);
    builtins::X_divideby_Y(q_cl, model.mr[imr_cl], tm);
    builtins::X_divideby_Y(q_ci, model.mr[imr_ci], tm);
    builtins::X_divideby_Y(q_r, model.mr[imr_r], tm);
    builtins::X_divideby_Y(q_s, model.mr[imr_s], tm);
    builtins::X_divideby_Y(q_g, model.mr[imr_g], tm);
    builtins::inc_X_plus_Y(q_v, tot.q);
    builtins::inc_X_plus_Y(q_cl, tot.qcl);
    builtins::inc_X_plus_Y(q_s, tot.qcf);
    for (int c = 0; c < nc; ++c) {
      const int b = wth->dofmap_host(c, 0);
      q_limit_test(nl, P(q_v) + b, P(q_cl) + b, P(q_s) + b, cl.area->r.data() + b, cl.bulk->r.data() + b,
                   cl.frozen->r.data() + b, cl.liquid->r.data() + b);
    }
    builtins::setval_c(one_minus_qs, 1.0);
    builtins::inc_X_minus_Y(one_minus_qs, q_v);
    builtins::inc_X_minus_Y(one_minus_qs, q_cl);
    builtins::inc_X_minus_Y(one_minus_qs, q_ci);
    builtins::inc_X_minus_Y(one_minus_qs, q_r);
    builtins::inc_X_minus_Y(one_minus_qs, q_s);
    builtins::inc_X_minus_Y(one_minus_qs, q_g);
    builtins::X_divideby_Y(model.mr[imr_v], q_v, one_minus_qs);
    builtins::X_divideby_Y(model.mr[imr_cl], q_cl, one_minus_qs);
    builtins::X_divideby_Y(model.mr[imr_ci], q_ci, one_minus_qs);
    builtins::X_divideby_Y(model.mr[imr_r], q_r, one_minus_qs);
    builtins::X_divideby_Y(model.mr[imr_s], q_s, one_minus_qs);
    builtins::X_divideby_Y(model.mr[imr_g], q_g, one_minus_qs);
  }

  // iau_pc2_assimilation
  if (iau.pc2) {
    Field& m_v = model.mr[imr_v];
    Field& m_cl = model.mr[imr_cl];
    Field& m_ci = model.mr[imr_ci];
    Field& m_s = model.mr[imr_s];
    const Field theta_forcing(wth, "theta_forcing_wth"), mv_forcing(wth, "mv_forcing_wth"), mcl_forcing(wth, "mcl_forcing_wth"),
        ms_forcing(wth, "ms_forcing_wth"), theta_inc(wth, "theta_inc_wth"), mv_inc(wth, "mv_inc_wth"),
        mcl_inc(wth, "mcl_inc_wth"), mci_inc(wth, "mci_inc_wth"), ms_inc(wth, "ms_inc_wth"), cff_inc(wth, "cff_inc_wth"),
        cfl_inc(wth, "cfl_inc_wth"), bcf_inc(wth, "bcf_inc_wth");
    for (const Field* f : {&theta_inc, &mv_inc, &mcl_inc, &mci_inc, &ms_inc, &cff_inc, &cfl_inc, &bcf_inc})
      builtins::setval_c(*f, 0.0);
    // the cloud fractions as fields of the model's space
    const Field cfl(wth, "cfl"), cff(wth, "cff"), bcf(wth, "bcf"), acf(wth, "acf");
    atm::export_field(*cl.liquid, cfl, store.ncells);
    atm::export_field(*cl.frozen, cff, store.ncells);
    atm::export_field(*cl.bulk, bcf, store.ncells);
    atm::export_field(*cl.area, acf, store.ncells);
    builtins::X_minus_Y(theta_forcing, model.theta, theta_earlier);
    builtins::X_minus_Y(mv_forcing, m_v, mv_earlier);
    builtins::X_minus_Y(mcl_forcing, m_cl, mcl_earlier);
    for (int c = 0; c < nc; ++c) {
      const int b = wth->dofmap_host(c, 0);
      pc2_homog_iau(nl, P(mv_earlier) + b, P(mcl_earlier) + b, P(cfl) + b, P(cff) + b, P(bcf) + b, P(theta_earlier) + b,
                    P(exner_wth) + b, P(exner_earlier_wth) + b, P(theta_forcing) + b, P(mv_forcing) + b, P(mcl_forcing) + b,
                    P(theta_inc) + b, P(mv_inc) + b, P(mcl_inc) + b, P(cfl_inc) + b, P(bcf_inc) + b, s.dt);
    }
    builtins::inc_X_plus_Y(m_cl, mcl_inc);
    builtins::inc_X_plus_Y(cfl, cfl_inc);
    builtins::inc_X_plus_Y(bcf, bcf_inc);
    builtins::X_minus_Y(ms_forcing, m_s, ms_earlier);
    for (int c = 0; c < nc; ++c) {
      const int b = wth->dofmap_host(c, 0);
      iau_pc2_cff(nl, P(ms_earlier) + b, P(ms_forcing) + b, P(bcf) + b, P(cfl) + b, P(cff) + b);
    }
    for (int c = 0; c < nc; ++c) {
      const int b = wth->dofmap_host(c, 0), b3 = w3->dofmap_host(c, 0);
      const int32_t map_wth = b + 1, map_w3 = b3 + 1;
      physics::pc2_checks_code(nl, P(m_v), P(m_cl), P(m_ci), P(m_s), P(cfl), P(cff), P(bcf), P(model.theta), P(exner_wth),
                               P(model.exner), P(theta_inc), P(mv_inc), P(mcl_inc), P(mci_inc), P(ms_inc), P(cfl_inc),
                               P(cff_inc), P(bcf_inc), 2, int32_t(N(m_v)), &map_wth, 1, int32_t(N(model.exner)), &map_w3);
    }
    builtins::inc_X_plus_Y(model.theta, theta_inc);
    builtins::inc_X_plus_Y(m_v, mv_inc);
    builtins::inc_X_plus_Y(m_cl, mcl_inc);
    builtins::inc_X_plus_Y(m_ci, mci_inc);
    builtins::inc_X_plus_Y(m_s, ms_inc);
    builtins::inc_X_plus_Y(cfl, cfl_inc);
    builtins::inc_X_plus_Y(cff, cff_inc);
    builtins::inc_X_plus_Y(bcf, bcf_inc);
    // enforce_lower_bound and enforce_upper_bound: the layers 0 to nlayers - 1 of the column
    const auto lower = [&](const Field& f) {
      double* d = P(f);
      for (int c = 0; c < nc; ++c) {
        const int b = wth->dofmap_host(c, 0);
        for (int k = 0; k < nl; ++k)
          if (d[b + k] < 0.0) d[b + k] = 0.0;
      }
    };
    const auto upper = [&](const Field& f) {
      double* d = P(f);
      for (int c = 0; c < nc; ++c) {
        const int b = wth->dofmap_host(c, 0);
        for (int k = 0; k < nl; ++k)
          if (d[b + k] > 1.0) d[b + k] = 1.0;
      }
    };
    lower(m_v);
    lower(m_cl);
    lower(m_ci);
    lower(m_s);
    lower(cfl);
    lower(cff);
    lower(bcf);
    upper(cfl);
    upper(cff);
    upper(bcf);
    builtins::setval_X(acf, bcf);
    atm::import_field(*cl.liquid, cfl, store.ncells);
    atm::import_field(*cl.frozen, cff, store.ncells);
    atm::import_field(*cl.bulk, bcf, store.ncells);
    atm::import_field(*cl.area, acf, store.ncells);
  }

  // temperature and pressure
  const Field temperature(wth, "temperature"), pressure(wth, "pressure");
  builtins::X_times_Y(temperature, exner_wth, model.theta);
  builtins::X_divideby_Y(pressure, temperature, model.theta);
  {
    const double one_over_kappa = s.cp / s.rd;
    double* p = P(pressure);
    for (std::size_t i = 0; i < N(pressure); ++i) p[i] = physics::frpow(p[i], one_over_kappa);
    for (std::size_t i = 0; i < N(pressure); ++i) p[i] = s.p_zero * p[i];
  }

  // locate_tropopause_alg
  std::vector<int32_t> trop_level(nc, 0);
  for (int c = 0; c < nc; ++c) {
    const int32_t map_wth = wth->dofmap_host(c, 0) + 1, map_2d = c + 1;
    physics::locate_tropopause_code(nl, P(model.theta), P(exner_wth), P(model.height_wth), trop_level.data(), 2,
                                    int32_t(N(model.theta)), &map_wth, 1, nc, &map_2d);
  }

  // iau_humidity_checks
  {
    double* mv = P(model.mr[imr_v]);
    const double* mv_saved = P(mv_earlier);
    const double* t = P(temperature);
    const double* p = P(pressure);
    double* mcl = P(model.mr[imr_cl]);
    double* mci = P(model.mr[imr_ci]);
    double* mrr = P(model.mr[imr_r]);
    double* ms = P(model.mr[imr_s]);
    double* mg = P(model.mr[imr_g]);
    double* cfl = cl.liquid->r.data();
    double* cff = cl.frozen->r.data();
    double* acf = cl.area->r.data();
    double* bcf = cl.bulk->r.data();
    // saturation_limit_kernel
    for (int c = 0; c < nc; ++c) {
      const int b = wth->dofmap_host(c, 0);
      for (int k = 0; k <= nl; ++k) {
        double msat;
        physics::qsat_wat_mix(&msat, t + b + k, p + b + k, 1);
        if (mv[b + k] > msat) mv[b + k] = msat;
      }
    }
    // tropopause_limits_kernel
    constexpr double trop_min_rh = 0.01;
    for (int c = 0; c < nc; ++c) {
      const int b = wth->dofmap_host(c, 0);
      const int i_trop = trop_level[c];
      for (int k = 0; k <= nl; ++k) {
        if (k <= i_trop) {
          double msat_out;
          physics::qsat_mix(&msat_out, t + b + k, p + b + k, 1);
          mv[b + k] = physics::fmax2(mv[b + k], msat_out * trop_min_rh);
        } else {
          mv[b + k] = mv_saved[b + k];
          mcl[b + k] = 0.0;
          mci[b + k] = 0.0;
          mrr[b + k] = 0.0;
          ms[b + k] = 0.0;
          mg[b + k] = 0.0;
          cfl[b + k] = 0.0;
          cff[b + k] = 0.0;
          acf[b + k] = 0.0;
          bcf[b + k] = 0.0;
        }
      }
    }
  }

  // dry_rho: the wet density increment (times r^2) to the dry density
  {
    const Field radius_w3(w3, "radius_w3"), wetrho_inc(w3, "wetrho_inc"), rho_inc(w3, "rho_inc");
    double* r = P(radius_w3);
    const double* h = P(model.height_w3);
    for (std::size_t i = 0; i < N(radius_w3); ++i) r[i] = s.planet_radius + h[i];
    builtins::X_divideby_Y(wetrho_inc, tot.rho_r2, radius_w3);
    builtins::inc_X_divideby_Y(wetrho_inc, radius_w3);
    // X_times_Y(rho_inc, wetrho_inc, one_minus_qs) in the Fortran runs over the dofs of rho_inc (W3) and reads
    // one_minus_qs (Wtheta) at the same index: the layouts differ (UPSTREAM_ISSUES N28)
    double* ri = P(rho_inc);
    const double* wr = P(wetrho_inc);
    const double* oq = P(one_minus_qs);
    for (std::size_t i = 0; i < N(rho_inc); ++i) ri[i] = wr[i] * oq[i];
    builtins::inc_X_plus_Y(model.rho, rho_inc);
  }

  model.theta.set_dirty();
  model.exner.set_dirty();
  model.rho.set_dirty();
  for (const Field& m : model.mr) m.set_dirty();
}

// update_iau_alg for the analysis increments
void update_iau(Model& model, int timestep) {
  const Settings::Iau& iau = model.settings.iau;
  IauState& st = *model.iau;
  log_event("IAU: calling iau on timestep " + [&] {
    std::string n = std::to_string(timestep);
    return std::string(n.size() < 10 ? 10 - n.size() : 0, ' ') + n;
  }());
  log_event("- Minmax and mean/rms IAU increment fields -");
  print_minmax_iau(st);

  // calc_total_inc_alg
  const double weight = iau_weight(model);
  IauState tot;
  const auto wth = model.fs(FsKind::Wtheta);
  const auto w3 = model.fs(FsKind::W3);
  tot.u = Field(w3, "u_in_w3_tot_inc");
  tot.v = Field(w3, "v_in_w3_tot_inc");
  tot.q = Field(wth, "q_tot_inc");
  tot.qcl = Field(wth, "qcl_tot_inc");
  tot.qcf = Field(wth, "qcf_tot_inc");
  tot.theta = Field(wth, "theta_tot_inc");
  tot.exner = Field(w3, "exner_tot_inc");
  tot.rho_r2 = Field(w3, "rho_r2_tot_inc");
  const auto accumulate = [&](const Field& total, const Field& inc) {
    builtins::setval_c(total, 0.0);
    double* t = P(total);
    const double* d = P(inc);
    for (std::size_t i = 0; i < N(total); ++i) t[i] = t[i] + weight * d[i];
  };
  accumulate(tot.u, st.u);
  accumulate(tot.v, st.v);
  accumulate(tot.q, st.q);
  accumulate(tot.qcl, st.qcl);
  accumulate(tot.qcf, st.qcf);
  accumulate(tot.theta, st.theta);
  accumulate(tot.exner, st.exner);
  accumulate(tot.rho_r2, st.rho_r2);
  log_event("IAU: weight used for analysis increments = " + fortran_f(weight, 16, 8));
  (void)iau;

  add_iau_inc(model, tot);

  moist_dyn_factors(model);
  map_physics_fields(model);
}

}  // namespace

void iau_initialise(Model& model) {
  const Settings& s = model.settings;
  if (!s.iau.on) return;
  if (!model.atm || !model.physics) throw std::runtime_error("iau: the increments need the UM physics (section_choice iau)");
  auto st = std::make_shared<IauState>();
  const auto wth = model.fs(FsKind::Wtheta);
  const auto w3 = model.fs(FsKind::W3);
  st->u = Field(w3, "u_in_w3_inc");
  st->v = Field(w3, "v_in_w3_inc");
  st->q = Field(wth, "q_inc");
  st->qcl = Field(wth, "qcl_inc");
  st->qcf = Field(wth, "qcf_inc");
  st->theta = Field(wth, "theta_inc");
  st->exner = Field(w3, "exner_inc");
  st->rho_r2 = Field(w3, "rho_r2_inc");
  st->path = s.iau.path + ".nc";
  log_event("Create IAU fields");
  log_event("IAU: read file in initialise");
  const auto read = [&](const Field& f, const char* variable, const char* field) {
    log_event(std::string("Reading ") + field);
    fill_cells(f, anc::read_variable(st->path, variable), variable);
  };
  read(st->u, "u_in_w3", "u_in_w3_inc");
  read(st->v, "v_in_w3", "v_in_w3_inc");
  read(st->q, "q", "q_inc");
  read(st->qcf, "qcf", "qcf_inc");
  read(st->qcl, "qcl", "qcl_inc");
  read(st->theta, "theta", "theta_inc");
  read(st->exner, "exner", "exner_inc");
  read(st->rho_r2, "rho_r2", "rho_r2_inc");
  model.iau = st;
}

void iau_initial_update(Model& model) {
  const Settings& s = model.settings;
  if (!s.iau.on || s.iau.mode != "instantaneous") return;
  update_iau(model, model.config.time.timestep_start);
  model.iau.reset();  // remove_field_collection("iau_fields")
}

void iau_step(Model& model, int timestep) {
  const Settings& s = model.settings;
  if (!s.iau.on || s.iau.mode != "time_window" || !model.iau) return;
  if (timestep >= s.iau.ts_start && timestep <= iau_ts_end(model)) {
    update_iau(model, timestep);
  } else if (timestep > iau_ts_end(model)) {
    model.iau.reset();
  }
}

}  // namespace gungho_model
