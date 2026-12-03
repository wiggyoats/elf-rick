#include "apps/gungho_model/atm_physics.hpp"

#include <algorithm>
#include <array>
#include <cstdio>
#include <cmath>
#include <fstream>
#include <limits>
#include <regex>
#include <sstream>
#include <cstdlib>
#include <stdexcept>

#include "apps/gungho_model/physics.hpp"
#include "physics/fortran.hpp"
#include "physics/um/modules/planet_constants_mod.hpp"
#include "apps/gungho_model/column_physics.hpp"
#include "science/builtins.hpp"

namespace gungho_model {

namespace {
#include "apps/gungho_model/atm_sites.inc"  // (layout_table, init_table)

using atm::Sc;

// The value of an init_*_fields setval_c argument.
double init_value(const std::string& v, const lfric::NamelistFile& nml) {
  if (v == "rmdi") return -32768.0 * 32768.0;
  if (v == "pi_by_two") return 1.5707963267948966;
  if (v == "default_conductivity") return 2.0 * nml.get_real("jules_sea_seaice", "kappai") / 0.1;  // c_kappai: de
  // (the cloud namelist items missing from the file keep the configuration module's rmdi)
  if (v == "cloud_horizontal_liq_fsd" || v == "cloud_horizontal_ice_fsd")
    return nml.raw("cloud", v) ? nml.get_real("cloud", v) : -32768.0 * 32768.0;
  char* end = nullptr;
  const double x = std::strtod(v.c_str(), &end);
  if (end == v.c_str() || *end != '\0') throw std::runtime_error("atm init: value '" + v + "' not ported");
  return x;
}

// The conditions of init_*_fields' setval_c calls that hold in a run of this
// configuration (checked on use: an unknown condition on a field that is
// held throws).
bool init_condition(const std::string& c, const lfric::NamelistFile& nml) {
  if (c.empty()) return true;
  // init_aerosol_fields: aerosol is 'none', so only the final else branch of its chain of options holds
  if (c.find("aerosol == aerosol_um") != std::string::npos) return c.rfind("!(!(!(", 0) == 0;
  if (c == "l_conv_prog_dtheta") return nml.get_logical("convection", "l_conv_prog_dtheta", false);
  if (c == "l_conv_prog_dq") return nml.get_logical("convection", "l_conv_prog_dq", false);
  if (c == "l_conv_prog_precip") return true;  // um_physics_init sets it
  if (c == "microphysics_casim" || c == "l_mcr_precfrac" || c == "l_urban2t" ||
      c == "init_option == init_option_analytic .or. ancil_option == ancil_option_none && l_urban2t" ||
      c == "o3_rad_opt == o3_rad_opt_profile && profile_size == 1" ||
      c.find("shcu_buoy") != std::string::npos || c.find("surf_temp_forcing") != std::string::npos)
    return false;
  if (c.find("method /= method_no_timestepping") == 0) {
    // (boundary_layer is 'um' and the scheme Kprof here)
    if (c.find("bl_scheme == bl_scheme_HoC") != std::string::npos) return false;
    return c.find("bl_scheme == bl_scheme_Kprof") != std::string::npos || c.find("&&") == std::string::npos;
  }
  if (c == "init_option == init_option_analytic .or. ancil_option == ancil_option_none") return true;
  if (c.find("surf_tile_fracs(ice) > 0.0_r_def") != std::string::npos) {
    // the ice tile is the last of the surface tiles
    const auto f = nml.get_real_list("ideal_surface", "surf_tile_fracs");
    return f.back() > 0.0;
  }
  throw std::runtime_error("atm init: condition '" + c + "' not ported");
}

}  // namespace

// Which diagnostics XIOS has active at a time step: those of the enabled files of iodef.xml (next to the
// configuration) whose output time it is (diagnostic_to_be_sampled / field_is_active).
struct DiagFile {
  double period;
  std::vector<std::string> fields;
};
static std::vector<DiagFile> read_iodef(const std::string& config_path, double dt) {
  std::vector<DiagFile> files;
  const auto slash = config_path.find_last_of('/');
  const std::string dir = slash == std::string::npos ? "" : config_path.substr(0, slash + 1);
  std::ifstream in(dir + "iodef.xml");
  if (!in) return files;
  std::stringstream ss;
  ss << in.rdbuf();
  const std::string text = ss.str();
  const std::regex file_re(R"re(<file\b([^>]*)>([\s\S]*?)</file>)re");
  for (std::sregex_iterator it(text.begin(), text.end(), file_re), end; it != end; ++it) {
    const std::string attrs = (*it)[1], body = (*it)[2];
    if (attrs.find("enabled=\".TRUE.\"") == std::string::npos || attrs.find("mode=\"read\"") != std::string::npos) continue;
    std::smatch m;
    const std::regex freq_re(R"re(output_freq="(\d+)(h|ts|s|d)")re");
    if (!std::regex_search(attrs, m, freq_re)) continue;
    DiagFile f;
    const double n = std::stod(m[1]);
    f.period = m[2] == "h" ? n * 3600.0 : m[2] == "d" ? n * 86400.0 : m[2] == "ts" ? n * dt : n;
    const std::regex ref_re(R"re(field_ref="([^"]+)")re");
    for (std::sregex_iterator fi(body.begin(), body.end(), ref_re), fe; fi != fe; ++fi)
      f.fields.push_back((*fi)[1]);
    files.push_back(std::move(f));
  }
  return files;
}
static std::vector<DiagFile> diag_files;

bool AtmPhysics::sampled(const std::string& id) const {
  const double t = double(model_.timestep) * model_.settings.dt;
  for (const auto& f : diag_files)
    if (std::fmod(t, f.period) == 0.0 && std::find(f.fields.begin(), f.fields.end(), id) != f.fields.end()) return true;
  return false;
}

AtmPhysics::AtmPhysics(Model& model, const std::string& config_path) : model_(model), nml_(config_path) {
  diag_files = read_iodef(config_path, model.settings.dt);
  const auto w3 = model.fs(lfric::FsKind::W3);
  store.ncells = w3->ncell();
  store.nlayers = w3->nlayers();
  store.get_space = [&model](lfric::FsKind k, bool twod) {
    return twod ? model.spaces.get_fs(model.meshes.twod, model.k_h, model.k_v, k) : model.fs(k);
  };
  store.config = &nml_;
}

atm::Fld& AtmPhysics::fresh(const std::string& name) { return store.create_like(name, store[name]); }
atm::Fld& AtmPhysics::fresh_like(const std::string& name, const std::string& like) {
  return store.create_like(name, store[like]);
}
void AtmPhysics::planet_constants_mod_init() { lfric::physics::planet_constants_mod::init(nml_); }

namespace {

// calc_dz_face_code over every cell: dz at the dofs 1..df_to_do of dz's space.
void calc_dz_face(atm::Fld& dz, const atm::Fld& height, const atm::Fld& height_face, int df_to_do, bool include_surface,
                  int ncells, int nlayers) {
  for (int c = 0; c < ncells; ++c)
    for (int df = 0; df < df_to_do; ++df) {
      const int mdz = dz.fs->dofmap_host(c, df), mh = height.fs->dofmap_host(c, df);
      dz.r[mdz] = height.r[mh] - height_face.r[mdz];
      for (int k = 1; k <= nlayers - 1; ++k) dz.r[mdz + k] = height.r[mh + k] - height.r[mh + k - 1];
      if (include_surface) dz.r[mdz + 1] = dz.r[mdz + 1] + dz.r[mdz];
      dz.r[mdz + nlayers] = 2.0 * (height_face.r[mdz + nlayers] - height.r[mh + nlayers - 1]);
    }
}

// calc_dz_centre_code
void calc_dz_centre(atm::Fld& dz, const atm::Fld& height, int df_to_do, int ncells, int nlayers) {
  for (int c = 0; c < ncells; ++c)
    for (int df = 0; df < df_to_do; ++df) {
      const int mdz = dz.fs->dofmap_host(c, df), mh = height.fs->dofmap_host(c, df);
      for (int k = 0; k < nlayers; ++k) dz.r[mdz + k] = height.r[mh + k + 1] - height.r[mh + k];
    }
}

// get_height_fv on a continuous space (W1, W2): the cells' contributions chi_3 * basis / multiplicity, summed in
// cell order as height_continuous_code does (planar). The chi coordinate space is Wtheta (two dofs, the bottom
// and the top of each layer); the basis weights of its two dofs at each dof of the height space follow.
void height_continuous(atm::Fld& height, const lfric::Field& chi3, int ncells, int nlayers) {
  const lfric::FunctionSpace& cfs = chi3.fs();
  const auto chi = chi3.data();
  const int ndf = height.ndf;
  std::vector<std::array<double, 2>> basis(ndf);
  for (int df = 0; df < ndf; ++df) {
    if (ndf == 6) basis[df] = df < 4 ? std::array<double, 2>{0.5, 0.5} : df == 4 ? std::array<double, 2>{1.0, 0.0} : std::array<double, 2>{0.0, 1.0};
    else if (ndf == 12) basis[df] = df < 4 ? std::array<double, 2>{1.0, 0.0} : df < 8 ? std::array<double, 2>{0.5, 0.5} : std::array<double, 2>{0.0, 1.0};
    else throw std::runtime_error("atm physics: height_continuous: unexpected space");
  }
  std::vector<double> mult(height.r.size(), 0.0), rm(height.r.size());
  for (int c = 0; c < ncells; ++c)
    for (int k = 0; k < nlayers; ++k)
      for (int df = 0; df < ndf; ++df) mult[height.fs->dofmap_host(c, df) + k] += 1.0;
  for (std::size_t i = 0; i < mult.size(); ++i) rm[i] = 1.0 / mult[i];
  std::fill(height.r.begin(), height.r.end(), 0.0);
  for (int c = 0; c < ncells; ++c)
    for (int df = 0; df < ndf; ++df) {
      const int hb = height.fs->dofmap_host(c, df);
      for (int dc = 0; dc < 2; ++dc) {
        // chi's dofs are the nodes of a horizontal order-2 grid at the bottom and top of a layer; on a flat
        // surface all of them hold the same height, so the weights fall on the node under the dof: its bottom
        // (dof 0) and its top (the dof whose stack continues dof 0's)
        int top = 1;
        while (cfs.dofmap_host(c, top) != cfs.dofmap_host(c, 0) + 1) ++top;
        const int cb = cfs.dofmap_host(c, dc == 0 ? 0 : top);
        for (int k = 0; k < nlayers; ++k) height.r[hb + k] = height.r[hb + k] + rm[hb + k] * chi(cb + k) * basis[df][dc];
      }
    }
}

}  // namespace

// The constants the physics algorithms fetch from sci_geometric_constants_mod and physics_constants_mod.
void AtmPhysics::geometry() {
  using lfric::FsKind;
  Model& m = model_;
  const int nc = store.ncells, nl = store.nlayers;
  const std::pair<const char*, FsKind> heights[] = {{"height_w1", FsKind::W1}, {"height_w2", FsKind::W2},
                                                    {"height_w3", FsKind::W3}, {"height_wth", FsKind::Wtheta}};
  for (const auto& [name, kind] : heights) {
    if (!store.has(name)) store.create_like(name, store["theta"]);  // (not captured: shape irrelevant)
    if (kind == FsKind::W1 || kind == FsKind::W2)
      height_continuous(store[name], m.coordinates.chi[2], nc, nl);
    else
      atm::import_field(store[name], compute_height(m, kind), nc);
  }
  atm::Fld& hw1 = store["height_w1"];
  atm::Fld& hw2 = store["height_w2"];
  atm::Fld& hw3 = store["height_w3"];
  atm::Fld& hwt = store["height_wth"];

  // get_dz_at_wtheta
  atm::Fld& dz_wth = store["dz_wth"];
  calc_dz_face(dz_wth, hw3, hwt, 1, false, nc, nl);

  // get_delta_at_wtheta: dx_at_w2 = detj_at_w2 / dA_at_w2, then the smallest dx of the four faces
  {
    const lfric::Field detj = get_detj_at_w2(m);
    const lfric::Field da = m.physics->da_at_w2;
    atm::Fld dx = store.create_like("dx_at_w2", store["height_w2"]);
    atm::Fld tmp = dx;
    atm::import_field(dx, detj, nc);
    atm::import_field(tmp, da, nc);
    atm::X_divideby_Y(dx, dx, tmp);
    atm::Fld& delta = store["delta"];
    const double large = std::numeric_limits<double>::max();
    for (int c = 0; c < nc; ++c) {
      const int mw = delta.fs->dofmap_host(c, 0), mw2 = delta.fs->dofmap_host(c, 1);
      delta.r[mw] = large;
      for (int k = 0; k < nl; ++k) {
        double mindx = large;
        for (int df = 0; df < 4; ++df) mindx = lfric::physics::fmin2(mindx, dx.r[dx.fs->dofmap_host(c, df) + k]);
        delta.r[mw2 + k] = mindx;
        delta.r[mw + k] = lfric::physics::fmin2(mindx, delta.r[mw + k]);
      }
    }
    store.erase("dx_at_w2");
  }

  // create_mixing_geometries
  const double dt = m.settings.dt;
  const double radius = nml_.get_real("extrusion", "planet_radius");
  {
    // rdz_w3 = 1 / dz_centre(height_wth)
    atm::Fld& rdz_w3 = store["rdz_w3"];
    calc_dz_centre(rdz_w3, hwt, 1, nc, nl);
    for (double& x : rdz_w3.r) x = lfric::physics::fipow(x, -1);
    // dtrdz_wth = dt / (dz_face(height_w3, height_wth, including the surface layer) * (R + height_wth)^2)
    atm::Fld& dtrdz = store["dtrdz_wth"];
    calc_dz_face(dtrdz, hw3, hwt, 1, true, nc, nl);
    for (std::size_t k = 0; k < dtrdz.r.size(); ++k) {
      const double r2 = lfric::physics::fipow(radius + hwt.r[k], 2);
      dtrdz.r[k] = dtrdz.r[k] * r2;
      dtrdz.r[k] = dt / dtrdz.r[k];
    }
    // rdz_fd1 (on W1) = 1 / dz_face(height_w2, height_w1) at the four horizontal-edge dofs
    atm::Fld& fd1 = store["rdz_fd1"];
    atm::setval_X(fd1, fd1);  // (keeps the layout)
    std::fill(fd1.r.begin(), fd1.r.end(), 1.0);
    calc_dz_face(fd1, hw2, hw1, 4, false, nc, nl);
    for (double& x : fd1.r) x = lfric::physics::fipow(x, -1);
    // max_diff_smag = (0.125 max_diff_factor / dt) delta^2
    atm::Fld& md = store["max_diff_smag"];
    const double factor = nml_.raw("mixing", "max_diff_factor") ? nml_.get_real("mixing", "max_diff_factor") : -32768.0 * 32768.0;
    const double diffusion_const = 0.125 * factor / dt;
    atm::setval_X(md, store["delta"]);
    for (double& x : md.r) x = lfric::physics::fipow(x, 2);
    atm::inc_a_times_X(diffusion_const, md);
  }

  // dtrdz_fd2 (on W2) = dt / (dz_centre(height_w1) (R + height_w2)^2) at the four horizontal-face dofs, and the latitude
  {
    atm::Fld& d = store.create_like("dtrdz_fd2", store["height_w2"]);
    std::fill(d.r.begin(), d.r.end(), 1.0);
    for (int c = 0; c < nc; ++c)
      for (int df = 0; df < 4; ++df) {
        const int mdz = d.fs->dofmap_host(c, df), mh = hw1.fs->dofmap_host(c, df);
        for (int k = 0; k < nl; ++k) d.r[mdz + k] = hw1.r[mh + k + 1] - hw1.r[mh + k];
      }
    for (std::size_t k = 0; k < d.r.size(); ++k) {
      const double r2 = lfric::physics::fipow(radius + hw2.r[k], 2);
      d.r[k] = d.r[k] * r2;
      d.r[k] = dt / d.r[k];
    }
    if (store.has("latitude")) {
      if (m.meshes.prime->is_spherical()) throw std::runtime_error("atm physics: latitude is ported for planar meshes");
      atm::Fld& lat = store["latitude"];
      std::fill(lat.r.begin(), lat.r.end(), m.settings.f_lat);
    }
  }

  // The area of the W2 faces and one over the number of cells sharing each
  {
    for (const char* n : {"dA", "da"})
      if (store.has(n)) atm::import_field(store[n], m.physics->da_at_w2, nc);
    atm::import_field(store["w2_rmultiplicity"], w2_rmultiplicity_fv(m), nc);
  }

  // face selectors (compute_face_selector over the 2D mesh)
  {
    auto w2h = m.spaces.get_fs(m.meshes.twod, m.k_h, m.k_v, FsKind::W2H);
    std::vector<int> counter(w2h->undf(), 0);
    atm::Fld& ew = store["face_selector_ew"];
    atm::Fld& ns = store["face_selector_ns"];
    std::fill(ew.i.begin(), ew.i.end(), 0);
    std::fill(ns.i.begin(), ns.i.end(), 0);
    for (int c = 0; c < nc; ++c) {
      const int idx = ew.fs->dofmap_host(c, 0);
      const int fw = w2h->dofmap_host(c, 0), fs_ = w2h->dofmap_host(c, 1), fe = w2h->dofmap_host(c, 2), fn = w2h->dofmap_host(c, 3);
      const int w_val = counter[fw], s_val = counter[fs_], e_val = counter[fe], n_val = counter[fn];
      if (ew.i[idx] == 0) {
        if (w_val == 0 && e_val == 0) { ew.i[idx] = 2; counter[fw] = 1; counter[fe] = 1; }
        else if (w_val == 0 && e_val == 1) { ew.i[idx] = 1; counter[fw] = 1; }
        else if (w_val == 1 && e_val == 0) { ew.i[idx] = -1; counter[fe] = 1; }
      }
      if (ns.i[idx] == 0) {
        if (s_val == 0 && n_val == 0) { ns.i[idx] = 2; counter[fs_] = 1; counter[fn] = 1; }
        else if (s_val == 0 && n_val == 1) { ns.i[idx] = 1; counter[fs_] = 1; }
        else if (s_val == 1 && n_val == 0) { ns.i[idx] = -1; counter[fn] = 1; }
      }
    }
  }
}

void AtmPhysics::initialise() {
  using atm::Store;
  for (const auto& l : layout_table) {
    // (fields in the spaces the port lacks, such as W1 and the finite-difference ones, are not created:
    // a kernel call that needs one stops with a message)
    try {
      store.create(l.field);
    } catch (const std::runtime_error& e) {
      if (std::string(e.what()).find("not ported") == std::string::npos) throw;
    }
  }

  // init_*_fields_alg: the constants, then the kernels.
  for (const auto& s : init_table) {
    if (!store.has(s.field)) continue;
    if (!init_condition(s.cond, nml_)) continue;
    atm::Fld& f = store[s.field];
    if (s.is_int)
      Store::setval(f, std::int32_t(std::atoi(s.value)));
    else
      Store::setval(f, init_value(s.value, nml_));
  }
  store.call("initial_cloud");
  store.call("initial_surface");
  store.call("initial_soil");
  store.call("process_soil.1");
  store.call("initial_snow");
  geometry();
}

}  // namespace gungho_model

// ---------------------------------------------------------------------------
// Time step: the state, then slow physics.

namespace gungho_model {

namespace {
const char* const mr_names[nummr] = {"imr_v", "imr_cl", "imr_r", "imr_s", "imr_g", "imr_ci"};  // the port's order
std::string mrn(int i) { return std::string("mr(") + mr_names[i] + ")"; }
std::string mrn_n(int i) { return std::string("mr_n(") + mr_names[i] + ")"; }
std::string dmrn(const std::string& base, int i) { return base + "(" + mr_names[i] + ")"; }
}  // namespace

void AtmPhysics::map_physics_fields() {
  Model& m = model_;
  PhysicsFields& f = *m.physics;
  const int nc = store.ncells, nl = store.nlayers;
  using atm::import_field;
  // the prognostic fields of the step's start
  import_field(store["theta"], m.theta, nc);
  import_field(store["rho"], m.rho, nc);
  import_field(store["exner"], m.exner, nc);
  for (int i = 0; i < nummr; ++i) {
    for (const std::string& n : {mrn(i), mrn_n(i)}) {
      if (!store.has(n)) store.create_like(n, store["theta"]);
      import_field(store[n], m.mr[i], nc);
    }
  }
  // the fields map_physics_fields_alg derives (the model's own for the ones it already makes)
  import_field(store["exner_in_wth"], f.exner_in_wth, nc);
  import_field(store["u_in_w3"], f.u_in_w3, nc);
  import_field(store["v_in_w3"], f.v_in_w3, nc);
  import_field(store["w_in_wth"], f.w_in_wth, nc);
  import_field(store["u_physics"], f.u_physics, nc);
  if (!rho_in_wth_p_.is_initialised()) rho_in_wth_p_ = lfric::Field(m.fs(lfric::FsKind::Wtheta), "rho_in_wth");
  sample_w3_to_wtheta(m, rho_in_wth_p_, m.rho);
  import_field(store["rho_in_wth"], rho_in_wth_p_, nc);
  {
    // wetrho_in_wth = rho_in_wth * moist_dyn(total_mass)
    atm::Fld& mt = store.create_like("moist_total_mass", store["theta"]);
    import_field(mt, m.moist_dyn[total_mass], nc);
    atm::X_times_Y(store["wetrho_in_wth"], store["rho_in_wth"], mt);
    store.erase("moist_total_mass");
  }
  {
    // sample_wtheta_to_w3
    atm::Fld& w3 = store["wetrho_in_w3"];
    const atm::Fld& wt = store["wetrho_in_wth"];
    for (int c = 0; c < nc; ++c)
      for (int k = 0; k < nl; ++k) {
        const int a = wt.fs->dofmap_host(c, 0) + k, b = wt.fs->dofmap_host(c, 1) + k;
        w3.r[w3.fs->dofmap_host(c, 0) + k] = 0.5 * (wt.r[a] + wt.r[b]);
      }
  }
  {
    // extract_w: velocity_w2v = u_physics at the fifth W2 dof
    atm::Fld& v = store["velocity_w2v"];
    const atm::Fld& u = store["u_physics"];
    for (int c = 0; c < nc; ++c)
      for (int k = 0; k <= nl; ++k) v.r[v.fs->dofmap_host(c, 0) + k] = u.r[u.fs->dofmap_host(c, 4) + k];
  }
}

namespace {
// day of year (1 to 366) of the Gregorian date origin + seconds
int day_of_year_at(const std::string& origin, long seconds) {
  int y, mo, d;
  if (std::sscanf(origin.c_str(), "%d-%d-%d", &y, &mo, &d) != 3) throw std::runtime_error("atm physics: calendar_origin " + origin);
  // days from civil (Howard Hinnant)
  auto days_from_civil = [](int yy, int mm, int dd) {
    yy -= mm <= 2;
    const long era = (yy >= 0 ? yy : yy - 399) / 400;
    const long yoe = yy - era * 400;
    const long doy = (153 * (mm + (mm > 2 ? -3 : 9)) + 2) / 5 + dd - 1;
    const long doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    return era * 146097 + doe - 719468;
  };
  const long day = days_from_civil(y, mo, d) + seconds / 86400;
  // civil from days
  const long z = day + 719468;
  const long era = (z >= 0 ? z : z - 146096) / 146097;
  const long doe = z - era * 146097;
  const long yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
  long yy = yoe + era * 400;
  const long doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
  const long mp = (5 * doy + 2) / 153;
  const long dd = doy - (153 * mp + 2) / 5 + 1;
  const long mm = mp < 10 ? mp + 3 : mp - 9;
  yy += mm <= 2;
  return int(day - days_from_civil(int(yy), 1, 1)) + 1;
}
}  // namespace

void AtmPhysics::slow_physics(const lfric::Field& du, const lfric::Field& dtheta, const std::array<lfric::Field, nummr>& mr) {
  using namespace atm;
  Model& m = model_;
  PhysicsFields& f = *m.physics;
  const int nc = store.ncells, nl = store.nlayers;
  const double dt = m.settings.dt;
  const Settings::Physics& p = m.settings.physics;
  (void)du;
  if (!p.external_forcing || p.theta_forcing != "temp_tend" || p.wind_forcing != "none" || p.vapour_forcing_kind != "none" ||
      p.theta_relaxation || p.vapour_relaxation || p.wind_relaxation || p.geostrophic_forcing)
    throw std::runtime_error("atm physics: this external forcing is not ported");
  if (nml_.get_string("cloud", "scheme") != "pc2" || !nml_.get_logical("external_forcing", "pc2_force_response"))
    throw std::runtime_error("atm physics: the cloud scheme and pc2_force_response of BOMEX only are ported");
  planet_constants_mod_init();

  Fld& dtheta_s = store["dtheta"];
  Store::setval(dtheta_s, 0.0);
  setval_X(store["exner_wth_n"], store["exner_in_wth"]);

  // external_forcing_alg
  Fld& dtheta_forcing = fresh_like("dtheta_forcing", "theta");
  Fld& dmv_forcing = fresh_like("dmv_forcing", "theta");
  Fld& dmcl_forcing = fresh_like("dmcl_forcing", "theta");
  Store::setval(dtheta_forcing, 0.0);
  {
    const double time_now = double(m.timestep) * dt;
    if (!dtheta_forcing_p_.is_initialised()) dtheta_forcing_p_ = lfric::Field(m.fs(lfric::FsKind::Wtheta), "dtheta_forcing");
    temp_tend_profile(m, dtheta_forcing_p_, f.exner_in_wth, time_now);
    import_field(dtheta_forcing, dtheta_forcing_p_, nc);
  }
  Store::setval(dmv_forcing, 0.0);
  Store::setval(dmcl_forcing, 0.0);
  {
    // pc2_force_response_alg
    Fld& dcfl_forcing = fresh_like("dcfl_forcing", "theta");
    Fld& dbcf_forcing = fresh_like("dbcf_forcing", "theta");
    for (const char* n : {"dtheta_pc2_inc", "dmv_pc2_inc", "dmcl_pc2_inc", "dcfl_pc2_inc", "dbcf_pc2_inc"}) fresh_like(n, "theta");
    store.call("pc2_homogeneous.1", {{"dt", dt}});
    inc_X_plus_Y(dtheta_forcing, store["dtheta_pc2_inc"]);
    inc_X_plus_Y(dmv_forcing, store["dmv_pc2_inc"]);
    inc_X_plus_Y(dmcl_forcing, store["dmcl_pc2_inc"]);
    setval_X(dcfl_forcing, store["dcfl_pc2_inc"]);
    setval_X(dbcf_forcing, store["dbcf_pc2_inc"]);
  }

  // fsd_condensate_alg (f_arr is created again each step)
  fresh("f_arr");
  store.call("fsd_condensate");
  if (store.has("sigma_mi")) setval_X(store["sigma_mi"], store["sigma_ml"]);

  // dmr_mphys: the increments of the mixing ratios, zero
  for (int i = 0; i < nummr; ++i) {
    Fld& d = fresh_like(dmrn("dmr_mphys", i), "theta");
    Store::setval(d, 0.0);
  }

  // mphys_alg
  {
    for (const char* n : {"dcfl_mphys", "dcff_mphys", "dbcf_mphys"}) Store::setval(fresh_like(n, "theta"), 0.0);
    Store::setval(store["dtheta_mphys"], 0.0);
    for (const char* n : {"superc_liq", "superc_rain", "sfwater", "sfrain", "sfsnow", "refl_tot", "refl_1km"})
      if (store.has(n)) fresh(n);
    store.call("mphys", {}, {{"dry_rho_in_w3", "rho"}});
    store.call("mphys_turb_gen.2", {}, {{"dz_in_wth", "dz_wth"}});
    if (store.has("dmv_mphys")) setval_X(store["dmv_mphys"], store[dmrn("dmr_mphys", imr_v)]);
  }

  // rad_tile_alg
  {
    fresh("tile_lw_albedo");
    store.call("lw_rad_tile.2", {{"n_lw_band", 31173}});  // (n_lw_band is never set: the reference's integer fill)
  }

  // jules_exp_alg
  {
    const long seconds = long(m.timestep) * long(dt);
    const std::string origin = nml_.get_string("time", "calendar_origin");
    if (nml_.get_string("specified_surface", "function_name_fluxes") != "constant")
      throw std::runtime_error("atm physics: only constant specified surface fluxes are ported");
    const double flux_h = nml_.get_real_list("specified_surface", "specified_flux_h").at(0);
    const double flux_e = nml_.get_real_list("specified_surface", "specified_flux_e").at(0);
    for (const char* n : {"recip_l_mo_sea", "rhostar", "t1_sd_2d", "q1_sd_2d"}) fresh(n);
    for (const char* n : {"z0h_eff", "gross_prim_prod", "soil_respiration", "chr10m"})
      if (store.has(n)) fresh(n);
    Fld& mr_ice = fresh_like("mr_ice", "theta");
    setval_X(mr_ice, store[mrn_n(imr_s)]);
    const int doy = day_of_year_at(origin, seconds) ;
    store.call("jules_exp", {{"day_of_year", doy}, {"second_of_day", int(seconds % 86400)}, {"flux_e", flux_e}, {"flux_h", flux_h}});
  }

  // bl_exp_alg
  {
    Fld& mr_ice = fresh_like("mr_ice", "theta");
    setval_X(mr_ice, store[mrn_n(imr_s)]);
    Fld& dtl = fresh_like("dtl_mphys", "theta");
    Fld& dmt = fresh_like("dmt_mphys", "theta");
    X_times_Y(dtl, store["dtheta_mphys"], store["exner_in_wth"]);
    inc_X_minus_bY(dtl, lfric::physics::planet_constants_mod::lcrcp, store[dmrn("dmr_mphys", imr_cl)]);
    X_plus_Y(dmt, store[dmrn("dmr_mphys", imr_v)], store[dmrn("dmr_mphys", imr_cl)]);
    if (!nml_.get_logical("blayer", "noice_in_turb")) {
      inc_X_minus_bY(dtl, lfric::physics::planet_constants_mod::lsrcp, store[dmrn("dmr_mphys", imr_s)]);
      inc_X_minus_bY(dtl, lfric::physics::planet_constants_mod::lsrcp, store[dmrn("dmr_mphys", imr_ci)]);
      inc_X_plus_Y(dmt, store[dmrn("dmr_mphys", imr_s)]);
      inc_X_plus_Y(dmt, store[dmrn("dmr_mphys", imr_ci)]);
    }
    for (const char* n : {"ngstress_w2", "fd_tau_w2", "ngstress_bl", "fd_taux", "fd_tauy", "zht", "oblen", "cape_undilute"})
      if (store.has(n)) fresh(n);
    store.call("bl_exp");
    for (const char* n : {"rhokm_w2", "surf_interp_w2", "ngstress_w2", "wetrho_in_w2", "tau_w2"}) Store::setval(store[n], 0.0);
    store.call("interp_bl");
    if (nml_.get_string("jules_surface", "formdrag") != "dist_drag") throw std::runtime_error("atm physics: formdrag other than dist_drag is not ported");
    {
      // the distributed-drag stress (fd_taux, fd_tauy) as a W2 field: set_wind, then divided by the face areas
      using lfric::FsKind;
      Fld& fd_tauz = fresh_like("fd_tauz", "theta");
      Store::setval(fd_tauz, 0.0);
      auto pf = [&](const char* n, FsKind k) -> lfric::Field& {
        auto it = port_tmp_.find(n);
        if (it == port_tmp_.end()) it = port_tmp_.emplace(n, lfric::Field(m.fs(k), n)).first;
        return it->second;
      };
      lfric::Field& px = pf("fd_taux", FsKind::W3);
      lfric::Field& py = pf("fd_tauy", FsKind::W3);
      lfric::Field& pz = pf("fd_tauz", FsKind::Wtheta);
      lfric::Field& pw = pf("fd_tau_w2", FsKind::W2);
      export_field(store["fd_taux"], px, nc);
      export_field(store["fd_tauy"], py, nc);
      export_field(fd_tauz, pz, nc);
      set_wind(m, pw, px, py, pz);
      import_field(store["fd_tau_w2"], pw, nc);
      Fld& dA = store.create_like("dA", store["fd_tau_w2"]);
      import_field(dA, f.da_at_w2, nc);
      inc_X_divideby_Y(store["fd_tau_w2"], dA);
      store.erase("dA");
    }
    store.call("bl_exp_du.1", {}, {});
  }

  // bm_tau_alg
  store.call("bm_tau");

  // The increments of the slow schemes
  inc_X_plus_Y(dtheta_s, dtheta_forcing);
  {
    // vapour forcing with the PC2 response
    inc_X_plus_Y(store[mrn(imr_v)], dmv_forcing);
    inc_X_plus_Y(store[mrn(imr_cl)], dmcl_forcing);
    inc_X_plus_Y(store["liquid_fraction"], store["dcfl_forcing"]);
    inc_X_plus_Y(store["bulk_fraction"], store["dbcf_forcing"]);
  }
  {
    // microphysics
    inc_X_plus_Y(dtheta_s, store["dtheta_mphys"]);
    for (int i = 0; i < nummr; ++i) X_plus_Y(store[mrn(i)], store[dmrn("dmr_mphys", i)], store[mrn(i)]);
    inc_X_plus_Y(store["liquid_fraction"], store["dcfl_mphys"]);
    inc_X_plus_Y(store["frozen_fraction"], store["dcff_mphys"]);
    inc_X_plus_Y(store["bulk_fraction"], store["dbcf_mphys"]);
  }
  // the end of the slow step: PC2 checks
  setval_X(store["departure_exner_wth"], store["exner_in_wth"]);
  {
    Fld& theta_updated = fresh_like("theta_updated", "theta");
    setval_X(theta_updated, store["theta"]);
    inc_X_plus_Y(theta_updated, dtheta_s);
    for (const char* n : {"dtheta_pc2_checks", "dmv_pc2_checks", "dmcl_pc2_checks", "dmci_pc2_checks", "dms_pc2_checks", "dcfl_pc2_checks",
                          "dcff_pc2_checks", "dbcf_pc2_checks"})
      fresh_like(n, "theta");
    store.call("pc2_checks.2", {}, {{"theta", "theta_updated"},
                                    {"dtheta_pc2_inc", "dtheta_pc2_checks"}, {"dmv_pc2_inc", "dmv_pc2_checks"},
                                    {"dmcl_pc2_inc", "dmcl_pc2_checks"}, {"dmci_pc2_inc", "dmci_pc2_checks"},
                                    {"dms_pc2_inc", "dms_pc2_checks"}, {"dcfl_pc2_inc", "dcfl_pc2_checks"},
                                    {"dcff_pc2_inc", "dcff_pc2_checks"}, {"dbcf_pc2_inc", "dbcf_pc2_checks"}});
    inc_X_plus_Y(dtheta_s, store["dtheta_pc2_checks"]);
    inc_X_plus_Y(store[mrn(imr_v)], store["dmv_pc2_checks"]);
    inc_X_plus_Y(store[mrn(imr_cl)], store["dmcl_pc2_checks"]);
    inc_X_plus_Y(store[mrn(imr_ci)], store["dmci_pc2_checks"]);
    inc_X_plus_Y(store[mrn(imr_s)], store["dms_pc2_checks"]);
    inc_X_plus_Y(store["liquid_fraction"], store["dcfl_pc2_checks"]);
    inc_X_plus_Y(store["frozen_fraction"], store["dcff_pc2_checks"]);
    inc_X_plus_Y(store["bulk_fraction"], store["dbcf_pc2_checks"]);
  }

  export_field(dtheta_s, dtheta, nc);
  for (int i = 0; i < nummr; ++i) export_field(store[mrn(i)], mr[i], nc);
  (void)nl;
}

}  // namespace gungho_model

// ---------------------------------------------------------------------------
// Fast physics.

namespace gungho_model {

namespace {
const char* const ice_names[] = {"imr_s", "imr_ci"};
}

void AtmPhysics::fast_physics(const lfric::Field& du, const lfric::Field& dtheta, const lfric::Field& theta_star,
                              const lfric::Field& u_star, int outer) {
  using namespace atm;
  using lfric::FsKind;
  Model& m = model_;
  PhysicsFields& f = *m.physics;
  const int nc = store.ncells;
  if (m.settings.outer_iterations != 1 || outer != 1) throw std::runtime_error("atm physics: more than one outer iteration is not ported");

  auto pf = [&](const char* n, FsKind k) -> lfric::Field& {
    auto it = port_tmp_.find(n);
    if (it == port_tmp_.end()) it = port_tmp_.emplace(n, lfric::Field(m.fs(k), n)).first;
    return it->second;
  };
  auto w2like = [&](const char* name) -> Fld& {
    if (!store.has(name)) return store.create_like(name, store["u_physics"]);
    return store.create_like(name, store["u_physics"]);
  };

  // The mixing ratios as the stepper holds them
  for (int i = 0; i < nummr; ++i) import_field(store[mrn(i)], m.mr[i], nc);
  Fld& theta_latest = store["theta_latest"];
  if (!store.has("u_latest")) store.create_like("u_latest", store["u_physics"]);
  Fld& u_latest = store["u_latest"];
  {
    Fld& ts = store.create_like("theta_star", store["theta"]);
    import_field(ts, theta_star, nc);
    Fld& us = w2like("u_star");
    import_field(us, u_star, nc);
    setval_X(theta_latest, ts);
    setval_X(u_latest, us);
  }
  Fld& dtheta_s = store["dtheta"];

  // conv_gr_alg
  {
    Fld& mr_ice = fresh_like("mr_ice", "theta");
    setval_X(mr_ice, store[mrn(imr_s)]);
    export_field(u_latest, pf("u_latest", FsKind::W2), nc);
    lfric::Field& pu = pf("u_in_w3_latest", FsKind::W3);
    lfric::Field& pv = pf("v_in_w3_latest", FsKind::W3);
    lfric::Field& pw = pf("w_in_w3_latest", FsKind::W3);
    map_physics_winds_of(m, pu, pv, pw, pf("u_latest", FsKind::W2));
    import_field(fresh_like("u_in_w3_latest", "u_in_w3"), pu, nc);
    import_field(fresh_like("v_in_w3_latest", "u_in_w3"), pv, nc);
    for (const char* n : {"dt_conv", "dmv_conv", "dmcl_conv", "dms_conv", "dcfl_conv", "dcff_conv", "dbcf_conv", "du_conv", "dv_conv", "massflux_up",
                          "massflux_down", "cape_diluted", "conv_rain", "conv_rain_3d", "conv_snow", "conv_snow_3d", "cca_2d"})
      if (store.has(n)) Store::setval(store[n], 0.0);
    // (initialise_diags_for_conv: cv_base is zeroed because the kernel tests it, cv_top is overwritten)
    Store::setval(fresh("cv_base"), 0.0);
    store.call("conv_gr", {{"outer", outer}});
    // set_wind of the convective wind increments (the vertical one zero) into du
    lfric::Field& pdu = pf("du_conv", FsKind::W3);
    lfric::Field& pdv = pf("dv_conv", FsKind::W3);
    lfric::Field& pdw = pf("dw_conv", FsKind::Wtheta);
    export_field(store["du_conv"], pdu, nc);
    export_field(store["dv_conv"], pdv, nc);
    lfric::builtins::setval_c(pdw, 0.0);
    set_wind(m, du, pdu, pdv, pdw);
    Fld& du_s = w2like("du");
    import_field(du_s, du, nc);
  }
  pc2_conv_coupling_alg();
  {
    // dtheta = dt_conv / exner_in_wth, and the state moves on by the convective increments
    X_divideby_Y(dtheta_s, store["dt_conv"], store["exner_in_wth"]);
    inc_X_plus_Y(theta_latest, dtheta_s);
    inc_X_plus_Y(u_latest, store["du"]);
  }
  bl_imp_alg(outer);
  inc_X_plus_Y(theta_latest, dtheta_s);
  inc_X_plus_Y(u_latest, store["du"]);

  // jules_extra_alg
  {
    if (nml_.get_logical("surface", "lake_water_conservation", false)) throw std::runtime_error("atm physics: lake_water_conservation is not ported");
    for (const char* n : {"soil_moisture_content", "throughfall"})
      if (store.has(n)) fresh(n);
    if (sampled("snow__grid_snow_mass"))
      Store::setval(store.create_like("grid_snow_mass", store["zh"]), 0.0);
    else
      store.create("grid_snow_mass");
    store.call("jules_extra");
  }

  X_minus_Y(dtheta_s, theta_latest, store["theta_star"]);
  X_minus_Y(store["du"], u_latest, store["u_star"]);
  export_field(dtheta_s, dtheta, nc);
  export_field(store["du"], du, nc);
  for (int i = 0; i < nummr; ++i) export_field(store[mrn(i)], m.mr[i], nc);
  (void)f;
}

void AtmPhysics::pc2_conv_coupling_alg() {
  using namespace atm;
  const double dt = model_.settings.dt;
  planet_constants_mod_init();
  store.call("pc2_conv_coupling.2", {{"dt", dt}});
  inc_X_plus_Y(store[mrn(imr_v)], store["dmv_conv"]);
  inc_X_plus_Y(store[mrn(imr_cl)], store["dmcl_conv"]);
  inc_X_plus_Y(store["liquid_fraction"], store["dcfl_conv"]);
  inc_X_plus_Y(store["frozen_fraction"], store["dcff_conv"]);
  inc_X_plus_Y(store["bulk_fraction"], store["dbcf_conv"]);
  if (nml_.get_logical("microphysics", "microphysics_casim", false)) throw std::runtime_error("atm physics: casim is not ported");
  inc_X_plus_Y(store[mrn(imr_s)], store["dms_conv"]);
}

void AtmPhysics::bl_imp_alg(int outer) {
  using namespace atm;
  using lfric::FsKind;
  Model& m = model_;
  PhysicsFields& f = *m.physics;
  const int nc = store.ncells;
  auto pf = [&](const char* n, FsKind k) -> lfric::Field& {
    auto it = port_tmp_.find(n);
    if (it == port_tmp_.end()) it = port_tmp_.emplace(n, lfric::Field(m.fs(k), n)).first;
    return it->second;
  };
  Fld& theta_latest = store["theta_latest"];
  Fld& u_latest = store["u_latest"];
  (void)theta_latest;

  // the implicit stress and the wind increment on the faces
  {
    Fld& dissip = store.create_like("dissip", store["u_physics"]);
    Store::setval(store["du"], 0.0);  // du_bl is the fast physics' du
    Store::setval(dissip, 0.0);
    for (const char* n : {"wind10m_w2", "wind10m_neut_w2", "pseudotau_w2"}) Store::setval(fresh_like(n, "tau_ssi_w2"), 0.0);
    Fld& ups = store.create_like("u_physics_star", store["u_physics"]);
    atm::Fld& dA = store["da"];
    X_divideby_Y(ups, u_latest, dA);
    store.call("bl_imp_du", {{"outer", outer}}, {{"rdz", "rdz_fd1"}, {"dtrdz", "dtrdz_fd2"}, {"dA", "da"}, {"du_bl", "du"}});
  }
  // (du_bl is the fast physics' du here)
  {
    Fld& du = store["du"];
    X_times_Y(du, du, store["da"]);
    X_times_Y(store["dissip"], store["dissip"], store["da"]);
    if (nml_.get_logical("blayer", "fric_heating", false)) {
      // map_physics_winds of the dissipation to W3 (diss_u, diss_v)
      lfric::Field& pd = pf("dissip", FsKind::W2);
      lfric::Field& pu = pf("diss_u", FsKind::W3);
      lfric::Field& pv = pf("diss_v", FsKind::W3);
      lfric::Field& pw = pf("diss_w", FsKind::W3);
      export_field(store["dissip"], pd, nc);
      map_physics_winds_of(m, pu, pv, pw, pd);
      import_field(fresh_like("diss_u", "u_in_w3"), pu, nc);
      import_field(fresh_like("diss_v", "u_in_w3"), pv, nc);
    } else {
      fresh_like("diss_u", "u_in_w3");
      fresh_like("diss_v", "u_in_w3");
    }
  }
  // the implicit scalar solve, twice, with the surface exchange between
  for (const char* n : {"dqw", "dtl", "dqw_nt", "dtl_nt", "qw", "tl", "ct_ctq"}) fresh_like(n, "theta");
  for (const char* n : {"dqw1", "dtl1", "ct_ctq1"}) fresh(n);
  fresh_like("ftl_star", "heat_flux_bl");
  fresh_like("fqw_star", "moist_flux_bl");
  setval_X(fresh_like("ftl", "heat_flux_bl"), store["heat_flux_bl"]);
  setval_X(fresh_like("fqw", "moist_flux_bl"), store["moist_flux_bl"]);
  setval_X(fresh_like("rhokh", "rhokh_bl"), store["rhokh_bl"]);
  setval_X(fresh_like("mrn_ice", "theta"), store[mrn_n(imr_s)]);
  setval_X(fresh_like("mr_ice", "theta"), store[mrn(imr_s)]);
  if (nml_.get_logical("microphysics", "microphysics_casim", false)) throw std::runtime_error("atm physics: casim is not ported");
  const Alias a_bl = {{"dtheta_bl", "dtheta"}};
  for (int loop = 1; loop <= 2; ++loop) {
    store.call("bl_imp", {{"loop", loop}});
    {
      // jules_imp_alg
      if (loop == 1) {
        // initialise_diags_for_jules_imp: latent_heat is a field when one of its sampled means needs it
        if (sampled("surface__latent_heat") || sampled("surface__grid_latent_heat") || sampled("surface__land_mean_latent_heat") ||
            sampled("surface__ssi_mean_latent_heat"))
          Store::setval(store.create_like("latent_heat", store["tile_temperature"]), 0.0);
        else
          store.create("latent_heat");
        fresh_like("surf_heat_flux", "tile_temperature");
        Store::setval(fresh_like("canopy_evap", "tile_temperature"), 0.0);
        fresh_like("water_extraction", "soil_temperature");
        Store::setval(fresh_like("lake_evap", "sw_down_surf"), 0.0);
      }
      store.call("jules_imp", {{"outer", outer}, {"loop", loop}});
    }
    store.call("bl_imp2", {{"outer", outer}, {"loop", loop}}, a_bl);
  }
  if (outer == m.settings.outer_iterations) {
    setval_X(store["heat_flux_bl"], store["ftl"]);
    setval_X(store["moist_flux_bl"], store["fqw"]);
  }
  (void)f;
}

// cld_alg after the step (the PC2 pressure forcing and initiation).
void AtmPhysics::cloud_update(const lfric::Field& theta, const lfric::Field& exner, const lfric::Field& theta_n,
                              const lfric::Field& dtheta_cld) {
  using namespace atm;
  using lfric::FsKind;
  Model& m = model_;
  const int nc = store.ncells;
  const double dt = m.settings.dt;
  (void)exner;
  (void)theta_n;
  // the final mixing ratios and theta as the stepper holds them
  for (int i = 0; i < nummr; ++i) import_field(store[mrn(i)], m.mr[i], nc);
  import_field(store.create_like("theta_state", store["theta"]), theta, nc);
  // exner_wth: map_physics_scalars of exner
  {
    if (!exner_wth_p_.is_initialised()) exner_wth_p_ = lfric::Field(m.fs(FsKind::Wtheta), "exner_wth");
    sample_w3_to_wtheta(m, exner_wth_p_, exner);
    import_field(store["exner_wth"], exner_wth_p_, nc);
  }
  // pc2_pressure_forcing_alg
  {
    for (const char* n : {"dtheta_pc2_inc_pres", "dmv_pc2_inc_pres", "dmcl_pc2_inc_pres", "dcfl_pc2_inc_pres", "dbcf_pc2_inc_pres"})
      fresh_like(n, "theta");
    for (const char* n : {"dtheta_forcing", "dmv_forcing", "dmcl_forcing"}) Store::setval(fresh_like(n, "theta"), 0.0);
    store.call("pc2_homogeneous.2", {{"dt", dt}},
               {{"theta", "theta_state"}, {"dtheta_pc2_inc", "dtheta_pc2_inc_pres"}, {"dmv_pc2_inc", "dmv_pc2_inc_pres"},
                {"dmcl_pc2_inc", "dmcl_pc2_inc_pres"}, {"dcfl_pc2_inc", "dcfl_pc2_inc_pres"}, {"dbcf_pc2_inc", "dbcf_pc2_inc_pres"}});
    inc_X_plus_Y(store[mrn(imr_v)], store["dmv_pc2_inc_pres"]);
    inc_X_plus_Y(store[mrn(imr_cl)], store["dmcl_pc2_inc_pres"]);
    inc_X_plus_Y(store["liquid_fraction"], store["dcfl_pc2_inc_pres"]);
    inc_X_plus_Y(store["bulk_fraction"], store["dbcf_pc2_inc_pres"]);
  }
  Fld& theta_updated = fresh_like("theta_updated", "theta");
  setval_X(theta_updated, store["theta_state"]);
  inc_X_plus_Y(theta_updated, store["dtheta_pc2_inc_pres"]);
  // pc2_initiation_alg
  {
    for (const char* n : {"dmv_pc2_inc", "dmcl_pc2_inc", "dmci_pc2_inc", "dms_pc2_inc", "dcfl_pc2_inc", "dcff_pc2_inc", "dbcf_pc2_inc"})
      fresh_like(n, "theta");
    if (!store.has("dtheta_cld")) Store::setval(store.create_like("dtheta_cld", store["theta"]), 0.0);
    for (const char* n : {"sskew_bm", "svar_bm", "svar_tb"})
      if (store.has(n)) fresh(n);
    store.call("pc2_initiation", {}, {{"theta", "theta_updated"}, {"exner_w3", "exner"}, {"theta_n", "theta"}, {"dtheta_pc2_inc", "dtheta_cld"}});
    inc_X_plus_Y(store[mrn(imr_v)], store["dmv_pc2_inc"]);
    inc_X_plus_Y(store[mrn(imr_cl)], store["dmcl_pc2_inc"]);
    inc_X_plus_Y(store[mrn(imr_ci)], store["dmci_pc2_inc"]);
    inc_X_plus_Y(store[mrn(imr_s)], store["dms_pc2_inc"]);
    inc_X_plus_Y(store["liquid_fraction"], store["dcfl_pc2_inc"]);
    inc_X_plus_Y(store["frozen_fraction"], store["dcff_pc2_inc"]);
    inc_X_plus_Y(store["bulk_fraction"], store["dbcf_pc2_inc"]);
    setval_X(store["area_fraction"], store["bulk_fraction"]);
  }
  inc_X_plus_Y(store["dtheta_cld"], store["dtheta_pc2_inc_pres"]);
  for (int i = 0; i < nummr; ++i)
    for (double& x : store[mrn(i)].r)
      if (x < 0.0) x = 0.0;
  export_field(store["dtheta_cld"], dtheta_cld, nc);
  for (int i = 0; i < nummr; ++i) export_field(store[mrn(i)], m.mr[i], nc);
}

}  // namespace gungho_model
