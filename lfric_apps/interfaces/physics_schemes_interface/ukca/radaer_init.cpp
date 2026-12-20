// RADAER set-up: um_radaer_lut_init (support/um_radaer_lut_init.f90), um_read_radaer_lut (support/um_read_radaer_lut_mod.f90,
// the UKCANML namelist files are read here), ukca_radaer_read_precalc (legacy/ukca_interface/ukca_radaer_read_precalc.f90,
// fixed-format reads) and um_radaer_init (translated).
#include "interfaces/physics_schemes_interface/ukca/radaer_init.hpp"

#include <cmath>
#include <cstdlib>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "interfaces/socrates_interface/modules/socrates_init_mod.hpp"
#include "interfaces/physics_schemes_interface/ukca/gen/radaer_init_mod.hpp"
#include "ukca/gen/ukca_radaer_populate_lut_mod.hpp"
#include "ukca/modules/ukca_mode_setup.hpp"
#include "ukca/modules/ukca_radaer_lut.hpp"
#include "ukca/modules/ukca_radaer_precalc.hpp"
#include "science/physics_schemes/um/modules/aerosol_config_mod.hpp"
#include "science/physics_schemes/um/modules/ukca_option_mod.hpp"

namespace lfric::physics::uk {

namespace {

constexpr int npd_x = 50, npd_nr = 50, npd_ni = 50;  // ukca_radaer_lut_read_in

// The variables of namelist /ukcanml/ (module ukca_radaer_lut_read_in); they keep their values between files.
struct LutNml {
  double stdev = 0, x_min = 0, x_max = 0, nr_min = 0, nr_max = 0, ni_min = 0, ni_max = 0, ni_c = 0;
  int n_x = 0, n_nr = 0, n_ni = 0;
  std::vector<double> absorption = std::vector<double>(std::size_t(npd_x + 1) * (npd_ni + 1) * (npd_nr + 1), 0.0);
  std::vector<double> scattering = absorption, asymmetry = absorption;
  std::vector<double> volume_fraction = std::vector<double>(npd_x + 1, 0.0);
};
LutNml lutnml;

std::string upper(std::string s) {
  for (auto& c : s) c = char(std::toupper(static_cast<unsigned char>(c)));
  return s;
}

// A list-directed value list: "r*v" repeats are expanded.
void push_values(const std::string& tok, std::vector<double>& out) {
  const auto star = tok.find('*');
  if (star == std::string::npos) {
    out.push_back(std::strtod(tok.c_str(), nullptr));
  } else {
    const int n = std::atoi(tok.substr(0, star).c_str());
    const std::string v = tok.substr(star + 1);
    for (int i = 0; i < n; ++i) out.push_back(v.empty() ? 0.0 : std::strtod(v.c_str(), nullptr));
  }
}

// Reads namelist /ukcanml/ from the file: `name = values` and `name(section) = values` (arrays 0:50 in each dimension).
void read_ukcanml(const std::string& filename) {
  std::ifstream f(filename, std::ios::binary);
  if (!f) throw std::runtime_error("um_read_radaer_lut: Problem opening file " + filename);
  std::stringstream ss;
  ss << f.rdbuf();
  const std::string t = ss.str();
  std::size_t i = t.find("&UKCANML");
  if (i == std::string::npos) i = t.find("&ukcanml");
  if (i == std::string::npos) throw std::runtime_error("um_read_radaer_lut: Problem reading file " + filename);
  i += 8;
  const std::size_t n = t.size();
  auto ws = [&](std::size_t k) {
    while (k < n && (t[k] == ' ' || t[k] == '\n' || t[k] == '\r' || t[k] == '\t' || t[k] == ',')) ++k;
    return k;
  };
  while (true) {
    i = ws(i);
    if (i >= n || t[i] == '/') break;
    std::size_t j = i;
    while (j < n && (std::isalnum(static_cast<unsigned char>(t[j])) || t[j] == '_')) ++j;
    const std::string name = upper(t.substr(i, j - i));
    i = j;
    while (i < n && t[i] == ' ') ++i;
    // section subscripts (lo:hi per dimension, default the whole 0:50)
    int lo[3] = {0, 0, 0}, hi[3] = {npd_x, npd_ni, npd_nr};
    int ndim = 0;
    bool has_section = false;
    if (i < n && t[i] == '(') {
      has_section = true;
      const std::size_t close = t.find(')', i);
      std::string spec = t.substr(i + 1, close - i - 1);
      i = close + 1;
      std::stringstream ps(spec);
      std::string part;
      while (std::getline(ps, part, ',')) {
        const auto c = part.find(':');
        if (c == std::string::npos) {
          lo[ndim] = hi[ndim] = std::atoi(part.c_str());
        } else {
          lo[ndim] = std::atoi(part.substr(0, c).c_str());
          hi[ndim] = std::atoi(part.substr(c + 1).c_str());
        }
        ++ndim;
      }
    }
    while (i < n && t[i] == ' ') ++i;
    if (i >= n || t[i] != '=') throw std::runtime_error("um_read_radaer_lut: Problem reading file " + filename + " near " + name);
    ++i;
    std::vector<double> vals;
    while (true) {
      i = ws(i);
      if (i >= n || t[i] == '/') break;
      const char c = t[i];
      if (!(std::isdigit(static_cast<unsigned char>(c)) || c == '+' || c == '-' || c == '.')) break;  // the next name
      std::size_t e = i;
      while (e < n && t[e] != ' ' && t[e] != ',' && t[e] != '\n' && t[e] != '\r' && t[e] != '\t') ++e;
      push_values(t.substr(i, e - i), vals);
      i = e;
    }
    auto scalar = [&](double& d) { d = vals.at(0); };
    auto iscalar = [&](int& d) { d = int(vals.at(0)); };
    if (name == "STDEV") scalar(lutnml.stdev);
    else if (name == "X_MIN") scalar(lutnml.x_min);
    else if (name == "X_MAX") scalar(lutnml.x_max);
    else if (name == "NR_MIN") scalar(lutnml.nr_min);
    else if (name == "NR_MAX") scalar(lutnml.nr_max);
    else if (name == "NI_MIN") scalar(lutnml.ni_min);
    else if (name == "NI_MAX") scalar(lutnml.ni_max);
    else if (name == "NI_C") scalar(lutnml.ni_c);
    else if (name == "N_X") iscalar(lutnml.n_x);
    else if (name == "N_NR") iscalar(lutnml.n_nr);
    else if (name == "N_NI") iscalar(lutnml.n_ni);
    else if (name == "VOLUME_FRACTION") {
      std::size_t k = 0;
      const int l0 = has_section ? lo[0] : 0, h0 = has_section ? hi[0] : npd_x;
      for (int a = l0; a <= h0; ++a) lutnml.volume_fraction[std::size_t(a)] = vals.at(k++);
    } else if (name == "UKCA_ABSORPTION" || name == "UKCA_SCATTERING" || name == "UKCA_ASYMMETRY") {
      std::vector<double>& arr = name == "UKCA_ABSORPTION" ? lutnml.absorption : name == "UKCA_SCATTERING" ? lutnml.scattering : lutnml.asymmetry;
      std::size_t k = 0;
      for (int c3 = lo[2]; c3 <= hi[2]; ++c3)
        for (int c2 = lo[1]; c2 <= hi[1]; ++c2)
          for (int c1 = lo[0]; c1 <= hi[0]; ++c1)
            arr[std::size_t(c1) + std::size_t(npd_x + 1) * (std::size_t(c2) + std::size_t(npd_ni + 1) * std::size_t(c3))] = vals.at(k++);
    } else {
      throw std::runtime_error("um_read_radaer_lut: unknown variable " + name + " in " + filename);
    }
  }
}

// um_read_radaer_lut
void um_read_radaer_lut(const std::string& filename, int aerosol_band, int wavelength_band) {
  int icode = 0;
  std::string cmessage;
  if (filename == "unset") {
    // blank tables: only (0,0,0) of the 3-d array is set in the Fortran (the rest is unused, zero here)
    std::vector<double> blank3(std::size_t(npd_x + 1) * (npd_ni + 1) * (npd_nr + 1), 0.0), blank1(npd_x + 1, 0.0);
    int n_x = npd_x, n_nr = npd_nr, n_ni = npd_ni;
    ukca_radaer_populate_lut(aerosol_band, wavelength_band, n_x, n_nr, n_ni, npd_x, npd_nr, npd_ni, 0.0, 0.0, 0.0, 0.0,
                             0.0, 0.0, 0.0, 0.0, blank3.data(), blank3.data(), blank3.data(), blank1.data(), icode, cmessage);
  } else {
    read_ukcanml(filename);
    ukca_radaer_populate_lut(aerosol_band, wavelength_band, lutnml.n_x, lutnml.n_nr, lutnml.n_ni, npd_x, npd_nr, npd_ni,
                             lutnml.stdev, lutnml.x_min, lutnml.x_max, lutnml.nr_min, lutnml.nr_max, lutnml.ni_min,
                             lutnml.ni_max, lutnml.ni_c, lutnml.absorption.data(), lutnml.scattering.data(),
                             lutnml.asymmetry.data(), lutnml.volume_fraction.data(), icode, cmessage);
  }
  if (icode != 0) throw std::runtime_error("um_read_radaer_lut: " + filename + " " + cmessage);
}

// Fixed-format reading of one line of the precalculated file (Fortran formats such as (6x,2(E12.5,1x))).
struct Lines {
  std::vector<std::string> l;
  std::size_t k = 0;
  const std::string& next() {
    if (k >= l.size()) throw std::runtime_error("ukca_radaer_read_precalc: unexpected end of file");
    return l[k++];
  }
};
std::string field(const std::string& s, std::size_t pos, std::size_t w) {
  std::string r = pos < s.size() ? s.substr(pos, w) : std::string();
  return r;
}
double fe(const std::string& s, std::size_t pos, std::size_t w = 12) { return std::strtod(field(s, pos, w).c_str(), nullptr); }
int fi(const std::string& s, std::size_t pos, std::size_t w) { return std::atoi(field(s, pos, w).c_str()); }

// ukca_radaer_read_precalc
void ukca_radaer_read_precalc(const std::string& filename, const Fal<double, 1>& sw_short, const Fal<double, 1>& sw_long,
                              const Fal<double, 1>& lw_short, const Fal<double, 1>& lw_long, int nbr_band_sw,
                              int nbr_band_lw) {
  namespace pc = ukca_radaer_precalc;
  constexpr int npd_integ_pts = 6, npd_ukca_band = 9, npd_ukca_spectrum = 2, npd_ukca_maxcomptype = 11;
  constexpr int ip_solar = 1, ip_infra_red = 2;
  auto& precalc = pc::precalc;
  double wavelength_short[npd_ukca_spectrum + 1][npd_ukca_band + 1] = {}, wavelength_long[npd_ukca_spectrum + 1][npd_ukca_band + 1] = {};
  int specf_n_band[npd_ukca_spectrum + 1] = {};
  for (int b = 1; b <= nbr_band_lw; ++b) {
    wavelength_short[ip_infra_red][b] = lw_short(b);
    wavelength_long[ip_infra_red][b] = lw_long(b);
  }
  for (int b = 1; b <= nbr_band_sw; ++b) {
    wavelength_short[ip_solar][b] = sw_short(b);
    wavelength_long[ip_solar][b] = sw_long(b);
  }
  specf_n_band[ip_solar] = nbr_band_sw;
  specf_n_band[ip_infra_red] = nbr_band_lw;
  if (filename.empty()) throw std::runtime_error("ukca_radaer_read_precalc: UKCA pre-computed filename is blank");
  std::ifstream f(filename);
  if (!f) throw std::runtime_error("ukca_radaer_read_precalc: Error opening UKCA pre-computed file: " + filename);
  Lines L;
  for (std::string s; std::getline(f, s);) {
    if (!s.empty() && s.back() == '\r') s.pop_back();
    L.l.push_back(s);
  }
  precalc.n_integ_pts = fi(L.next(), 29, 3);
  if (precalc.n_integ_pts > npd_integ_pts)
    throw std::runtime_error("ukca_radaer_read_precalc: Increase the maximum number of integration points in UKCA_RADAER pcalc file " + filename);
  L.next();  // column header
  for (int n = 1; n <= precalc.n_integ_pts; ++n) precalc.weight(n) = fe(L.next(), 4);
  const std::string spectrum_name[npd_ukca_spectrum + 1] = {"", "shortwave", "longwave"};
  const bool l_scale_ppe = ukca_option_mod::l_ukca_scale_ppe;
  const int cp_bc = ukca_mode_setup::cp_bc;
  for (int i = 1; i <= npd_ukca_spectrum; ++i) {
    L.next();  // spectrum header
    const int n_band = fi(L.next(), 20, 3);
    if (n_band != specf_n_band[i])
      throw std::runtime_error("ukca_radaer_read_precalc: UKCA RADAER pcalc file " + filename + " is not compatible with the " + spectrum_name[i] + " spectral file.");
    if (n_band > npd_ukca_band) throw std::runtime_error("ukca_radaer_read_precalc: Too many wavebands.");
    for (int j = 1; j <= n_band; ++j) {
      const std::string& bl = L.next();
      const double wl_short = fe(bl, 14), wl_long = fe(bl, 14 + 12 + 3);
      if ((std::abs(wl_short - wavelength_short[i][j]) / wl_short >= 1.0e-5) ||
          (std::abs(wl_long - wavelength_long[i][j]) / wl_long >= 1.0e-5))
        throw std::runtime_error("ukca_radaer_read_precalc: Wavelength limits in RADAER PCALC.ukca file do not match those in " + spectrum_name[i] + " spectral file.");
      L.next();  // column header
      for (int n = 1; n <= precalc.n_integ_pts; ++n) {
        const std::string& s = L.next();
        precalc.wavelength(n, j, i) = fe(s, 6);
        precalc.irrad(n, j, i) = fe(s, 6 + 12 + 1);
      }
      precalc.flux(j, i) = fe(L.next(), 27);
      L.next();  // header
      for (int k = 1; k <= npd_ukca_maxcomptype; ++k) {
        const int aerosol_index = fi(L.next(), 25, 2);
        L.next();  // column header
        for (int n = 1; n <= precalc.n_integ_pts; ++n) {
          const std::string& s = L.next();
          if (l_scale_ppe && aerosol_index == cp_bc && spectrum_name[i] == "shortwave") {
            precalc.realrefr(aerosol_index, n, j, i) = fe(s, 8);
            const double bc_refrac_im_tmp = fe(s, 8 + 12 + 1);
            precalc.imagrefr(aerosol_index, n, j, i) = bc_refrac_im_tmp * ukca_option_mod::bc_refrac_im_scaling;
          } else {
            precalc.realrefr(aerosol_index, n, j, i) = fe(s, 8);
            precalc.imagrefr(aerosol_index, n, j, i) = fe(s, 8 + 12 + 1);
          }
        }
      }
    }
  }
  L.next();  // header
  precalc.n_ukca_aod_wavel = fi(L.next(), 22, 3);
  if (precalc.n_ukca_aod_wavel > pc::npd_ukca_aod_wavel)
    throw std::runtime_error("ukca_radaer_read_precalc: Increase npd_ukca_aod_wavel in UKCAPCALC.");
  L.next();  // column header
  for (int i = 1; i <= precalc.n_ukca_aod_wavel; ++i) precalc.aod_wavel(i) = fe(L.next(), 4);
  L.next();  // header
  for (int k = 1; k <= npd_ukca_maxcomptype; ++k) {
    const int aerosol_index = fi(L.next(), 25, 2);
    L.next();  // column header
    for (int n = 1; n <= precalc.n_ukca_aod_wavel; ++n) {
      const std::string& s = L.next();
      if (l_scale_ppe && aerosol_index == cp_bc) {
        precalc.aod_realrefr(aerosol_index, n) = fe(s, 8);
        const double bc_refrac_im_tmp = fe(s, 8 + 12 + 1);
        precalc.aod_imagrefr(aerosol_index, n) = bc_refrac_im_tmp * ukca_option_mod::bc_refrac_im_scaling;
      } else {
        precalc.aod_realrefr(aerosol_index, n) = fe(s, 8);
        precalc.aod_imagrefr(aerosol_index, n) = fe(s, 8 + 12 + 1);
      }
    }
  }
}

std::string resolve(const std::filesystem::path& dir, const std::string& f) {
  if (f == "unset") return f;
  std::filesystem::path p(f);
  return p.is_absolute() ? f : (dir / p).string();
}

std::string initialised_for;

}  // namespace

void radaer_init(const lfric::NamelistFile& nml) {
  namespace ac = aerosol_config_mod;
  ac::init(nml);
  if (!ac::l_radaer || nml.get_string("section_choice", "aerosol", "none") != "um") return;
  if (initialised_for == nml.path()) return;
  using namespace ukca_radaer_lut;
  const bool lut_modes = ac::glomap_mode == ac::glomap_mode_climatology || ac::glomap_mode == ac::glomap_mode_dust_and_clim ||
                         ac::glomap_mode == ac::glomap_mode_radaer_test || ac::glomap_mode == ac::glomap_mode_ukca;
  if (lut_modes) {
    // um_radaer_lut_init: the files are named relative to the case directory (the Fortran's working directory)
    const std::filesystem::path dir = std::filesystem::path(nml.path()).parent_path();
    namespace s = ::lfric::physics::socrates_init_mod;
    um_read_radaer_lut(resolve(dir, ac::aclw_file), ip_ukca_lut_accum, ip_ukca_lut_lw);
    um_read_radaer_lut(resolve(dir, ac::acsw_file), ip_ukca_lut_accum, ip_ukca_lut_sw);
    um_read_radaer_lut(resolve(dir, ac::anlw_file), ip_ukca_lut_accnarrow, ip_ukca_lut_lw);
    um_read_radaer_lut(resolve(dir, ac::answ_file), ip_ukca_lut_accnarrow, ip_ukca_lut_sw);
    um_read_radaer_lut(resolve(dir, ac::crlw_file), ip_ukca_lut_coarse, ip_ukca_lut_lw);
    um_read_radaer_lut(resolve(dir, ac::crsw_file), ip_ukca_lut_coarse, ip_ukca_lut_sw);
    um_read_radaer_lut("unset", ip_ukca_lut_cornarrow, ip_ukca_lut_lw);
    um_read_radaer_lut("unset", ip_ukca_lut_cornarrow, ip_ukca_lut_sw);
    um_read_radaer_lut("unset", ip_ukca_lut_supercoarse, ip_ukca_lut_lw);
    um_read_radaer_lut("unset", ip_ukca_lut_supercoarse, ip_ukca_lut_sw);
    ukca_radaer_read_precalc(resolve(dir, ac::prec_file), s::sw_wavelength_short, s::sw_wavelength_long,
                             s::lw_wavelength_short, s::lw_wavelength_long, s::n_sw_band, s::n_lw_band);
  }
  um_radaer_init();
  initialised_for = nml.path();
}

}  // namespace lfric::physics::uk
