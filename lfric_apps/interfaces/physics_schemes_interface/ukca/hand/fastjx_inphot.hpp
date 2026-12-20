// fastjx_inphot (fastjx_inphot_mod.f90, with fastjx_specs_mod's fastjx_rd_xxx / fastjx_rd_mie and fastjx_read_ascii_mod's
// fastjx_rd_xxx_file / fastjx_rd_mie_file): reads the FastJX spectral (cross-section) file and scattering file named by
// the chemistry namelist (fastjx_dir, fjx_spec_file, fjx_scat_file) into ukca_init's arrays, which photol_setup stores
// for photol_kernel. The Fortran formatted reads are reproduced field by field (fixed columns, E/F editing: a field with
// a decimal point is read as written, so strtod; a blank field is zero). Every rank reads the file (the Fortran reads on
// rank 0 and broadcasts: the same values). The solar-cycle file (fjx_solcyc_type > 0, fjx_solar_file) is read too
// (fastjx_rd_sol_file). Not ported (thrown): fastjx_numwavel other than 18 (the 12 and 8 wavelength truncations).
#pragma once

#include <cstdlib>
#include <fstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "interfaces/physics_schemes_interface/ukca/modules/chemistry_config_mod.hpp"

namespace lfric::physics::uk {

namespace fjx_detail {

// the characters [pos, pos+w) of a record (1-based, blank padded past its end)
inline std::string field(const std::string& line, int pos, int w) {
  std::string f;
  for (int i = pos - 1; i < pos - 1 + w; ++i) f += (i < int(line.size()) ? line[std::size_t(i)] : ' ');
  return f;
}

// Fw.d / Ew.d input editing: blank is zero; a decimal point in the field fixes the value; otherwise the last d digits
// are the fraction
inline double fnum(const std::string& line, int pos, int w, int d) {
  const std::string f = field(line, pos, w);
  std::string t;
  for (char c : f)
    if (c != ' ') t += (c == 'D' || c == 'd') ? 'E' : c;
  if (t.empty()) return 0.0;
  double v = std::strtod(t.c_str(), nullptr);
  if (t.find('.') == std::string::npos)
    for (int i = 0; i < d; ++i) v /= 10.0;
  return v;
}

inline int fint(const std::string& line, int pos, int w) {
  std::string t;
  for (char c : field(line, pos, w))
    if (c != ' ') t += c;
  return t.empty() ? 0 : std::atoi(t.c_str());
}

inline std::vector<std::string> read_lines(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw std::runtime_error(path + ": Fast-JX file does not exist");
  std::vector<std::string> v;
  std::string l;
  while (std::getline(in, l)) {
    if (!l.empty() && l.back() == '\r') l.pop_back();
    v.push_back(l);
  }
  return v;
}

inline std::string rtrim(std::string s) {
  while (!s.empty() && s.back() == ' ') s.pop_back();
  return s;
}

}  // namespace fjx_detail

inline void fastjx_inphot(int max_miesets, int n_solcyc_av, int sw_band_aer, int sw_phases, int max_wvl,
                          int wvl_intervals, int max_crossec, int /*num_tvals*/, int n_phot_spc, int& njval, int& nw1,
                          int& nw2, double* fl, double* q1d, double* qo2, double* qo3, double* qqq, double* qrayl,
                          double* tqq, double* wl, std::string* titlej, std::string* jlabel, double* jfacta, int* jind,
                          int& jtaumx, int& naa, double& atau, double& atau0, double* daa, double* paa, double* qaa,
                          double* raa, double* saa, double* waa, int n_solcyc_ts, double* solcyc_av,
                          double* solcyc_quanta, double* solcyc_ts, double* solcyc_spec) {
  using namespace fjx_detail;
  namespace cc = chemistry_config_mod;
  const int numwvl = cc::fastjx_numwavel;
  if (numwvl != max_wvl) throw std::runtime_error("fastjx_inphot: fastjx_numwavel /= 18 (trop-only truncation) is not ported");
  const std::string dir = rtrim(cc::fastjx_dir) + "/";

  // ---- the solar cycle (fastjx_rd_sol_file), when fjx_solcyc_type > 0: the spectral component (wx_ values, E10.3, six to a record), the quanta
  // component (E10.3, seven to a record), the observed monthly time series (F9.5, six to a record) and the average cycle (F9.5, eight to a
  // record); each is preceded by a title record whose count n sits in columns 51 onwards ----
  if (cc::fjx_solcyc_type > 0) {
    const auto S = read_lines(dir + rtrim(cc::fjx_solar_file));
    std::size_t r = 0;
    auto rec = [&]() -> const std::string& {
      if (r >= S.size()) throw std::runtime_error("fastjx_rd_sol_file: end of file in the solar cycle file");
      return S[r++];
    };
    const auto block = [&](int width_i, int per, int w, int d, double* out, int expect, const char* what) {
      const int n = fint(rec(), 51, width_i);
      if (n != expect) throw std::runtime_error(std::string("fastjx_rd_sol_file: incorrect number of ") + what);
      for (int i = 0; i < (n + per - 1) / per; ++i) {
        const std::string& l = rec();
        for (int j = 0; j < per; ++j) out[j + i * per] = fnum(l, 1 + w * j, w, d);
      }
    };
    block(2, 6, 10, 3, solcyc_spec, max_wvl, "wavelengths");
    block(3, 7, 10, 3, solcyc_quanta, wvl_intervals, "quanta");
    {
      const int n = fint(rec(), 51, 4);
      if (n != n_solcyc_ts) throw std::runtime_error("fastjx_rd_sol_file: the solar cycle file's number of months differs from fjx_solcyc_months");
      for (int i = 0; i < (n + 5) / 6; ++i) {
        const std::string& l = rec();
        for (int j = 0; j < 6; ++j) solcyc_ts[j + i * 6] = fnum(l, 1 + 9 * j, 9, 5);
      }
    }
    block(3, 8, 9, 5, solcyc_av, n_solcyc_av, "average cycle times");
  }

  // ---- cross sections (fastjx_rd_xxx_file) ----
  {
    const auto L = read_lines(dir + rtrim(cc::fjx_spec_file));
    std::size_t r = 0;
    auto rec = [&]() -> const std::string& {
      if (r >= L.size()) throw std::runtime_error("fastjx_inphot: end of file in the spectral data file");
      return L[r++];
    };
    for (int j = 0; j < 3 * max_crossec; ++j) tqq[j] = 0.0;
    rec();  // title
    const std::string& h = rec();
    njval = fint(h, 11, 5);
    const int n_xsections = fint(h, 16, 5);
    const int n_wl_bins = fint(h, 21, 5);
    nw1 = 1;
    nw2 = n_wl_bins;
    if (njval > max_crossec || n_xsections > max_crossec)
      throw std::runtime_error("fastjx_rd_xxx_file: Number of Cross Sections exceeds Maximum Allowed");
    if (n_wl_bins > max_wvl) throw std::runtime_error("fastjx_rd_xxx_file: too many wavelength bins");
    // n_wl_bins E10.3 values: six per record, the first record's after its first 10 characters (FMT '(10X,6E10.3/(10X,6E10.3)/...)')
    auto read_e = [&](double* out) -> std::string {
      std::string l0 = rec();
      const std::string* cur = &l0;
      for (int iw = 0; iw < n_wl_bins; ++iw) {
        if (iw > 0 && iw % 6 == 0) cur = &rec();
        out[iw] = fnum(*cur, 11 + 10 * (iw % 6), 10, 3);
      }
      return l0;
    };
    read_e(wl);
    read_e(fl);
    read_e(qrayl);
    // a record set: A7 title, F3.0 temperature, then the values (as read_e)
    auto read_x = [&](std::string* title, double* tq, double* out) {
      const std::string l0 = read_e(out);
      if (title) *title = field(l0, 1, 7);
      *tq = fnum(l0, 8, 3, 0);
    };
    // tqq(3, x_): (k-1) + 3*(j-1); qo2/qo3/q1d(wx_, 3): (iw-1) + wx_*(k-1)
    read_x(&titlej[0], &tqq[0], &qo2[0]);
    read_x(nullptr, &tqq[1], &qo2[max_wvl]);
    read_x(nullptr, &tqq[2], &qo2[2 * max_wvl]);
    read_x(&titlej[1], &tqq[3], &qo3[0]);
    read_x(nullptr, &tqq[4], &qo3[max_wvl]);
    read_x(nullptr, &tqq[5], &qo3[2 * max_wvl]);
    read_x(&titlej[2], &tqq[6], &q1d[0]);
    read_x(nullptr, &tqq[7], &q1d[max_wvl]);
    read_x(nullptr, &tqq[8], &q1d[2 * max_wvl]);
    int jj = 4;
    for (int j = 4; j <= n_xsections; ++j) {
      // qqq(wx_, 2, x_): (iw-1) + wx_*(k-1) + 2*wx_*(jj-1)
      double* q0 = &qqq[std::size_t(2) * max_wvl * (jj - 1)];
      read_x(&titlej[jj - 1], &tqq[3 * (jj - 1)], q0);
      std::string t2;
      read_x(&t2, &tqq[3 * (jj - 1) + 1], q0 + max_wvl);
      if (numwvl == 18 || t2[6] != 'x') ++jj;
    }
    const int n_xsections_read = jj - 1;
    njval += (n_xsections_read - n_xsections);
  }
  // ---- jind: which file column each photolysis reaction uses (fastjx_rd_xxx) ----
  for (int j = 1; j <= njval; ++j)
    for (int k = 1; k <= n_phot_spc; ++k)
      if (rtrim(jlabel[k - 1]) == rtrim(titlej[j - 1])) jind[k - 1] = j;
  for (int k = 1; k <= n_phot_spc; ++k)
    if (jind[k - 1] == 0) {
      if (jfacta[k - 1] < 1.0e-20)
        jind[k - 1] = 1;
      else
        throw std::runtime_error(" Which J-rate for photolysis reaction " + jlabel[k - 1] + " ?");
    }

  // ---- scattering data (fastjx_rd_mie_file) ----
  {
    const auto L = read_lines(dir + rtrim(cc::fjx_scat_file));
    std::size_t r = 0;
    auto rec = [&]() -> const std::string& {
      if (r >= L.size()) throw std::runtime_error("fastjx_inphot: end of file in the scattering data file");
      return L[r++];
    };
    naa = fint(rec(), 1, 2);
    if (naa > max_miesets) throw std::runtime_error("fastjx_rd_mie_file: Too many scattering data sets");
    const std::string& h = rec();
    jtaumx = fint(h, 6, 5);
    atau = fnum(h, 11, 10, 5);
    atau0 = fnum(h, 21, 10, 5);
    rec();  // blank record
    for (int j = 1; j <= naa; ++j) {
      const std::string& l = rec();
      // 3X, A7, 45X, F5.3, 15X, F5.3
      raa[j - 1] = fnum(l, 56, 5, 3);
      daa[j - 1] = fnum(l, 76, 5, 3);
      for (int k = 1; k <= 5; ++k) {
        const std::string& m = rec();
        // F4.0, F7.4, F7.4, 7F6.3 -> waa(k,j), qaa(k,j), saa(k,j), paa(2:8,k,j)
        const int ia = (k - 1) + sw_band_aer * (j - 1);
        waa[ia] = fnum(m, 1, 4, 0);
        qaa[ia] = fnum(m, 5, 7, 4);
        saa[ia] = fnum(m, 12, 7, 4);
        for (int i = 2; i <= 8; ++i) paa[(i - 1) + sw_phases * ia] = fnum(m, 19 + 6 * (i - 2), 6, 3);
        paa[sw_phases * ia] = 1.0e0;
      }
    }
  }
}

}  // namespace lfric::physics::uk
