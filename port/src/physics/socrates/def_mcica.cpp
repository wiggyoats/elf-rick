// def_mcica (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/def_mcica.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/def_mcica.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// read_mcica_data (def_mcica.f90 lines 72-215)
void read_mcica_data(strmcica& mcica_data, std::string filename, strspecdata* sp_sw_p, strspecdata* sp_lw_p) {
  const std::string routinename = "READ_MCICA_DATA";
  constexpr int iu_mcd = 80;
  constexpr int zhook_in = 0;
  constexpr int zhook_out = 1;
  [[maybe_unused]] int icode = uninit_value<int>();
  std::string cmessage(80, ' ');
  std::string line(80, ' ');
  [[maybe_unused]] int band = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int subcol = uninit_value<int>();
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  icode = fio_open(iu_mcd, filename);
  if ((icode != 0)) {
    cmessage = "McICA data file could not be opened.";
    throw std::runtime_error("read_mcica_data: error exit (ereport): " + ftrim(cmessage));
  }
  { for (;;) {
    { FRead _r(iu_mcd, "(a80)");
      _r.get(line);
      icode = _r.finish(); }
    if ((fseq(fsub(line, 1, 5), "*DATA"))) break;
    if ((icode != 0)) {
      cmessage = "No *DATA block present in McICA data file";
      throw std::runtime_error("read_mcica_data: error exit (ereport): " + ftrim(cmessage));
    }
  } }
  { for (;;) {
    { FRead _r(iu_mcd, "(a80)");
      _r.get(line);
      icode = _r.finish(); }
    if ((fseq(fsub(line, 1, 4), "*END"))) break;
    { const auto _c1 = line;
    if (fseq(_c1, "tot_subcol_gen") || fseq(_c1, "n_subcol_gen")) {
      { FRead _r(iu_mcd, "*");
        _r.get(mcica_data.n_subcol_gen);
        icode = _r.finish(); }
    }
    else if (fseq(_c1, "subcol_need_single") || fseq(_c1, "n_subcol_req_single")) {
      { FRead _r(iu_mcd, "*");
        _r.get(mcica_data.n_subcol_req_single);
        icode = _r.finish(); }
    }
    else if (fseq(_c1, "subcol_need_optimal") || fseq(_c1, "n_subcol_req_optimal")) {
      { FRead _r(iu_mcd, "*");
        _r.get(mcica_data.n_subcol_req_optimal);
        icode = _r.finish(); }
    }
    else if (fseq(_c1, "ipph")) {
      { FRead _r(iu_mcd, "*");
        _r.get(mcica_data.ipph);
        icode = _r.finish(); }
    }
    else if (fseq(_c1, "lw_subcol_reorder_single")) {
      mcica_data.lw_subcol_reorder_single.allocate(1, mcica_data.n_subcol_req_single);
      if ((icode != 0)) {
        cmessage = "Cannot allocate array: lw_subcol_reorder_single";
        throw std::runtime_error("read_mcica_data: error exit (ereport): " + ftrim(cmessage));
      }
      { FRead _r(iu_mcd, "*");
        { const auto _v2 = fview(mcica_data.lw_subcol_reorder_single);
          for (int _i3 = 1; _i3 <= _v2.ext[0]; ++_i3)
            _r.get(_v2.at(_i3));
        }
        icode = _r.finish(); }
    }
    else if (fseq(_c1, "lw_subcol_reorder_optimal")) {
      mcica_data.lw_subcol_reorder_optimal.allocate(1, mcica_data.n_subcol_req_optimal);
      if ((icode != 0)) {
        cmessage = "Cannot allocate array: lw_subcol_reorder_optimal";
        throw std::runtime_error("read_mcica_data: error exit (ereport): " + ftrim(cmessage));
      }
      { FRead _r(iu_mcd, "*");
        { const auto _v4 = fview(mcica_data.lw_subcol_reorder_optimal);
          for (int _i5 = 1; _i5 <= _v4.ext[0]; ++_i5)
            _r.get(_v4.at(_i5));
        }
        icode = _r.finish(); }
    }
    else if (fseq(_c1, "sw_subcol_k")) {
      if ((sp_sw_p != nullptr)) {
        mcica_data.sw_subcol_k.allocate(1, (*sp_sw_p).dim.nd_band, 1, (*sp_sw_p).dim.nd_k_term);
        if ((icode != 0)) {
          cmessage = "Cannot allocate array: sw_subcol_k";
          throw std::runtime_error("read_mcica_data: error exit (ereport): " + ftrim(cmessage));
        }
        {
          const auto _l13 = fview(mcica_data.sw_subcol_k);
          for (int _i7 = 1; _i7 <= _l13.ext[1]; ++_i7)
            for (int _i6 = 1; _i6 <= _l13.ext[0]; ++_i6)
              _l13.at(_i6, _i7) = 1;
        }
        { for (;;) {
          { FRead _r(iu_mcd, "(3i4)");
            _r.get(band);
            _r.get(k);
            _r.get(subcol);
            icode = _r.finish(); }
          if ((band == (-99))) break;
          mcica_data.sw_subcol_k(band, k) = subcol;
          if ((icode != 0)) {
            cmessage = "Error reading data for sw_subcol_k";
            throw std::runtime_error("read_mcica_data: error exit (ereport): " + ftrim(cmessage));
          }
        } }
      }
    }
    else if (fseq(_c1, "lw_subcol_k")) {
      if ((sp_lw_p != nullptr)) {
        mcica_data.lw_subcol_k.allocate(1, (*sp_lw_p).dim.nd_band, 1, (*sp_lw_p).dim.nd_k_term);
        if ((icode != 0)) {
          cmessage = "Cannot allocate array: lw_subcol_k";
          throw std::runtime_error("read_mcica_data: error exit (ereport): " + ftrim(cmessage));
        }
        {
          const auto _l21 = fview(mcica_data.lw_subcol_k);
          for (int _i15 = 1; _i15 <= _l21.ext[1]; ++_i15)
            for (int _i14 = 1; _i14 <= _l21.ext[0]; ++_i14)
              _l21.at(_i14, _i15) = 1;
        }
        { for (;;) {
          { FRead _r(iu_mcd, "(3i4)");
            _r.get(band);
            _r.get(k);
            _r.get(subcol);
            icode = _r.finish(); }
          if ((band == (-99))) break;
          mcica_data.lw_subcol_k(band, k) = subcol;
          if ((icode != 0)) {
            cmessage = "Error reading data for lw_subcol_k";
            throw std::runtime_error("read_mcica_data: error exit (ereport): " + ftrim(cmessage));
          }
        } }
      }
    }
    else if (fseq(_c1, "n1")) {
      { FRead _r(iu_mcd, "*");
        _r.get(mcica_data.n1);
        icode = _r.finish(); }
    }
    else if (fseq(_c1, "n2")) {
      { FRead _r(iu_mcd, "*");
        _r.get(mcica_data.n2);
        icode = _r.finish(); }
    }
    else if (fseq(_c1, "xcw")) {
      mcica_data.xcw.allocate(1, mcica_data.n1, 1, mcica_data.n2);
      if ((icode != 0)) {
        cmessage = "Cannot allocate array: xcw";
        throw std::runtime_error("read_mcica_data: error exit (ereport): " + ftrim(cmessage));
      }
      { FRead _r(iu_mcd, "*");
        { const auto _v22 = fview(mcica_data.xcw);
          for (int _i24 = 1; _i24 <= _v22.ext[1]; ++_i24)
            for (int _i23 = 1; _i23 <= _v22.ext[0]; ++_i23)
              _r.get(_v22.at(_i23, _i24));
        }
        icode = _r.finish(); }
    }
    }
    if ((icode != 0)) {
      cmessage = "Error reading data from McICA data file";
      throw std::runtime_error("read_mcica_data: error exit (ereport): " + ftrim(cmessage));
    }
  } }
  fio_close(iu_mcd);
}

}  // namespace lfric::physics
