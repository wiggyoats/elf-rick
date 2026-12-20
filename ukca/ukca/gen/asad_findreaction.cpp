// asad_findreaction (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/asad_findreaction.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"

namespace lfric::physics::uk {

// asad_findreaction (asad_findreaction.f90 lines 85-203)
int asad_findreaction(std::string react1, std::string react2, std::string* products_p, int np, std::string* reactions_p, int* idx_in_p, int nr, int ns) {
  V1<std::string> products{products_p, 1};
  V2<std::string> reactions{reactions_p, 1, (nr), 1, (ns)};
  V1<int> idx_in{idx_in_p, 1};
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "ASAD_FINDREACTION";
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int jp = uninit_value<int>();
  [[maybe_unused]] int jp2 = uninit_value<int>();
  [[maybe_unused]] int jr = uninit_value<int>();
  [[maybe_unused]] int nreacts = uninit_value<int>();
  [[maybe_unused]] int nprods = uninit_value<int>();
  [[maybe_unused]] int iprods = uninit_value<int>();
  [[maybe_unused]] int ipargs = uninit_value<int>();
  [[maybe_unused]] A1<std::string> prods(1, (ns - 2), std::string());
  [[maybe_unused]] A1<std::string> inprods(1, (ns - 2), std::string());
  std::string empty_ten;
  [[maybe_unused]] A1<lg> found(1, (ns - 2));
  [[maybe_unused]] lg thelast = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  int asad_findreaction = uninit_value<int>();
  asad_findreaction = 0;
  empty_ten = "         ";
  nreacts = ((nr) - (1) + 1);
  nprods = (((ns) - (1) + 1) - 2);
  ipargs = 0;
  for (int _i1 = 1; _i1 <= (ns - 2); ++_i1)
    inprods(_i1) = empty_ten;
  { const int _e2 = np;
  for (j = 1; j <= _e2; ++j) {
    if ((!fstreq(std::string(products(j)), std::string(empty_ten)))) {
      ipargs = (ipargs + 1);
      inprods(ipargs) = products(j);
    }
  } }
  j = 1;
  { for (;;) {
    jr = idx_in(j);
    if (((((fstreq(std::string(reactions(j, 1)), std::string(react1))) && (fstreq(std::string(reactions(j, 2)), std::string(react2))))) || (((fstreq(std::string(reactions(j, 1)), std::string(react2))) && (fstreq(std::string(reactions(j, 2)), std::string(react1))))))) {
      for (int _i3 = 1; _i3 <= (ns - 2); ++_i3)
        prods(_i3) = empty_ten;
      for (int _i4 = 1; _i4 <= (ns - 2); ++_i4)
        found(_i4) = false;
      iprods = 0;
      { const int _e5 = nprods;
      for (jp = 1; jp <= _e5; ++jp) {
        if ((!fstreq(std::string(reactions(j, (2 + jp))), std::string(empty_ten)))) {
          iprods = (iprods + 1);
          prods(iprods) = reactions(j, (2 + jp));
        }
      } }
      if ((iprods != ipargs)) {
        j = (j + 1);
        if ((j > nreacts)) goto lbl_9999;
        continue;
      }
      { const int _e6 = iprods;
      for (jp = 1; jp <= _e6; ++jp) {
        { const int _e7 = iprods;
        for (jp2 = 1; jp2 <= _e7; ++jp2) {
          if (((!found(jp)) && (fstreq(std::string(inprods(jp)), std::string(prods(jp2)))))) {
            found(jp) = true;
            prods(jp2) = empty_ten;
          }
        } }
      } }
      thelast = true;
      { const int _e8 = iprods;
      for (jp = 1; jp <= _e8; ++jp) {
        thelast = (thelast && found(jp));
      } }
      if (thelast) {
        asad_findreaction = jr;
        goto lbl_9999;
      }
    }
    j = (j + 1);
    if ((j > nreacts)) {
      return asad_findreaction;
    }
  } }
  lbl_9999:;
  return asad_findreaction;
  return asad_findreaction;
}

}  // namespace lfric::physics::uk
