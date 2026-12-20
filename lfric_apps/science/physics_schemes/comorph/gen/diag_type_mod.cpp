// diag_type_mod (CoMorph), ported from the preprocessed Fortran by comorph/f2c/f2c.py
#include "science/physics_schemes/comorph/gen/diag_type_mod.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "support/cm_rt.hpp"
#include "science/physics_schemes/comorph/types.hpp"
#include "science/physics_schemes/um/qsat_mod.hpp"

namespace lfric::physics::cm {

// diag_assign (diag_type_mod.f90 lines 139-276)
void diag_assign(std::string diag_name, lg l_count_diags, dom_type& doms, diag_type& diag, V1<diag_list_type> list_v, int& i_diag, int& i_super, int* i_field_p) {
  V1<diag_list_type> list = rebase(list_v, 1);
  const std::string routinename = "DIAG_ASSIGN";
  [[maybe_unused]] lg l_error = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  if (l_count_diags) {
    l_error = false;
    if (diag.request.x_y) {
      diag.l_req = true;
      if ((!doms.x_y)) l_error = true;
    }
    if (diag.request.x_y_typ) {
      throw std::runtime_error("diag_assign: lines 194-195 not ported (not run in the BOMEX reference)");
    }
    if (diag.request.x_y_lay_typ) {
      throw std::runtime_error("diag_assign: lines 198-199 not ported (not run in the BOMEX reference)");
    }
    if (diag.request.x_y_z) {
      diag.l_req = true;
      if ((!doms.x_y_z)) l_error = true;
    }
    if (diag.request.x_y_z_typ) {
      throw std::runtime_error("diag_assign: lines 207-208 not ported (not run in the BOMEX reference)");
    }
    if (diag.request.x_y_z_lay_typ) {
      throw std::runtime_error("diag_assign: lines 211-212 not ported (not run in the BOMEX reference)");
    }
    if (diag.l_req) {
      if (l_error) {
        throw std::runtime_error("diag_assign: lines 220-223 not ported (not run in the BOMEX reference)");
      } else {
        diag.flag = true;
      }
    }
  }
  if (diag.l_req) i_diag = (i_diag + 1);
  if ((!l_count_diags)) {
    if (diag.flag) {
      diag.diag_name = diag_name;
      i_super = (i_super + 1);
      diag.i_super = i_super;
      if ((i_field_p != nullptr)) {
        diag.i_field = (*i_field_p);
        if (((*i_field_p) == 0)) {
          throw std::runtime_error("diag_assign: lines 259-262 not ported (not run in the BOMEX reference)");
        }
      }
      if (diag.l_req) list(i_diag).pt = &diag;
    }
  }
  return;
}

}  // namespace lfric::physics::cm
