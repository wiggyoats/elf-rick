// interp_edge_kernel_mod (lfric_atm): a cell-centred field added to the four vertical faces, weighted by the faces'
// reciprocal multiplicity (bl_hoc_exp_alg's rhokm_w2, wetrho_in_w2 and surf_interp_w2). Ported bit for bit.
#include <cstdlib>
#include <stdexcept>
#include <string>

#include "support/kcap.hpp"

namespace lfric::physics {

namespace {

void interp_edge_code(bool flag_surface, int n_interp, const double* data_center, double* data_edge,
                      const double* w2_rmultiplicity, const int32_t* map_in, const int32_t* map_out,
                      const int32_t* map_w2) {
  for (int df = 1; df <= 4; ++df)
    for (int k = 0; k <= n_interp - 1; ++k)
      data_edge[map_out[df - 1] + k - 1] = data_edge[map_out[df - 1] + k - 1] +
                                           w2_rmultiplicity[map_w2[df - 1] + (flag_surface ? 0 : k) - 1] *
                                               data_center[map_in[0] + k - 1];
}

// The three calls of the site (one key) differ in their fields: the record's names are found from its maps (the
// input's map_ads1_<field>, the output's map_as1_<field>). The algorithm's parameters (sw_on or sw_off; bl_levels or
// n_surf_interp = 11 of jules_control_init_mod) are recorded by name, n_surf_interp only when the driver puts it.
void run(kcap::Record& r, const kcap::Context&) {
  std::string in, out;
  for (const kcap::Array& a : r.args) {
    if (a.name.rfind("map_ads1_", 0) == 0) in = a.name.substr(9);
    if (a.name.rfind("map_as1_", 0) == 0) out = a.name.substr(8);
  }
  if (in.empty() || out.empty()) throw std::runtime_error("interp_edge: no input or output map in the record");
  bool flag_surface;
  if (r.has("sw_on")) flag_surface = r.l4s("sw_on");
  else if (r.has("sw_off")) flag_surface = r.l4s("sw_off");
  else throw std::runtime_error("interp_edge: no sw_on/sw_off in the record");
  const int n_interp = r.has("bl_levels") ? r.i4s("bl_levels") : (r.has("n_surf_interp") ? r.i4s("n_surf_interp") : 11);
  const int32_t ndf_in = r.i4s("ndf_ads1_" + in), ndf_out = r.i4s("ndf_as1_" + out), ndf_w2 = r.i4s("ndf_w2");
  for (int32_t cell = r.i4s("kcap_loop_start"); cell <= r.i4s("kcap_loop_stop"); ++cell)
    interp_edge_code(flag_surface, n_interp, r.r8(in + "_data"), r.r8(out + "_data"), r.r8("w2_rmultiplicity_data"),
                     r.i4("map_ads1_" + in) + (cell - 1) * ndf_in, r.i4("map_as1_" + out) + (cell - 1) * ndf_out,
                     r.i4("map_w2") + (cell - 1) * ndf_w2);
}

}  // namespace

LFRIC_KCAP_KERNEL("interp_edge", run);

}  // namespace lfric::physics
