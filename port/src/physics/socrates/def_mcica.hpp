// def_mcica (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

struct strmcica {
  int n_subcol_gen = 0;
  int n_subcol_req_single = 0;
  int n_subcol_req_optimal = 0;
  int ipph = 0;
  Fal<int, 1> lw_subcol_reorder_single;
  Fal<int, 1> lw_subcol_reorder_optimal;
  Fal<int, 2> sw_subcol_k;
  Fal<int, 2> lw_subcol_k;
  int n1 = 0;
  int n2 = 0;
  Fal<double, 2> xcw;
};

void read_mcica_data(strmcica& mcica_data, std::string filename, strspecdata* sp_sw_p, strspecdata* sp_lw_p);

}  // namespace lfric::physics
