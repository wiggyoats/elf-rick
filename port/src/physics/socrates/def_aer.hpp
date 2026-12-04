// def_aer (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

struct straer {
  Fal<int, 1> mr_type_index;
  Fal<int, 1> mr_source;
  Fal<double, 3> mix_ratio;
  Fal<double, 2> mean_rel_humidity;
  int n_mode;
  Fal<double, 3> mode_mix_ratio;
  Fal<double, 4> mode_absorption;
  Fal<double, 4> mode_scattering;
  Fal<double, 4> mode_asymmetry;
  Fal<int, 1> n_opt_level_prsc;
  Fal<int, 1> n_phase_term_prsc;
  Fal<double, 3> pressure_prsc;
  Fal<double, 4> absorption_prsc;
  Fal<double, 4> scattering_prsc;
  Fal<double, 5> phase_fnc_prsc;
};

void deallocate_aer_prsc(straer& aer);
void deallocate_aer(straer& aer);
void allocate_aer(straer& aer, strdim& dimen, strspecdata& sp);
void allocate_aer_prsc(straer& aer, strdim& dimen, strspecdata& sp);

}  // namespace lfric::physics
