// RADAER's set-up as the model does it after um_ukca_init (gungho_model_mod basic_initialisations):
// um_radaer_lut_init (the look-up tables and the precalculated file) and um_radaer_init (ukca_radaer_lfric_init).
#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics::uk {

// Idempotent per configuration; does nothing without l_radaer. Needs the SOCRATES set-up (socrates_setup::init) first,
// for the band wavelengths.
void radaer_init(const lfric::NamelistFile& nml);

}  // namespace lfric::physics::uk
