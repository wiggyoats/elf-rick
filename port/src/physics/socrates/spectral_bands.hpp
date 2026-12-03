// Band limits of a SOCRATES spectral file (block TYPE=1 of the file read by read_spectrum): the
// wavelength_short/wavelength_long that socrates_init_mod keeps for the radiation tile kernels.
#pragma once

#include <string>
#include <vector>

#include "infrastructure/namelist.hpp"

namespace lfric::physics::socrates {

// Reads the band limits (metres) of the spectral file named by the namelist item (e.g. "radiation",
// "spectral_file_sw"). A relative path is tried from the working directory, then from the directory of the
// configuration file.
void read_band_limits(const lfric::NamelistFile& nml, const std::string& group, const std::string& key,
                      int n_band, std::vector<double>& wavelength_short, std::vector<double>& wavelength_long);

}  // namespace lfric::physics::socrates
