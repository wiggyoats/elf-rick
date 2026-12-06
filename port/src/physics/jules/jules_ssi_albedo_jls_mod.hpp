#pragma once

#include "infrastructure/namelist.hpp"

namespace lfric::physics {

// jules_ssi_albedo_mod: jules_ssi_albedo for open sea (no sea-ice points: sea-ice albedo throws "not ported").
// Arrays are Fortran column-major with the extents of the Fortran declaration; sea_index, ssi_index and
// sice_index_ncat hold 1-based point numbers.
// Reads the sea-ice albedo settings (alpham, alphac, dtice); throws for the unported schemes.
void jules_ssi_albedo_init(const lfric::NamelistFile& nml);

// Sea-ice arrays follow the Fortran shapes: tstar_sice_cat(n_points,nice_use), sice_index_ncat(n_points,nice),
// sice_frac_ncat(n_points,nice), alb_sicat(n_points,nice_use,4). Only the operational NWP sea-ice scheme is ported.
void jules_ssi_albedo(const double* flandg, const double* aice, const double* tstar, const double* tstar_sice_cat,
                      const double* cosz, const double* ws_10m, const double* chloro, int n_points, int n_band_dim,
                      int n_bands, int nice, int nice_use, const double* spec_band_bot, const double* spec_band_top,
                      double* sa_sice, double* saos, const int* sea_index, const int* ssi_index,
                      const int* sice_index_ncat, const double* sice_frac_ncat, const int* sice_pts_ncat,
                      int sea_pts, double* alb_sicat, double* penabs_rad_frac);

}  // namespace lfric::physics
