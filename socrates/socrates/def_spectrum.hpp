// def_spectrum (SOCRATES)
#pragma once

#include <string>

#include "physics/socrates/fio.hpp"

namespace lfric::physics {

struct strspecdim {
  int nd_alloc_int = (18);
  int nd_alloc_real = (1);
  int nd_alloc_log = (1);
  int nd_type = 0;
  int nd_band = 0;
  int nd_exclude = 0;
  int nd_k_term = 0;
  int nd_species = 0;
  int nd_scale_variable = 0;
  int nd_continuum = 0;
  int nd_drop_type = 0;
  int nd_ice_type = 0;
  int nd_aerosol_species = 0;
  int nd_aerosol_mr = 0;
  int nd_thermal_coeff = 0;
  int nd_cloud_parameter = 0;
  int nd_humidity = 0;
  int nd_aod_wavel = 0;
  int nd_phase_term = 0;
  int nd_tmp = 0;
  int nd_pre = 0;
  int nd_mix = 0;
  int nd_band_mix_gas = 0;
  int nd_sub_band_k = 0;
  int nd_k_sub_band = 0;
  int nd_k_term_map = 0;
  int nd_sub_band_gas = 0;
  int nd_sub_band = 0;
  int nd_times = 0;
  int nd_cont = 0;
  int nd_t_lookup_cont = 0;
  int nd_k_term_cont = 0;
  int nd_species_sb = 0;
  int nd_gas_frac = 0;
  int nd_pathway = 0;
  int nd_t_lookup_photol = 0;
  int nd_wl_lookup_photol = 0;
  int nd_t_lookup_gas = 0;
};

struct strspecbasic {
  Fal<lg, 1> l_present;
  int n_band = 0;
  Fal<double, 1> wavelength_long;
  Fal<double, 1> wavelength_short;
  Fal<int, 1> n_band_exclude;
  Fal<int, 2> index_exclude;
};

struct strspecsolar {
  Fal<double, 1> solar_flux_band;
  Fal<double, 2> solar_flux_band_ses;
  Fal<double, 1> weight_blue;
};

struct strspecrayleigh {
  int i_rayleigh_scheme = 0;
  Fal<double, 1> rayleigh_coeff;
  int n_gas_rayleigh = 0;
  Fal<int, 1> index_rayleigh;
  Fal<double, 2> rayleigh_coeff_gas;
};

struct strspecgas {
  int n_absorb = 0;
  int n_absorb_sb = 0;
  int n_gas_frac = 0;
  Fal<int, 1> n_band_absorb;
  Fal<int, 2> index_absorb;
  Fal<int, 1> index_sb;
  Fal<int, 1> type_absorb;
  Fal<int, 1> n_mix_gas;
  Fal<int, 2> index_mix_gas;
  Fal<int, 1> num_mix;
  Fal<int, 1> mix_gas_band;
  Fal<int, 2> num_ref_p;
  Fal<int, 2> num_ref_t;
  Fal<int, 2> i_band_k;
  Fal<int, 1> i_band_k_ses;
  Fal<int, 2> i_scale_k;
  Fal<int, 2> i_scale_fnc;
  Fal<int, 3> i_scat;
  Fal<int, 1> i_overlap;
  Fal<lg, 1> l_self_broadening;
  Fal<double, 3> k;
  Fal<double, 3> w;
  Fal<double, 4> scale;
  Fal<double, 2> p_ref;
  Fal<double, 2> t_ref;
  Fal<double, 1> p_lookup;
  Fal<double, 2> t_lookup;
  Fal<double, 1> gf_lookup;
  Fal<double, 5> k_lookup;
  Fal<double, 6> k_lookup_sb;
  Fal<double, 2> w_ses;
  Fal<double, 5> k_mix_gas;
  Fal<double, 1> f_mix;
  Fal<int, 1> n_t_lookup_gas;
  Fal<double, 2> t_lookup_gas;
  Fal<double, 4> k_t_lookup_gas;
  Fal<lg, 1> l_doppler;
  Fal<double, 1> doppler_cor;
  Fal<int, 2> n_sub_band_gas;
  Fal<int, 3> sub_band_k;
  Fal<double, 3> sub_band_w;
  Fal<double, 4> wavelength_sub_band;
};

struct strspecplanck {
  int n_deg_fit = 0;
  Fal<double, 2> thermal_coeff;
  Fal<double, 1> theta_planck_tbl;
  double t_ref_planck;
  lg l_planck_tbl = false;
};

struct strspeccont {
  Fal<int, 1> n_band_continuum;
  Fal<int, 2> index_continuum;
  int index_water = 0;
  Fal<int, 2> i_scale_fnc_cont;
  Fal<double, 2> k_cont;
  Fal<double, 3> scale_cont;
  Fal<double, 2> p_ref_cont;
  Fal<double, 2> t_ref_cont;
  Fal<double, 4> k_cont_ses;
  Fal<double, 4> k_h2oc;
};

struct strspeccontgen {
  int n_cont = 0;
  Fal<int, 1> n_band_cont;
  Fal<int, 2> index_cont;
  Fal<int, 1> index_cont_gas_1;
  Fal<int, 1> index_cont_gas_2;
  Fal<int, 2> i_band_k_cont;
  Fal<int, 2> i_cont_overlap_band;
  Fal<int, 3> i_scat_cont;
  Fal<lg, 1> l_cont_major;
  Fal<double, 3> k_cont;
  Fal<double, 3> w_cont;
  int n_t_lookup_cont = 0;
  Fal<double, 1> t_lookup_cont;
  Fal<double, 4> k_lookup_cont;
};

struct strspecdrop {
  Fal<lg, 1> l_drop_type;
  Fal<int, 1> i_drop_parm;
  Fal<int, 1> n_phf;
  Fal<double, 3> parm_list;
  Fal<double, 1> parm_min_dim;
  Fal<double, 1> parm_max_dim;
};

struct strspecaerosol {
  Fal<lg, 1> l_aero_spec;
  int n_aerosol = 0;
  int n_aerosol_mr = 0;
  Fal<int, 1> type_aerosol;
  Fal<int, 1> i_aerosol_parm;
  Fal<int, 1> n_aerosol_phf_term;
  Fal<int, 1> nhumidity;
  Fal<double, 3> abs_;
  Fal<double, 3> scat;
  Fal<double, 4> phf_fnc;
  Fal<double, 2> humidities;
  int n_aod_wavel = 0;
  Fal<int, 1> i_aod_type;
  Fal<double, 1> aod_wavel;
  Fal<double, 3> aod_abs;
  Fal<double, 3> aod_scat;
};

struct strspecice {
  Fal<lg, 1> l_ice_type;
  Fal<int, 1> i_ice_parm;
  Fal<int, 1> n_phf;
  Fal<double, 3> parm_list;
  Fal<double, 1> parm_min_dim;
  Fal<double, 1> parm_max_dim;
};

struct strspecvar {
  int n_sub_band = 0;
  int n_times = 0;
  int n_repeat_times = 0;
  int n_rayleigh_coeff = 0;
  Fal<int, 2> index_sub_band;
  Fal<double, 2> wavelength_sub_band;
  Fal<int, 2> time;
  Fal<double, 1> total_solar_flux;
  Fal<double, 2> solar_flux_sub_band;
  Fal<double, 2> rayleigh_coeff;
};

struct strspecphotol {
  Fal<lg, 1> l_thermalise;
  int n_pathway = 0;
  Fal<int, 1> pathway_absorber;
  Fal<int, 1> pathway_products;
  Fal<int, 1> n_t_lookup_photol;
  Fal<int, 1> n_wl_lookup_photol;
  Fal<int, 2> qy_sub;
  Fal<double, 2> t_lookup_photol;
  Fal<double, 2> wl_lookup_photol;
  Fal<double, 3> quantum_yield;
  Fal<double, 1> threshold_wavelength;
};

struct strspecmap {
  Fal<int, 2> n_sub_band_k;
  Fal<int, 3> list_sub_band_k;
  Fal<double, 3> weight_sub_band_k;
  Fal<int, 2> n_k_sub_band;
  Fal<int, 3> list_k_sub_band;
  Fal<double, 3> weight_k_sub_band;
  Fal<double, 4> weight_k_major;
};

struct strspecdata {
  strspecdim dim;
  strspecbasic basic;
  strspecsolar solar;
  strspecrayleigh rayleigh;
  strspecgas gas;
  strspecplanck planck;
  strspeccont cont;
  strspeccontgen contgen;
  strspecdrop drop;
  strspecaerosol aerosol;
  strspecice ice;
  strspecvar var;
  strspecphotol photol;
  strspecmap map;
};

void allocate_spectrum(strspecdata& sp);

}  // namespace lfric::physics
