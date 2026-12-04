// socrates_set_atm (SOCRATES), translated from the preprocessed Fortran by f2c_soc.py
#include "physics/socrates/socrates_set_atm.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/socrates/fio.hpp"
#include "physics/socrates/modules/gas_list_pcf.hpp"
#include "physics/socrates/def_atm.hpp"
#include "physics/socrates/def_control.hpp"
#include "physics/socrates/def_dimen.hpp"
#include "physics/socrates/def_spectrum.hpp"

namespace lfric::physics {

// set_atm (socrates_set_atm.f90 lines 26-647)
void set_atm(stratm& atm, strctrl& control, strdim& dimen, strspecdata& spectrum, int n_profile, int n_layer, Fa<int, 1> profile_list_a, int* n_layer_stride_p, int* n_level_stride_p, Fa<double, 2> p_layer_a, Fa<double, 2> t_layer_a, Fa<double, 2> mass_a, Fa<double, 2> density_a, Fa<double, 2> p_level_a, Fa<double, 2> t_level_a, Fa<double, 2> r_layer_a, Fa<double, 2> r_level_a, Fa<double, 1> p_layer_1d_a, Fa<double, 1> t_layer_1d_a, Fa<double, 1> mass_1d_a, Fa<double, 1> density_1d_a, Fa<double, 1> p_level_1d_a, Fa<double, 1> t_level_1d_a, Fa<double, 1> r_layer_1d_a, Fa<double, 1> r_level_1d_a, Fa<double, 2> h2o_a, Fa<double, 2> co2_a, Fa<double, 2> o3_a, Fa<double, 2> n2o_a, Fa<double, 2> co_a, Fa<double, 2> ch4_a, Fa<double, 2> o2_a, Fa<double, 2> no_a, Fa<double, 2> so2_a, Fa<double, 2> no2_a, Fa<double, 2> nh3_a, Fa<double, 2> hno3_a, Fa<double, 2> n2_a, Fa<double, 2> cfc11_a, Fa<double, 2> cfc12_a, Fa<double, 2> cfc113_a, Fa<double, 2> hcfc22_a, Fa<double, 2> hfc125_a, Fa<double, 2> hfc134a_a, Fa<double, 2> cfc114_a, Fa<double, 2> tio_a, Fa<double, 2> vo_a, Fa<double, 2> h2_a, Fa<double, 2> he_a, Fa<double, 2> ocs_a, Fa<double, 2> na_a, Fa<double, 2> k_a, Fa<double, 2> feh_a, Fa<double, 2> crh_a, Fa<double, 2> li_a, Fa<double, 2> rb_a, Fa<double, 2> cs_a, Fa<double, 2> ph3_a, Fa<double, 2> c2h2_a, Fa<double, 2> hcn_a, Fa<double, 2> h2s_a, Fa<double, 2> ar_a, Fa<double, 2> o_a, Fa<double, 2> n_a, Fa<double, 2> no3_a, Fa<double, 2> n2o5_a, Fa<double, 2> hono_a, Fa<double, 2> ho2no2_a, Fa<double, 2> h2o2_a, Fa<double, 2> c2h6_a, Fa<double, 2> ch3_a, Fa<double, 2> h2co_a, Fa<double, 2> ho2_a, Fa<double, 2> hdo_a, Fa<double, 2> hcl_a, Fa<double, 2> hf_a, Fa<double, 2> cosso_a, Fa<double, 2> tosso_a, Fa<double, 2> yosos_a, Fa<double, 2> ch3cho_a, Fa<double, 2> ch3ooh_a, Fa<double, 2> ch3coch3_a, Fa<double, 2> ch3cocho_a, Fa<double, 2> chocho_a, Fa<double, 2> c2h5cho_a, Fa<double, 2> hoch2cho_a, Fa<double, 2> c2h5coch3_a, Fa<double, 2> mvk_a, Fa<double, 2> macr_a, Fa<double, 2> pan_a, Fa<double, 2> ch3ono2_a, Fa<double, 1> h2o_1d_a, Fa<double, 1> co2_1d_a, Fa<double, 1> o3_1d_a, Fa<double, 1> n2o_1d_a, Fa<double, 1> co_1d_a, Fa<double, 1> ch4_1d_a, Fa<double, 1> o2_1d_a, Fa<double, 1> no_1d_a, Fa<double, 1> so2_1d_a, Fa<double, 1> no2_1d_a, Fa<double, 1> nh3_1d_a, Fa<double, 1> hno3_1d_a, Fa<double, 1> n2_1d_a, Fa<double, 1> cfc11_1d_a, Fa<double, 1> cfc12_1d_a, Fa<double, 1> cfc113_1d_a, Fa<double, 1> hcfc22_1d_a, Fa<double, 1> hfc125_1d_a, Fa<double, 1> hfc134a_1d_a, Fa<double, 1> cfc114_1d_a, Fa<double, 1> tio_1d_a, Fa<double, 1> vo_1d_a, Fa<double, 1> h2_1d_a, Fa<double, 1> he_1d_a, Fa<double, 1> ocs_1d_a, Fa<double, 1> na_1d_a, Fa<double, 1> k_1d_a, Fa<double, 1> feh_1d_a, Fa<double, 1> crh_1d_a, Fa<double, 1> li_1d_a, Fa<double, 1> rb_1d_a, Fa<double, 1> cs_1d_a, Fa<double, 1> ph3_1d_a, Fa<double, 1> c2h2_1d_a, Fa<double, 1> hcn_1d_a, Fa<double, 1> h2s_1d_a, Fa<double, 1> ar_1d_a, Fa<double, 1> o_1d_a, Fa<double, 1> n_1d_a, Fa<double, 1> no3_1d_a, Fa<double, 1> n2o5_1d_a, Fa<double, 1> hono_1d_a, Fa<double, 1> ho2no2_1d_a, Fa<double, 1> h2o2_1d_a, Fa<double, 1> c2h6_1d_a, Fa<double, 1> ch3_1d_a, Fa<double, 1> h2co_1d_a, Fa<double, 1> ho2_1d_a, Fa<double, 1> hdo_1d_a, Fa<double, 1> hcl_1d_a, Fa<double, 1> hf_1d_a, Fa<double, 1> cosso_1d_a, Fa<double, 1> tosso_1d_a, Fa<double, 1> yosos_1d_a, Fa<double, 1> ch3cho_1d_a, Fa<double, 1> ch3ooh_1d_a, Fa<double, 1> ch3coch3_1d_a, Fa<double, 1> ch3cocho_1d_a, Fa<double, 1> chocho_1d_a, Fa<double, 1> c2h5cho_1d_a, Fa<double, 1> hoch2cho_1d_a, Fa<double, 1> c2h5coch3_1d_a, Fa<double, 1> mvk_1d_a, Fa<double, 1> macr_1d_a, Fa<double, 1> pan_1d_a, Fa<double, 1> ch3ono2_1d_a, double* h2o_mix_ratio_p, double* co2_mix_ratio_p, double* o3_mix_ratio_p, double* n2o_mix_ratio_p, double* co_mix_ratio_p, double* ch4_mix_ratio_p, double* o2_mix_ratio_p, double* no_mix_ratio_p, double* so2_mix_ratio_p, double* no2_mix_ratio_p, double* nh3_mix_ratio_p, double* hno3_mix_ratio_p, double* n2_mix_ratio_p, double* cfc11_mix_ratio_p, double* cfc12_mix_ratio_p, double* cfc113_mix_ratio_p, double* hcfc22_mix_ratio_p, double* hfc125_mix_ratio_p, double* hfc134a_mix_ratio_p, double* cfc114_mix_ratio_p, double* tio_mix_ratio_p, double* vo_mix_ratio_p, double* h2_mix_ratio_p, double* he_mix_ratio_p, double* ocs_mix_ratio_p, double* na_mix_ratio_p, double* k_mix_ratio_p, double* feh_mix_ratio_p, double* crh_mix_ratio_p, double* li_mix_ratio_p, double* rb_mix_ratio_p, double* cs_mix_ratio_p, double* ph3_mix_ratio_p, double* c2h2_mix_ratio_p, double* hcn_mix_ratio_p, double* h2s_mix_ratio_p, double* ar_mix_ratio_p, double* o_mix_ratio_p, double* n_mix_ratio_p, double* no3_mix_ratio_p, double* n2o5_mix_ratio_p, double* hono_mix_ratio_p, double* ho2no2_mix_ratio_p, double* h2o2_mix_ratio_p, double* c2h6_mix_ratio_p, double* ch3_mix_ratio_p, double* h2co_mix_ratio_p, double* ho2_mix_ratio_p, double* hdo_mix_ratio_p, double* hcl_mix_ratio_p, double* hf_mix_ratio_p, double* cosso_mix_ratio_p, double* tosso_mix_ratio_p, double* yosos_mix_ratio_p, double* ch3cho_mix_ratio_p, double* ch3ooh_mix_ratio_p, double* ch3coch3_mix_ratio_p, double* ch3cocho_mix_ratio_p, double* chocho_mix_ratio_p, double* c2h5cho_mix_ratio_p, double* hoch2cho_mix_ratio_p, double* c2h5coch3_mix_ratio_p, double* mvk_mix_ratio_p, double* macr_mix_ratio_p, double* pan_mix_ratio_p, double* ch3ono2_mix_ratio_p, lg* l_h2o_well_mixed_p, lg* l_co2_well_mixed_p, lg* l_o3_well_mixed_p, lg* l_n2o_well_mixed_p, lg* l_co_well_mixed_p, lg* l_ch4_well_mixed_p, lg* l_o2_well_mixed_p, lg* l_no_well_mixed_p, lg* l_so2_well_mixed_p, lg* l_no2_well_mixed_p, lg* l_nh3_well_mixed_p, lg* l_hno3_well_mixed_p, lg* l_n2_well_mixed_p, lg* l_cfc11_well_mixed_p, lg* l_cfc12_well_mixed_p, lg* l_cfc113_well_mixed_p, lg* l_hcfc22_well_mixed_p, lg* l_hfc125_well_mixed_p, lg* l_hfc134a_well_mixed_p, lg* l_cfc114_well_mixed_p, lg* l_tio_well_mixed_p, lg* l_vo_well_mixed_p, lg* l_h2_well_mixed_p, lg* l_he_well_mixed_p, lg* l_ocs_well_mixed_p, lg* l_na_well_mixed_p, lg* l_k_well_mixed_p, lg* l_feh_well_mixed_p, lg* l_crh_well_mixed_p, lg* l_li_well_mixed_p, lg* l_rb_well_mixed_p, lg* l_cs_well_mixed_p, lg* l_ph3_well_mixed_p, lg* l_c2h2_well_mixed_p, lg* l_hcn_well_mixed_p, lg* l_h2s_well_mixed_p, lg* l_ar_well_mixed_p, lg* l_o_well_mixed_p, lg* l_n_well_mixed_p, lg* l_no3_well_mixed_p, lg* l_n2o5_well_mixed_p, lg* l_hono_well_mixed_p, lg* l_ho2no2_well_mixed_p, lg* l_h2o2_well_mixed_p, lg* l_c2h6_well_mixed_p, lg* l_ch3_well_mixed_p, lg* l_h2co_well_mixed_p, lg* l_ho2_well_mixed_p, lg* l_hdo_well_mixed_p, lg* l_hcl_well_mixed_p, lg* l_hf_well_mixed_p, lg* l_cosso_well_mixed_p, lg* l_tosso_well_mixed_p, lg* l_yosos_well_mixed_p, lg* l_ch3cho_well_mixed_p, lg* l_ch3ooh_well_mixed_p, lg* l_ch3coch3_well_mixed_p, lg* l_ch3cocho_well_mixed_p, lg* l_chocho_well_mixed_p, lg* l_c2h5cho_well_mixed_p, lg* l_hoch2cho_well_mixed_p, lg* l_c2h5coch3_well_mixed_p, lg* l_mvk_well_mixed_p, lg* l_macr_well_mixed_p, lg* l_pan_well_mixed_p, lg* l_ch3ono2_well_mixed_p, lg* l_invert_p, lg* l_profile_last_p, lg* l_debug_p, int* i_profile_debug_p) {
  using gas_list_pcf::ip_h2o;
  using gas_list_pcf::ip_co2;
  using gas_list_pcf::ip_o3;
  using gas_list_pcf::ip_n2o;
  using gas_list_pcf::ip_co;
  using gas_list_pcf::ip_ch4;
  using gas_list_pcf::ip_o2;
  using gas_list_pcf::ip_no;
  using gas_list_pcf::ip_so2;
  using gas_list_pcf::ip_no2;
  using gas_list_pcf::ip_nh3;
  using gas_list_pcf::ip_hno3;
  using gas_list_pcf::ip_n2;
  using gas_list_pcf::ip_cfc11;
  using gas_list_pcf::ip_cfc12;
  using gas_list_pcf::ip_cfc113;
  using gas_list_pcf::ip_hcfc22;
  using gas_list_pcf::ip_hfc125;
  using gas_list_pcf::ip_hfc134a;
  using gas_list_pcf::ip_cfc114;
  using gas_list_pcf::ip_tio;
  using gas_list_pcf::ip_vo;
  using gas_list_pcf::ip_h2;
  using gas_list_pcf::ip_he;
  using gas_list_pcf::ip_ocs;
  using gas_list_pcf::ip_na;
  using gas_list_pcf::ip_k;
  using gas_list_pcf::ip_feh;
  using gas_list_pcf::ip_crh;
  using gas_list_pcf::ip_li;
  using gas_list_pcf::ip_rb;
  using gas_list_pcf::ip_cs;
  using gas_list_pcf::ip_ph3;
  using gas_list_pcf::ip_c2h2;
  using gas_list_pcf::ip_hcn;
  using gas_list_pcf::ip_h2s;
  using gas_list_pcf::ip_ar;
  using gas_list_pcf::ip_o;
  using gas_list_pcf::ip_n;
  using gas_list_pcf::ip_no3;
  using gas_list_pcf::ip_n2o5;
  using gas_list_pcf::ip_hono;
  using gas_list_pcf::ip_ho2no2;
  using gas_list_pcf::ip_h2o2;
  using gas_list_pcf::ip_c2h6;
  using gas_list_pcf::ip_ch3;
  using gas_list_pcf::ip_h2co;
  using gas_list_pcf::ip_ho2;
  using gas_list_pcf::ip_hdo;
  using gas_list_pcf::ip_hcl;
  using gas_list_pcf::ip_hf;
  using gas_list_pcf::ip_cosso;
  using gas_list_pcf::ip_tosso;
  using gas_list_pcf::ip_yosos;
  using gas_list_pcf::ip_ch3cho;
  using gas_list_pcf::ip_ch3ooh;
  using gas_list_pcf::ip_ch3coch3;
  using gas_list_pcf::ip_ch3cocho;
  using gas_list_pcf::ip_chocho;
  using gas_list_pcf::ip_c2h5cho;
  using gas_list_pcf::ip_hoch2cho;
  using gas_list_pcf::ip_c2h5coch3;
  using gas_list_pcf::ip_mvk;
  using gas_list_pcf::ip_macr;
  using gas_list_pcf::ip_pan;
  using gas_list_pcf::ip_ch3ono2;
  Fa<int, 1> profile_list = profile_list_a.rebase(1);
  Fa<double, 2> p_layer = p_layer_a.rebase(1, 1);
  Fa<double, 2> t_layer = t_layer_a.rebase(1, 1);
  Fa<double, 2> mass = mass_a.rebase(1, 1);
  Fa<double, 2> density = density_a.rebase(1, 1);
  Fa<double, 2> p_level = p_level_a.rebase(1, 1);
  Fa<double, 2> t_level = t_level_a.rebase(1, 1);
  Fa<double, 2> r_layer = r_layer_a.rebase(1, 1);
  Fa<double, 2> r_level = r_level_a.rebase(1, 1);
  Fa<double, 1> p_layer_1d = p_layer_1d_a.rebase(1);
  Fa<double, 1> t_layer_1d = t_layer_1d_a.rebase(1);
  Fa<double, 1> mass_1d = mass_1d_a.rebase(1);
  Fa<double, 1> density_1d = density_1d_a.rebase(1);
  Fa<double, 1> p_level_1d = p_level_1d_a.rebase(1);
  Fa<double, 1> t_level_1d = t_level_1d_a.rebase(1);
  Fa<double, 1> r_layer_1d = r_layer_1d_a.rebase(1);
  Fa<double, 1> r_level_1d = r_level_1d_a.rebase(1);
  Fa<double, 2> h2o = h2o_a.rebase(1, 1);
  Fa<double, 2> co2 = co2_a.rebase(1, 1);
  Fa<double, 2> o3 = o3_a.rebase(1, 1);
  Fa<double, 2> n2o = n2o_a.rebase(1, 1);
  Fa<double, 2> co = co_a.rebase(1, 1);
  Fa<double, 2> ch4 = ch4_a.rebase(1, 1);
  Fa<double, 2> o2 = o2_a.rebase(1, 1);
  Fa<double, 2> no = no_a.rebase(1, 1);
  Fa<double, 2> so2 = so2_a.rebase(1, 1);
  Fa<double, 2> no2 = no2_a.rebase(1, 1);
  Fa<double, 2> nh3 = nh3_a.rebase(1, 1);
  Fa<double, 2> hno3 = hno3_a.rebase(1, 1);
  Fa<double, 2> n2 = n2_a.rebase(1, 1);
  Fa<double, 2> cfc11 = cfc11_a.rebase(1, 1);
  Fa<double, 2> cfc12 = cfc12_a.rebase(1, 1);
  Fa<double, 2> cfc113 = cfc113_a.rebase(1, 1);
  Fa<double, 2> hcfc22 = hcfc22_a.rebase(1, 1);
  Fa<double, 2> hfc125 = hfc125_a.rebase(1, 1);
  Fa<double, 2> hfc134a = hfc134a_a.rebase(1, 1);
  Fa<double, 2> cfc114 = cfc114_a.rebase(1, 1);
  Fa<double, 2> tio = tio_a.rebase(1, 1);
  Fa<double, 2> vo = vo_a.rebase(1, 1);
  Fa<double, 2> h2 = h2_a.rebase(1, 1);
  Fa<double, 2> he = he_a.rebase(1, 1);
  Fa<double, 2> ocs = ocs_a.rebase(1, 1);
  Fa<double, 2> na = na_a.rebase(1, 1);
  Fa<double, 2> k = k_a.rebase(1, 1);
  Fa<double, 2> feh = feh_a.rebase(1, 1);
  Fa<double, 2> crh = crh_a.rebase(1, 1);
  Fa<double, 2> li = li_a.rebase(1, 1);
  Fa<double, 2> rb = rb_a.rebase(1, 1);
  Fa<double, 2> cs = cs_a.rebase(1, 1);
  Fa<double, 2> ph3 = ph3_a.rebase(1, 1);
  Fa<double, 2> c2h2 = c2h2_a.rebase(1, 1);
  Fa<double, 2> hcn = hcn_a.rebase(1, 1);
  Fa<double, 2> h2s = h2s_a.rebase(1, 1);
  Fa<double, 2> ar = ar_a.rebase(1, 1);
  Fa<double, 2> o = o_a.rebase(1, 1);
  Fa<double, 2> n = n_a.rebase(1, 1);
  Fa<double, 2> no3 = no3_a.rebase(1, 1);
  Fa<double, 2> n2o5 = n2o5_a.rebase(1, 1);
  Fa<double, 2> hono = hono_a.rebase(1, 1);
  Fa<double, 2> ho2no2 = ho2no2_a.rebase(1, 1);
  Fa<double, 2> h2o2 = h2o2_a.rebase(1, 1);
  Fa<double, 2> c2h6 = c2h6_a.rebase(1, 1);
  Fa<double, 2> ch3 = ch3_a.rebase(1, 1);
  Fa<double, 2> h2co = h2co_a.rebase(1, 1);
  Fa<double, 2> ho2 = ho2_a.rebase(1, 1);
  Fa<double, 2> hdo = hdo_a.rebase(1, 1);
  Fa<double, 2> hcl = hcl_a.rebase(1, 1);
  Fa<double, 2> hf = hf_a.rebase(1, 1);
  Fa<double, 2> cosso = cosso_a.rebase(1, 1);
  Fa<double, 2> tosso = tosso_a.rebase(1, 1);
  Fa<double, 2> yosos = yosos_a.rebase(1, 1);
  Fa<double, 2> ch3cho = ch3cho_a.rebase(1, 1);
  Fa<double, 2> ch3ooh = ch3ooh_a.rebase(1, 1);
  Fa<double, 2> ch3coch3 = ch3coch3_a.rebase(1, 1);
  Fa<double, 2> ch3cocho = ch3cocho_a.rebase(1, 1);
  Fa<double, 2> chocho = chocho_a.rebase(1, 1);
  Fa<double, 2> c2h5cho = c2h5cho_a.rebase(1, 1);
  Fa<double, 2> hoch2cho = hoch2cho_a.rebase(1, 1);
  Fa<double, 2> c2h5coch3 = c2h5coch3_a.rebase(1, 1);
  Fa<double, 2> mvk = mvk_a.rebase(1, 1);
  Fa<double, 2> macr = macr_a.rebase(1, 1);
  Fa<double, 2> pan = pan_a.rebase(1, 1);
  Fa<double, 2> ch3ono2 = ch3ono2_a.rebase(1, 1);
  Fa<double, 1> h2o_1d = h2o_1d_a.rebase(1);
  Fa<double, 1> co2_1d = co2_1d_a.rebase(1);
  Fa<double, 1> o3_1d = o3_1d_a.rebase(1);
  Fa<double, 1> n2o_1d = n2o_1d_a.rebase(1);
  Fa<double, 1> co_1d = co_1d_a.rebase(1);
  Fa<double, 1> ch4_1d = ch4_1d_a.rebase(1);
  Fa<double, 1> o2_1d = o2_1d_a.rebase(1);
  Fa<double, 1> no_1d = no_1d_a.rebase(1);
  Fa<double, 1> so2_1d = so2_1d_a.rebase(1);
  Fa<double, 1> no2_1d = no2_1d_a.rebase(1);
  Fa<double, 1> nh3_1d = nh3_1d_a.rebase(1);
  Fa<double, 1> hno3_1d = hno3_1d_a.rebase(1);
  Fa<double, 1> n2_1d = n2_1d_a.rebase(1);
  Fa<double, 1> cfc11_1d = cfc11_1d_a.rebase(1);
  Fa<double, 1> cfc12_1d = cfc12_1d_a.rebase(1);
  Fa<double, 1> cfc113_1d = cfc113_1d_a.rebase(1);
  Fa<double, 1> hcfc22_1d = hcfc22_1d_a.rebase(1);
  Fa<double, 1> hfc125_1d = hfc125_1d_a.rebase(1);
  Fa<double, 1> hfc134a_1d = hfc134a_1d_a.rebase(1);
  Fa<double, 1> cfc114_1d = cfc114_1d_a.rebase(1);
  Fa<double, 1> tio_1d = tio_1d_a.rebase(1);
  Fa<double, 1> vo_1d = vo_1d_a.rebase(1);
  Fa<double, 1> h2_1d = h2_1d_a.rebase(1);
  Fa<double, 1> he_1d = he_1d_a.rebase(1);
  Fa<double, 1> ocs_1d = ocs_1d_a.rebase(1);
  Fa<double, 1> na_1d = na_1d_a.rebase(1);
  Fa<double, 1> k_1d = k_1d_a.rebase(1);
  Fa<double, 1> feh_1d = feh_1d_a.rebase(1);
  Fa<double, 1> crh_1d = crh_1d_a.rebase(1);
  Fa<double, 1> li_1d = li_1d_a.rebase(1);
  Fa<double, 1> rb_1d = rb_1d_a.rebase(1);
  Fa<double, 1> cs_1d = cs_1d_a.rebase(1);
  Fa<double, 1> ph3_1d = ph3_1d_a.rebase(1);
  Fa<double, 1> c2h2_1d = c2h2_1d_a.rebase(1);
  Fa<double, 1> hcn_1d = hcn_1d_a.rebase(1);
  Fa<double, 1> h2s_1d = h2s_1d_a.rebase(1);
  Fa<double, 1> ar_1d = ar_1d_a.rebase(1);
  Fa<double, 1> o_1d = o_1d_a.rebase(1);
  Fa<double, 1> n_1d = n_1d_a.rebase(1);
  Fa<double, 1> no3_1d = no3_1d_a.rebase(1);
  Fa<double, 1> n2o5_1d = n2o5_1d_a.rebase(1);
  Fa<double, 1> hono_1d = hono_1d_a.rebase(1);
  Fa<double, 1> ho2no2_1d = ho2no2_1d_a.rebase(1);
  Fa<double, 1> h2o2_1d = h2o2_1d_a.rebase(1);
  Fa<double, 1> c2h6_1d = c2h6_1d_a.rebase(1);
  Fa<double, 1> ch3_1d = ch3_1d_a.rebase(1);
  Fa<double, 1> h2co_1d = h2co_1d_a.rebase(1);
  Fa<double, 1> ho2_1d = ho2_1d_a.rebase(1);
  Fa<double, 1> hdo_1d = hdo_1d_a.rebase(1);
  Fa<double, 1> hcl_1d = hcl_1d_a.rebase(1);
  Fa<double, 1> hf_1d = hf_1d_a.rebase(1);
  Fa<double, 1> cosso_1d = cosso_1d_a.rebase(1);
  Fa<double, 1> tosso_1d = tosso_1d_a.rebase(1);
  Fa<double, 1> yosos_1d = yosos_1d_a.rebase(1);
  Fa<double, 1> ch3cho_1d = ch3cho_1d_a.rebase(1);
  Fa<double, 1> ch3ooh_1d = ch3ooh_1d_a.rebase(1);
  Fa<double, 1> ch3coch3_1d = ch3coch3_1d_a.rebase(1);
  Fa<double, 1> ch3cocho_1d = ch3cocho_1d_a.rebase(1);
  Fa<double, 1> chocho_1d = chocho_1d_a.rebase(1);
  Fa<double, 1> c2h5cho_1d = c2h5cho_1d_a.rebase(1);
  Fa<double, 1> hoch2cho_1d = hoch2cho_1d_a.rebase(1);
  Fa<double, 1> c2h5coch3_1d = c2h5coch3_1d_a.rebase(1);
  Fa<double, 1> mvk_1d = mvk_1d_a.rebase(1);
  Fa<double, 1> macr_1d = macr_1d_a.rebase(1);
  Fa<double, 1> pan_1d = pan_1d_a.rebase(1);
  Fa<double, 1> ch3ono2_1d = ch3ono2_1d_a.rebase(1);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int ii = uninit_value<int>();
  [[maybe_unused]] int l = uninit_value<int>();
  [[maybe_unused]] int ll = uninit_value<int>();
  [[maybe_unused]] int i_gas = uninit_value<int>();
  [[maybe_unused]] Fal<int, 1> list; list.allocate(1, n_profile);
  [[maybe_unused]] int layer_offset = uninit_value<int>();
  [[maybe_unused]] int level_offset = uninit_value<int>();
  [[maybe_unused]] int stride_layer = uninit_value<int>();
  [[maybe_unused]] int stride_level = uninit_value<int>();
  [[maybe_unused]] lg l_last = 1;  // uninitialised logicals are .true. in the reference build
  auto set_layer_field = [&](Fa<double, 2> out_field_a, Fa<double, 2> full_field_a, Fa<double, 1> oned_field_a) -> void {
    Fa<double, 2> out_field = out_field_a.rebase(1, 1);
    Fa<double, 2> full_field = full_field_a.rebase(1, 1);
    Fa<double, 1> oned_field = oned_field_a.rebase(1);
    if ((full_field.p != nullptr)) {
      throw std::runtime_error("set_layer_field: lines 461-475 not ported (not run in the reference cases)");
    } else if ((oned_field.p != nullptr)) {
      if (l_last) {
        { const int _e1 = n_layer;
        for (i = 1; i <= _e1; ++i) {
          ii = std::abs((layer_offset - i));
          { const int _e2 = n_profile;
          for (l = 1; l <= _e2; ++l) {
            ll = ((stride_layer * ((list(l) - 1))) + ii);
            out_field(l, i) = static_cast<double>(oned_field(ll));
          } }
        } }
      } else {
        throw std::runtime_error("set_layer_field: lines 486-492 not ported (not run in the reference cases)");
      }
    }
  };
  auto set_level_field = [&](Fa<double, 2> out_field_a, Fa<double, 2> full_field_a, Fa<double, 1> oned_field_a) -> void {
    Fa<double, 2> out_field = out_field_a.rebase(1, 0);
    Fa<double, 2> full_field = full_field_a.rebase(1, 1);
    Fa<double, 1> oned_field = oned_field_a.rebase(1);
    if ((full_field.p != nullptr)) {
      throw std::runtime_error("set_level_field: lines 509-523 not ported (not run in the reference cases)");
    } else if ((oned_field.p != nullptr)) {
      if (l_last) {
        { const int _e3 = n_layer;
        for (i = 0; i <= _e3; ++i) {
          ii = (std::abs((level_offset - i)) + 1);
          { const int _e4 = n_profile;
          for (l = 1; l <= _e4; ++l) {
            ll = ((stride_level * ((list(l) - 1))) + ii);
            out_field(l, i) = static_cast<double>(oned_field(ll));
          } }
        } }
      } else {
        throw std::runtime_error("set_level_field: lines 534-540 not ported (not run in the reference cases)");
      }
    }
  };
  auto set_photol_only = [&]() -> void {
    { const int _e5 = spectrum.photol.n_pathway;
    for (i = 1; i <= _e5; ++i) {
      if ((spectrum.photol.pathway_absorber(i) == i_gas)) {
        throw std::runtime_error("set_photol_only: lines 642-642 not ported (not run in the reference cases)");
      }
    } }
  };
  auto set_gas_mix_ratio = [&](Fa<double, 2> full_field_a, Fa<double, 1> oned_field_a, double* mix_ratio_p, lg* l_well_mixed_p) -> void {
    Fa<double, 2> full_field = full_field_a.rebase(1, 1);
    Fa<double, 1> oned_field = oned_field_a.rebase(1);
    constexpr int ip_zero = 0;
    constexpr int ip_full_field = 1;
    constexpr int ip_oned_field = 2;
    constexpr int ip_well_mixed = 3;
    [[maybe_unused]] int i_select = uninit_value<int>();
    if ((full_field.p != nullptr)) {
      i_select = ip_full_field;
    } else if ((oned_field.p != nullptr)) {
      i_select = ip_oned_field;
    } else if ((mix_ratio_p != nullptr)) {
      i_select = ip_well_mixed;
    } else {
      i_select = ip_zero;
    }
    if (((mix_ratio_p != nullptr) && (l_well_mixed_p != nullptr))) {
      if ((*l_well_mixed_p)) {
        i_select = ip_well_mixed;
      }
    }
    { const auto _c6 = i_select;
    if (_c6 == ip_full_field) {
      throw std::runtime_error("set_gas_mix_ratio: lines 581-597 not ported (not run in the reference cases)");
    }
    else if (_c6 == ip_oned_field) {
      if (l_last) {
        { const int _e7 = n_layer;
        for (i = 1; i <= _e7; ++i) {
          ii = std::abs((layer_offset - i));
          { const int _e8 = n_profile;
          for (l = 1; l <= _e8; ++l) {
            ll = ((stride_layer * ((list(l) - 1))) + ii);
            atm.gas_mix_ratio(l, i, i_gas) = fmax2(static_cast<double>(oned_field(ll)), 0.0);
          } }
        } }
      } else {
        throw std::runtime_error("set_gas_mix_ratio: lines 609-616 not ported (not run in the reference cases)");
      }
    }
    else if (_c6 == ip_well_mixed) {
      { const int _e9 = n_layer;
      for (i = 1; i <= _e9; ++i) {
        { const int _e10 = n_profile;
        for (l = 1; l <= _e10; ++l) {
          atm.gas_mix_ratio(l, i, i_gas) = static_cast<double>((*mix_ratio_p));
        } }
      } }
      if (((*mix_ratio_p) < std::numeric_limits<double>::epsilon())) set_photol_only();
    }
    else if (_c6 == ip_zero) {
      { const int _e11 = n_layer;
      for (i = 1; i <= _e11; ++i) {
        { const int _e12 = n_profile;
        for (l = 1; l <= _e12; ++l) {
          atm.gas_mix_ratio(l, i, i_gas) = 0.0;
        } }
      } }
      set_photol_only();
    }
    }
  };
  allocate_atm(atm, dimen, spectrum);
  atm.n_profile = n_profile;
  atm.n_layer = n_layer;
  if ((profile_list.p != nullptr)) {
    {
      const auto _l21 = fview(list);
      const auto _v20 = fview(profile_list.sec<1>(RG(1, n_profile, 1)));
      for (int _i13 = 1; _i13 <= _l21.ext[0]; ++_i13)
        _l21.at(_i13) = _v20.at(_i13);
    }
  } else {
    throw std::runtime_error("set_atm: lines 224-226 not ported (not run in the reference cases)");
  }
  layer_offset = 0;
  level_offset = 0;
  if ((l_invert_p != nullptr)) {
    if ((*l_invert_p)) {
      layer_offset = (n_layer + 1);
      level_offset = n_layer;
    }
  }
  if ((l_profile_last_p != nullptr)) {
    l_last = (*l_profile_last_p);
  } else {
    throw std::runtime_error("set_atm: lines 242-242 not ported (not run in the reference cases)");
  }
  if ((n_layer_stride_p != nullptr)) {
    stride_layer = (*n_layer_stride_p);
  } else {
    throw std::runtime_error("set_atm: lines 249-249 not ported (not run in the reference cases)");
  }
  if ((n_level_stride_p != nullptr)) {
    throw std::runtime_error("set_atm: lines 252-252 not ported (not run in the reference cases)");
  } else {
    stride_level = (n_layer + 1);
  }
  set_layer_field(atm.p, p_layer, p_layer_1d);
  set_layer_field(atm.t, t_layer, t_layer_1d);
  set_layer_field(atm.mass, mass, mass_1d);
  set_layer_field(atm.density, density, density_1d);
  set_layer_field(atm.r_layer, r_layer, r_layer_1d);
  set_level_field(atm.p_level, p_level, p_level_1d);
  set_level_field(atm.t_level, t_level, t_level_1d);
  set_level_field(atm.r_level, r_level, r_level_1d);
  { const int _e22 = spectrum.gas.n_absorb;
  for (i_gas = 1; i_gas <= _e22; ++i_gas) {
    { const auto _c23 = spectrum.gas.type_absorb(i_gas);
    if (_c23 == ip_h2o) {
      set_gas_mix_ratio(h2o, h2o_1d, h2o_mix_ratio_p, l_h2o_well_mixed_p);
    }
    else if (_c23 == ip_co2) {
      set_gas_mix_ratio(co2, co2_1d, co2_mix_ratio_p, l_co2_well_mixed_p);
    }
    else if (_c23 == ip_o3) {
      set_gas_mix_ratio(o3, o3_1d, o3_mix_ratio_p, l_o3_well_mixed_p);
    }
    else if (_c23 == ip_n2o) {
      set_gas_mix_ratio(n2o, n2o_1d, n2o_mix_ratio_p, l_n2o_well_mixed_p);
    }
    else if (_c23 == ip_co) {
      throw std::runtime_error("set_atm: lines 280-280 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_ch4) {
      set_gas_mix_ratio(ch4, ch4_1d, ch4_mix_ratio_p, l_ch4_well_mixed_p);
    }
    else if (_c23 == ip_o2) {
      set_gas_mix_ratio(o2, o2_1d, o2_mix_ratio_p, l_o2_well_mixed_p);
    }
    else if (_c23 == ip_no) {
      throw std::runtime_error("set_atm: lines 286-286 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_so2) {
      set_gas_mix_ratio(so2, so2_1d, so2_mix_ratio_p, l_so2_well_mixed_p);
    }
    else if (_c23 == ip_no2) {
      throw std::runtime_error("set_atm: lines 290-290 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_nh3) {
      throw std::runtime_error("set_atm: lines 292-292 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_hno3) {
      throw std::runtime_error("set_atm: lines 294-294 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_n2) {
      throw std::runtime_error("set_atm: lines 296-296 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_cfc11) {
      set_gas_mix_ratio(cfc11, cfc11_1d, cfc11_mix_ratio_p, l_cfc11_well_mixed_p);
    }
    else if (_c23 == ip_cfc12) {
      set_gas_mix_ratio(cfc12, cfc12_1d, cfc12_mix_ratio_p, l_cfc12_well_mixed_p);
    }
    else if (_c23 == ip_cfc113) {
      set_gas_mix_ratio(cfc113, cfc113_1d, cfc113_mix_ratio_p, l_cfc113_well_mixed_p);
    }
    else if (_c23 == ip_hcfc22) {
      set_gas_mix_ratio(hcfc22, hcfc22_1d, hcfc22_mix_ratio_p, l_hcfc22_well_mixed_p);
    }
    else if (_c23 == ip_hfc125) {
      throw std::runtime_error("set_atm: lines 308-309 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_hfc134a) {
      set_gas_mix_ratio(hfc134a, hfc134a_1d, hfc134a_mix_ratio_p, l_hfc134a_well_mixed_p);
    }
    else if (_c23 == ip_cfc114) {
      throw std::runtime_error("set_atm: lines 314-315 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_tio) {
      throw std::runtime_error("set_atm: lines 317-317 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_vo) {
      throw std::runtime_error("set_atm: lines 319-319 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_h2) {
      throw std::runtime_error("set_atm: lines 321-321 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_he) {
      throw std::runtime_error("set_atm: lines 323-323 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_ocs) {
      set_gas_mix_ratio(ocs, ocs_1d, ocs_mix_ratio_p, l_ocs_well_mixed_p);
    }
    else if (_c23 == ip_na) {
      throw std::runtime_error("set_atm: lines 327-327 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_k) {
      throw std::runtime_error("set_atm: lines 329-329 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_feh) {
      throw std::runtime_error("set_atm: lines 331-331 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_crh) {
      throw std::runtime_error("set_atm: lines 333-333 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_li) {
      throw std::runtime_error("set_atm: lines 335-335 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_rb) {
      throw std::runtime_error("set_atm: lines 337-337 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_cs) {
      throw std::runtime_error("set_atm: lines 339-339 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_ph3) {
      throw std::runtime_error("set_atm: lines 341-341 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_c2h2) {
      throw std::runtime_error("set_atm: lines 343-343 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_hcn) {
      throw std::runtime_error("set_atm: lines 345-345 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_h2s) {
      throw std::runtime_error("set_atm: lines 347-347 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_ar) {
      throw std::runtime_error("set_atm: lines 349-349 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_o) {
      throw std::runtime_error("set_atm: lines 351-351 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_n) {
      throw std::runtime_error("set_atm: lines 353-353 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_no3) {
      throw std::runtime_error("set_atm: lines 355-355 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_n2o5) {
      throw std::runtime_error("set_atm: lines 357-357 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_hono) {
      throw std::runtime_error("set_atm: lines 359-359 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_ho2no2) {
      throw std::runtime_error("set_atm: lines 361-362 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_h2o2) {
      throw std::runtime_error("set_atm: lines 364-364 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_c2h6) {
      throw std::runtime_error("set_atm: lines 366-366 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_ch3) {
      throw std::runtime_error("set_atm: lines 368-368 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_h2co) {
      throw std::runtime_error("set_atm: lines 370-370 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_ho2) {
      throw std::runtime_error("set_atm: lines 372-372 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_hdo) {
      throw std::runtime_error("set_atm: lines 374-374 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_hcl) {
      throw std::runtime_error("set_atm: lines 376-376 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_hf) {
      throw std::runtime_error("set_atm: lines 378-378 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_cosso) {
      throw std::runtime_error("set_atm: lines 380-380 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_tosso) {
      throw std::runtime_error("set_atm: lines 382-382 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_yosos) {
      throw std::runtime_error("set_atm: lines 384-384 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_ch3cho) {
      throw std::runtime_error("set_atm: lines 386-387 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_ch3ooh) {
      throw std::runtime_error("set_atm: lines 389-390 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_ch3coch3) {
      throw std::runtime_error("set_atm: lines 392-393 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_ch3cocho) {
      throw std::runtime_error("set_atm: lines 395-396 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_chocho) {
      throw std::runtime_error("set_atm: lines 398-399 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_c2h5cho) {
      throw std::runtime_error("set_atm: lines 401-402 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_hoch2cho) {
      throw std::runtime_error("set_atm: lines 404-405 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_c2h5coch3) {
      throw std::runtime_error("set_atm: lines 407-408 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_mvk) {
      throw std::runtime_error("set_atm: lines 410-410 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_macr) {
      throw std::runtime_error("set_atm: lines 412-412 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_pan) {
      throw std::runtime_error("set_atm: lines 414-414 not ported (not run in the reference cases)");
    }
    else if (_c23 == ip_ch3ono2) {
      throw std::runtime_error("set_atm: lines 416-417 not ported (not run in the reference cases)");
    }
    else {
      { const int _e24 = n_layer;
      for (i = 1; i <= _e24; ++i) {
        throw std::runtime_error("set_atm: lines 420-422 not ported (not run in the reference cases)");
      } }
      set_photol_only();
    }
    }
  } }
  if ((l_debug_p != nullptr)) {
    throw std::runtime_error("set_atm: lines 429-445 not ported (not run in the reference cases)");
  }
}

}  // namespace lfric::physics
