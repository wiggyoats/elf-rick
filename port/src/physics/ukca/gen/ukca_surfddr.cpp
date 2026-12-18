// ukca_surfddr (UKCA), ported from the preprocessed Fortran by ukca/f2c/f2c.py
#include "physics/ukca/gen/ukca_surfddr.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

#include "physics/comorph/cm_rt.hpp"
#include "physics/ukca/types.hpp"
#include "physics/um/qsat_mod.hpp"
#include "physics/ukca/modules/asad_mod.hpp"
#include "physics/ukca/modules/ukca_environment_fields_mod.hpp"
#include "physics/ukca/modules/ukca_config_specification_mod.hpp"
#include "physics/um/modules/umprintmgr.hpp"
#include "physics/ukca/gen/umprintmgr.hpp"

namespace lfric::physics::uk {

// ukca_surfddr (ukca_surfddr.f90 lines 43-2679)
void ukca_surfddr(int row_length, int rows, int ntype, int npft, double* sinlat_p, double* t0_p, double* p0_p, double* rh_p, double* smr_p, double* u_s_p, double* gsf_p, double* stcon_p, double* t0tile_p, double* lai_ft_p, double* so4_vd_p, double* rc_p, double* o3_stom_frac_p) {
  using asad_mod::ndepd;
  using asad_mod::nldepd;
  using asad_mod::speci;
  using asad_mod::jpdd;
  using ukca_environment_fields_mod::surf_wetness;
  using ukca_config_specification_mod::ukca_config;
  using umprintmgr::printstatus;
  using umprintmgr::prstatus_diag;
  using umprintmgr::ummessage;
  V2<double> sinlat{sinlat_p, 1, (row_length), 1, (rows)};
  V2<double> t0{t0_p, 1, (row_length), 1, (rows)};
  V2<double> p0{p0_p, 1, (row_length), 1, (rows)};
  V2<double> rh{rh_p, 1, (row_length), 1, (rows)};
  V2<double> smr{smr_p, 1, (row_length), 1, (rows)};
  V2<double> u_s{u_s_p, 1, (row_length), 1, (rows)};
  V3<double> gsf{gsf_p, 1, (row_length), 1, (rows), 1, (ntype)};
  V3<double> stcon{stcon_p, 1, (row_length), 1, (rows), 1, (npft)};
  V3<double> t0tile{t0tile_p, 1, (row_length), 1, (rows), 1, (ntype)};
  V3<double> lai_ft{lai_ft_p, 1, (row_length), 1, (rows), 1, (npft)};
  V2<double> so4_vd{so4_vd_p, 1, (row_length), 1, (rows)};
  V4<double> rc{rc_p, 1, (row_length), 1, (rows), 1, (ntype), 1, (jpdd)};
  V2<double> o3_stom_frac{o3_stom_frac_p, 1, (row_length), 1, (rows)};
  const double r_null = 1.0e50;
  const int n_elev_ice = 10;
  const int first_term = 1;
  const int second_term = 2;
  const int third_term = 3;
  const int fourth_term = 4;
  const int r_stom_spec = 5;
  const int r_stom_no2 = 1;
  const int r_stom_o3 = 2;
  const int r_stom_pan = 3;
  const int r_stom_so2 = 4;
  const int r_stom_nh3 = 5;
  const double tol = 1.0e-10;
  const double soil_moist_thresh = 0.3;
  const double rh_thresh = 0.813;
  const double minus1degc = 272.15;
  const double minus5degc = 268.15;
  const double r_wet_so2 = 1.0;
  const double r_dry_so2 = 2000.0;
  const double r_cut_so2_5degc = 500.0;
  const double r_cut_so2_5to_1 = 200.0;
  const double so2con1 = 2.5e4;
  const double so2con2 = 0.58e12;
  const double so2con3 = (-6.93);
  const double so2con4 = (-27.8);
  const double smfrac1 = 0.16;
  const double smfrac2 = 0.30;
  const double smfrac3 = 0.50;
  const double smfrac4 = 0.20;
  const double tar_scaling = 15.0;
  const double glmin = 1.0e-6;
  const int r_tundra_spec = 5;
  const int r_tundra_no2 = 1;
  const int r_tundra_co = 2;
  const int r_tundra_o3 = 3;
  const int r_tundra_pan = 5;
  const double min_tile_frac = 0.0;
  const int zhook_in = 0;
  const int zhook_out = 1;
  const std::string routinename = "UKCA_SURFDDR";
  [[maybe_unused]] int errcode = uninit_value<int>();
  static lg first = true;
  std::string cmessage;
  [[maybe_unused]] static int brd_leaf = uninit_value<int>();
  [[maybe_unused]] static int brd_leaf_dec = uninit_value<int>();
  [[maybe_unused]] static int brd_leaf_eg_trop = uninit_value<int>();
  [[maybe_unused]] static int brd_leaf_eg_temp = uninit_value<int>();
  [[maybe_unused]] static int ndl_leaf = uninit_value<int>();
  [[maybe_unused]] static int ndl_leaf_dec = uninit_value<int>();
  [[maybe_unused]] static int ndl_leaf_eg = uninit_value<int>();
  [[maybe_unused]] static int c3_grass = uninit_value<int>();
  [[maybe_unused]] static int c3_crop = uninit_value<int>();
  [[maybe_unused]] static int c3_pasture = uninit_value<int>();
  [[maybe_unused]] static int c4_grass = uninit_value<int>();
  [[maybe_unused]] static int c4_crop = uninit_value<int>();
  [[maybe_unused]] static int c4_pasture = uninit_value<int>();
  [[maybe_unused]] static int shrub = uninit_value<int>();
  [[maybe_unused]] static int shrub_dec = uninit_value<int>();
  [[maybe_unused]] static int shrub_eg = uninit_value<int>();
  [[maybe_unused]] static int urban = uninit_value<int>();
  [[maybe_unused]] static int lake = uninit_value<int>();
  [[maybe_unused]] static int soil = uninit_value<int>();
  [[maybe_unused]] static int ice = uninit_value<int>();
  [[maybe_unused]] static A1<int> elev_ice(1, n_elev_ice);
  [[maybe_unused]] int i = uninit_value<int>();
  [[maybe_unused]] int k = uninit_value<int>();
  [[maybe_unused]] int j = uninit_value<int>();
  [[maybe_unused]] int n = uninit_value<int>();
  [[maybe_unused]] double sm = uninit_value<double>();
  [[maybe_unused]] double rr = uninit_value<double>();
  [[maybe_unused]] double ts = uninit_value<double>();
  [[maybe_unused]] double f_ch4_uptk = uninit_value<double>();
  [[maybe_unused]] double t_surf1 = uninit_value<double>();
  [[maybe_unused]] double p_surf1 = uninit_value<double>();
  [[maybe_unused]] double ustar = uninit_value<double>();
  [[maybe_unused]] double sst = uninit_value<double>();
  [[maybe_unused]] double rc_ocean = uninit_value<double>();
  static double mml = 1.008e5;
  static double r_wet_o3 = 500.0;
  static double cuticle_o3 = 5000.0;
  static double tundra_s_limit = 0.866;
  [[maybe_unused]] A2<double> r_cut_o3(1, row_length, 1, npft);
  [[maybe_unused]] double r_cut_so2 = uninit_value<double>();
  [[maybe_unused]] A4<double> r_stom(1, row_length, 1, rows, 1, npft, 1, r_stom_spec);
  [[maybe_unused]] static A2<double> rsurf;
  [[maybe_unused]] static A1<double> r_null_tile;
  [[maybe_unused]] static A1<double> rooh;
  [[maybe_unused]] static A1<double> aerosol;
  [[maybe_unused]] static A1<double> tenpointzero;
  [[maybe_unused]] static A1<double> ch4_up_flux;
  [[maybe_unused]] static A1<double> h2dd_c;
  [[maybe_unused]] static A1<double> h2dd_m;
  [[maybe_unused]] static A1<double> h2dd_q;
  static A1<double> r_tundra = mk1<double>(1, {1200.0, 25000.0, 800.0, 3850.0, 1100.0});
  static A1<double> ch4dd_tun = mk1<double>(1, {(-4.757e-6), 4.0288e-3, (-1.13592), 106.636});
  static A1<double> hno3dd_ice = mk1<double>(1, {(-13.57), 6841.9, (-857410.6)});
  static A1<double> dif = mk1<double>(1, {1.6, 1.6, 2.6, 1.9, 0.97});
  [[maybe_unused]] A3<lg> todo(1, row_length, 1, rows, 1, ntype);
  [[maybe_unused]] A2<lg> microb(1, row_length, 1, rows);
  [[maybe_unused]] int n_nosurf = uninit_value<int>();
  [[maybe_unused]] static lg l_fix_improve_drydep = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] static lg l_fix_ukca_h2dd_x = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] static lg l_fix_drydep_so2_water = 1;  // uninitialised logicals are .true. in the reference build (-finit-logical=true)
  [[maybe_unused]] double zhook_handle = uninit_value<double>();
  if (first) {
    l_fix_improve_drydep = ukca_config.l_fix_improve_drydep;
    l_fix_ukca_h2dd_x = ukca_config.l_fix_ukca_h2dd_x;
    l_fix_drydep_so2_water = ukca_config.l_fix_drydep_so2_water;
    brd_leaf = ukca_config.i_brd_leaf;
    brd_leaf_dec = ukca_config.i_brd_leaf_dec;
    brd_leaf_eg_trop = ukca_config.i_brd_leaf_eg_trop;
    brd_leaf_eg_temp = ukca_config.i_brd_leaf_eg_temp;
    ndl_leaf = ukca_config.i_ndl_leaf;
    ndl_leaf_dec = ukca_config.i_ndl_leaf_dec;
    ndl_leaf_eg = ukca_config.i_ndl_leaf_eg;
    c3_grass = ukca_config.i_c3_grass;
    c3_crop = ukca_config.i_c3_crop;
    c3_pasture = ukca_config.i_c3_pasture;
    c4_grass = ukca_config.i_c4_grass;
    c4_crop = ukca_config.i_c4_crop;
    c4_pasture = ukca_config.i_c4_pasture;
    shrub = ukca_config.i_shrub;
    shrub_dec = ukca_config.i_shrub_dec;
    shrub_eg = ukca_config.i_shrub_eg;
    urban = ukca_config.i_urban;
    lake = ukca_config.i_lake;
    soil = ukca_config.i_soil;
    ice = ukca_config.i_ice;
    if ((ntype == 27)) {
      throw std::runtime_error("ukca_surfddr: lines 332-339 not ported (not run in the BOMEX reference)");
    }
    rsurf = A2<double>(1, ntype, 1, jpdd);
    r_null_tile = A1<double>(1, ntype);
    rooh = A1<double>(1, ntype);
    aerosol = A1<double>(1, ntype);
    tenpointzero = A1<double>(1, ntype);
    ch4_up_flux = A1<double>(1, ntype);
    h2dd_c = A1<double>(1, ntype);
    h2dd_m = A1<double>(1, ntype);
    h2dd_q = A1<double>(1, ntype);
    for (int _i2 = rsurf.lb(2); _i2 <= rsurf.ub(2); ++_i2)
      for (int _i1 = rsurf.lb(1); _i1 <= rsurf.ub(1); ++_i1)
        rsurf(_i1, _i2) = r_null;
    for (int _i3 = r_null_tile.lb(1); _i3 <= r_null_tile.ub(1); ++_i3)
      r_null_tile(_i3) = r_null;
    for (int _i4 = tenpointzero.lb(1); _i4 <= tenpointzero.ub(1); ++_i4)
      tenpointzero(_i4) = 10.0;
    { const auto _c5 = ntype;
    if (_c5 == 9) {
      if ((((((((((brd_leaf != 1) || (ndl_leaf != 2)) || (c3_grass != 3)) || (c4_grass != 4)) || (shrub != 5)) || (urban != 6)) || (lake != 7)) || (soil != 8)) || (ice != 9))) {
        throw std::runtime_error("ukca_surfddr: lines 375-378 not ported (not run in the BOMEX reference)");
      }
    }
    else if (_c5 == 13 || _c5 == 17 || _c5 == 27) {
      throw std::runtime_error("ukca_surfddr: lines 381-393 not ported (not run in the BOMEX reference)");
    }
    else {
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
      errcode = 1002;
      throw std::runtime_error("ukca_surfddr: error exit (ereport)");
    }
    }
    { const auto _c6 = ntype;
    if (_c6 == 13) {
      throw std::runtime_error("ukca_surfddr: lines 405-418 not ported (not run in the BOMEX reference)");
    }
    else if (_c6 == 17 || _c6 == 27) {
      if ((((((((((((c3_crop != 7) || (c3_pasture != 8)) || (c4_grass != 9)) || (c4_crop != 10)) || (c4_pasture != 11)) || (shrub_dec != 12)) || (shrub_eg != 13)) || (urban != 14)) || (lake != 15)) || (soil != 16)) || (ice != 17))) {
        throw std::runtime_error("ukca_surfddr: lines 434-437 not ported (not run in the BOMEX reference)");
      }
    }
    }
    if ((ntype == 27)) {
      throw std::runtime_error("ukca_surfddr: lines 442-458 not ported (not run in the BOMEX reference)");
    }
    { const auto _c7 = ntype;
    if (_c7 == 9) {
      if (l_fix_improve_drydep) {
        rooh((rooh.lb(1) + 0)) = 279.2;
        rooh((rooh.lb(1) + 1)) = 238.2;
        rooh((rooh.lb(1) + 2)) = 366.3;
        rooh((rooh.lb(1) + 3)) = 322.9;
        rooh((rooh.lb(1) + 4)) = 362.5;
        rooh((rooh.lb(1) + 5)) = 424.9;
        rooh((rooh.lb(1) + 6)) = 933.1;
        rooh((rooh.lb(1) + 7)) = 585.4;
        rooh((rooh.lb(1) + 8)) = 1156.1;
      } else {
        rooh((rooh.lb(1) + 0)) = 30.0;
        rooh((rooh.lb(1) + 1)) = 10.0;
        rooh((rooh.lb(1) + 2)) = 10.0;
        rooh((rooh.lb(1) + 3)) = 10.0;
        rooh((rooh.lb(1) + 4)) = 10.0;
        rooh((rooh.lb(1) + 5)) = 10.0;
        rooh((rooh.lb(1) + 6)) = 10.0;
        rooh((rooh.lb(1) + 7)) = 10.0;
        rooh((rooh.lb(1) + 8)) = 10.0;
      }
      aerosol((aerosol.lb(1) + 0)) = r_null;
      aerosol((aerosol.lb(1) + 1)) = r_null;
      aerosol((aerosol.lb(1) + 2)) = r_null;
      aerosol((aerosol.lb(1) + 3)) = r_null;
      aerosol((aerosol.lb(1) + 4)) = r_null;
      aerosol((aerosol.lb(1) + 5)) = r_null;
      aerosol((aerosol.lb(1) + 6)) = 1000.0;
      aerosol((aerosol.lb(1) + 7)) = r_null;
      aerosol((aerosol.lb(1) + 8)) = 20000.0;
      if (l_fix_improve_drydep) {
        ch4_up_flux((ch4_up_flux.lb(1) + 0)) = 39.5;
        ch4_up_flux((ch4_up_flux.lb(1) + 1)) = 50.0;
        ch4_up_flux((ch4_up_flux.lb(1) + 2)) = 30.0;
        ch4_up_flux((ch4_up_flux.lb(1) + 3)) = 37.0;
        ch4_up_flux((ch4_up_flux.lb(1) + 4)) = 27.5;
        ch4_up_flux((ch4_up_flux.lb(1) + 5)) = 0.0;
        ch4_up_flux((ch4_up_flux.lb(1) + 6)) = 0.0;
        ch4_up_flux((ch4_up_flux.lb(1) + 7)) = 30.0;
        ch4_up_flux((ch4_up_flux.lb(1) + 8)) = 0.0;
      } else {
        ch4_up_flux((ch4_up_flux.lb(1) + 0)) = 39.5;
        ch4_up_flux((ch4_up_flux.lb(1) + 1)) = 50.0;
        ch4_up_flux((ch4_up_flux.lb(1) + 2)) = 30.0;
        ch4_up_flux((ch4_up_flux.lb(1) + 3)) = 37.0;
        ch4_up_flux((ch4_up_flux.lb(1) + 4)) = 27.5;
        ch4_up_flux((ch4_up_flux.lb(1) + 5)) = 0.0;
        ch4_up_flux((ch4_up_flux.lb(1) + 6)) = 0.0;
        ch4_up_flux((ch4_up_flux.lb(1) + 7)) = 27.5;
        ch4_up_flux((ch4_up_flux.lb(1) + 8)) = 0.0;
      }
      if (l_fix_ukca_h2dd_x) {
        h2dd_c((h2dd_c.lb(1) + 0)) = 19.70;
        h2dd_c((h2dd_c.lb(1) + 1)) = 19.70;
        h2dd_c((h2dd_c.lb(1) + 2)) = 17.70;
        h2dd_c((h2dd_c.lb(1) + 3)) = 1.235;
        h2dd_c((h2dd_c.lb(1) + 4)) = 1.000;
        h2dd_c((h2dd_c.lb(1) + 5)) = 0.000;
        h2dd_c((h2dd_c.lb(1) + 6)) = 0.000;
        h2dd_c((h2dd_c.lb(1) + 7)) = 0.000;
        h2dd_c((h2dd_c.lb(1) + 8)) = 0.000;
        h2dd_m((h2dd_m.lb(1) + 0)) = (-41.90);
        h2dd_m((h2dd_m.lb(1) + 1)) = (-41.90);
        h2dd_m((h2dd_m.lb(1) + 2)) = (-41.39);
        h2dd_m((h2dd_m.lb(1) + 3)) = (-0.472);
        h2dd_m((h2dd_m.lb(1) + 4)) = 0.000;
        h2dd_m((h2dd_m.lb(1) + 5)) = 0.000;
        h2dd_m((h2dd_m.lb(1) + 6)) = 0.000;
        h2dd_m((h2dd_m.lb(1) + 7)) = (-0.000);
        h2dd_m((h2dd_m.lb(1) + 8)) = 0.000;
        h2dd_q((h2dd_q.lb(1) + 0)) = 0.00;
        h2dd_q((h2dd_q.lb(1) + 1)) = 0.00;
        h2dd_q((h2dd_q.lb(1) + 2)) = 0.00;
        h2dd_q((h2dd_q.lb(1) + 3)) = 0.27;
        h2dd_q((h2dd_q.lb(1) + 4)) = 0.00;
        h2dd_q((h2dd_q.lb(1) + 5)) = 0.00;
        h2dd_q((h2dd_q.lb(1) + 6)) = 0.00;
        h2dd_q((h2dd_q.lb(1) + 7)) = 0.00;
        h2dd_q((h2dd_q.lb(1) + 8)) = 0.00;
      } else {
        h2dd_c((h2dd_c.lb(1) + 0)) = 0.00197;
        h2dd_c((h2dd_c.lb(1) + 1)) = 0.00197;
        h2dd_c((h2dd_c.lb(1) + 2)) = 0.00177;
        h2dd_c((h2dd_c.lb(1) + 3)) = 1.23460;
        h2dd_c((h2dd_c.lb(1) + 4)) = 0.00010;
        h2dd_c((h2dd_c.lb(1) + 5)) = 0.00000;
        h2dd_c((h2dd_c.lb(1) + 6)) = 0.00000;
        h2dd_c((h2dd_c.lb(1) + 7)) = 0.00000;
        h2dd_c((h2dd_c.lb(1) + 8)) = 0.00000;
        h2dd_m((h2dd_m.lb(1) + 0)) = (-0.00419);
        h2dd_m((h2dd_m.lb(1) + 1)) = (-0.00419);
        h2dd_m((h2dd_m.lb(1) + 2)) = (-0.00414);
        h2dd_m((h2dd_m.lb(1) + 3)) = (-0.47200);
        h2dd_m((h2dd_m.lb(1) + 4)) = 0.00000;
        h2dd_m((h2dd_m.lb(1) + 5)) = 0.00000;
        h2dd_m((h2dd_m.lb(1) + 6)) = 0.00000;
        h2dd_m((h2dd_m.lb(1) + 7)) = 0.00000;
        h2dd_m((h2dd_m.lb(1) + 8)) = 0.00000;
        h2dd_q((h2dd_q.lb(1) + 0)) = 0.27;
        h2dd_q((h2dd_q.lb(1) + 1)) = 0.27;
        h2dd_q((h2dd_q.lb(1) + 2)) = 0.27;
        h2dd_q((h2dd_q.lb(1) + 3)) = 0.27;
        h2dd_q((h2dd_q.lb(1) + 4)) = 0.27;
        h2dd_q((h2dd_q.lb(1) + 5)) = 0.27;
        h2dd_q((h2dd_q.lb(1) + 6)) = 0.27;
        h2dd_q((h2dd_q.lb(1) + 7)) = 0.27;
        h2dd_q((h2dd_q.lb(1) + 8)) = 0.27;
      }
    }
    else if (_c7 == 13 || _c7 == 17 || _c7 == 27) {
      throw std::runtime_error("ukca_surfddr: lines 519-528 not ported (not run in the BOMEX reference)");
    }
    else {
      umprint(std::string(ummessage), nullptr, nullptr, cm_tmp(std::string(routinename)), nullptr, nullptr, nullptr, nullptr);
      errcode = 1;
      throw std::runtime_error("ukca_surfddr: error exit (ereport)");
    }
    }
    { const auto _c19 = ntype;
    if (_c19 == 13) {
      throw std::runtime_error("ukca_surfddr: lines 542-559 not ported (not run in the BOMEX reference)");
    }
    else if (_c19 == 17 || _c19 == 27) {
      rooh((7 + 0)) = 366.3;
      rooh((7 + 1)) = 366.3;
      rooh((7 + 2)) = 322.9;
      rooh((7 + 3)) = 322.9;
      rooh((7 + 4)) = 322.9;
      rooh((7 + 5)) = 332.8;
      rooh((7 + 6)) = 392.2;
      rooh((7 + 7)) = 424.9;
      rooh((7 + 8)) = 933.1;
      rooh((7 + 9)) = 585.4;
      rooh((7 + 10)) = 1156.1;
      aerosol((7 + 0)) = r_null;
      aerosol((7 + 1)) = r_null;
      aerosol((7 + 2)) = r_null;
      aerosol((7 + 3)) = r_null;
      aerosol((7 + 4)) = r_null;
      aerosol((7 + 5)) = r_null;
      aerosol((7 + 6)) = r_null;
      aerosol((7 + 7)) = r_null;
      aerosol((7 + 8)) = 1000.0;
      aerosol((7 + 9)) = r_null;
      aerosol((7 + 10)) = 20000.0;
      if (l_fix_ukca_h2dd_x) {
        ch4_up_flux((7 + 0)) = 30.0;
        ch4_up_flux((7 + 1)) = 30.0;
        ch4_up_flux((7 + 2)) = 37.0;
        ch4_up_flux((7 + 3)) = 37.0;
        ch4_up_flux((7 + 4)) = 37.0;
        ch4_up_flux((7 + 5)) = 27.5;
        ch4_up_flux((7 + 6)) = 27.5;
        ch4_up_flux((7 + 7)) = 0.0;
        ch4_up_flux((7 + 8)) = 0.0;
        ch4_up_flux((7 + 9)) = 30.0;
        ch4_up_flux((7 + 10)) = 0.0;
        h2dd_c((7 + 0)) = 17.70;
        h2dd_c((7 + 1)) = 17.70;
        h2dd_c((7 + 2)) = 1.235;
        h2dd_c((7 + 3)) = 1.235;
        h2dd_c((7 + 4)) = 1.235;
        h2dd_c((7 + 5)) = 1.000;
        h2dd_c((7 + 6)) = 1.000;
        h2dd_c((7 + 7)) = 0.000;
        h2dd_c((7 + 8)) = 0.000;
        h2dd_c((7 + 9)) = 0.000;
        h2dd_c((7 + 10)) = 0.0;
        h2dd_m((7 + 0)) = (-41.39);
        h2dd_m((7 + 1)) = (-41.39);
        h2dd_m((7 + 2)) = (-0.472);
        h2dd_m((7 + 3)) = (-0.472);
        h2dd_m((7 + 4)) = (-0.472);
        h2dd_m((7 + 5)) = 0.000;
        h2dd_m((7 + 6)) = 0.000;
        h2dd_m((7 + 7)) = 0.000;
        h2dd_m((7 + 8)) = 0.000;
        h2dd_m((7 + 9)) = (-41.39);
        h2dd_m((7 + 10)) = 0.0;
        h2dd_q((7 + 0)) = 0.00;
        h2dd_q((7 + 1)) = 0.00;
        h2dd_q((7 + 2)) = 0.27;
        h2dd_q((7 + 3)) = 0.27;
        h2dd_q((7 + 4)) = 0.27;
        h2dd_q((7 + 5)) = 0.00;
        h2dd_q((7 + 6)) = 0.00;
        h2dd_q((7 + 7)) = 0.00;
        h2dd_q((7 + 8)) = 0.00;
        h2dd_q((7 + 9)) = 0.00;
        h2dd_q((7 + 10)) = 0.0;
      } else {
        ch4_up_flux((7 + 0)) = 30.0;
        ch4_up_flux((7 + 1)) = 30.0;
        ch4_up_flux((7 + 2)) = 37.0;
        ch4_up_flux((7 + 3)) = 37.0;
        ch4_up_flux((7 + 4)) = 37.0;
        ch4_up_flux((7 + 5)) = 27.5;
        ch4_up_flux((7 + 6)) = 27.5;
        ch4_up_flux((7 + 7)) = 0.0;
        ch4_up_flux((7 + 8)) = 0.0;
        ch4_up_flux((7 + 9)) = 27.5;
        ch4_up_flux((7 + 10)) = 0.0;
        h2dd_c((7 + 0)) = 0.00177;
        h2dd_c((7 + 1)) = 0.00177;
        h2dd_c((7 + 2)) = 1.23460;
        h2dd_c((7 + 3)) = 1.23460;
        h2dd_c((7 + 4)) = 1.23460;
        h2dd_c((7 + 5)) = 0.00010;
        h2dd_c((7 + 6)) = 0.00010;
        h2dd_c((7 + 7)) = 0.00000;
        h2dd_c((7 + 8)) = 0.00000;
        h2dd_c((7 + 9)) = 0.00000;
        h2dd_c((7 + 10)) = 0.0;
        h2dd_m((7 + 0)) = (-0.00414);
        h2dd_m((7 + 1)) = (-0.00414);
        h2dd_m((7 + 2)) = (-0.47200);
        h2dd_m((7 + 3)) = (-0.47200);
        h2dd_m((7 + 4)) = (-0.47200);
        h2dd_m((7 + 5)) = 0.00000;
        h2dd_m((7 + 6)) = 0.00000;
        h2dd_m((7 + 7)) = 0.00000;
        h2dd_m((7 + 8)) = 0.00000;
        h2dd_m((7 + 9)) = 0.00000;
        h2dd_m((7 + 10)) = 0.0;
        h2dd_q((7 + 0)) = 0.27;
        h2dd_q((7 + 1)) = 0.27;
        h2dd_q((7 + 2)) = 0.27;
        h2dd_q((7 + 3)) = 0.27;
        h2dd_q((7 + 4)) = 0.27;
        h2dd_q((7 + 5)) = 0.27;
        h2dd_q((7 + 6)) = 0.27;
        h2dd_q((7 + 7)) = 0.27;
        h2dd_q((7 + 8)) = 0.27;
        h2dd_q((7 + 9)) = 0.27;
        h2dd_q((7 + 10)) = 0.27;
      }
    }
    }
    if ((ntype == 27)) {
      throw std::runtime_error("ukca_surfddr: lines 598-614 not ported (not run in the BOMEX reference)");
    }
    { const auto _c30 = ntype;
    if (_c30 == 9) {
      n_nosurf = 0;
      { const int _e31 = ndepd;
      for (n = 1; n <= _e31; ++n) {
        { const auto _c32 = speci(nldepd(n));
        if (fstreq(std::string(_c32), std::string("O3        ")) || fstreq(std::string(_c32), std::string("O3S       "))) {
          if (l_fix_improve_drydep) {
            rsurf((rsurf.lb(1) + 0), n) = 219.3;
            rsurf((rsurf.lb(1) + 1), n) = 233.0;
            rsurf((rsurf.lb(1) + 2), n) = 355.0;
            rsurf((rsurf.lb(1) + 3), n) = 309.3;
            rsurf((rsurf.lb(1) + 4), n) = 358.2;
            rsurf((rsurf.lb(1) + 5), n) = 444.4;
            rsurf((rsurf.lb(1) + 6), n) = 2000.0;
            rsurf((rsurf.lb(1) + 7), n) = 645.2;
            rsurf((rsurf.lb(1) + 8), n) = 2000.0;
          } else {
            rsurf((rsurf.lb(1) + 0), n) = 200.0;
            rsurf((rsurf.lb(1) + 1), n) = 200.0;
            rsurf((rsurf.lb(1) + 2), n) = 200.0;
            rsurf((rsurf.lb(1) + 3), n) = 200.0;
            rsurf((rsurf.lb(1) + 4), n) = 400.0;
            rsurf((rsurf.lb(1) + 5), n) = 800.0;
            rsurf((rsurf.lb(1) + 6), n) = 2200.0;
            rsurf((rsurf.lb(1) + 7), n) = 800.0;
            rsurf((rsurf.lb(1) + 8), n) = 2500.0;
          }
        }
        else if (fstreq(std::string(_c32), std::string("NO2       ")) || fstreq(std::string(_c32), std::string("NO3       "))) {
          if (l_fix_improve_drydep) {
            rsurf((rsurf.lb(1) + 0), n) = 364.1;
            rsurf((rsurf.lb(1) + 1), n) = 291.3;
            rsurf((rsurf.lb(1) + 2), n) = 443.8;
            rsurf((rsurf.lb(1) + 3), n) = 386.6;
            rsurf((rsurf.lb(1) + 4), n) = 447.8;
            rsurf((rsurf.lb(1) + 5), n) = 555.6;
            rsurf((rsurf.lb(1) + 6), n) = 2500.0;
            rsurf((rsurf.lb(1) + 7), n) = 806.5;
            rsurf((rsurf.lb(1) + 8), n) = 2500.0;
          } else {
            rsurf((rsurf.lb(1) + 0), n) = 225.0;
            rsurf((rsurf.lb(1) + 1), n) = 225.0;
            rsurf((rsurf.lb(1) + 2), n) = 400.0;
            rsurf((rsurf.lb(1) + 3), n) = 400.0;
            rsurf((rsurf.lb(1) + 4), n) = 600.0;
            rsurf((rsurf.lb(1) + 5), n) = 1200.0;
            rsurf((rsurf.lb(1) + 6), n) = 2600.0;
            rsurf((rsurf.lb(1) + 7), n) = 1200.0;
            rsurf((rsurf.lb(1) + 8), n) = 3500.0;
          }
        }
        else if (fstreq(std::string(_c32), std::string("NO        "))) {
          if (l_fix_improve_drydep) {
            rsurf((rsurf.lb(1) + 0), n) = 2184.5;
            rsurf((rsurf.lb(1) + 1), n) = 1747.6;
            rsurf((rsurf.lb(1) + 2), n) = 3662.7;
            rsurf((rsurf.lb(1) + 3), n) = 2319.6;
            rsurf((rsurf.lb(1) + 4), n) = 2686.8;
            rsurf((rsurf.lb(1) + 5), n) = 3333.3;
            rsurf((rsurf.lb(1) + 6), n) = 15000.0;
            rsurf((rsurf.lb(1) + 7), n) = 4838.7;
            rsurf((rsurf.lb(1) + 8), n) = 15000.0;
          } else {
            rsurf((rsurf.lb(1) + 0), n) = 1350.0;
            rsurf((rsurf.lb(1) + 1), n) = 1350.0;
            rsurf((rsurf.lb(1) + 2), n) = 2400.0;
            rsurf((rsurf.lb(1) + 3), n) = 2400.0;
            rsurf((rsurf.lb(1) + 4), n) = 3600.0;
            rsurf((rsurf.lb(1) + 5), n) = 72000.0;
            rsurf((rsurf.lb(1) + 6), n) = r_null;
            rsurf((rsurf.lb(1) + 7), n) = 72000.0;
            rsurf((rsurf.lb(1) + 8), n) = 21000.0;
          }
        }
        else if (fstreq(std::string(_c32), std::string("HNO3      ")) || fstreq(std::string(_c32), std::string("HONO2     ")) || fstreq(std::string(_c32), std::string("B2ndry    ")) || fstreq(std::string(_c32), std::string("A2ndry    ")) || fstreq(std::string(_c32), std::string("N2O5      "))) {
          if (l_fix_improve_drydep) {
            rsurf((rsurf.lb(1) + 0), n) = 8.5;
            rsurf((rsurf.lb(1) + 1), n) = 8.4;
            rsurf((rsurf.lb(1) + 2), n) = 13.2;
            rsurf((rsurf.lb(1) + 3), n) = 12.0;
            rsurf((rsurf.lb(1) + 4), n) = 62.3;
            rsurf((rsurf.lb(1) + 5), n) = 12.8;
            rsurf((rsurf.lb(1) + 6), n) = 13.9;
            rsurf((rsurf.lb(1) + 7), n) = 16.0;
            rsurf((rsurf.lb(1) + 8), n) = 19.4;
          } else {
            for (int _i40 = rsurf.lb(1); _i40 <= rsurf.ub(1); ++_i40)
              rsurf(_i40, n) = tenpointzero((_i40 - (rsurf.lb(1)) + (tenpointzero.lb(1))));
          }
        }
        else if (fstreq(std::string(_c32), std::string("HNO4      ")) || fstreq(std::string(_c32), std::string("HO2NO2    "))) {
          if (l_fix_improve_drydep) {
            rsurf((rsurf.lb(1) + 0), n) = 17.0;
            rsurf((rsurf.lb(1) + 1), n) = 16.8;
            rsurf((rsurf.lb(1) + 2), n) = 26.4;
            rsurf((rsurf.lb(1) + 3), n) = 24.0;
            rsurf((rsurf.lb(1) + 4), n) = 24.9;
            rsurf((rsurf.lb(1) + 5), n) = 25.7;
            rsurf((rsurf.lb(1) + 6), n) = 27.7;
            rsurf((rsurf.lb(1) + 7), n) = 32.1;
            rsurf((rsurf.lb(1) + 8), n) = 38.8;
          } else {
            for (int _i42 = rsurf.lb(1); _i42 <= rsurf.ub(1); ++_i42)
              rsurf(_i42, n) = tenpointzero((_i42 - (rsurf.lb(1)) + (tenpointzero.lb(1))));
          }
        }
        else if (fstreq(std::string(_c32), std::string("ISON      ")) || fstreq(std::string(_c32), std::string("HOC2H4NO3 ")) || fstreq(std::string(_c32), std::string("RTX24NO3  ")) || fstreq(std::string(_c32), std::string("RN9NO3    ")) || fstreq(std::string(_c32), std::string("RN12NO3   ")) || fstreq(std::string(_c32), std::string("RN15NO3   ")) || fstreq(std::string(_c32), std::string("RN18NO3   ")) || fstreq(std::string(_c32), std::string("RU14NO3   ")) || fstreq(std::string(_c32), std::string("RTN28NO3  ")) || fstreq(std::string(_c32), std::string("RTN25NO3  ")) || fstreq(std::string(_c32), std::string("RTX28NO3  ")) || fstreq(std::string(_c32), std::string("RTX22NO3  ")) || fstreq(std::string(_c32), std::string("RA22NO3   ")) || fstreq(std::string(_c32), std::string("RA25NO3   ")) || fstreq(std::string(_c32), std::string("RTN23NO3  ")) || fstreq(std::string(_c32), std::string("RU12NO3   ")) || fstreq(std::string(_c32), std::string("RU10NO3   ")) || fstreq(std::string(_c32), std::string("RA13NO3   ")) || fstreq(std::string(_c32), std::string("RA16NO3   ")) || fstreq(std::string(_c32), std::string("RA19NO3   "))) {
          if (l_fix_improve_drydep) {
            rsurf((rsurf.lb(1) + 0), n) = 582.5;
            rsurf((rsurf.lb(1) + 1), n) = 466.0;
            rsurf((rsurf.lb(1) + 2), n) = 710.1;
            rsurf((rsurf.lb(1) + 3), n) = 618.6;
            rsurf((rsurf.lb(1) + 4), n) = 716.5;
            rsurf((rsurf.lb(1) + 5), n) = 888.9;
            rsurf((rsurf.lb(1) + 6), n) = 4000.0;
            rsurf((rsurf.lb(1) + 7), n) = 1290.3;
            rsurf((rsurf.lb(1) + 8), n) = 4000.0;
          } else {
            for (int _i44 = rsurf.lb(1); _i44 <= rsurf.ub(1); ++_i44)
              rsurf(_i44, n) = tenpointzero((_i44 - (rsurf.lb(1)) + (tenpointzero.lb(1))));
          }
        }
        else if (fstreq(std::string(_c32), std::string("HCl       ")) || fstreq(std::string(_c32), std::string("HOCl      ")) || fstreq(std::string(_c32), std::string("HBr       ")) || fstreq(std::string(_c32), std::string("HOBr      "))) {
          if (l_fix_improve_drydep) {
            rsurf((rsurf.lb(1) + 0), n) = 8.5;
            rsurf((rsurf.lb(1) + 1), n) = 8.4;
            rsurf((rsurf.lb(1) + 2), n) = 13.2;
            rsurf((rsurf.lb(1) + 3), n) = 12.0;
            rsurf((rsurf.lb(1) + 4), n) = 62.3;
            rsurf((rsurf.lb(1) + 5), n) = 12.8;
            rsurf((rsurf.lb(1) + 6), n) = 13.9;
            rsurf((rsurf.lb(1) + 7), n) = 16.0;
            rsurf((rsurf.lb(1) + 8), n) = 19.4;
          } else {
            for (int _i46 = rsurf.lb(1); _i46 <= rsurf.ub(1); ++_i46)
              rsurf(_i46, n) = r_null_tile((_i46 - (rsurf.lb(1)) + (r_null_tile.lb(1))));
          }
        }
        else if (fstreq(std::string(_c32), std::string("H2SO4     "))) {
          if (l_fix_improve_drydep) {
            rsurf((rsurf.lb(1) + 0), n) = 84.9;
            rsurf((rsurf.lb(1) + 1), n) = 83.8;
            rsurf((rsurf.lb(1) + 2), n) = 131.9;
            rsurf((rsurf.lb(1) + 3), n) = 120.0;
            rsurf((rsurf.lb(1) + 4), n) = 124.4;
            rsurf((rsurf.lb(1) + 5), n) = 128.5;
            rsurf((rsurf.lb(1) + 6), n) = 138.6;
            rsurf((rsurf.lb(1) + 7), n) = 160.4;
            rsurf((rsurf.lb(1) + 8), n) = 194.2;
          } else {
            for (int _i48 = rsurf.lb(1); _i48 <= rsurf.ub(1); ++_i48)
              rsurf(_i48, n) = r_null_tile((_i48 - (rsurf.lb(1)) + (r_null_tile.lb(1))));
          }
        }
        else if (fstreq(std::string(_c32), std::string("H2O2      ")) || fstreq(std::string(_c32), std::string("HOOH      "))) {
          if (l_fix_improve_drydep) {
            rsurf((rsurf.lb(1) + 0), n) = 84.9;
            rsurf((rsurf.lb(1) + 1), n) = 83.8;
            rsurf((rsurf.lb(1) + 2), n) = 131.9;
            rsurf((rsurf.lb(1) + 3), n) = 120.0;
            rsurf((rsurf.lb(1) + 4), n) = 124.4;
            rsurf((rsurf.lb(1) + 5), n) = 128.5;
            rsurf((rsurf.lb(1) + 6), n) = 138.6;
            rsurf((rsurf.lb(1) + 7), n) = 160.4;
            rsurf((rsurf.lb(1) + 8), n) = 194.2;
          } else {
            for (int _i50 = rsurf.lb(1); _i50 <= rsurf.ub(1); ++_i50)
              rsurf(_i50, n) = tenpointzero((_i50 - (rsurf.lb(1)) + (tenpointzero.lb(1))));
          }
        }
        else if (fstreq(std::string(_c32), std::string("CH3OOH    ")) || fstreq(std::string(_c32), std::string("MeOOH     ")) || fstreq(std::string(_c32), std::string("C2H5OOH   ")) || fstreq(std::string(_c32), std::string("EtOOH     ")) || fstreq(std::string(_c32), std::string("n_C3H7OOH ")) || fstreq(std::string(_c32), std::string("i_C3H7OOH ")) || fstreq(std::string(_c32), std::string("n-PrOOH   ")) || fstreq(std::string(_c32), std::string("i-PrOOH   ")) || fstreq(std::string(_c32), std::string("MeCOCH2OOH")) || fstreq(std::string(_c32), std::string("ISOOH     ")) || fstreq(std::string(_c32), std::string("MACROOH   ")) || fstreq(std::string(_c32), std::string("MeCO3H    ")) || fstreq(std::string(_c32), std::string("MeCO2H    ")) || fstreq(std::string(_c32), std::string("HCOOH     ")) || fstreq(std::string(_c32), std::string("PropeOOH  ")) || fstreq(std::string(_c32), std::string("MEKOOH    ")) || fstreq(std::string(_c32), std::string("ALKAOOH   ")) || fstreq(std::string(_c32), std::string("AROMOOH   ")) || fstreq(std::string(_c32), std::string("BSVOC1    ")) || fstreq(std::string(_c32), std::string("BSVOC2    ")) || fstreq(std::string(_c32), std::string("ASVOC1    ")) || fstreq(std::string(_c32), std::string("ASVOC2    ")) || fstreq(std::string(_c32), std::string("ISOSVOC1  ")) || fstreq(std::string(_c32), std::string("ISOSVOC2  ")) || fstreq(std::string(_c32), std::string("s-BuOOH   ")) || fstreq(std::string(_c32), std::string("MVKOOH    ")) || fstreq(std::string(_c32), std::string("HACET     ")) || fstreq(std::string(_c32), std::string("EtCO3H    ")) || fstreq(std::string(_c32), std::string("HOCH2CO3H ")) || fstreq(std::string(_c32), std::string("RCOOH25   ")) || fstreq(std::string(_c32), std::string("HOC2H4OOH ")) || fstreq(std::string(_c32), std::string("RN10OOH   ")) || fstreq(std::string(_c32), std::string("RN13OOH   ")) || fstreq(std::string(_c32), std::string("RN16OOH   ")) || fstreq(std::string(_c32), std::string("RN19OOH   ")) || fstreq(std::string(_c32), std::string("RN8OOH    ")) || fstreq(std::string(_c32), std::string("RN11OOH   ")) || fstreq(std::string(_c32), std::string("RN14OOH   ")) || fstreq(std::string(_c32), std::string("RN17OOH   ")) || fstreq(std::string(_c32), std::string("RU14OOH   ")) || fstreq(std::string(_c32), std::string("RU12OOH   ")) || fstreq(std::string(_c32), std::string("RU10OOH   ")) || fstreq(std::string(_c32), std::string("NRU14OOH  ")) || fstreq(std::string(_c32), std::string("NRU12OOH  ")) || fstreq(std::string(_c32), std::string("RN9OOH    ")) || fstreq(std::string(_c32), std::string("RN12OOH   ")) || fstreq(std::string(_c32), std::string("RN15OOH   ")) || fstreq(std::string(_c32), std::string("RN18OOH   ")) || fstreq(std::string(_c32), std::string("NRN6OOH   ")) || fstreq(std::string(_c32), std::string("NRN9OOH   ")) || fstreq(std::string(_c32), std::string("NRN12OOH  ")) || fstreq(std::string(_c32), std::string("RA13OOH   ")) || fstreq(std::string(_c32), std::string("RA16OOH   ")) || fstreq(std::string(_c32), std::string("RA19OOH   ")) || fstreq(std::string(_c32), std::string("RTN28OOH  ")) || fstreq(std::string(_c32), std::string("NRTN28OOH ")) || fstreq(std::string(_c32), std::string("RTN26OOH  ")) || fstreq(std::string(_c32), std::string("RTN25OOH  ")) || fstreq(std::string(_c32), std::string("RTN24OOH  ")) || fstreq(std::string(_c32), std::string("RTN23OOH  ")) || fstreq(std::string(_c32), std::string("RTN14OOH  ")) || fstreq(std::string(_c32), std::string("RTN10OOH  ")) || fstreq(std::string(_c32), std::string("RTX28OOH  ")) || fstreq(std::string(_c32), std::string("RTX24OOH  ")) || fstreq(std::string(_c32), std::string("RTX22OOH  ")) || fstreq(std::string(_c32), std::string("NRTX28OOH ")) || fstreq(std::string(_c32), std::string("CARB7     ")) || fstreq(std::string(_c32), std::string("CARB10    ")) || fstreq(std::string(_c32), std::string("CARB13    ")) || fstreq(std::string(_c32), std::string("CARB16    ")) || fstreq(std::string(_c32), std::string("RA22OOH   ")) || fstreq(std::string(_c32), std::string("RA25OOH   ")) || fstreq(std::string(_c32), std::string("HPUCARB12 ")) || fstreq(std::string(_c32), std::string("DHPCARB9  ")) || fstreq(std::string(_c32), std::string("DHPR12OOH"))) {
          for (int _i51 = rsurf.lb(1); _i51 <= rsurf.ub(1); ++_i51)
            rsurf(_i51, n) = rooh((_i51 - (rsurf.lb(1)) + (rooh.lb(1))));
        }
        else if (fstreq(std::string(_c32), std::string("PAN       ")) || fstreq(std::string(_c32), std::string("PPAN      ")) || fstreq(std::string(_c32), std::string("PHAN      ")) || fstreq(std::string(_c32), std::string("RU12PAN   ")) || fstreq(std::string(_c32), std::string("RTN26PAN  "))) {
          if (l_fix_improve_drydep) {
            rsurf((rsurf.lb(1) + 0), n) = 485.4;
            rsurf((rsurf.lb(1) + 1), n) = 388.4;
            rsurf((rsurf.lb(1) + 2), n) = 591.7;
            rsurf((rsurf.lb(1) + 3), n) = 515.5;
            rsurf((rsurf.lb(1) + 4), n) = 597.1;
            rsurf((rsurf.lb(1) + 5), n) = 740.7;
            rsurf((rsurf.lb(1) + 6), n) = 3333.3;
            rsurf((rsurf.lb(1) + 7), n) = 1075.3;
            rsurf((rsurf.lb(1) + 8), n) = 3333.3;
          } else {
            rsurf((rsurf.lb(1) + 0), n) = 500.0;
            rsurf((rsurf.lb(1) + 1), n) = 500.0;
            rsurf((rsurf.lb(1) + 2), n) = 500.0;
            rsurf((rsurf.lb(1) + 3), n) = 500.0;
            rsurf((rsurf.lb(1) + 4), n) = 500.0;
            rsurf((rsurf.lb(1) + 5), n) = r_null;
            rsurf((rsurf.lb(1) + 6), n) = 12500.0;
            rsurf((rsurf.lb(1) + 7), n) = 500.0;
            rsurf((rsurf.lb(1) + 8), n) = 12500.0;
          }
        }
        else if (fstreq(std::string(_c32), std::string("MPAN      "))) {
          if (l_fix_improve_drydep) {
            rsurf((rsurf.lb(1) + 0), n) = 970.9;
            rsurf((rsurf.lb(1) + 1), n) = 776.7;
            rsurf((rsurf.lb(1) + 2), n) = 1183.4;
            rsurf((rsurf.lb(1) + 3), n) = 1030.9;
            rsurf((rsurf.lb(1) + 4), n) = 1194.2;
            rsurf((rsurf.lb(1) + 5), n) = 1481.5;
            rsurf((rsurf.lb(1) + 6), n) = 6666.7;
            rsurf((rsurf.lb(1) + 7), n) = 2150.5;
            rsurf((rsurf.lb(1) + 8), n) = 6666.7;
          } else {
            rsurf((rsurf.lb(1) + 0), n) = 500.0;
            rsurf((rsurf.lb(1) + 1), n) = 500.0;
            rsurf((rsurf.lb(1) + 2), n) = 500.0;
            rsurf((rsurf.lb(1) + 3), n) = 500.0;
            rsurf((rsurf.lb(1) + 4), n) = 500.0;
            rsurf((rsurf.lb(1) + 5), n) = r_null;
            rsurf((rsurf.lb(1) + 6), n) = 12500.0;
            rsurf((rsurf.lb(1) + 7), n) = 500.0;
            rsurf((rsurf.lb(1) + 8), n) = 12500.0;
          }
        }
        else if (fstreq(std::string(_c32), std::string("OnitU     "))) {
          throw std::runtime_error("ukca_surfddr: lines 739-745 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("NH3       "))) {
          if (l_fix_improve_drydep) {
            rsurf((rsurf.lb(1) + 0), n) = 120.0;
            rsurf((rsurf.lb(1) + 1), n) = 130.9;
            rsurf((rsurf.lb(1) + 2), n) = 209.8;
            rsurf((rsurf.lb(1) + 3), n) = 196.1;
            rsurf((rsurf.lb(1) + 4), n) = 191.0;
            rsurf((rsurf.lb(1) + 5), n) = 180.7;
            rsurf((rsurf.lb(1) + 6), n) = 148.9;
            rsurf((rsurf.lb(1) + 7), n) = 213.5;
            rsurf((rsurf.lb(1) + 8), n) = 215.1;
          } else {
            for (int _i57 = rsurf.lb(1); _i57 <= rsurf.ub(1); ++_i57)
              rsurf(_i57, n) = tenpointzero((_i57 - (rsurf.lb(1)) + (tenpointzero.lb(1))));
          }
        }
        else if (fstreq(std::string(_c32), std::string("CO        "))) {
          if (l_fix_improve_drydep) {
            rsurf((rsurf.lb(1) + 0), n) = 3700.0;
            rsurf((rsurf.lb(1) + 1), n) = 7300.0;
            rsurf((rsurf.lb(1) + 2), n) = 4550.0;
            rsurf((rsurf.lb(1) + 3), n) = 1960.0;
            rsurf((rsurf.lb(1) + 4), n) = 4550.0;
            rsurf((rsurf.lb(1) + 5), n) = r_null;
            rsurf((rsurf.lb(1) + 6), n) = r_null;
            rsurf((rsurf.lb(1) + 7), n) = 4550.0;
            rsurf((rsurf.lb(1) + 8), n) = r_null;
          } else {
            rsurf((rsurf.lb(1) + 0), n) = 3700.0;
            rsurf((rsurf.lb(1) + 1), n) = 7300.0;
            rsurf((rsurf.lb(1) + 2), n) = 4550.0;
            rsurf((rsurf.lb(1) + 3), n) = 1960.0;
            rsurf((rsurf.lb(1) + 4), n) = 4550.0;
            rsurf((rsurf.lb(1) + 5), n) = r_null;
            rsurf((rsurf.lb(1) + 6), n) = r_null;
            rsurf((rsurf.lb(1) + 7), n) = 4550.0;
            rsurf((rsurf.lb(1) + 8), n) = r_null;
          }
        }
        else if (fstreq(std::string(_c32), std::string("CH4       "))) {
          throw std::runtime_error("ukca_surfddr: lines 763-767 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("HONO      "))) {
          for (int _i60 = rsurf.lb(1); _i60 <= rsurf.ub(1); ++_i60)
            rsurf(_i60, n) = r_null_tile((_i60 - (rsurf.lb(1)) + (r_null_tile.lb(1))));
        }
        else if (fstreq(std::string(_c32), std::string("H2        "))) {
          for (int _i61 = rsurf.lb(1); _i61 <= rsurf.ub(1); ++_i61)
            rsurf(_i61, n) = r_null_tile((_i61 - (rsurf.lb(1)) + (r_null_tile.lb(1))));
        }
        else if (fstreq(std::string(_c32), std::string("SO2       "))) {
          if (ukca_config.l_ukca_dry_dep_so2wet) {
            rsurf((rsurf.lb(1) + 0), n) = 120.0;
            rsurf((rsurf.lb(1) + 1), n) = 130.9;
            rsurf((rsurf.lb(1) + 2), n) = 209.8;
            rsurf((rsurf.lb(1) + 3), n) = 196.1;
            rsurf((rsurf.lb(1) + 4), n) = 191.0;
            rsurf((rsurf.lb(1) + 5), n) = 180.7;
            rsurf((rsurf.lb(1) + 6), n) = 1.0;
            rsurf((rsurf.lb(1) + 7), n) = 213.5;
            rsurf((rsurf.lb(1) + 8), n) = 215.1;
          } else {
            throw std::runtime_error("ukca_surfddr: lines 780-786 not ported (not run in the BOMEX reference)");
          }
        }
        else if (fstreq(std::string(_c32), std::string("BSOA      ")) || fstreq(std::string(_c32), std::string("ASOA      ")) || fstreq(std::string(_c32), std::string("ISOSOA    "))) {
          for (int _i63 = rsurf.lb(1); _i63 <= rsurf.ub(1); ++_i63)
            rsurf(_i63, n) = aerosol((_i63 - (rsurf.lb(1)) + (aerosol.lb(1))));
        }
        else if (fstreq(std::string(_c32), std::string("ORGNIT    "))) {
          throw std::runtime_error("ukca_surfddr: lines 791-796 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("Sec_Org   ")) || fstreq(std::string(_c32), std::string("SEC_ORG_I "))) {
          if (l_fix_improve_drydep) {
            for (int _i64 = rsurf.lb(1); _i64 <= rsurf.ub(1); ++_i64)
              rsurf(_i64, n) = aerosol((_i64 - (rsurf.lb(1)) + (aerosol.lb(1))));
          } else {
            for (int _i65 = rsurf.lb(1); _i65 <= rsurf.ub(1); ++_i65)
              rsurf(_i65, n) = r_null_tile((_i65 - (rsurf.lb(1)) + (r_null_tile.lb(1))));
          }
        }
        else if (fstreq(std::string(_c32), std::string("HCHO      "))) {
          if (l_fix_improve_drydep) {
            rsurf((rsurf.lb(1) + 0), n) = 136.0;
            rsurf((rsurf.lb(1) + 1), n) = 143.5;
            rsurf((rsurf.lb(1) + 2), n) = 228.5;
            rsurf((rsurf.lb(1) + 3), n) = 211.6;
            rsurf((rsurf.lb(1) + 4), n) = 210.5;
            rsurf((rsurf.lb(1) + 5), n) = 205.1;
            rsurf((rsurf.lb(1) + 6), n) = 182.7;
            rsurf((rsurf.lb(1) + 7), n) = 246.5;
            rsurf((rsurf.lb(1) + 8), n) = 261.8;
          } else {
            rsurf((rsurf.lb(1) + 0), n) = 100.0;
            rsurf((rsurf.lb(1) + 1), n) = 100.0;
            rsurf((rsurf.lb(1) + 2), n) = 150.0;
            rsurf((rsurf.lb(1) + 3), n) = 350.0;
            rsurf((rsurf.lb(1) + 4), n) = 600.0;
            rsurf((rsurf.lb(1) + 5), n) = 400.0;
            rsurf((rsurf.lb(1) + 6), n) = 200.0;
            rsurf((rsurf.lb(1) + 7), n) = 700.0;
            rsurf((rsurf.lb(1) + 8), n) = 700.0;
          }
        }
        else if (fstreq(std::string(_c32), std::string("MeOH      ")) || fstreq(std::string(_c32), std::string("EtOH      ")) || fstreq(std::string(_c32), std::string("i-PrOH    ")) || fstreq(std::string(_c32), std::string("n-PrOH    ")) || fstreq(std::string(_c32), std::string("AROH14    ")) || fstreq(std::string(_c32), std::string("ARNOH14   ")) || fstreq(std::string(_c32), std::string("AROH17    ")) || fstreq(std::string(_c32), std::string("ARNOH17   ")) || fstreq(std::string(_c32), std::string("IEPOX     ")) || fstreq(std::string(_c32), std::string("HMML      ")) || fstreq(std::string(_c32), std::string("HUCARB9   ")) || fstreq(std::string(_c32), std::string("DHCARB9   "))) {
          if (l_fix_improve_drydep) {
            rsurf((rsurf.lb(1) + 0), n) = 187.1;
            rsurf((rsurf.lb(1) + 1), n) = 199.4;
            rsurf((rsurf.lb(1) + 2), n) = 318.3;
            rsurf((rsurf.lb(1) + 3), n) = 295.6;
            rsurf((rsurf.lb(1) + 4), n) = 292.2;
            rsurf((rsurf.lb(1) + 5), n) = 282.1;
            rsurf((rsurf.lb(1) + 6), n) = 245.1;
            rsurf((rsurf.lb(1) + 7), n) = 337.2;
            rsurf((rsurf.lb(1) + 8), n) = 352.2;
          } else {
            for (int _i69 = rsurf.lb(1); _i69 <= rsurf.ub(1); ++_i69)
              rsurf(_i69, n) = r_null_tile((_i69 - (rsurf.lb(1)) + (r_null_tile.lb(1))));
          }
        }
        else if (fstreq(std::string(_c32), std::string("MeCHO     ")) || fstreq(std::string(_c32), std::string("EtCHO     ")) || fstreq(std::string(_c32), std::string("MACR      ")) || fstreq(std::string(_c32), std::string("NALD      ")) || fstreq(std::string(_c32), std::string("HOCH2CHO  ")) || fstreq(std::string(_c32), std::string("CARB14    ")) || fstreq(std::string(_c32), std::string("CARB17    ")) || fstreq(std::string(_c32), std::string("CARB11A   ")) || fstreq(std::string(_c32), std::string("UCARB10   ")) || fstreq(std::string(_c32), std::string("CARB15    ")) || fstreq(std::string(_c32), std::string("UCARB12   ")) || fstreq(std::string(_c32), std::string("UDCARB8   ")) || fstreq(std::string(_c32), std::string("UDCARB11  ")) || fstreq(std::string(_c32), std::string("UDCARB14  ")) || fstreq(std::string(_c32), std::string("TNCARB26  ")) || fstreq(std::string(_c32), std::string("TNCARB10  ")) || fstreq(std::string(_c32), std::string("TNCARB12  ")) || fstreq(std::string(_c32), std::string("TNCARB11  ")) || fstreq(std::string(_c32), std::string("CCARB12   ")) || fstreq(std::string(_c32), std::string("TNCARB15  ")) || fstreq(std::string(_c32), std::string("TXCARB24  ")) || fstreq(std::string(_c32), std::string("TXCARB22  ")) || fstreq(std::string(_c32), std::string("UDCARB17  ")) || fstreq(std::string(_c32), std::string("NOA       ")) || fstreq(std::string(_c32), std::string("NUCARB12  ")) || fstreq(std::string(_c32), std::string("ANHY      "))) {
          if (l_fix_improve_drydep) {
            rsurf((rsurf.lb(1) + 0), n) = 5825.2;
            rsurf((rsurf.lb(1) + 1), n) = 4660.3;
            rsurf((rsurf.lb(1) + 2), n) = 7100.6;
            rsurf((rsurf.lb(1) + 3), n) = 6185.6;
            rsurf((rsurf.lb(1) + 4), n) = 7164.8;
            rsurf((rsurf.lb(1) + 5), n) = 8888.9;
            rsurf((rsurf.lb(1) + 6), n) = 40000.0;
            rsurf((rsurf.lb(1) + 7), n) = 12903.2;
            rsurf((rsurf.lb(1) + 8), n) = 40000.0;
          } else {
            rsurf((rsurf.lb(1) + 0), n) = 1200.0;
            rsurf((rsurf.lb(1) + 1), n) = 1200.0;
            rsurf((rsurf.lb(1) + 2), n) = 1200.0;
            rsurf((rsurf.lb(1) + 3), n) = 1200.0;
            rsurf((rsurf.lb(1) + 4), n) = 1000.0;
            rsurf((rsurf.lb(1) + 5), n) = 2400.0;
            rsurf((rsurf.lb(1) + 6), n) = r_null;
            rsurf((rsurf.lb(1) + 7), n) = r_null;
            rsurf((rsurf.lb(1) + 8), n) = r_null;
          }
        }
        else if (fstreq(std::string(_c32), std::string("MGLY      ")) || fstreq(std::string(_c32), std::string("CARB3     ")) || fstreq(std::string(_c32), std::string("CARB6     ")) || fstreq(std::string(_c32), std::string("CARB9     ")) || fstreq(std::string(_c32), std::string("CARB12    "))) {
          if (l_fix_improve_drydep) {
            rsurf((rsurf.lb(1) + 0), n) = 12001.2;
            rsurf((rsurf.lb(1) + 1), n) = 13086.3;
            rsurf((rsurf.lb(1) + 2), n) = 20979.0;
            rsurf((rsurf.lb(1) + 3), n) = 19607.8;
            rsurf((rsurf.lb(1) + 4), n) = 19091.9;
            rsurf((rsurf.lb(1) + 5), n) = 18072.3;
            rsurf((rsurf.lb(1) + 6), n) = 14888.3;
            rsurf((rsurf.lb(1) + 7), n) = 21352.3;
            rsurf((rsurf.lb(1) + 8), n) = 21505.4;
          } else {
            rsurf((rsurf.lb(1) + 0), n) = 1200.0;
            rsurf((rsurf.lb(1) + 1), n) = 1200.0;
            rsurf((rsurf.lb(1) + 2), n) = 1200.0;
            rsurf((rsurf.lb(1) + 3), n) = 1200.0;
            rsurf((rsurf.lb(1) + 4), n) = 1000.0;
            rsurf((rsurf.lb(1) + 5), n) = 2400.0;
            rsurf((rsurf.lb(1) + 6), n) = r_null;
            rsurf((rsurf.lb(1) + 7), n) = r_null;
            rsurf((rsurf.lb(1) + 8), n) = r_null;
          }
        }
        else if (fstreq(std::string(_c32), std::string("DMSO      ")) || fstreq(std::string(_c32), std::string("Monoterp  ")) || fstreq(std::string(_c32), std::string("APINENE   ")) || fstreq(std::string(_c32), std::string("BPINENE   "))) {
          for (int _i74 = rsurf.lb(1); _i74 <= rsurf.ub(1); ++_i74)
            rsurf(_i74, n) = r_null_tile((_i74 - (rsurf.lb(1)) + (r_null_tile.lb(1))));
        }
        else {
          n_nosurf = (n_nosurf + 1);
          if ((first && (printstatus == prstatus_diag))) {
            throw std::runtime_error("ukca_surfddr: lines 853-855 not ported (not run in the BOMEX reference)");
          }
        }
        }
      } }
      if ((first && (n_nosurf > 0))) {
        throw std::runtime_error("ukca_surfddr: lines 861-864 not ported (not run in the BOMEX reference)");
      }
    }
    else if (_c30 == 13 || _c30 == 17 || _c30 == 27) {
      throw std::runtime_error("ukca_surfddr: lines 872-1007 not ported (not run in the BOMEX reference)");
    }
    else {
      errcode = 319;
      throw std::runtime_error("ukca_surfddr: error exit (ereport)");
    }
    }
    { const auto _c75 = ntype;
    if (_c75 == 13) {
      throw std::runtime_error("ukca_surfddr: lines 1022-1112 not ported (not run in the BOMEX reference)");
    }
    else if (_c75 == 17 || _c75 == 27) {
      { const int _e76 = ndepd;
      for (n = 1; n <= _e76; ++n) {
        throw std::runtime_error("ukca_surfddr: lines 1118-1228 not ported (not run in the BOMEX reference)");
      } }
    }
    }
    if ((ntype == 27)) {
      throw std::runtime_error("ukca_surfddr: lines 1235-1328 not ported (not run in the BOMEX reference)");
    }
    first = false;
  }
  for (int _i78 = 1; _i78 <= rows; ++_i78)
    for (int _i77 = 1; _i77 <= row_length; ++_i77)
      o3_stom_frac(_i77, _i78) = 0.0;
  { const int _e79 = ntype;
  for (n = 1; n <= _e79; ++n) {
    { const int _e80 = rows;
    for (k = 1; k <= _e80; ++k) {
      { const int _e81 = row_length;
      for (i = 1; i <= _e81; ++i) {
        todo(i, k, n) = ((gsf(i, k, n) > min_tile_frac));
      } }
    } }
  } }
  for (int _i83 = 1; _i83 <= rows; ++_i83)
    for (int _i82 = 1; _i82 <= row_length; ++_i82)
      microb(_i82, _i83) = (((rh(_i82, _i83) > 0.4) && (t0(_i82, _i83) > 278.0)));
  { const int _e84 = ntype;
  for (n = 1; n <= _e84; ++n) {
    { const int _e85 = rows;
    for (k = 1; k <= _e85; ++k) {
      { const int _e86 = row_length;
      for (i = 1; i <= _e86; ++i) {
        p_surf1 = p0(i, k);
        t_surf1 = t0(i, k);
        ustar = u_s(i, k);
        sst = t0(i, k);
        if (todo(i, k, n)) {
          { const int _e87 = ndepd;
          for (j = 1; j <= _e87; ++j) {
            rc(i, k, n, j) = rsurf(n, j);
            if (ukca_config.l_ukca_ddepo3_ocean) {
              throw std::runtime_error("ukca_surfddr: lines 1374-1396 not ported (not run in the BOMEX reference)");
            }
          } }
        } else {
          { const int _e88 = ndepd;
          for (j = 1; j <= _e88; ++j) {
            rc(i, k, n, j) = r_null;
          } }
        }
      } }
    } }
  } }
  { const int _e89 = npft;
  for (n = 1; n <= _e89; ++n) {
    { const int _e90 = rows;
    for (k = 1; k <= _e90; ++k) {
      { const int _e91 = row_length;
      for (i = 1; i <= _e91; ++i) {
        if ((todo(i, k, n) && (stcon(i, k, n) > glmin))) {
          r_stom(i, k, n, r_stom_no2) = ((1.5 * dif(r_stom_no2)) / stcon(i, k, n));
          r_stom(i, k, n, r_stom_o3) = (dif(r_stom_o3) / stcon(i, k, n));
          r_stom(i, k, n, r_stom_pan) = (dif(r_stom_pan) / stcon(i, k, n));
          r_stom(i, k, n, r_stom_so2) = (dif(r_stom_so2) / stcon(i, k, n));
          r_stom(i, k, n, r_stom_nh3) = (dif(r_stom_nh3) / stcon(i, k, n));
        } else {
          r_stom(i, k, n, r_stom_no2) = r_null;
          r_stom(i, k, n, r_stom_o3) = r_null;
          r_stom(i, k, n, r_stom_pan) = r_null;
          r_stom(i, k, n, r_stom_so2) = r_null;
          r_stom(i, k, n, r_stom_nh3) = r_null;
        }
      } }
    } }
  } }
  { const int _e92 = ndepd;
  for (j = 1; j <= _e92; ++j) {
    if ((fstreq(std::string(speci(nldepd(j))), std::string("O3        ")))) {
      { const int _e93 = rows;
      for (k = 1; k <= _e93; ++k) {
        { const int _e94 = row_length;
        for (i = 1; i <= _e94; ++i) {
          if ((smr(i, k) > soil_moist_thresh)) {
            { const int _e95 = npft;
            for (n = 1; n <= _e95; ++n) {
              if (todo(i, k, n)) rc(i, k, n, j) = r_wet_o3;
            } }
            if (todo(i, k, soil)) rc(i, k, soil, j) = r_wet_o3;
          }
        } }
        if ((((!l_fix_ukca_h2dd_x)) || ((ntype == 9)))) {
          if (l_fix_ukca_h2dd_x) {
            n = shrub;
          } else {
            n = npft;
          }
          { const int _e96 = row_length;
          for (i = 1; i <= _e96; ++i) {
            if ((sinlat(i, k) > tundra_s_limit)) {
              if (todo(i, k, n)) rc(i, k, n, j) = r_tundra(r_tundra_o3);
            }
          } }
        } else if (((((ntype == 13)) || ((ntype == 17))) || ((ntype == 27)))) {
          throw std::runtime_error("ukca_surfddr: lines 1463-1469 not ported (not run in the BOMEX reference)");
        } else {
          throw std::runtime_error("ukca_surfddr: lines 1472-1477 not ported (not run in the BOMEX reference)");
        }
        { const int _e97 = row_length;
        for (i = 1; i <= _e97; ++i) {
          if ((sinlat(i, k) > tundra_s_limit)) {
            if (todo(i, k, soil)) rc(i, k, soil, j) = r_tundra(r_tundra_o3);
          }
        } }
        { const int _e98 = npft;
        for (n = 1; n <= _e98; ++n) {
          { const int _e99 = row_length;
          for (i = 1; i <= _e99; ++i) {
            if ((todo(i, k, n) && (lai_ft(i, k, n) > 0.0))) {
              r_cut_o3(i, n) = (cuticle_o3 / lai_ft(i, k, n));
            } else {
              r_cut_o3(i, n) = r_null;
            }
          } }
        } }
        { const int _e100 = npft;
        for (n = 1; n <= _e100; ++n) {
          { const int _e101 = row_length;
          for (i = 1; i <= _e101; ++i) {
            if (todo(i, k, n)) {
              rr = ((((1.0 / r_stom(i, k, n, r_stom_o3))) + ((1.0 / r_cut_o3(i, n)))) + ((1.0 / rc(i, k, n, j))));
              rc(i, k, n, j) = (1.0 / rr);
              o3_stom_frac(i, k) = (o3_stom_frac(i, k) + (gsf(i, k, n) / ((rr * r_stom(i, k, n, r_stom_o3)))));
            }
          } }
        } }
      } }
    } else if ((fstreq(std::string(speci(nldepd(j))), std::string("SO2       ")))) {
      if (ukca_config.l_ukca_dry_dep_so2wet) {
        if ((soil > 0)) {
          { const int _e102 = rows;
          for (k = 1; k <= _e102; ++k) {
            { const int _e103 = row_length;
            for (i = 1; i <= _e103; ++i) {
              if (((smr(i, k) > soil_moist_thresh) || (surf_wetness(i, k) > tol))) {
                if ((t0tile(i, k, soil) > minus1degc)) {
                  if (todo(i, k, soil)) {
                    rc(i, k, soil, j) = r_wet_so2;
                  }
                }
              }
            } }
          } }
        }
        { const int _e104 = npft;
        for (n = 1; n <= _e104; ++n) {
          { const int _e105 = rows;
          for (k = 1; k <= _e105; ++k) {
            { const int _e106 = row_length;
            for (i = 1; i <= _e106; ++i) {
              if (todo(i, k, n)) {
                if (((smr(i, k) > soil_moist_thresh) || (surf_wetness(i, k) > tol))) {
                  if ((t0tile(i, k, n) > minus1degc)) {
                    rc(i, k, n, j) = r_wet_so2;
                  }
                }
                if ((lai_ft(i, k, n) > tol)) {
                  if ((t0tile(i, k, n) >= minus1degc)) {
                    if (((smr(i, k) > soil_moist_thresh) || (surf_wetness(i, k) > tol))) {
                      r_cut_so2 = r_wet_so2;
                    } else {
                      if ((((n == c3_crop)) || ((n == c4_crop)))) {
                        r_cut_so2 = rc(i, k, n, j);
                      } else {
                        if ((rh(i, k) < rh_thresh)) {
                          r_cut_so2 = (so2con1 * std::exp((so2con3 * rh(i, k))));
                        } else {
                          r_cut_so2 = (so2con2 * std::exp((so2con4 * rh(i, k))));
                        }
                      }
                      r_cut_so2 = fmax2(r_wet_so2, fmin2(r_dry_so2, r_cut_so2));
                    }
                  } else if ((t0tile(i, k, n) >= minus5degc)) {
                    r_cut_so2 = r_cut_so2_5to_1;
                  } else {
                    r_cut_so2 = r_cut_so2_5degc;
                  }
                } else {
                  r_cut_so2 = r_null;
                }
                rr = ((((1.0 / r_stom(i, k, n, r_stom_so2))) + ((1.0 / r_cut_so2))) + ((1.0 / rc(i, k, n, j))));
                rc(i, k, n, j) = (1.0 / rr);
              }
            } }
          } }
        } }
      }
    } else if ((fstreq(std::string(speci(nldepd(j))), std::string("NO2       ")))) {
      { const int _e107 = rows;
      for (k = 1; k <= _e107; ++k) {
        if ((((!l_fix_ukca_h2dd_x)) || ((ntype == 9)))) {
          if (l_fix_ukca_h2dd_x) {
            n = shrub;
          } else {
            n = npft;
          }
          { const int _e108 = row_length;
          for (i = 1; i <= _e108; ++i) {
            if ((sinlat(i, k) > tundra_s_limit)) {
              if (todo(i, k, n)) rc(i, k, n, j) = r_tundra(r_tundra_no2);
            }
          } }
        } else if (((((ntype == 13)) || ((ntype == 17))) || ((ntype == 27)))) {
          throw std::runtime_error("ukca_surfddr: lines 1632-1638 not ported (not run in the BOMEX reference)");
        } else {
          throw std::runtime_error("ukca_surfddr: lines 1641-1646 not ported (not run in the BOMEX reference)");
        }
        { const int _e109 = row_length;
        for (i = 1; i <= _e109; ++i) {
          if ((sinlat(i, k) > tundra_s_limit)) {
            if (todo(i, k, soil)) rc(i, k, soil, j) = r_tundra(r_tundra_no2);
          }
        } }
        { const int _e110 = npft;
        for (n = 1; n <= _e110; ++n) {
          { const int _e111 = row_length;
          for (i = 1; i <= _e111; ++i) {
            if (todo(i, k, n)) {
              rr = (((1.0 / r_stom(i, k, n, r_stom_no2))) + ((1.0 / rc(i, k, n, j))));
              rc(i, k, n, j) = (1.0 / rr);
            }
          } }
        } }
      } }
    } else if ((fstreq(std::string(speci(nldepd(j))), std::string("PAN       ")))) {
      { const int _e112 = rows;
      for (k = 1; k <= _e112; ++k) {
        if ((((!l_fix_ukca_h2dd_x)) || ((ntype == 9)))) {
          if (l_fix_ukca_h2dd_x) {
            n = shrub;
          } else {
            n = npft;
          }
          { const int _e113 = row_length;
          for (i = 1; i <= _e113; ++i) {
            if ((sinlat(i, k) > tundra_s_limit)) {
              if (todo(i, k, n)) rc(i, k, n, j) = r_tundra(r_tundra_pan);
            }
          } }
        } else if (((((ntype == 13)) || ((ntype == 17))) || ((ntype == 27)))) {
          throw std::runtime_error("ukca_surfddr: lines 1689-1695 not ported (not run in the BOMEX reference)");
        } else {
          throw std::runtime_error("ukca_surfddr: lines 1698-1703 not ported (not run in the BOMEX reference)");
        }
        { const int _e114 = row_length;
        for (i = 1; i <= _e114; ++i) {
          if ((sinlat(i, k) > tundra_s_limit)) {
            if (todo(i, k, soil)) rc(i, k, soil, j) = r_tundra(r_tundra_pan);
          }
        } }
        { const int _e115 = npft;
        for (n = 1; n <= _e115; ++n) {
          { const int _e116 = row_length;
          for (i = 1; i <= _e116; ++i) {
            if (todo(i, k, n)) {
              rr = (((1.0 / r_stom(i, k, n, r_stom_pan))) + ((1.0 / rc(i, k, n, j))));
              rc(i, k, n, j) = (1.0 / rr);
            }
          } }
        } }
      } }
    } else if ((fstreq(std::string(speci(nldepd(j))), std::string("PPAN      ")))) {
      { const int _e117 = rows;
      for (k = 1; k <= _e117; ++k) {
        if ((((!l_fix_ukca_h2dd_x)) || ((ntype == 9)))) {
          if (l_fix_ukca_h2dd_x) {
            n = shrub;
          } else {
            n = npft;
          }
          { const int _e118 = row_length;
          for (i = 1; i <= _e118; ++i) {
            if ((sinlat(i, k) > tundra_s_limit)) {
              if (todo(i, k, n)) rc(i, k, n, j) = r_tundra(r_tundra_pan);
            }
          } }
        } else if (((((ntype == 13)) || ((ntype == 17))) || ((ntype == 27)))) {
          throw std::runtime_error("ukca_surfddr: lines 1746-1752 not ported (not run in the BOMEX reference)");
        } else {
          throw std::runtime_error("ukca_surfddr: lines 1755-1760 not ported (not run in the BOMEX reference)");
        }
        { const int _e119 = row_length;
        for (i = 1; i <= _e119; ++i) {
          if ((sinlat(i, k) > tundra_s_limit)) {
            if (todo(i, k, soil)) rc(i, k, soil, j) = r_tundra(r_tundra_pan);
          }
        } }
        { const int _e120 = npft;
        for (n = 1; n <= _e120; ++n) {
          { const int _e121 = row_length;
          for (i = 1; i <= _e121; ++i) {
            if (todo(i, k, n)) {
              rr = (((1.0 / r_stom(i, k, n, r_stom_pan))) + ((1.0 / rc(i, k, n, j))));
              rc(i, k, n, j) = (1.0 / rr);
            }
          } }
        } }
      } }
    } else if ((fstreq(std::string(speci(nldepd(j))), std::string("MPAN      ")))) {
      { const int _e122 = rows;
      for (k = 1; k <= _e122; ++k) {
        if ((((!l_fix_ukca_h2dd_x)) || ((ntype == 9)))) {
          if (l_fix_ukca_h2dd_x) {
            n = shrub;
          } else {
            n = npft;
          }
          { const int _e123 = row_length;
          for (i = 1; i <= _e123; ++i) {
            if ((sinlat(i, k) > tundra_s_limit)) {
              if (todo(i, k, n)) rc(i, k, n, j) = r_tundra(r_tundra_pan);
            }
          } }
        } else if (((((ntype == 13)) || ((ntype == 17))) || ((ntype == 27)))) {
          throw std::runtime_error("ukca_surfddr: lines 1804-1810 not ported (not run in the BOMEX reference)");
        } else {
          throw std::runtime_error("ukca_surfddr: lines 1813-1818 not ported (not run in the BOMEX reference)");
        }
        { const int _e124 = row_length;
        for (i = 1; i <= _e124; ++i) {
          if ((sinlat(i, k) > tundra_s_limit)) {
            if (todo(i, k, soil)) rc(i, k, soil, j) = r_tundra(r_tundra_pan);
          }
        } }
        { const int _e125 = npft;
        for (n = 1; n <= _e125; ++n) {
          { const int _e126 = row_length;
          for (i = 1; i <= _e126; ++i) {
            if (todo(i, k, n)) {
              rr = (((1.0 / r_stom(i, k, n, r_stom_pan))) + ((1.0 / rc(i, k, n, j))));
              rc(i, k, n, j) = (1.0 / rr);
            }
          } }
        } }
      } }
    } else if ((fstreq(std::string(speci(nldepd(j))), std::string("ONITU     ")))) {
      throw std::runtime_error("ukca_surfddr: lines 1844-1896 not ported (not run in the BOMEX reference)");
    } else if ((fstreq(std::string(speci(nldepd(j))), std::string("H2        ")))) {
      throw std::runtime_error("ukca_surfddr: lines 1902-2198 not ported (not run in the BOMEX reference)");
    } else if ((fstreq(std::string(speci(nldepd(j))), std::string("CH4       ")))) {
      throw std::runtime_error("ukca_surfddr: lines 2207-2525 not ported (not run in the BOMEX reference)");
    } else if ((fstreq(std::string(speci(nldepd(j))), std::string("CO        ")))) {
      if ((((!l_fix_ukca_h2dd_x)) || ((ntype == 9)))) {
        if (l_fix_ukca_h2dd_x) {
          n = shrub;
        } else {
          n = npft;
        }
        { const int _e127 = rows;
        for (k = 1; k <= _e127; ++k) {
          { const int _e128 = row_length;
          for (i = 1; i <= _e128; ++i) {
            if (((sinlat(i, k) > tundra_s_limit) && microb(i, k))) {
              if (todo(i, k, n)) rc(i, k, n, j) = r_tundra(r_tundra_co);
            }
          } }
        } }
      } else if (((((ntype == 13)) || ((ntype == 17))) || ((ntype == 27)))) {
        throw std::runtime_error("ukca_surfddr: lines 2548-2556 not ported (not run in the BOMEX reference)");
      } else {
        throw std::runtime_error("ukca_surfddr: lines 2559-2564 not ported (not run in the BOMEX reference)");
      }
      { const int _e129 = rows;
      for (k = 1; k <= _e129; ++k) {
        { const int _e130 = row_length;
        for (i = 1; i <= _e130; ++i) {
          if (((sinlat(i, k) > tundra_s_limit) && microb(i, k))) {
            if (todo(i, k, soil)) rc(i, k, soil, j) = r_tundra(r_tundra_co);
          }
        } }
      } }
    } else if ((((((fstreq(std::string(speci(nldepd(j))), std::string("HNO3      "))) || (fstreq(std::string(speci(nldepd(j))), std::string("HONO2     ")))) || (fstreq(std::string(speci(nldepd(j))), std::string("ISON      "))))) || (((((((fstreq(std::string(speci(nldepd(j))), std::string("HCl       "))) || (fstreq(std::string(speci(nldepd(j))), std::string("HOCl      ")))) || (fstreq(std::string(speci(nldepd(j))), std::string("HBr       ")))) || (fstreq(std::string(speci(nldepd(j))), std::string("HOBr      "))))) && (l_fix_improve_drydep))))) {
      if ((((!l_fix_ukca_h2dd_x)) || (((((ntype == 9)) || ((ntype == 13))) || ((ntype == 17)))))) {
        if (l_fix_ukca_h2dd_x) {
          n = ice;
        } else {
          n = ntype;
        }
        { const int _e131 = rows;
        for (k = 1; k <= _e131; ++k) {
          { const int _e132 = row_length;
          for (i = 1; i <= _e132; ++i) {
            if (todo(i, k, n)) {
              ts = fmax2(t0tile(i, k, n), 252.0);
              rr = (hno3dd_ice(third_term) + ((ts * ((hno3dd_ice(second_term) + ((ts * hno3dd_ice(first_term))))))));
              rc(i, k, n, j) = fmax2(rr, 10.0);
            }
          } }
        } }
      } else if ((ntype == 27)) {
        throw std::runtime_error("ukca_surfddr: lines 2614-2630 not ported (not run in the BOMEX reference)");
      } else {
        throw std::runtime_error("ukca_surfddr: lines 2633-2638 not ported (not run in the BOMEX reference)");
      }
    } else if ((((((((fstreq(std::string(speci(nldepd(j))), std::string("ORGNIT    "))) || (fstreq(std::string(speci(nldepd(j))), std::string("BSOA      ")))) || (fstreq(std::string(speci(nldepd(j))), std::string("ASOA      ")))) || (fstreq(std::string(speci(nldepd(j))), std::string("ISOSOA    "))))) || (((fstreq(std::string(speci(nldepd(j))), std::string("Sec_Org   "))) && (l_fix_improve_drydep)))) || (((fstreq(std::string(speci(nldepd(j))), std::string("SEC_ORG_I "))) && (l_fix_improve_drydep))))) {
      { const int _e133 = urban;
      for (n = 1; n <= _e133; ++n) {
        { const int _e134 = rows;
        for (k = 1; k <= _e134; ++k) {
          { const int _e135 = row_length;
          for (i = 1; i <= _e135; ++i) {
            if (((so4_vd(i, k) > 0.0) && (gsf(i, k, n) > 0.0))) {
              rr = (1.0 / so4_vd(i, k));
              rc(i, k, n, j) = rr;
            }
          } }
        } }
      } }
      n = soil;
      { const int _e136 = rows;
      for (k = 1; k <= _e136; ++k) {
        { const int _e137 = row_length;
        for (i = 1; i <= _e137; ++i) {
          if (((so4_vd(i, k) > 0.0) && (gsf(i, k, n) > 0.0))) {
            rr = (1.0 / so4_vd(i, k));
            rc(i, k, n, j) = rr;
          }
        } }
      } }
    }
  } }
  return;
}

}  // namespace lfric::physics::uk
