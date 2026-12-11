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
          throw std::runtime_error("ukca_surfddr: lines 629-635 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("NO2       ")) || fstreq(std::string(_c32), std::string("NO3       "))) {
          throw std::runtime_error("ukca_surfddr: lines 638-644 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("NO        "))) {
          throw std::runtime_error("ukca_surfddr: lines 646-652 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("HNO3      ")) || fstreq(std::string(_c32), std::string("HONO2     ")) || fstreq(std::string(_c32), std::string("B2ndry    ")) || fstreq(std::string(_c32), std::string("A2ndry    ")) || fstreq(std::string(_c32), std::string("N2O5      "))) {
          throw std::runtime_error("ukca_surfddr: lines 654-658 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("HNO4      ")) || fstreq(std::string(_c32), std::string("HO2NO2    "))) {
          throw std::runtime_error("ukca_surfddr: lines 660-664 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("ISON      ")) || fstreq(std::string(_c32), std::string("HOC2H4NO3 ")) || fstreq(std::string(_c32), std::string("RTX24NO3  ")) || fstreq(std::string(_c32), std::string("RN9NO3    ")) || fstreq(std::string(_c32), std::string("RN12NO3   ")) || fstreq(std::string(_c32), std::string("RN15NO3   ")) || fstreq(std::string(_c32), std::string("RN18NO3   ")) || fstreq(std::string(_c32), std::string("RU14NO3   ")) || fstreq(std::string(_c32), std::string("RTN28NO3  ")) || fstreq(std::string(_c32), std::string("RTN25NO3  ")) || fstreq(std::string(_c32), std::string("RTX28NO3  ")) || fstreq(std::string(_c32), std::string("RTX22NO3  ")) || fstreq(std::string(_c32), std::string("RA22NO3   ")) || fstreq(std::string(_c32), std::string("RA25NO3   ")) || fstreq(std::string(_c32), std::string("RTN23NO3  ")) || fstreq(std::string(_c32), std::string("RU12NO3   ")) || fstreq(std::string(_c32), std::string("RU10NO3   ")) || fstreq(std::string(_c32), std::string("RA13NO3   ")) || fstreq(std::string(_c32), std::string("RA16NO3   ")) || fstreq(std::string(_c32), std::string("RA19NO3   "))) {
          throw std::runtime_error("ukca_surfddr: lines 672-677 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("HCl       ")) || fstreq(std::string(_c32), std::string("HOCl      ")) || fstreq(std::string(_c32), std::string("HBr       ")) || fstreq(std::string(_c32), std::string("HOBr      "))) {
          throw std::runtime_error("ukca_surfddr: lines 679-683 not ported (not run in the BOMEX reference)");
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
            for (int _i34 = rsurf.lb(1); _i34 <= rsurf.ub(1); ++_i34)
              rsurf(_i34, n) = r_null_tile((_i34 - (rsurf.lb(1)) + (r_null_tile.lb(1))));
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
            for (int _i36 = rsurf.lb(1); _i36 <= rsurf.ub(1); ++_i36)
              rsurf(_i36, n) = tenpointzero((_i36 - (rsurf.lb(1)) + (tenpointzero.lb(1))));
          }
        }
        else if (fstreq(std::string(_c32), std::string("CH3OOH    ")) || fstreq(std::string(_c32), std::string("MeOOH     ")) || fstreq(std::string(_c32), std::string("C2H5OOH   ")) || fstreq(std::string(_c32), std::string("EtOOH     ")) || fstreq(std::string(_c32), std::string("n_C3H7OOH ")) || fstreq(std::string(_c32), std::string("i_C3H7OOH ")) || fstreq(std::string(_c32), std::string("n-PrOOH   ")) || fstreq(std::string(_c32), std::string("i-PrOOH   ")) || fstreq(std::string(_c32), std::string("MeCOCH2OOH")) || fstreq(std::string(_c32), std::string("ISOOH     ")) || fstreq(std::string(_c32), std::string("MACROOH   ")) || fstreq(std::string(_c32), std::string("MeCO3H    ")) || fstreq(std::string(_c32), std::string("MeCO2H    ")) || fstreq(std::string(_c32), std::string("HCOOH     ")) || fstreq(std::string(_c32), std::string("PropeOOH  ")) || fstreq(std::string(_c32), std::string("MEKOOH    ")) || fstreq(std::string(_c32), std::string("ALKAOOH   ")) || fstreq(std::string(_c32), std::string("AROMOOH   ")) || fstreq(std::string(_c32), std::string("BSVOC1    ")) || fstreq(std::string(_c32), std::string("BSVOC2    ")) || fstreq(std::string(_c32), std::string("ASVOC1    ")) || fstreq(std::string(_c32), std::string("ASVOC2    ")) || fstreq(std::string(_c32), std::string("ISOSVOC1  ")) || fstreq(std::string(_c32), std::string("ISOSVOC2  ")) || fstreq(std::string(_c32), std::string("s-BuOOH   ")) || fstreq(std::string(_c32), std::string("MVKOOH    ")) || fstreq(std::string(_c32), std::string("HACET     ")) || fstreq(std::string(_c32), std::string("EtCO3H    ")) || fstreq(std::string(_c32), std::string("HOCH2CO3H ")) || fstreq(std::string(_c32), std::string("RCOOH25   ")) || fstreq(std::string(_c32), std::string("HOC2H4OOH ")) || fstreq(std::string(_c32), std::string("RN10OOH   ")) || fstreq(std::string(_c32), std::string("RN13OOH   ")) || fstreq(std::string(_c32), std::string("RN16OOH   ")) || fstreq(std::string(_c32), std::string("RN19OOH   ")) || fstreq(std::string(_c32), std::string("RN8OOH    ")) || fstreq(std::string(_c32), std::string("RN11OOH   ")) || fstreq(std::string(_c32), std::string("RN14OOH   ")) || fstreq(std::string(_c32), std::string("RN17OOH   ")) || fstreq(std::string(_c32), std::string("RU14OOH   ")) || fstreq(std::string(_c32), std::string("RU12OOH   ")) || fstreq(std::string(_c32), std::string("RU10OOH   ")) || fstreq(std::string(_c32), std::string("NRU14OOH  ")) || fstreq(std::string(_c32), std::string("NRU12OOH  ")) || fstreq(std::string(_c32), std::string("RN9OOH    ")) || fstreq(std::string(_c32), std::string("RN12OOH   ")) || fstreq(std::string(_c32), std::string("RN15OOH   ")) || fstreq(std::string(_c32), std::string("RN18OOH   ")) || fstreq(std::string(_c32), std::string("NRN6OOH   ")) || fstreq(std::string(_c32), std::string("NRN9OOH   ")) || fstreq(std::string(_c32), std::string("NRN12OOH  ")) || fstreq(std::string(_c32), std::string("RA13OOH   ")) || fstreq(std::string(_c32), std::string("RA16OOH   ")) || fstreq(std::string(_c32), std::string("RA19OOH   ")) || fstreq(std::string(_c32), std::string("RTN28OOH  ")) || fstreq(std::string(_c32), std::string("NRTN28OOH ")) || fstreq(std::string(_c32), std::string("RTN26OOH  ")) || fstreq(std::string(_c32), std::string("RTN25OOH  ")) || fstreq(std::string(_c32), std::string("RTN24OOH  ")) || fstreq(std::string(_c32), std::string("RTN23OOH  ")) || fstreq(std::string(_c32), std::string("RTN14OOH  ")) || fstreq(std::string(_c32), std::string("RTN10OOH  ")) || fstreq(std::string(_c32), std::string("RTX28OOH  ")) || fstreq(std::string(_c32), std::string("RTX24OOH  ")) || fstreq(std::string(_c32), std::string("RTX22OOH  ")) || fstreq(std::string(_c32), std::string("NRTX28OOH ")) || fstreq(std::string(_c32), std::string("CARB7     ")) || fstreq(std::string(_c32), std::string("CARB10    ")) || fstreq(std::string(_c32), std::string("CARB13    ")) || fstreq(std::string(_c32), std::string("CARB16    ")) || fstreq(std::string(_c32), std::string("RA22OOH   ")) || fstreq(std::string(_c32), std::string("RA25OOH   ")) || fstreq(std::string(_c32), std::string("HPUCARB12 ")) || fstreq(std::string(_c32), std::string("DHPCARB9  ")) || fstreq(std::string(_c32), std::string("DHPR12OOH"))) {
          for (int _i37 = rsurf.lb(1); _i37 <= rsurf.ub(1); ++_i37)
            rsurf(_i37, n) = rooh((_i37 - (rsurf.lb(1)) + (rooh.lb(1))));
        }
        else if (fstreq(std::string(_c32), std::string("PAN       ")) || fstreq(std::string(_c32), std::string("PPAN      ")) || fstreq(std::string(_c32), std::string("PHAN      ")) || fstreq(std::string(_c32), std::string("RU12PAN   ")) || fstreq(std::string(_c32), std::string("RTN26PAN  "))) {
          throw std::runtime_error("ukca_surfddr: lines 723-729 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("MPAN      "))) {
          throw std::runtime_error("ukca_surfddr: lines 731-737 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("OnitU     "))) {
          throw std::runtime_error("ukca_surfddr: lines 739-745 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("NH3       "))) {
          throw std::runtime_error("ukca_surfddr: lines 747-752 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("CO        "))) {
          throw std::runtime_error("ukca_surfddr: lines 754-760 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("CH4       "))) {
          throw std::runtime_error("ukca_surfddr: lines 763-767 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("HONO      "))) {
          for (int _i38 = rsurf.lb(1); _i38 <= rsurf.ub(1); ++_i38)
            rsurf(_i38, n) = r_null_tile((_i38 - (rsurf.lb(1)) + (r_null_tile.lb(1))));
        }
        else if (fstreq(std::string(_c32), std::string("H2        "))) {
          for (int _i39 = rsurf.lb(1); _i39 <= rsurf.ub(1); ++_i39)
            rsurf(_i39, n) = r_null_tile((_i39 - (rsurf.lb(1)) + (r_null_tile.lb(1))));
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
          for (int _i41 = rsurf.lb(1); _i41 <= rsurf.ub(1); ++_i41)
            rsurf(_i41, n) = aerosol((_i41 - (rsurf.lb(1)) + (aerosol.lb(1))));
        }
        else if (fstreq(std::string(_c32), std::string("ORGNIT    "))) {
          throw std::runtime_error("ukca_surfddr: lines 791-796 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("Sec_Org   ")) || fstreq(std::string(_c32), std::string("SEC_ORG_I "))) {
          if (l_fix_improve_drydep) {
            for (int _i42 = rsurf.lb(1); _i42 <= rsurf.ub(1); ++_i42)
              rsurf(_i42, n) = aerosol((_i42 - (rsurf.lb(1)) + (aerosol.lb(1))));
          } else {
            for (int _i43 = rsurf.lb(1); _i43 <= rsurf.ub(1); ++_i43)
              rsurf(_i43, n) = r_null_tile((_i43 - (rsurf.lb(1)) + (r_null_tile.lb(1))));
          }
        }
        else if (fstreq(std::string(_c32), std::string("HCHO      "))) {
          throw std::runtime_error("ukca_surfddr: lines 804-810 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("MeOH      ")) || fstreq(std::string(_c32), std::string("EtOH      ")) || fstreq(std::string(_c32), std::string("i-PrOH    ")) || fstreq(std::string(_c32), std::string("n-PrOH    ")) || fstreq(std::string(_c32), std::string("AROH14    ")) || fstreq(std::string(_c32), std::string("ARNOH14   ")) || fstreq(std::string(_c32), std::string("AROH17    ")) || fstreq(std::string(_c32), std::string("ARNOH17   ")) || fstreq(std::string(_c32), std::string("IEPOX     ")) || fstreq(std::string(_c32), std::string("HMML      ")) || fstreq(std::string(_c32), std::string("HUCARB9   ")) || fstreq(std::string(_c32), std::string("DHCARB9   "))) {
          throw std::runtime_error("ukca_surfddr: lines 815-820 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("MeCHO     ")) || fstreq(std::string(_c32), std::string("EtCHO     ")) || fstreq(std::string(_c32), std::string("MACR      ")) || fstreq(std::string(_c32), std::string("NALD      ")) || fstreq(std::string(_c32), std::string("HOCH2CHO  ")) || fstreq(std::string(_c32), std::string("CARB14    ")) || fstreq(std::string(_c32), std::string("CARB17    ")) || fstreq(std::string(_c32), std::string("CARB11A   ")) || fstreq(std::string(_c32), std::string("UCARB10   ")) || fstreq(std::string(_c32), std::string("CARB15    ")) || fstreq(std::string(_c32), std::string("UCARB12   ")) || fstreq(std::string(_c32), std::string("UDCARB8   ")) || fstreq(std::string(_c32), std::string("UDCARB11  ")) || fstreq(std::string(_c32), std::string("UDCARB14  ")) || fstreq(std::string(_c32), std::string("TNCARB26  ")) || fstreq(std::string(_c32), std::string("TNCARB10  ")) || fstreq(std::string(_c32), std::string("TNCARB12  ")) || fstreq(std::string(_c32), std::string("TNCARB11  ")) || fstreq(std::string(_c32), std::string("CCARB12   ")) || fstreq(std::string(_c32), std::string("TNCARB15  ")) || fstreq(std::string(_c32), std::string("TXCARB24  ")) || fstreq(std::string(_c32), std::string("TXCARB22  ")) || fstreq(std::string(_c32), std::string("UDCARB17  ")) || fstreq(std::string(_c32), std::string("NOA       ")) || fstreq(std::string(_c32), std::string("NUCARB12  ")) || fstreq(std::string(_c32), std::string("ANHY      "))) {
          throw std::runtime_error("ukca_surfddr: lines 832-838 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("MGLY      ")) || fstreq(std::string(_c32), std::string("CARB3     ")) || fstreq(std::string(_c32), std::string("CARB6     ")) || fstreq(std::string(_c32), std::string("CARB9     ")) || fstreq(std::string(_c32), std::string("CARB12    "))) {
          throw std::runtime_error("ukca_surfddr: lines 841-847 not ported (not run in the BOMEX reference)");
        }
        else if (fstreq(std::string(_c32), std::string("DMSO      ")) || fstreq(std::string(_c32), std::string("Monoterp  ")) || fstreq(std::string(_c32), std::string("APINENE   ")) || fstreq(std::string(_c32), std::string("BPINENE   "))) {
          for (int _i44 = rsurf.lb(1); _i44 <= rsurf.ub(1); ++_i44)
            rsurf(_i44, n) = r_null_tile((_i44 - (rsurf.lb(1)) + (r_null_tile.lb(1))));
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
    { const auto _c45 = ntype;
    if (_c45 == 13) {
      throw std::runtime_error("ukca_surfddr: lines 1022-1112 not ported (not run in the BOMEX reference)");
    }
    else if (_c45 == 17 || _c45 == 27) {
      { const int _e46 = ndepd;
      for (n = 1; n <= _e46; ++n) {
        throw std::runtime_error("ukca_surfddr: lines 1118-1228 not ported (not run in the BOMEX reference)");
      } }
    }
    }
    if ((ntype == 27)) {
      throw std::runtime_error("ukca_surfddr: lines 1235-1328 not ported (not run in the BOMEX reference)");
    }
    first = false;
  }
  for (int _i48 = 1; _i48 <= rows; ++_i48)
    for (int _i47 = 1; _i47 <= row_length; ++_i47)
      o3_stom_frac(_i47, _i48) = 0.0;
  { const int _e49 = ntype;
  for (n = 1; n <= _e49; ++n) {
    { const int _e50 = rows;
    for (k = 1; k <= _e50; ++k) {
      { const int _e51 = row_length;
      for (i = 1; i <= _e51; ++i) {
        todo(i, k, n) = ((gsf(i, k, n) > min_tile_frac));
      } }
    } }
  } }
  for (int _i53 = 1; _i53 <= rows; ++_i53)
    for (int _i52 = 1; _i52 <= row_length; ++_i52)
      microb(_i52, _i53) = (((rh(_i52, _i53) > 0.4) && (t0(_i52, _i53) > 278.0)));
  { const int _e54 = ntype;
  for (n = 1; n <= _e54; ++n) {
    { const int _e55 = rows;
    for (k = 1; k <= _e55; ++k) {
      { const int _e56 = row_length;
      for (i = 1; i <= _e56; ++i) {
        p_surf1 = p0(i, k);
        t_surf1 = t0(i, k);
        ustar = u_s(i, k);
        sst = t0(i, k);
        if (todo(i, k, n)) {
          { const int _e57 = ndepd;
          for (j = 1; j <= _e57; ++j) {
            rc(i, k, n, j) = rsurf(n, j);
            if (ukca_config.l_ukca_ddepo3_ocean) {
              throw std::runtime_error("ukca_surfddr: lines 1374-1396 not ported (not run in the BOMEX reference)");
            }
          } }
        } else {
          { const int _e58 = ndepd;
          for (j = 1; j <= _e58; ++j) {
            rc(i, k, n, j) = r_null;
          } }
        }
      } }
    } }
  } }
  { const int _e59 = npft;
  for (n = 1; n <= _e59; ++n) {
    { const int _e60 = rows;
    for (k = 1; k <= _e60; ++k) {
      { const int _e61 = row_length;
      for (i = 1; i <= _e61; ++i) {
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
  { const int _e62 = ndepd;
  for (j = 1; j <= _e62; ++j) {
    if ((fstreq(std::string(speci(nldepd(j))), std::string("O3        ")))) {
      throw std::runtime_error("ukca_surfddr: lines 1438-1512 not ported (not run in the BOMEX reference)");
    } else if ((fstreq(std::string(speci(nldepd(j))), std::string("SO2       ")))) {
      if (ukca_config.l_ukca_dry_dep_so2wet) {
        if ((soil > 0)) {
          { const int _e63 = rows;
          for (k = 1; k <= _e63; ++k) {
            { const int _e64 = row_length;
            for (i = 1; i <= _e64; ++i) {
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
        { const int _e65 = npft;
        for (n = 1; n <= _e65; ++n) {
          { const int _e66 = rows;
          for (k = 1; k <= _e66; ++k) {
            { const int _e67 = row_length;
            for (i = 1; i <= _e67; ++i) {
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
      throw std::runtime_error("ukca_surfddr: lines 1614-1665 not ported (not run in the BOMEX reference)");
    } else if ((fstreq(std::string(speci(nldepd(j))), std::string("PAN       ")))) {
      throw std::runtime_error("ukca_surfddr: lines 1671-1723 not ported (not run in the BOMEX reference)");
    } else if ((fstreq(std::string(speci(nldepd(j))), std::string("PPAN      ")))) {
      throw std::runtime_error("ukca_surfddr: lines 1729-1780 not ported (not run in the BOMEX reference)");
    } else if ((fstreq(std::string(speci(nldepd(j))), std::string("MPAN      ")))) {
      throw std::runtime_error("ukca_surfddr: lines 1786-1838 not ported (not run in the BOMEX reference)");
    } else if ((fstreq(std::string(speci(nldepd(j))), std::string("ONITU     ")))) {
      throw std::runtime_error("ukca_surfddr: lines 1844-1896 not ported (not run in the BOMEX reference)");
    } else if ((fstreq(std::string(speci(nldepd(j))), std::string("H2        ")))) {
      throw std::runtime_error("ukca_surfddr: lines 1902-2198 not ported (not run in the BOMEX reference)");
    } else if ((fstreq(std::string(speci(nldepd(j))), std::string("CH4       ")))) {
      throw std::runtime_error("ukca_surfddr: lines 2207-2525 not ported (not run in the BOMEX reference)");
    } else if ((fstreq(std::string(speci(nldepd(j))), std::string("CO        ")))) {
      throw std::runtime_error("ukca_surfddr: lines 2532-2574 not ported (not run in the BOMEX reference)");
    } else if ((((((fstreq(std::string(speci(nldepd(j))), std::string("HNO3      "))) || (fstreq(std::string(speci(nldepd(j))), std::string("HONO2     ")))) || (fstreq(std::string(speci(nldepd(j))), std::string("ISON      "))))) || (((((((fstreq(std::string(speci(nldepd(j))), std::string("HCl       "))) || (fstreq(std::string(speci(nldepd(j))), std::string("HOCl      ")))) || (fstreq(std::string(speci(nldepd(j))), std::string("HBr       ")))) || (fstreq(std::string(speci(nldepd(j))), std::string("HOBr      "))))) && (l_fix_improve_drydep))))) {
      throw std::runtime_error("ukca_surfddr: lines 2590-2639 not ported (not run in the BOMEX reference)");
    } else if ((((((((fstreq(std::string(speci(nldepd(j))), std::string("ORGNIT    "))) || (fstreq(std::string(speci(nldepd(j))), std::string("BSOA      ")))) || (fstreq(std::string(speci(nldepd(j))), std::string("ASOA      ")))) || (fstreq(std::string(speci(nldepd(j))), std::string("ISOSOA    "))))) || (((fstreq(std::string(speci(nldepd(j))), std::string("Sec_Org   "))) && (l_fix_improve_drydep)))) || (((fstreq(std::string(speci(nldepd(j))), std::string("SEC_ORG_I "))) && (l_fix_improve_drydep))))) {
      { const int _e68 = urban;
      for (n = 1; n <= _e68; ++n) {
        { const int _e69 = rows;
        for (k = 1; k <= _e69; ++k) {
          { const int _e70 = row_length;
          for (i = 1; i <= _e70; ++i) {
            if (((so4_vd(i, k) > 0.0) && (gsf(i, k, n) > 0.0))) {
              rr = (1.0 / so4_vd(i, k));
              rc(i, k, n, j) = rr;
            }
          } }
        } }
      } }
      n = soil;
      { const int _e71 = rows;
      for (k = 1; k <= _e71; ++k) {
        { const int _e72 = row_length;
        for (i = 1; i <= _e72; ++i) {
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
