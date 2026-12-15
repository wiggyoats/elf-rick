#!/usr/bin/env python3
"""Hand fixes for the UKCA translation (physics/ukca/gen); run after every ukca/f2c regeneration (idempotent)."""
import os
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')


def sub(path, a, b):
    p = os.path.join(D, path)
    s = open(p).read()
    if b in s:  # already applied (b may contain a)
        return
    if a in s:
        open(p, 'w').write(s.replace(a, b))
        print('patched', path)
    elif b not in s:
        print('!! cannot patch', path)


# cloud_inputs_mod::rhcrit is a plain array indexed from 1 in the UM mirror
sub('gen/glomap_aerosol_kernel_mod.cpp', 'rh_crit_um(k) = rhcrit(k);', 'rh_crit_um(k) = rhcrit[k];  // hand')

# selected_real_kind(prec64, range64): the kind value of real(8)
sub('modules/um_types.hpp', '// F2C-TODO: real_64: unknown function selected_real_kind',
    'inline constexpr int real_64 = 8;  // hand: selected_real_kind(15, 307)')

# bl_option_mod::alpha_cd is a function in the UM mirror (alpha_cd(1) = 2.0, else 1.5): pass an array
sub('gen/lfric_ukca_callback_mod.cpp', 'ptr(alpha_cd),',
    '[&]() { static thread_local std::vector<double> a; a.resize(std::size_t(bl_levels)); '
    'for (int k = 1; k <= bl_levels; ++k) a[std::size_t(k - 1)] = alpha_cd(k); return a.data(); }(),  /* hand */')
# cloud_inputs_mod::rhcrit is a plain array indexed from 1 in the UM mirror
sub('gen/atmos_ukca_humidity_mod.cpp', 'rhcrit(k)', 'rhcrit[k]')


def sub_re(path, pat, rep_):
    import re
    p = os.path.join(D, path)
    s = open(p).read()
    s2, n = re.subn(pat, rep_, s, flags=re.S)
    if n:
        open(p, 'w').write(s2)
        print('patched', path)


# array_dims: the UM mirror's struct (atm_fields_bounds_mod::pdims is passed to tr_mix)
sub_re('types.hpp', r'struct array_dims \{.*?\n\};\n', '')
sub('types.hpp', 'struct array_dims;\n',
    '}  // namespace lfric::physics::uk\n#include "physics/um/modules/atm_fields_bounds_mod.hpp"\n'
    'namespace lfric::physics::uk {\nusing array_dims = ::lfric::physics::atm_fields_bounds_mod::array_dims;  // hand\n')

# setup_spfuljac (asad_sparse_vars.f90:306): integer MATMUL(MATMUL(permute, nonzero_map), TRANSPOSE(permute))
sub('gen/asad_sparse_vars.cpp',
    '''  /* F2C-UNSUPPORTED (line 306): elementwise call ('name', 'matmul') */
  throw std::runtime_error("setup_spfuljac: line 306 not ported (elementwise call ('name', 'matmul'))");''',
    '''  {  // hand: nonzero_map_unordered = MATMUL(MATMUL(permute, nonzero_map), TRANSPOSE(permute)) (integer, exact)
    const int n_ = jpcspf;
    A2<int> pa_(1, n_, 1, n_);
    for (int j_ = 1; j_ <= n_; ++j_)
      for (int i_ = 1; i_ <= n_; ++i_) {
        int s_ = 0;
        for (int k_ = 1; k_ <= n_; ++k_) s_ += permute(i_, k_) * nonzero_map(k_, j_);
        pa_(i_, j_) = s_;
      }
    A2<int> r_(1, n_, 1, n_);
    for (int j_ = 1; j_ <= n_; ++j_)
      for (int i_ = 1; i_ <= n_; ++i_) {
        int s_ = 0;
        for (int k_ = 1; k_ <= n_; ++k_) s_ += pa_(i_, k_) * permute(j_, k_);
        r_(i_, j_) = s_;
      }
    nonzero_map_unordered = r_;
  }''')

# ukca_water_content_v (line 343): wc(idx(:m)) = (1.0/18.0e-3)*dum(:m)
sub('gen/ukca_water_content_v.cpp',
    '''  /* F2C-UNSUPPORTED (line 343): section used as element */
  throw std::runtime_error("ukca_water_content_v: line 343 not ported (section used as element)");''',
    '''  for (int _i = 1; _i <= m; ++_i) wc(idx(_i)) = ((1.0 / 18.0e-3)) * dum(_i);  // hand''')

# asad_cinit: gfortran (-Og) folds sfmin = 10.0**(INT(LOG10(TINY(1.0)))+1) at compile time, exactly (1e-306);
# at run time __powidf2 would give 9.999999999999994e-307
sub('gen/asad_cinit.cpp', 'sfmin = fipow(10.0, ((static_cast<int>(std::log10(sfmin)) + 1)));',
    'sfmin = 1.0e-306;  // hand: the reference build folds 10.0**(INT(LOG10(TINY(1.0)))+1) exactly')


# RADAER: ukca_radaer_get_lut_index is a generic interface (scalar and array versions) the translator cannot resolve;
# the call in ukca_radaer_band_average passes the arrays (im_m, n_ni), so it is the array version.
sub('gen/ukca_radaer_band_average.cpp',
    '''              /* F2C-UNSUPPORTED (line 506): unknown routine ukca_radaer_get_lut_index */
              throw std::runtime_error("ukca_radaer_band_average: line 506 not ported (unknown routine ukca_radaer_get_lut_index)");''',
    '''              ukca_radaer_get_lut_index_array(nni, ptr(im_m), ni_min, ni_max, ni_c, ptr(n_ni), precalc.n_integ_pts, &ni_c_power);  // hand''')
sub('gen/ukca_radaer_band_average.cpp', '#include "physics/ukca/gen/ukca_radaer_ri_calc_mod.hpp"',
    '#include "physics/ukca/gen/ukca_radaer_ri_calc_mod.hpp"\n#include "physics/ukca/gen/ukca_radaer_lut_in.hpp"')
# ni_ind(:) = nint(b * logs_array_out(:) * inv_ln_10) + 1 and nint((im_m(:) - ni_min) / incr_ni) + 1 (elementwise nint)
sub('gen/ukca_radaer_lut_in.cpp',
    '''    /* F2C-UNSUPPORTED (line 175): elementwise nint */
    throw std::runtime_error("ukca_radaer_get_lut_index_array: line 175 not ported (elementwise nint)");''',
    '''    for (int _i3 = 1; _i3 <= length; ++_i3)  // hand
      ni_ind(_i3) = fnint(((b * logs_array_out(_i3)) * inv_ln_10)) + 1;''')
sub('gen/ukca_radaer_lut_in.cpp',
    '''    /* F2C-UNSUPPORTED (line 180): elementwise nint */
    throw std::runtime_error("ukca_radaer_get_lut_index_array: line 180 not ported (elementwise nint)");''',
    '''    for (int _i3 = 1; _i3 <= length; ++_i3)  // hand
      ni_ind(_i3) = fnint(((im_m(_i3) - ni_min) / incr_ni)) + 1;''')
# ukca_radaer_ri_calc: the complex refr_mix is only used by the Maxwell-Garnett BC mixing (not ported)
sub('gen/ukca_radaer_ri_calc_mod.cpp', '  [[maybe_unused]] UNKNOWN_None refr_mix = uninit_value<UNKNOWN_None>();\n',
    '  // hand: complex refr_mix (only the unported Maxwell-Garnett branch)\n')

# ancillary case (glob-gal10-dump-ancil, 2026-12-14): dust emission in ukca_prim_du (lines 209-228) and
# ukca_check_md_nd, which only reports (and stops) with the print status at operational level or above
sub('gen/ukca_prim_du_mod.cpp',
    '#include "physics/ukca/modules/ukca_mode_setup.hpp"\n',
    '#include "physics/ukca/modules/ukca_mode_setup.hpp"\n#include "physics/ukca/modules/ukca_constants.hpp"\n#include "physics/fortran.hpp"\n')
sub('gen/ukca_prim_du_mod.cpp',
    '  using ukca_mode_setup::mode_sup_insol;\n',
    '  using ukca_mode_setup::mode_sup_insol;\n  using ukca_mode_setup::cp_du;\n')
sub('gen/ukca_prim_du_mod.cpp',
    '        if (((fracduem(idiv, imode) > 0.0) && [&]() { for (int _i9 = 1; _i9 <= row_length; ++_i9) for (int _i10 = 1; _i10 <= rows; ++_i10) if ((dust_flux(_i9, _i10, idiv) > 1.0e-20)) return true; return false; }())) {\n          throw std::runtime_error("ukca_prim_du: lines 209-228 not ported (not run in the BOMEX reference)");\n',
    '        if (((fracduem(idiv, imode) > 0.0) && [&]() { for (int _i9 = 1; _i9 <= row_length; ++_i9) for (int _i10 = 1; _i10 <= rows; ++_i10) if ((dust_flux(_i9, _i10, idiv) > 1.0e-20)) return true; return false; }())) {\n          // dust volume emission flux, then the number emission flux in kg(air) m-2 s-1 (drep: ukca_environment_fields_mod)\n          static const double drep[6] = {0.112468e-06, 0.355656e-06, 0.112468e-05, 0.355656e-05, 0.112468e-04, 0.355656e-04};\n          const double rhodu = glomap_variables.rhocomp(cp_du);\n          for (int j = 1; j <= rows; ++j)\n            for (int i = 1; i <= row_length; ++i) {\n              const double emcdu = dust_flux(i, j, idiv) * fracduem(idiv, imode);\n              const double emcv = emcdu / rhodu;\n              const double totn = emcv * 6.0 / (ukca_constants::pi * frpow(drep[idiv - 1], 3.0));\n              const double deln = ms_part_to_kg * totn;\n              aer_num_primdu(i, j, 1, imode) = aer_num_primdu(i, j, 1, imode) + deln;\n              aer_mas_du_primdu(i, j, 1, imode) = aer_mas_du_primdu(i, j, 1, imode) + emcdu;\n            }\n')
sub('gen/ukca_check_md_nd.cpp',
    '#include "physics/ukca/modules/ukca_mode_setup.hpp"\n',
    '#include "physics/ukca/modules/ukca_mode_setup.hpp"\n#include "physics/um/modules/umprintmgr.hpp"\n')
sub('gen/ukca_check_md_nd.cpp',
    '  using ukca_mode_setup::nmodes;\n',
    '  using ukca_mode_setup::nmodes;\n  using umprintmgr::printstatus;\n  using umprintmgr::prstatus_oper;\n')
sub('gen/ukca_check_md_nd.cpp',
    '            if (mask5(jl)) {\n              throw std::runtime_error("ukca_check_md_nd: lines 181-190 not ported (not run in the BOMEX reference)");\n',
    '            if (mask5(jl)) {\n              if ((printstatus >= prstatus_oper))\n                throw std::runtime_error("ukca_check_md_nd: lines 181-186 (the printout) not ported");\n              toterr = (toterr + 1);\n')
sub('gen/ukca_check_md_nd.cpp',
    '  if ((toterr > 0)) {\n    throw std::runtime_error("ukca_check_md_nd: lines 199-205 not ported (not run in the BOMEX reference)");\n',
    '  if ((toterr > 0)) {\n    // (only reported, and the run stopped, with the print status at operational level or above)\n    if ((printstatus >= prstatus_oper))\n      throw std::runtime_error("ukca_check_md_nd: lines 199-205 not ported");\n')

# ukca_calcnucrate (ukca_calcnucrate.f90:377-394 Vehkamaki, 409-435 boundary-layer nucleation): not run until step 12
sub('gen/ukca_calcnucrate.cpp',
    '            throw std::runtime_error("ukca_calcnucrate: lines 377-394 not ported (not run in the BOMEX reference)");\n',
    '''            // hand: Vehkamaki apparent nucleation rate (japp), then the sulfuric acid it removes
            japp(jl) = (jveh(jl) * std::exp((((0.23 * (((1.0 / 3.0) - (1.0 / ((2 * rc(jl))))))) * s_cond_s(jl)) / (((1.0e6 * h2so4(jl)) * 1.0e-13)))));
            if ((japp(jl) > 1.0e-3)) {
              jrate(jl) = (jrate(jl) + japp(jl));
              h2so4old2 = h2so4(jl);
              h2so4(jl) = (h2so4(jl) - ((jrate(jl) * nmol) * dtz));
              if ((h2so4(jl) > h2so4old2)) h2so4(jl) = h2so4old2;
              if ((h2so4(jl) < 0.0)) h2so4(jl) = 0.0;
              delh2so4_nucl(jl) = ((delh2so4_nucl(jl) + h2so4old2) - h2so4(jl));
            }
''')
sub('gen/ukca_calcnucrate.cpp',
    '        throw std::runtime_error("ukca_calcnucrate: lines 409-435 not ported (not run in the BOMEX reference)");\n',
    '''        // hand: boundary-layer nucleation
        if ((h2so4(jl) > conc_eps)) {
          if ((ibln == 1)) {
            jbln = (afac_act * h2so4(jl));
          } else if ((ibln == 2)) {
            jbln = ((afac_kin * h2so4(jl)) * h2so4(jl));
          } else if ((ibln == 3)) {
            jbln = ((afac_pna * h2so4(jl)) * sec_org(jl));
          } else {
            cmessage = " Value of IBLN outside range";
            errcode = 1;
            throw std::runtime_error("ukca_calcnucrate: error exit (ereport)");
          }
          japp_bln = (jbln * std::exp((((0.23 * (((1.0 / 3.0) - (1.0 / dpbln)))) * s_cond_s(jl)) / (((1.0e6 * h2so4(jl)) * 1.0e-13)))));
          if ((japp_bln > 1.0e-3)) {
            jrate(jl) = (jrate(jl) + japp_bln);
            h2so4old2 = h2so4(jl);
            h2so4(jl) = (h2so4(jl) - ((japp_bln * nmol) * dtz));
            if ((h2so4(jl) > h2so4old2)) h2so4(jl) = h2so4old2;
            if ((h2so4(jl) < 0.0)) h2so4(jl) = 0.0;
            delh2so4_nucl(jl) = ((delh2so4_nucl(jl) + h2so4old2) - h2so4(jl));
          }
        }
''')


# fastjx_inphot reads the FastJX data files (FastJX, roadmap item 5, not ported): ukca_init calls the hand stub, which reads nothing
sub('gen/um_ukca_init_mod.cpp', '#include "physics/ukca/gen/fastjx_inphot_mod.hpp"', '#include "physics/ukca/hand/fastjx_inphot.hpp"  // hand')

# asad_flux_dat.f90:9347 asad_chemical_fluxes(:)%reactants(1) = initstring (component section), :9502 ANY(...%reactants(1) == initstring)
sub('gen/asad_flux_dat.cpp',
    '''  /* F2C-UNSUPPORTED (line 9347): section used as element */
  throw std::runtime_error("asad_load_default_fluxes: line 9347 not ported (section used as element)");''',
    '''  for (int i_ = asad_chemical_fluxes.lb(1); i_ <= asad_chemical_fluxes.ub(1); ++i_) asad_chemical_fluxes(i_).reactants(1) = initstring;  // hand: 9347''')
sub('gen/asad_flux_dat.cpp',
    '''  /* F2C-UNSUPPORTED (line 9502): any without arrays */
  throw std::runtime_error("asad_load_default_fluxes: line 9502 not ported (any without arrays)");''',
    '''  for (int i_ = asad_chemical_fluxes.lb(1); i_ <= asad_chemical_fluxes.ub(1); ++i_)  // hand: 9502 ANY(%reactants(1) == initstring)
    if (asad_chemical_fluxes(i_).reactants(1) == initstring)
      throw std::runtime_error("asad_flux_dat: Updating asad_chemical_fluxes failed - array not completely filled");''')

# photol_setup (photol_setup_mod.f90:532-550): CALL copy_config_value(x, photol_config%x), a generic interface the translator does not resolve
for _ln, _nm in zip([532, 533, 534, 535, 536, 537, 538, 539, 540, 541, 542, 543, 544, 545, 547, 548, 549, 550],
                    'fl q1d qo2 qo3 qqq qrayl tqq wl daa paa qaa raa saa waa jind jfacta jlabel titlej'.split()):
    sub('gen/photol_setup_mod.cpp',
        '    /* F2C-UNSUPPORTED (line %d): unknown routine copy_config_value */\n'
        '    throw std::runtime_error("photol_setup: line %d not ported (unknown routine copy_config_value)");' % (_ln, _ln),
        '    copy_config_value(%s_p, photol_config.%s);  // hand: %d' % (_nm, _nm, _ln))
sub('gen/photol_setup_mod.cpp', '#include "physics/ukca/types.hpp"', '#include "physics/ukca/types.hpp"\n#include "physics/ukca/hand/copy_config_value.hpp"')

# asad_spimpmjp.f90:574 coeff = DOT_PRODUCT(G_f(jl,:), delta_G(jl,:)) / DOT_PRODUCT(delta_G(jl,:), delta_G(jl,:)) (sequential sums, as the inline loop)
sub('gen/asad_spimpmjp.cpp',
    '''          /* F2C-UNSUPPORTED (line 574): intrinsic dot_product */
          throw std::runtime_error("asad_spimpmjp: line 574 not ported (intrinsic dot_product)");''',
    '''          {  // hand: 574
            double dp1_ = 0.0, dp2_ = 0.0;
            for (int k_ = g_f.lb(2); k_ <= g_f.ub(2); ++k_) dp1_ += g_f(jl, k_) * delta_g(jl, k_);
            for (int k_ = delta_g.lb(2); k_ <= delta_g.ub(2); ++k_) dp2_ += delta_g(jl, k_) * delta_g(jl, k_);
            coeff = dp1_ / dp2_;
          }''')
