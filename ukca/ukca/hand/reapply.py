#!/usr/bin/env python3
"""Hand fixes for the UKCA translation; run after every ukca/f2c regeneration (idempotent). The translated files are
in this repository (ukca/gen, ukca/modules) and, for the LFRic interface routines, in lfric_apps
(interfaces/physics_schemes_interface/ukca), which f2c_parse finds beside this clone or from LFRIC_APPS_DIR."""
import os
import sys
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
sys.path.insert(0, os.path.join(D, 'f2c'))
from f2c_parse import ROOT  # the lfric_apps clone


def where(path):
    p = os.path.join(D, path)
    q = os.path.join(ROOT, 'interfaces', 'physics_schemes_interface', 'ukca', path)
    return q if not os.path.exists(p) and os.path.exists(q) else p


def sub(path, a, b):
    p = where(path)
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

# photol_init_environ_req lines 351-359: the convective cloud fields when PC2 is not the cloud scheme
sub('gen/photol_environment_mod.cpp', """    if ((!photol_config.l_cloud_pc2)) {
      throw std::runtime_error("photol_init_environ_req: lines 351-359 not ported (not run in the BOMEX reference)");
    }
""", """    if ((!photol_config.l_cloud_pc2)) {  // hand: lines 351-359 (the convective cloud fields, when PC2 is not the cloud scheme)
      if ((n_fields <= n_max_fields)) {
        register_env_field(n_fields, std::string(fldname_conv_cloud_amount), group_fullht_real);
      }
      if ((n_fields <= n_max_fields)) {
        register_env_field(n_fields, std::string(fldname_conv_cloud_lwp), group_flat_real);
      }
    }
""")

sub('gen/photol_environment_mod.cpp', '  using photol_fieldname_mod::fldname_conv_cloud_top;\n',
    '  using photol_fieldname_mod::fldname_conv_cloud_top;\n  using photol_fieldname_mod::fldname_conv_cloud_amount;  // hand\n  using photol_fieldname_mod::fldname_conv_cloud_lwp;  // hand\n')

# photol_code lines 550-554 and 652-659: the convective cloud lwp and amount (not PC2)
sub('gen/photol_kernel_mod.cpp', """        throw std::runtime_error("photol_code: lines 550-554 not ported (not run in the BOMEX reference)");
""", """        { const int _e_h = seg_len;  // hand: lines 550-554
        for (i = 1; i <= _e_h; ++i) {
          fldgroup_flat_real(i, 1, m) = static_cast<double>(conv_cloud_lwp(map_2d(1, i)));
        } }
        append_fieldname(n, std::string(photol_fldname_conv_cloud_lwp), env_fldnames_avail.view());
""")
sub('gen/photol_kernel_mod.cpp', """        throw std::runtime_error("photol_code: lines 652-659 not ported (not run in the BOMEX reference)");
""", """        { const int _e_h = seg_len;  // hand: lines 652-659
        for (i = 1; i <= _e_h; ++i) {
          { const int _e_k = nlayers;
          for (k = 1; k <= _e_k; ++k) {
            fldgroup_fullht_real(i, 1, k, m) = static_cast<double>(conv_cloud_amount((map_wth(1, i) + k)));
          } }
        } }
        append_fieldname(n, std::string(photol_fldname_conv_cloud_amount), env_fldnames_avail.view());
""")

# GC3 emissions: the 3D biomass burning BC and OM (aerosol_ukca_code 4259-4271)
sub('gen/aerosol_ukca_kernel_mod.cpp', """      throw std::runtime_error("aerosol_ukca_code: lines 4259-4264 not ported (not run in the BOMEX reference)");
""", """      { const int _e_h1 = seg_len;  // hand: lines 4259-4264
      for (i = 1; i <= _e_h1; ++i) {
        { const int _e_h2 = nlayers;
        for (k = 1; k <= _e_h2; ++k) {
          emissions_fullht(i, 1, k, m) = static_cast<double>(emiss_bc_biomass((map_wth(1, i) + k)));
        } }
      } }
""")
sub('gen/aerosol_ukca_kernel_mod.cpp', """      throw std::runtime_error("aerosol_ukca_code: lines 4266-4271 not ported (not run in the BOMEX reference)");
""", """      { const int _e_h1 = seg_len;  // hand: lines 4266-4271
      for (i = 1; i <= _e_h1; ++i) {
        { const int _e_h2 = nlayers;
        for (k = 1; k <= _e_h2; ++k) {
          emissions_fullht(i, 1, k, m) = static_cast<double>(emiss_om_biomass((map_wth(1, i) + k)));
        } }
      } }
""")

# photol_step_control lines 343-344 and 390-391: unpack the convective cloud lwp and amount
sub('gen/photol_step_control.cpp', """          throw std::runtime_error("photol_step_control: lines 343-344 not ported (not run in the BOMEX reference)");
""", """          conv_cloud_lwp = A2<double>(1, x_dim, 1, y_dim);  // hand: lines 343-344
          for (int _jh = conv_cloud_lwp.lb(2); _jh <= conv_cloud_lwp.ub(2); ++_jh)
            for (int _ih = conv_cloud_lwp.lb(1); _ih <= conv_cloud_lwp.ub(1); ++_ih)
              conv_cloud_lwp(_ih, _jh) = envgroup_flat_real((_ih - (conv_cloud_lwp.lb(1)) + (envgroup_flat_real.lb(1))), (_jh - (conv_cloud_lwp.lb(2)) + (envgroup_flat_real.lb(2))), n);
""")
sub('gen/photol_step_control.cpp', """          throw std::runtime_error("photol_step_control: lines 390-391 not ported (not run in the BOMEX reference)");
""", """          conv_cloud_amount = A3<double>(1, x_dim, 1, y_dim, 1, z_dim);  // hand: lines 390-391
          for (int _kh = conv_cloud_amount.lb(3); _kh <= conv_cloud_amount.ub(3); ++_kh)
            for (int _jh = conv_cloud_amount.lb(2); _jh <= conv_cloud_amount.ub(2); ++_jh)
              for (int _ih = conv_cloud_amount.lb(1); _ih <= conv_cloud_amount.ub(1); ++_ih)
                conv_cloud_amount(_ih, _jh, _kh) = envgroup_fullht_real((_ih - (conv_cloud_amount.lb(1)) + (envgroup_fullht_real.lb(1))), (_jh - (conv_cloud_amount.lb(2)) + (envgroup_fullht_real.lb(2))), (_kh - (conv_cloud_amount.lb(3)) + (envgroup_fullht_real.lb(3))), n);
""")


def sub_re(path, pat, rep_):
    import re
    p = where(path)
    s = open(p).read()
    s2, n = re.subn(pat, rep_, s, flags=re.S)
    if n:
        open(p, 'w').write(s2)
        print('patched', path)


# array_dims: the UM mirror's struct (atm_fields_bounds_mod::pdims is passed to tr_mix)
sub_re('types.hpp', r'struct array_dims \{.*?\n\};\n', '')
sub('types.hpp', 'struct array_dims;\n',
    '}  // namespace lfric::physics::uk\n#include "ukca/host/atm_fields_bounds_mod.hpp"\n'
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
sub('gen/ukca_radaer_band_average.cpp', '#include "ukca/gen/ukca_radaer_ri_calc_mod.hpp"',
    '#include "ukca/gen/ukca_radaer_ri_calc_mod.hpp"\n#include "ukca/gen/ukca_radaer_lut_in.hpp"')
# one integration point (the RAL4 tasks' precalc file)
sub('gen/ukca_radaer_band_average.cpp',
    '''                throw std::runtime_error("ukca_radaer_band_average: lines 569-600 not ported (not run in the BOMEX reference)");
''',
    '''                // hand: lines 569-600, one integration point
                factor = (1.0 / (((ukca_modal_density(i_prof, i_layr, i_mode) * loc_vol) * precalc.wavelength(1, i_band, isolir))));
                if ((i_ukca_radaer_prescribe_ssa != do_not_prescribe)) {
                  i_band_ssa = std::min<int>(npd_band_ssa, i_band);
                  this_ssa = ukca_radaer_presc_ssa(i_prof, i_layr, i_band_ssa);
                  ukca_absorption(i_prof, i_layr, i_mode, i_band) = fmax2(0.0, ((loc_sca(1) * factor) * ((1.0 - this_ssa))));
                  ukca_scattering(i_prof, i_layr, i_mode, i_band) = fmax2(0.0, ((loc_sca(1) * factor) * this_ssa));
                } else {
                  loc_abs(1) = ukca_lut(this_mode_type, isolir).ukca_absorption(n_x, n_ni(1), n_nr);
                  ukca_absorption(i_prof, i_layr, i_mode, i_band) = fmax2(0.0, (loc_abs(1) * factor));
                  ukca_scattering(i_prof, i_layr, i_mode, i_band) = fmax2(0.0, (loc_sca(1) * factor));
                }
                ukca_asymmetry(i_prof, i_layr, i_mode, i_band) = fmax2(minus1_plus_epsi1, fmin2(one_minus_epsi1, loc_asy(1)));
''')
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
    '#include "ukca/modules/ukca_mode_setup.hpp"\n',
    '#include "ukca/modules/ukca_mode_setup.hpp"\n#include "ukca/modules/ukca_constants.hpp"\n#include "support/fortran.hpp"\n')
sub('gen/ukca_prim_du_mod.cpp',
    '  using ukca_mode_setup::mode_sup_insol;\n',
    '  using ukca_mode_setup::mode_sup_insol;\n  using ukca_mode_setup::cp_du;\n')
sub('gen/ukca_prim_du_mod.cpp',
    '        if (((fracduem(idiv, imode) > 0.0) && [&]() { for (int _i9 = 1; _i9 <= row_length; ++_i9) for (int _i10 = 1; _i10 <= rows; ++_i10) if ((dust_flux(_i9, _i10, idiv) > 1.0e-20)) return true; return false; }())) {\n          throw std::runtime_error("ukca_prim_du: lines 209-228 not ported (not run in the BOMEX reference)");\n',
    '        if (((fracduem(idiv, imode) > 0.0) && [&]() { for (int _i9 = 1; _i9 <= row_length; ++_i9) for (int _i10 = 1; _i10 <= rows; ++_i10) if ((dust_flux(_i9, _i10, idiv) > 1.0e-20)) return true; return false; }())) {\n          // dust volume emission flux, then the number emission flux in kg(air) m-2 s-1 (drep: ukca_environment_fields_mod)\n          static const double drep[6] = {0.112468e-06, 0.355656e-06, 0.112468e-05, 0.355656e-05, 0.112468e-04, 0.355656e-04};\n          const double rhodu = glomap_variables.rhocomp(cp_du);\n          for (int j = 1; j <= rows; ++j)\n            for (int i = 1; i <= row_length; ++i) {\n              const double emcdu = dust_flux(i, j, idiv) * fracduem(idiv, imode);\n              const double emcv = emcdu / rhodu;\n              const double totn = emcv * 6.0 / (ukca_constants::pi * frpow(drep[idiv - 1], 3.0));\n              const double deln = ms_part_to_kg * totn;\n              aer_num_primdu(i, j, 1, imode) = aer_num_primdu(i, j, 1, imode) + deln;\n              aer_mas_du_primdu(i, j, 1, imode) = aer_mas_du_primdu(i, j, 1, imode) + emcdu;\n            }\n')
sub('gen/ukca_check_md_nd.cpp',
    '#include "ukca/modules/ukca_mode_setup.hpp"\n',
    '#include "ukca/modules/ukca_mode_setup.hpp"\n#include "ukca/host/umprintmgr.hpp"\n')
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
sub('gen/um_ukca_init_mod.cpp', '#include "ukca/gen/fastjx_inphot_mod.hpp"', '#include "interfaces/physics_schemes_interface/ukca/hand/fastjx_inphot.hpp"  // hand')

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
sub('gen/photol_setup_mod.cpp', '#include "ukca/types.hpp"', '#include "ukca/types.hpp"\n#include "ukca/hand/copy_config_value.hpp"')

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


# ---------------------------------------------------------------------------------------------------------------------
# FastJX photolysis (glob-gal10-dump-strattrop, 2026-12-15): the photolysis interface (photol_code, photol_step_control,
# photol_ctl), ukca_fastjx and FastJX's routines, the stratospheric photolysis (ukca_um_strat_photol and photolib)

# ukca_fastjx: fastjx_set_arrays is CONTAINed in ukca_fastjx and uses its dummy arguments (host association, which the
# translator does not resolve): hand/fastjx_set_arrays.hpp has it, called with the arguments
sub_re('gen/ukca_fastjx.cpp', r'\n// fastjx_set_arrays \(ukca_fastjx\.f90 lines 487-699\)\nvoid fastjx_set_arrays\(\) \{.*?\n\}\n(?=\n\}  // namespace)', '')
sub_re('gen/ukca_fastjx.hpp', r'void fastjx_set_arrays\(\);\n', '')
sub('gen/ukca_fastjx.cpp', '  fastjx_set_arrays();',
    '  fastjx_set_arrays(row_length, rows, model_levels, p_layer_boundaries, t_theta_levels, r_theta_levels, r_rho_levels, sulph_aitk,\n'
    '                    sulph_accu, qcl, qcf, area_cloud_fraction, aod_sulph_accum, aod_sulph_aitk, ozone, surf_albedo,\n'
    '                    land_fraction, conv_cloud_top, conv_cloud_base, conv_cloud_lwp, conv_cloud_amount);  // hand')
sub('gen/ukca_fastjx.cpp', '#include "ukca/gen/ukca_error_mod.hpp"',
    '#include "ukca/gen/ukca_error_mod.hpp"\n#include "ukca/hand/fastjx_set_arrays.hpp"')
# fastjx_solar2(timej, sin_latitude, pi_over_180*longitude, l_cal360): the longitude argument is an expression
sub('gen/ukca_fastjx.cpp',
    '''  /* F2C-UNSUPPORTED (line 323): scalar actual for assumed-shape dummy */
  throw std::runtime_error("ukca_fastjx: line 323 not ported (scalar actual for assumed-shape dummy)");''',
    '''  {  // hand: 323, the array expression pi_over_180*longitude is a temporary
    A2<double> lon_(1, row_length, 1, rows);
    for (int j_ = 1; j_ <= rows; ++j_)
      for (int i_ = 1; i_ <= row_length; ++i_) lon_(i_, j_) = pi_over_180 * longitude(i_, j_);
    fastjx_solar2(timej, sin_latitude.view(), lon_.view(), photol_config.l_cal360);
  }''')

# photol_ctl: USE ukca_solang_mod, ONLY: photol_solang => ukca_solang (a renamed routine)
sub('gen/photol_ctl_mod.cpp',
    '''    /* F2C-UNSUPPORTED (line 273): unknown routine photol_solang */
    throw std::runtime_error("photol_ctl: line 273 not ported (unknown routine photol_solang)");''',
    '''    ukca_solang(sin_declination, seconds_since_midnight, r_secs_per_step, equation_of_time, ptr(sin_latitude), ptr(cos_latitude), ptr(longitude), theta_field_size, ptr(cos_zenith_angle));  // hand: 273''')
sub('gen/photol_ctl_mod.cpp', '#include "ukca/gen/ukca_fastjx.hpp"', '#include "ukca/gen/ukca_fastjx.hpp"\n#include "ukca/gen/ukca_solang.hpp"')

# photol_step_control: check_environ_group is a generic interface (one routine per group rank / type)
for _ln, _call in [
        (288, 'check_envgroup_scalar_real(envgroup_scalar_real.view(), "scalar_real", error_code_ptr, l_fields_this_group, &(*error_message_p), &(*error_routine_p));'),
        (313, 'check_envgroup_flat_integer(envgroup_flat_integer.view(), "flat_integer", x_dim, y_dim, error_code_ptr, l_fields_this_group, &(*error_message_p), &(*error_routine_p));'),
        (336, 'check_envgroup_flat_real(envgroup_flat_real.view(), "flat_real", x_dim, y_dim, error_code_ptr, l_fields_this_group, &(*error_message_p), &(*error_routine_p));'),
        (374, 'check_envgroup_fullht_real(envgroup_fullht_real.view(), "fullht_real", x_dim, y_dim, z_dim, error_code_ptr, l_fields_this_group, &(*error_message_p), &(*error_routine_p));'),
        (433, 'check_envgroup_fullht_real(envgroup_fullht0_real.view(), "fullht0_real", x_dim, y_dim, z_dim, error_code_ptr, l_fields_this_group, &(*error_message_p), &(*error_routine_p));')]:
    sub('gen/photol_step_control.cpp',
        '    /* F2C-UNSUPPORTED (line %d): unknown routine check_environ_group */\n'
        '    throw std::runtime_error("photol_step_control: line %d not ported (unknown routine check_environ_group)");' % (_ln, _ln),
        '    %s  // hand: %d' % (_call, _ln))

# inijtab:242 READ(UNIT=stdto3(l), FMT=*) rdpres(l), rdtemp(l), rdo3v(l): list-directed reads of the standard atmosphere
sub('gen/inijtab_mod.cpp',
    '''    /* F2C-UNSUPPORTED (line 242): statement kind read */
    throw std::runtime_error("inijtab: line 242 not ported (statement kind read)");''',
    '''    {  // hand: 242, the three reals of the record (strtod is correctly rounded, as the list-directed read)
      char* e_ = nullptr;
      rdpres(l) = std::strtod(ukca_stdto3_mod::stdto3[l - 1], &e_);
      rdtemp(l) = std::strtod(e_, &e_);
      rdo3v(l) = std::strtod(e_, &e_);
    }''')
sub('gen/inijtab_mod.cpp', '#include "ukca/modules/ukca_stdto3_mod.hpp"',
    '#include "ukca/modules/ukca_stdto3_mod.hpp"\n#include <cstdlib>\n#include "ukca/hand/ukca_stdto3_table.hpp"')

# strat_photol:459 CALL calcjs(1, n, RESHAPE(cos_zenith_angle, [n]), RESHAPE(pressure, [n]), ...): the same memory as a rank-1 array
sub('gen/ukca_um_strat_photol_mod.cpp',
    '''  /* F2C-UNSUPPORTED (line 459): reshape to a shape of another rank than the expression */
  throw std::runtime_error("strat_photol: line 459 not ported (reshape to a shape of another rank than the expression)");''',
    '''  calcjs(1, theta_field_size, cos_zenith_angle_p, pressure_p, temp_p, ozonecol_p, theta_field_size);  // hand: 459''')

# fastjx_photoj (rz_block(ix,:), od600(ix,:), pz_block(ix,:), tz_block(ix,:): rows of 2-D arrays, stride kpcx, passed to
# explicit-shape dummies) and ukca_chemistry_ctl_col's asad_cdrive(zftr(kcs:kce,:), ...): f2c now passes a contiguous copy
# (copy-in, copy-out unless intent(in)) of a non-contiguous section, as Fortran does (f2c_ext.pack_section); no hand edit needed.

# RADAER optical depth diagnostics (2026-12-22): ukca_radaer_compute_aod is ported by hand (hand/ukca_radaer_compute_aod.cpp)
sub('gen/ukca_radaer_lfric_api_mod.cpp',
    '''    throw std::runtime_error("ukca_radaer_lfric_interface: lines 460-531 not ported (not run in the BOMEX reference)");
''',
    '''    compute_aod(ukca_mode_setup::ip_ukca_mode_aitken, soluble_wanted, ukca_mode_setup::mode_ait_sol - 1);  // hand: lines 460-531
''')
sub('gen/ukca_radaer_lfric_api_mod.cpp',
    '''    throw std::runtime_error("ukca_radaer_lfric_interface: lines 540-611 not ported (not run in the BOMEX reference)");
''',
    '''    compute_aod(ukca_mode_setup::ip_ukca_mode_accum, soluble_wanted, ukca_mode_setup::mode_acc_sol - 1);  // hand: lines 540-611
''')
sub('gen/ukca_radaer_lfric_api_mod.cpp',
    '''    throw std::runtime_error("ukca_radaer_lfric_interface: lines 620-691 not ported (not run in the BOMEX reference)");
''',
    '''    compute_aod(ukca_mode_setup::ip_ukca_mode_coarse, soluble_wanted, ukca_mode_setup::mode_cor_sol - 1);  // hand: lines 620-691
''')
sub('gen/ukca_radaer_lfric_api_mod.cpp',
    '''    throw std::runtime_error("ukca_radaer_lfric_interface: lines 700-771 not ported (not run in the BOMEX reference)");
''',
    '''    compute_aod(ukca_mode_setup::ip_ukca_mode_aitken, soluble_unwanted, ukca_mode_setup::mode_ait_insol - 1);  // hand: lines 700-771
''')
sub('gen/ukca_radaer_lfric_api_mod.cpp',
    '''    throw std::runtime_error("ukca_radaer_lfric_interface: lines 780-851 not ported (not run in the BOMEX reference)");
''',
    '''    compute_aod(ukca_mode_setup::ip_ukca_mode_accum, soluble_unwanted, ukca_mode_setup::mode_acc_insol - 1);  // hand: lines 780-851
''')
sub('gen/ukca_radaer_lfric_api_mod.cpp',
    '''    throw std::runtime_error("ukca_radaer_lfric_interface: lines 859-930 not ported (not run in the BOMEX reference)");
''',
    '''    compute_aod(ukca_mode_setup::ip_ukca_mode_coarse, soluble_unwanted, ukca_mode_setup::mode_cor_insol - 1);  // hand: lines 859-930
''')
sub('gen/ukca_radaer_lfric_api_mod.cpp',
    '''  if ((l_aod_ukca_ait_sol || l_aaod_ukca_ait_sol)) {
''',
    '''  // hand: the call of ukca_radaer_compute_aod and the two copies of its results that the six blocks below share
  const auto compute_aod = [&](const int type_wanted, const lg soluble, const int m) {
    ukca_radaer_compute_aod(npd_profile, npd_layer, n_ukca_mode, n_ukca_cpnt, npd_ukca_aod_wavel, nmodes, ncp_max, ncp_max_x_nmodes, ptr(i_cpnt_index), ptr(i_cpnt_type), ptr(n_cpnt_in_mode), l_nitrate, ptr(l_soluble), l_sustrat, ptr(i_mode_type), l_cornarrow_ins, ptr(ukca_dry_diam), ptr(ukca_wet_diam), ptr(d_mass_theta_levels), ptr(ukca_comp_vol), ptr(ukca_modal_vol), ptr(ukca_modal_rho), ptr(ukca_modal_wtv), ptr(ukca_mode_mix_ratio), ptr(ukca_modal_number), type_wanted, soluble, i_ukca_radaer_prescribe_ssa, ptr(trindxrad), ptr(aod_ukca_this_mode), ptr(sod_ukca_this_mode), ptr(aaod_ukca_this_mode), npd_profile, npd_layer, n_radaer_mode, npd_ukca_aod_wavel);
    for (int kk = 1; kk <= npd_ukca_aod_wavel; ++kk)
      for (int ii = 1; ii <= npd_profile; ++ii) aod_ukca_all_modes(ii, kk, m) = aod_ukca_this_mode(ii, kk);
    for (int kk = 1; kk <= npd_ukca_aod_wavel; ++kk)
      for (int ii = 1; ii <= npd_profile; ++ii) aaod_ukca_all_modes(ii, kk, m) = aaod_ukca_this_mode(ii, kk);
  };
  if ((l_aod_ukca_ait_sol || l_aaod_ukca_ait_sol)) {
''')
sub('gen/ukca_radaer_lfric_api_mod.cpp',
    '''#include "ukca/gen/ukca_radaer_band_average.hpp"
''',
    '''#include "ukca/gen/ukca_radaer_band_average.hpp"
#include "ukca/hand/ukca_radaer_compute_aod.hpp"  // hand
''')
# (this file is in lfric_apps: interfaces/physics_schemes_interface/ukca)
sub('../../lfric_apps/interfaces/physics_schemes_interface/ukca/gen/radaer_kernel_mod.cpp',
    '''    throw std::runtime_error("radaer_code: lines 1336-1347 not ported (not run in the BOMEX reference)");
''',
    '''    // hand: lines 1336-1347, the mass thickness of the levels
    d_mass_theta_levels(1, 1, 1) = (rho_in_wth(map_wth(2)) * ((dz_in_wth(map_wth(2)) + dz_in_wth(map_wth(1)))));
    for (k = 2; k <= (nlayers - 1); ++k) d_mass_theta_levels(1, 1, k) = (rho_in_wth((map_wth(1) + k)) * dz_in_wth((map_wth(1) + k)));
    d_mass_theta_levels(1, 1, nlayers) = ((p_zero * frpow(exner_in_w3(((map_w3(1) + nlayers) - 1)), ((1.0 / kappa)))) / planet_constants_mod::g);
''')
sub('../../lfric_apps/interfaces/physics_schemes_interface/ukca/gen/radaer_kernel_mod.cpp',
    '''    throw std::runtime_error("radaer_code: lines 1533-1538 not ported (not run in the BOMEX reference)");
''',
    '''    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aod_ukca_ait_sol(((map_aod_wavel(1) + k) - 1)) = aod_ukca_all_modes(1, k, (ukca_mode_setup::mode_ait_sol - 1));  // hand: lines 1533-1538
''')
sub('../../lfric_apps/interfaces/physics_schemes_interface/ukca/gen/radaer_kernel_mod.cpp',
    '''    throw std::runtime_error("radaer_code: lines 1542-1547 not ported (not run in the BOMEX reference)");
''',
    '''    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aaod_ukca_ait_sol(((map_aod_wavel(1) + k) - 1)) = aaod_ukca_all_modes(1, k, (ukca_mode_setup::mode_ait_sol - 1));  // hand: lines 1542-1547
''')
sub('../../lfric_apps/interfaces/physics_schemes_interface/ukca/gen/radaer_kernel_mod.cpp',
    '''    throw std::runtime_error("radaer_code: lines 1555-1560 not ported (not run in the BOMEX reference)");
''',
    '''    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aod_ukca_acc_sol(((map_aod_wavel(1) + k) - 1)) = aod_ukca_all_modes(1, k, (ukca_mode_setup::mode_acc_sol - 1));  // hand: lines 1555-1560
''')
sub('../../lfric_apps/interfaces/physics_schemes_interface/ukca/gen/radaer_kernel_mod.cpp',
    '''    throw std::runtime_error("radaer_code: lines 1564-1569 not ported (not run in the BOMEX reference)");
''',
    '''    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aaod_ukca_acc_sol(((map_aod_wavel(1) + k) - 1)) = aaod_ukca_all_modes(1, k, (ukca_mode_setup::mode_acc_sol - 1));  // hand: lines 1564-1569
''')
sub('../../lfric_apps/interfaces/physics_schemes_interface/ukca/gen/radaer_kernel_mod.cpp',
    '''    throw std::runtime_error("radaer_code: lines 1577-1582 not ported (not run in the BOMEX reference)");
''',
    '''    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aod_ukca_cor_sol(((map_aod_wavel(1) + k) - 1)) = aod_ukca_all_modes(1, k, (ukca_mode_setup::mode_cor_sol - 1));  // hand: lines 1577-1582
''')
sub('../../lfric_apps/interfaces/physics_schemes_interface/ukca/gen/radaer_kernel_mod.cpp',
    '''    throw std::runtime_error("radaer_code: lines 1586-1591 not ported (not run in the BOMEX reference)");
''',
    '''    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aaod_ukca_cor_sol(((map_aod_wavel(1) + k) - 1)) = aaod_ukca_all_modes(1, k, (ukca_mode_setup::mode_cor_sol - 1));  // hand: lines 1586-1591
''')
sub('../../lfric_apps/interfaces/physics_schemes_interface/ukca/gen/radaer_kernel_mod.cpp',
    '''    throw std::runtime_error("radaer_code: lines 1599-1604 not ported (not run in the BOMEX reference)");
''',
    '''    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aod_ukca_ait_ins(((map_aod_wavel(1) + k) - 1)) = aod_ukca_all_modes(1, k, (ukca_mode_setup::mode_ait_insol - 1));  // hand: lines 1599-1604
''')
sub('../../lfric_apps/interfaces/physics_schemes_interface/ukca/gen/radaer_kernel_mod.cpp',
    '''    throw std::runtime_error("radaer_code: lines 1608-1613 not ported (not run in the BOMEX reference)");
''',
    '''    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aaod_ukca_ait_ins(((map_aod_wavel(1) + k) - 1)) = aaod_ukca_all_modes(1, k, (ukca_mode_setup::mode_ait_insol - 1));  // hand: lines 1608-1613
''')
sub('../../lfric_apps/interfaces/physics_schemes_interface/ukca/gen/radaer_kernel_mod.cpp',
    '''    throw std::runtime_error("radaer_code: lines 1621-1626 not ported (not run in the BOMEX reference)");
''',
    '''    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aod_ukca_acc_ins(((map_aod_wavel(1) + k) - 1)) = aod_ukca_all_modes(1, k, (ukca_mode_setup::mode_acc_insol - 1));  // hand: lines 1621-1626
''')
sub('../../lfric_apps/interfaces/physics_schemes_interface/ukca/gen/radaer_kernel_mod.cpp',
    '''    throw std::runtime_error("radaer_code: lines 1630-1635 not ported (not run in the BOMEX reference)");
''',
    '''    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aaod_ukca_acc_ins(((map_aod_wavel(1) + k) - 1)) = aaod_ukca_all_modes(1, k, (ukca_mode_setup::mode_acc_insol - 1));  // hand: lines 1630-1635
''')
sub('../../lfric_apps/interfaces/physics_schemes_interface/ukca/gen/radaer_kernel_mod.cpp',
    '''    throw std::runtime_error("radaer_code: lines 1643-1648 not ported (not run in the BOMEX reference)");
''',
    '''    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aod_ukca_cor_ins(((map_aod_wavel(1) + k) - 1)) = aod_ukca_all_modes(1, k, (ukca_mode_setup::mode_cor_insol - 1));  // hand: lines 1643-1648
''')
sub('../../lfric_apps/interfaces/physics_schemes_interface/ukca/gen/radaer_kernel_mod.cpp',
    '''    throw std::runtime_error("radaer_code: lines 1652-1657 not ported (not run in the BOMEX reference)");
''',
    '''    for (k = 1; k <= npd_ukca_aod_wavel; ++k) aaod_ukca_cor_ins(((map_aod_wavel(1) + k) - 1)) = aaod_ukca_all_modes(1, k, (ukca_mode_setup::mode_cor_insol - 1));  // hand: lines 1652-1657
''')
sub('../../lfric_apps/interfaces/physics_schemes_interface/ukca/gen/radaer_kernel_mod.cpp',
    '''#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
''',
    '''#include "science/physics_schemes/um/modules/nlsizes_namelist_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"  // hand
''')
