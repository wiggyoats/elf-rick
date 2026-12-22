#!/usr/bin/env python3
"""Hand fixes for the HoC / Smith translation (science/physics_schemes/hoc/gen); run after every hoc/f2c regeneration (idempotent)."""
import os
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')


def sub(path, a, b):
    p = os.path.join(D, path)
    s = open(p).read()
    if a in s:
        open(p, 'w').write(s.replace(a, b))
        print('patched', path)
    elif b not in s:
        print('!! cannot patch', path)


import re


def sub_re(path, a, b):
    p = os.path.join(D, path)
    s = open(p).read()
    s2 = re.sub(a, b, s, flags=re.S)
    if s2 != s:
        open(p, 'w').write(s2)
        print('patched', path)


# array_dims: the UM mirror's struct (atm_fields_bounds_mod::pdims is passed to tr_mix)
sub_re('types.hpp', r'struct array_dims \{.*?\n\};\n', '')
sub('types.hpp', 'struct array_dims;\n',
    '}  // namespace lfric::physics::hoc\n#include "science/physics_schemes/um/modules/atm_fields_bounds_mod.hpp"\n'
    'namespace lfric::physics::hoc {\nusing array_dims = ::lfric::physics::atm_fields_bounds_mod::array_dims;  // hand\n')

# select case (model_type) / case default: the translator dropped the default case's condition
sub('gen/bl_diags_mod.cpp', '{ const auto _c1 = model_type;\n   {\n    throw',
    '{ const auto _c1 = model_type;\n   if (_c1 != mt_single_column && _c1 != mt_lfric) {  // hand: case default\n    throw')

# bl_diag: the module variable, in the translated type (the UM mirror's BLDiag is the hand-ported kernels' one)
sub('gen/bl_hoc_exp_kernel_mod.cpp', '  using bl_diags_mod::bl_diag;',
    '  strnewbldiag& bl_diag = hoc_bl_diag;  // hand')
sub('gen/bl_hoc_exp_kernel_mod.cpp', '#include "science/physics_schemes/um/modules/bl_diags_mod.hpp"\n',
    '#include "science/physics_schemes/hoc/hand/bl_diag.hpp"\n#include "science/physics_schemes/um/buoy_tq.hpp"\n')

# l_scmdiags(nscmdpkgs) = .false. (a parameter array)
sub('gen/bl_hoc_exp_kernel_mod.cpp', '  /* F2C-UNSUPPORTED: parameter array l_scmdiags */',
    '  A1<lg> l_scmdiags(1, nscmdpkgs);  // hand: parameter array, all .false.\n'
    '  for (int _i = 1; _i <= nscmdpkgs; ++_i) l_scmdiags(_i) = false;')

# buoy_tq: the hand-ported routine (science/physics_schemes/um/buoy_tq.cpp)
sub('gen/bl_hoc_exp_kernel_mod.cpp',
    '  /* F2C-UNSUPPORTED (line 756): unknown routine buoy_tq */\n'
    '  throw std::runtime_error("bl_hoc_exp_code: line 756 not ported (unknown routine buoy_tq)");',
    '  ::lfric::physics::buoy_tq(seg_len, bl_levels, p_theta_levels, temperature, q, qcf, qcl, bulk_cloud_fraction, bt, bq,\n'
    '                            bt_cld, bq_cld, bt_gb, bq_gb, a_qs, a_dqsdt, dqsdt);  // hand')

# my_prod_adj_fact(1:max_bl_levels) = 0.225 (a parameter array)
sub('modules/mym_option_mod.hpp', '// F2C-TODO: my_prod_adj_fact: array init my_prod_adj_fact',
    'inline constexpr double my_prod_adj_fact_v = 0.225;  // hand: my_prod_adj_fact(1:max_bl_levels) = 0.225\n'
    'inline constexpr double my_prod_adj_fact(int) { return my_prod_adj_fact_v; }')

# tr_mix of w (bl_mix_w): rhokm_mix(1:seg_len,2:bl_levels) and rhokm_mix(1:seg_len,1) are sections, alpha_cd an array
sub('gen/bl_hoc_exp_kernel_mod.cpp',
    '    /* F2C-UNSUPPORTED (line 903): scalar actual for assumed-shape dummy */\n'
    '    throw std::runtime_error("bl_hoc_exp_code: line 903 not ported (scalar actual for assumed-shape dummy)");',
    '    {  // hand: line 903\n'
    '      std::vector<double> alpha_cd_a(static_cast<std::size_t>(bl_levels), 0.0);\n'
    '      for (int k2 = 1; k2 <= bl_levels; ++k2) alpha_cd_a[std::size_t(k2 - 1)] = bl_option_mod::alpha_cd(k2);\n'
    '      tr_mix(&r_theta_levels(1, 0), &r_rho_levels(1, 1), atm_fields_bounds_mod::pdims, bl_levels, alpha_cd_a.data(),\n'
    '             V2<double>{&rhokm_mix(1, 2), 1, seg_len, 1, bl_levels - 1}, V1<double>{&rhokm_mix(1, 1), 1, seg_len},\n'
    '             dtrdz_charney_grid, zeroes_2d, zeroes_2d, kent_dummy, zeroes_ent, zeroes_ent, zeroes_ent, kent_dummy,\n'
    '             zeroes_ent, zeroes_ent, zeroes_ent, zeroes_2d, zeroes_2d, z_rho, w_mixed, w_flux, surf_dep_flux);\n'
    '    }')
