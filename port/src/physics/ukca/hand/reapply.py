#!/usr/bin/env python3
"""Hand fixes for the UKCA translation (physics/ukca/gen); run after every ukca/f2c regeneration (idempotent)."""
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
