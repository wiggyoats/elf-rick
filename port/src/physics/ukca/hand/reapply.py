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
