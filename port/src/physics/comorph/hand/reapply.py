#!/usr/bin/env python3
"""Hand fixes for things f2c cannot translate; run after every f2c regeneration (idempotent)."""
import os, re
D = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..')
def sub(path, a, b):
    p = os.path.join(D, path); s = open(p).read()
    if a in s: open(p, 'w').write(s.replace(a, b)); print('patched', path)
    elif b not in s: print('!! cannot patch', path)
sub('gen/limit_turb_perts.cpp',
'''        /* F2C-UNSUPPORTED (line 171): maxval without arrays */
        throw std::runtime_error("limit_turb_perts: line 171 not ported (maxval without arrays)");
''',
'''        min_w = std::max(std::max(std::abs(ftl(i, j, k)) / max_tl, std::abs(fqw(i, j, k)) / max_qw),
                         std::max(std::abs(fu_rh(i, j, k)) / max_uv, std::abs(fv_rh(i, j, k)) / max_uv));  // hand
''')
sub('gen/assign_fields.cpp',
'''  /* F2C-UNSUPPORTED (line 325): section used as element */
  throw std::runtime_error("assign_fields: line 325 not ported (section used as element)");
''',
'''  grid.r_surf = V2<double>{&r_theta_levels(lb(1), lb(2), 0), lb(1), r_theta_levels.n1, lb(2), r_theta_levels.n2};  // hand
''')
P = [('params_cl','cl',0,'1.0E8f','zero','1.0f','1.0e-6f','i_sg_frac_liq','i_cf'),
     ('params_rain','rain',0,'1000.0f','zero','1.0f','0.0f','i_sg_frac_prec','i_graup'),
     ('params_cf','cf',1,'300.0f','(-one / 8.18f)','10.0f','5.0e-6f','i_sg_frac_ice','i_rain'),
     ('params_snow','snow',1,'300.0f','zero','10.0f','0.0f','i_sg_frac_ice','i_rain'),
     ('params_graup','graup',1,'100.0f','zero','1.0f','0.0f','i_sg_frac_prec','i_rain')]
for (nm, cn, ice, n, f, a, rm, sg, fr) in P:
    sub('modules/comorph_constants_mod.hpp', 'inline cond_params_type %s;' % nm,
        'inline cond_params_type %s{.cond_name = "%s", .l_ice = %d, .cp = 0.0f, .rho = 0.0f, .n = %s, .fac_tdep_n = %s, .area_coef = %s, .r_min = %s, .i_sg = %s, .i_frzmlt = %s, .i_cond_frzmlt = 0};  // hand: structure constructor' % (nm, cn, ice, n, f, a, rm, sg, fr))
