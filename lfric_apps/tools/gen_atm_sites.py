#!/usr/bin/env python3
"""Generates applications/gungho_model/atm_sites.inc: for every kernel call site the
BOMEX capture covers, the Fortran invoke's actual arguments (from the
algorithm's .x90), each resolved to the name of the field in the algorithm's
collections (the alg's get_field calls rename some), and the shape of every
field as the Fortran captured it (type, number of values, dofs per cell) so the
port can lay its own fields out the same way.

usage: gen_atm_sites.py > applications/gungho_model/atm_sites.inc"""
import json, os, re, struct, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))  # lfric_apps
W = ROOT + '/reference/src/lfric_apps/applications/lfric_atm/working/'
# The captures the tables come from: BOMEX first (its layouts win), then the cases whose kernels BOMEX lacks. A
# capture of another number of levels is normalised to BOMEX's 85 (counts per component 4*nl, 4*(nl+1), ...).
CASES = ['bomex', 'gal10_bomex', 'gal10_cbl_dry', 'llcs', 'rad_gas', 'gal10_sahara', 'gal10_seaice', 'gal10_comp_tran_ref',
         'gal10_toga']
CASES += [c for c in os.environ.get('ATM_SITES_CASES', '').split(',') if c]
m = json.load(open(ROOT + '/reference/kcap/manifest.json'))
def rd(p):
    out = {}
    with open(p, 'rb') as f:
        f.read(8); (n,) = struct.unpack('<i', f.read(4))
        for _ in range(n):
            name = f.read(48).decode().strip()
            t, r, a, b, c = struct.unpack('<5i', f.read(20))
            size = 8 if t in (1, 4) else 4
            raw = f.read(a * b * c * size)
            out[name] = (t, a * b * c, raw)
    return out


# A 'glob:' case is a global capture (reference/atm/glob-*, one rank): its counts are scaled from its cells to the
# SCMs' 2x2 before the levels are normalised.
def case_dir(case):
    if case.startswith('lam:'): return ROOT + f'/reference/atm/lam-{case[4:]}'  # (a limited-area capture, likewise)
    return ROOT + (f'/reference/atm/glob-{case[5:]}' if case.startswith('glob:') else f'/reference/atm/scm-{case}')
def ncells_of(case):
    if not case.startswith(('glob:', 'lam:')): return 4
    d = case_dir(case) + '/kcap/'
    for l in sorted(os.listdir(d)):
        if l.endswith('_1_in.bin'):
            cap = rd(d + l)
            if 'ncell_2d_no_halos' in cap: return struct.unpack('<i', cap['ncell_2d_no_halos'][2])[0]
    raise SystemExit('no cell count for ' + case)
def nlayers_of(case):
    t = open(case_dir(case) + '/configuration.nml').read()
    return int(re.search(r'number_of_layers\s*=\s*(\d+)', t).group(1))
def norm(cnt, ndf, nl, nc=4):
    """count of a field's values in a case of nc cells and nl levels -> the count on the 2x2, 85-level reference"""
    if nc != 4 and cnt > 1:
        if cnt % nc: return None  # (shared dofs, as W2's faces: no per-cell layout)
        cnt = cnt // nc * 4
    if nl == 85 or cnt == 1: return cnt
    per3 = {1: 4 * nl, 2: 4 * (nl + 1), 6: 12 * nl + 4, 12: 12 * nl + 8}
    per2 = {1: 4, 2: 4 * (nl + 1), 6: 16, 12: 1028}
    ref3 = {1: 340, 2: 344, 6: 1024, 12: 1028}
    ref2 = {1: 4, 2: 344, 6: 16, 12: 1028}
    if ndf not in per3: return cnt
    if cnt % per3[ndf] == 0: return cnt // per3[ndf] * ref3[ndf]
    if cnt % per2[ndf] == 0: return cnt // per2[ndf] * ref2[ndf]
    raise SystemExit(f'cannot normalise {cnt} values of ndf {ndf} at {nl} levels')
def nst_of(case):
    """surface tiles of the case: the values per cell of its tile_fraction in a capture"""
    d = case_dir(case) + '/kcap/'
    if not os.path.isdir(d): return None
    for l in sorted(os.listdir(d)):
        if l.endswith('_1_in.bin'):
            cap = rd(d + l)
            if 'tile_fraction_data' in cap: return cap['tile_fraction_data'][1] // ncells_of(case)
    return None
NST = {c: nst_of(c) for c in CASES}
# (a case with radiation has its band fields allocated, so its layouts are a variant: +1000)
def rad_of(c): return os.path.exists(case_dir(c) + '/kcap/sw.args')
NST = {c: (None if NST[c] is None else NST[c] + (1000 if rad_of(c) else 0)) for c in CASES}
capdir = {}
for c in CASES:
    d = case_dir(c) + '/kcap/'
    if not os.path.isdir(d): continue
    for l in os.listdir(d):
        if l.endswith('.args'): capdir.setdefault(l[:-5], []).append((d, nlayers_of(c), CASES.index(c), NST[c], ncells_of(c)))
used = sorted(capdir, key=lambda k: (capdir[k][0][2], k))
STRUCT = re.compile(r'^(nlayers|ndf_|undf_|map_|ncell|kcap_|.*_stencil_)')


def split_top(s):
    out = []; d = 0; cur = ''
    for ch in s:
        if ch in '([': d += 1
        if ch in ')]': d -= 1
        if ch == ',' and d == 0:
            out.append(cur.strip()); cur = ''
        else:
            cur += ch
    if cur.strip(): out.append(cur.strip())
    return out


def clean(path):
    s = open(path).read()
    s = re.sub(r'!.*', '', s)
    return re.sub(r'&\s*\n\s*&?', '', s)


def invoke_args(x90, kernel):
    s = clean(W + x90)
    res = []
    for mm in re.finditer(r'\b(?:invoke_)?' + kernel + r'_kernel_type\s*\(', s):
        i = mm.end(); d = 1; j = i
        while d:
            if s[j] == '(': d += 1
            elif s[j] == ')': d -= 1
            j += 1
        res.append(split_top(s[i:j - 1]))
    return res


def aliases(x90):
    s = clean(W + x90)
    al = {}
    for mm in re.finditer(r"%\s*get_field\s*\(\s*'([a-z0-9_]+)'\s*,\s*([A-Za-z0-9_]+)\s*\)", s, re.I):
        al[mm.group(2).lower()] = mm.group(1)
    return al


def meta_spaces(kernel):
    path = None
    for dp, dn, fn in os.walk(W + 'kernel'):
        if kernel + '_kernel_mod.f90' in fn: path = dp + '/' + kernel + '_kernel_mod.f90'
    if not path:
        for dp, dn, fn in os.walk(W):
            if kernel + '_kernel_mod.f90' in fn: path = dp + '/' + kernel + '_kernel_mod.f90'
    if not path: raise SystemExit('no kernel module for ' + kernel)
    s = clean(path)
    i = s.lower().index('meta_args')
    i = s.index('(/', i) + 2
    j = s.index('/)', i)
    out = []
    for a in split_top(s[i:j]):
        m = re.match(r'arg_type\s*\((.*)\)\s*$', a, re.I | re.S)
        parts = split_top(m.group(1))
        kind = parts[0].upper()
        sp = ''
        if kind == 'GH_FIELD':
            sp = [p for p in parts[3:] if not re.match(r'(stencil|mesh_arg)', p, re.I)][0].lower()
        out.append((kind, sp))
    return out


def score(inv, user):
    names = {a['name'][:-5] if a['name'] and a['name'].endswith('_data') else a['name'] for a in user if a['name']}
    return sum(1 for e in inv if e in names)


layout = {}
alt_layout = {}
sites = []
for k in used:
  if k not in m: continue  # (a kernel the manifest lacks, such as orographic_drag, is called by hand)
  for ci, (KC, NL, _, NS, NC) in enumerate(capdir[k]):
    if ci > 0 and any(NS == e[3] and NL == e[1] for e in capdir[k][:ci]) and False: continue
    v = m[k]; site = v['site'].split(':')[0].replace('_psy.f90', '.x90')
    if not os.path.exists(W + site):
        print(f'// {k}: {site} is hand-written (psykal_lite); bound in code', file=sys.stderr)
        continue
    kern = v['kernel']
    if site.startswith('psy/'): site = 'algorithm/' + kern.replace('_kernel_type', '') + '_alg_mod.x90'
    user = [a for a in v['args'] if a['literal'] or not STRUCT.match(a['name'])]
    cands = invoke_args(site, kern)
    cands = [c[2:-1] if (c[:2] == ['ncells', 'ncells_halo'] and c[-1] == 'stencil_depth') else c for c in cands]
    cands = [c for c in cands if len(c) == len(user)]
    if not cands: print("NO CAND", k, len(user), [len(c) for c in invoke_args(site, kern)], file=sys.stderr); continue
    inv = max(cands, key=lambda c: score(c, user))
    al = aliases(site)
    cap = rd(KC + k + '_1_in.bin')
    if any(a['name'] and a['name'].endswith('_data') and a['name'] not in cap for a in user) and os.path.exists(KC + k + '_2_in.bin'):
        cap = rd(KC + k + '_2_in.bin')  # (a site that runs twice per step with different arguments, e.g. taux then tauy)
    if any(a['name'] and a['name'].endswith('_data') and a['name'] not in cap for a in user):
        # (one key for calls of different fields whose capture is not the call the manifest lists, as interp_edge.1 of
        # bl_hoc_exp_alg: the port binds it in code)
        print(f'// {k}: the capture is another call than the listed one; bound in code', file=sys.stderr)
        continue
    # (ndf, undf) triples of the capture, to give each field its dofs per cell
    triples = {}
    for n, (t, cnt, raw) in cap.items():
        if n.startswith('undf_'):
            triples[n[5:]] = struct.unpack('<i', raw)[0]
    ndfs = {n[4:]: struct.unpack('<i', raw)[0] for n, (t, cnt, raw) in cap.items() if n.startswith('ndf_')}
    undf_ndf = {}
    for n, u in triples.items(): undf_ndf.setdefault(u, set()).add(ndfs[n])
    meta = meta_spaces(kern)
    if len(meta) != len(user): raise SystemExit(f'{k}: {len(meta)} metadata args but {len(user)} arguments')
    # the spaces of the call in order of first appearance, and their dofs per cell as the capture lists them
    labels = []
    for mk, msp in meta:
        if mk == 'GH_FIELD' and msp not in labels: labels.append(msp)
    ndf_list = [struct.unpack('<i', raw)[0] for n, (t, cnt, raw) in cap.items() if n.startswith('ndf_')]
    undf_list = [struct.unpack('<i', raw)[0] for n, (t, cnt, raw) in cap.items() if n.startswith('undf_')]
    args = []
    for (a, e), (mk, msp) in zip(zip(user, inv), meta):
        if a['literal']:
            args.append(('', e, '', 0, 0, 0, '')); continue
        nm = a['name']
        if nm.endswith('_data') or a['expr'].endswith('%data'):
            psy = nm[:-5] if nm.endswith('_data') else nm
            base = e.strip().lower()
            fld = al.get(base, base) if re.fullmatch(r'[a-z0-9_]+', base) else e.strip()
            t, cnt, raw = cap[nm]
            per_lev = 0
            sp = cnt  # values of the field's space (an empty field holds one value but is in a space)
            nd = sorted(undf_ndf.get(cnt, [0]))
            if cnt == 1:
                nd = [0]; sp = 0
                for tn, u in triples.items():
                    if tn.endswith('_' + psy) and u > 1:
                        nd = [ndfs[tn]]; sp = u
            if cnt == 1 and sp == 0 and msp in labels and len(labels) == len(ndf_list) and len(undf_list) == len(ndf_list):
                # (an empty field is in the space its argument label names)
                u = undf_list[labels.index(msp)]
                if u > 1:
                    nd = [ndf_list[labels.index(msp)]]; sp = u
                    if ndf_list[labels.index(msp)] == 1 and u % (NC * (NL + 1)) == 0: per_lev = u // NC * 4 // (NL + 1)  # (per level and one more: scaled with the run's levels)
                elif u == 0 and ndf_list[labels.index(msp)] > 1: nd = [ndf_list[labels.index(msp)]]  # (an empty space of dofs without values)
            if len(nd) > 1 and msp in labels and len(labels) == len(ndf_list): nd = [ndf_list[labels.index(msp)]]
            elif len(nd) > 1 and msp in ('wtheta', 'w3', 'w2', 'w1'): nd = [{'wtheta': 2, 'w3': 1, 'w2': 6, 'w1': 12}[msp]]
            n0 = nd[0] if len(nd) == 1 else nd[-1]
            cnt, sp = norm(cnt, n0, NL, NC), norm(sp, n0, NL, NC)
            if cnt is None or sp is None:
                # (a global capture's field of shared dofs: the SCMs' layout stands; a new site cannot use it)
                # (a new site's argument too: the field's layout must come from another site or the algorithm, as
                # copy_field_properties)
                if ci == 0: print(f'// SHARED {k}: {nm} has no per-cell layout in a global capture', file=sys.stderr)
                args.append((psy, e.strip(), fld, t, 0, 0, msp)); continue
            if per_lev and cnt == 1: sp = -per_lev
            args.append((psy, e.strip(), fld, t, cnt, nd[0] if len(nd) == 1 else -len(nd), msp))
            lay = (t, cnt, args[-1][5], sp)
            if args[-1][5] == 1 and cnt > 1 and cnt % (4 * (NL + 1)) == 0:
                # (a 2D multidata field of one value per level and one more: scaled with the run's levels)
                lay = (t, -(cnt // (NL + 1)), 1, -(cnt // (NL + 1)))
            if (fld, NS) in layout and layout[(fld, NS)][:3] != lay[:3] and layout[(fld, NS)][1] != 1 and lay[1] != 1:
                print(f'// CONFLICT {fld}: {layout[(fld, NS)]} vs {lay} (site {k}, nst {NS})', file=sys.stderr)
            # (the first capture that has a field gives its layout, BOMEX's before the others'; a later one only
            # settles the dofs per cell when the first could not)
            lk = (fld, NS)
            if lk not in layout or (layout[lk][2] < 0 and lay[2] > 0 and layout[lk][:2] == lay[:2]): layout[lk] = lay
            elif (layout[lk][1] == 1) != (lay[1] == 1) and lk not in alt_layout:
                # (empty in one case, allocated in another: the other variant is kept as a row with nst + 5000)
                alt_layout[lk] = lay
                print(f'// ALT {fld}: {layout[lk]} vs {lay} (site {k}, nst {NS})', file=sys.stderr)
        else:
            args.append((nm, e.strip(), '', 0, 0, 0, ''))
    if ci == 0: sites.append((k, args))

print('// Generated by tools/gen_atm_sites.py from reference/kcap/manifest.json, the algorithms\' .x90 and')
print('// the BOMEX capture. {psy var, Fortran actual argument, field name, type (1 real, 3 int), values, ndf}.')
print('struct SiteArgInfo { const char* psy; const char* expr; const char* field; int type; int count; int ndf; const char* space; };')
print('struct SiteInfo { const char* key; std::vector<SiteArgInfo> args; };')
print('static const std::vector<SiteInfo> site_table = {')
for k, args in sites:
    print(f' {{"{k}", {{')
    for a in args:
        print('  {' + ', '.join(f'"{x}"' if isinstance(x, str) else str(x) for x in a) + '},')
    print(' }},')
print('};')
# the orography gradients: fields of sd_orog's space that only the orographic drag kernel reads
for (f, ns) in list(layout):
    if f == 'sd_orog':
        for g in ('grad_xx_orog', 'grad_xy_orog', 'grad_yy_orog'): layout[(g, ns)] = layout[(f, ns)]
print('struct LayoutInfo { const char* field; int type; int count; int ndf; int space_count; int nst; };  // nst: surface tiles of the capture')
print('static const std::vector<LayoutInfo> layout_table = {')
for (f, ns), (t, c, nd, sp) in sorted(layout.items(), key=lambda kv: (kv[0][0], -(kv[0][1] or 0))):
    print(f' {{"{f}", {t}, {c}, {nd}, {sp}, {ns or 0}}},')
for (f, ns), (t, c, nd, sp) in sorted(alt_layout.items(), key=lambda kv: (kv[0][0], -(kv[0][1] or 0))):
    print(f' {{"{f}", {t}, {c}, {nd}, {sp}, {(ns or 0) + 5000}}},')
print('};')

# ---- the initial values the field-initialisation algorithms set (setval_c) ----
INIT = ['init_chemistry_fields', 'init_radiation_fields', 'init_microphysics_fields', 'init_orography_fields', 'init_turbulence_fields',
        'init_convection_fields', 'init_cloud_fields', 'init_surface_fields', 'init_soil_fields', 'init_snow_fields',
        'init_aerosol_fields']
print('// The setval_c / int_setval_c calls of the init_*_fields algorithms, in order: {algorithm, field, value, enclosing condition}.')
print('struct InitSet { const char* alg; const char* field; const char* value; const char* cond; bool is_int; };')
print('static const std::vector<InitSet> init_table = {')
for alg in INIT:
    x90 = f'algorithm/{alg}_alg_mod.x90'
    al = aliases(x90)
    s = clean(W + x90)
    s = s[s.index('subroutine ' + alg + '_alg'):]
    # statements, with their if-nesting
    stack = []
    sels = []
    pos = 0
    toks = re.finditer(r'(?im)^\s*(if\s*\((.*)\)\s*then\s*$|else\s*if\s*\((.*)\)\s*then\s*$|else\s*$|end\s*if\s*$|select\s+case\s*\((.*)\)\s*$|case\s*\((.*)\)\s*$|case\s+default\s*$|end\s+select\s*$|if\s*\((.*?)\)\s*call\s+invoke\s*\(|call\s+invoke\s*\()', s)
    for t in toks:
        txt = t.group(1).lower()
        if txt.startswith('select'): sels.append(t.group(4).strip()); stack.append(''); continue
        if txt.startswith('case default'): stack[-1] = 'default'; continue
        if re.match(r'case\s*\(', txt): stack[-1] = sels[-1] + ' == ' + t.group(5).strip(); continue
        if re.match(r'end\s+select', txt): sels.pop(); stack.pop(); continue
        if re.match(r'if\s*\(.*\)\s*then', txt): stack.append(t.group(2).strip()); continue
        if re.match(r'else\s*if', txt): stack[-1] = '!(' + stack[-1] + ') && ' + t.group(3).strip(); continue
        if txt.startswith('else'): stack[-1] = '!(' + stack[-1] + ')'; continue
        if re.match(r'end\s*if', txt): stack.pop(); continue
        cond = ' && '.join([c for c in stack if c] + ([t.group(6).strip()] if t.group(6) else []))
        i = t.end(); d = 1; j = i
        while d:
            if s[j] == '(': d += 1
            elif s[j] == ')': d -= 1
            j += 1
        for a in split_top(s[i:j - 1]):
            mm = re.match(r'(int_)?setval_c\s*\(\s*([A-Za-z0-9_]+)\s*,\s*(.*)\)$', a, re.I | re.S)
            if mm:
                fld = al.get(mm.group(2).lower(), mm.group(2).lower())
                val = re.sub(r'_(r|i)_def', '', mm.group(3).strip())
                print(f' {{"{alg}", "{fld}", "{val}", "{cond}", {"true" if mm.group(1) else "false"}}},')
print('};')
