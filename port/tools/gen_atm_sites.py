#!/usr/bin/env python3
"""Generates src/apps/gungho_model/atm_sites.inc: for every kernel call site the
BOMEX capture covers, the Fortran invoke's actual arguments (from the
algorithm's .x90), each resolved to the name of the field in the algorithm's
collections (the alg's get_field calls rename some), and the shape of every
field as the Fortran captured it (type, number of values, dofs per cell) so the
port can lay its own fields out the same way.

usage: gen_atm_sites.py > src/apps/gungho_model/atm_sites.inc"""
import json, os, re, struct, sys

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
W = ROOT + '/reference/src/lfric_apps/applications/lfric_atm/working/'
KC = ROOT + '/reference/atm/scm-bomex/kcap/'
m = json.load(open(ROOT + '/reference/kcap/manifest.json'))
used = sorted(l[:-5] for l in os.listdir(KC) if l.endswith('.args'))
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
sites = []
for k in used:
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
            sp = cnt  # values of the field's space (an empty field holds one value but is in a space)
            nd = sorted(undf_ndf.get(cnt, [0]))
            if cnt == 1:
                nd = [0]; sp = 0
                for tn, u in triples.items():
                    if tn.endswith('_' + psy) and u > 1:
                        nd = [ndfs[tn]]; sp = u
            args.append((psy, e.strip(), fld, t, cnt, nd[0] if len(nd) == 1 else -len(nd), msp))
            lay = (t, cnt, args[-1][5], sp)
            if fld in layout and layout[fld][:3] != lay[:3] and layout[fld][1] != 1 and lay[1] != 1:
                print(f'// CONFLICT {fld}: {layout[fld]} vs {lay} (site {k})', file=sys.stderr)
            if fld not in layout or layout[fld][1] == 1 or (layout[fld][3] == 0 and lay[3] > 0): layout[fld] = lay
        else:
            args.append((nm, e.strip(), '', 0, 0, 0, ''))
    sites.append((k, args))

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
print('struct LayoutInfo { const char* field; int type; int count; int ndf; int space_count; };')
print('static const std::vector<LayoutInfo> layout_table = {')
for f, (t, c, nd, sp) in sorted(layout.items()):
    print(f' {{"{f}", {t}, {c}, {nd}, {sp}}},')
print('};')

# ---- the initial values the field-initialisation algorithms set (setval_c) ----
INIT = ['init_radiation_fields', 'init_microphysics_fields', 'init_orography_fields', 'init_turbulence_fields',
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
