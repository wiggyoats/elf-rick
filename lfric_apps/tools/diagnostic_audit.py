#!/usr/bin/env python3
# Which XIOS diagnostics the Fortran lfric_atm can send, which of them the suite's diagnostic files ask for, and what the port does with each.
#
#   python3 tools/diagnostic_audit.py <Fortran lfric_apps> [--unwritten] [--cases DIR] [--suite-file NAME]
#
# <Fortran lfric_apps>  the Met Office source tree (applications/, interfaces/, science/, rose-stem/)
# (default)             the tables of DIAGNOSTIC_AUDIT.md, on standard output
# --unwritten           only the ids that a suite file asks for and the port does not write
# --cases DIR           the reference cases under DIR whose configuration the port would refuse at the start (refuse_unported_diagnostics),
#                       by the rules of applications/gungho_model/diagnostic_requests.cpp; exit status 1 if there are any
#
# --suite-file NAME     the ids that file_def_diags_NAME.xml asks for and the port writes, one a line (for make_glob_cases.sh)
#
# The ids are those of the field definitions (field_def_diags.xml, field_def_initial_diags.xml, field_def_lbc_diags.xml) and the prognostics'. The senders are found
# by text: a statement that names the id in a write_field, init_diag or diagnostic_to_be_sampled call, or builds it from pieces. "no sender" is
# therefore a hint, not a proof. What the port writes is applications/gungho_model/diagnostic_table.inc, which the port itself uses.
import argparse
import collections
import glob
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
TABLE = os.path.join(HERE, '..', 'applications', 'gungho_model', 'diagnostic_table.inc')
UNVERIFIED = os.path.join(HERE, '..', 'applications', 'gungho_model', 'unverified_diagnostics.inc')
MIXING_RATIOS = ['m_v', 'm_cl', 'm_r', 'm_s', 'm_g', 'm_ci']


def without_comments(text):
    return re.sub(r'<!--.*?-->', '', text, flags=re.S)


def attribute(attrs, name):
    m = re.search(r'\b' + name + r'\s*=\s*"([^"]*)"', attrs)
    return m[1] if m else ''


def operands(text):
    return [m[0] for m in re.finditer(r'\$?\w+', text) if m[0][0].isalpha()]


def ported():
    with open(TABLE) as f:
        have = collections.defaultdict(list)
        for m in re.finditer(r'^\{"([^"]+)", "([^"]*)", "([^"]*)"\}', f.read(), re.M):
            have[m[1]].append(m[2])
        return dict(have)


def unverified(cv_scheme=None):
    """The ids the port writes only with LFRIC_UNVERIFIED=1 (diagnostic_unverified): with this cv_scheme, or for None with any."""
    with open(UNVERIFIED) as f:
        rows = re.findall(r'^\{"([^"]+)", "([^"]*)"\}', f.read(), re.M)
    return {i for i, scheme in rows if not scheme or cv_scheme == scheme}


def not_with(get):
    """The sites that diagnostic_ported leaves out for a configuration."""
    value = lambda key, default='': get(key, "'%s'" % default).strip("'")
    um = lambda section: value(section, 'none') == 'um'
    out = set()
    if um('aerosol') and get('coarse_rad_aerosol').lower() == '.true.':
        out.add('glomap_prime_mesh')
    if not any(um(s) for s in ('microphysics', 'convection', 'boundary_layer', 'aerosol', 'cloud')) and value('radiation') != 'socrates':
        out |= {'derived', 'external_forcing'}
    return out


def definitions(paths):
    """The field definitions: ids in order, and what an id is made of in the XML (field_ref, or the operands of its expression)."""
    ids, made_of = [], {}
    for p in paths:
        if not os.path.exists(p):
            continue
        s = without_comments(open(p).read())
        for m in re.finditer(r'<field\b([^>]*?)(/?)>([^<]*)', s):
            i = attribute(m[1], 'id')
            if not i:
                continue
            ids.append(i)
            parts = operands(m[3]) if not m[2] else []
            if not parts and attribute(m[1], 'field_ref'):
                parts = [attribute(m[1], 'field_ref')]
            if parts:
                made_of[i] = parts
    return ids, made_of


def sent_for(i, made_of, depth=0):
    if i not in made_of or depth > 16:
        return [i]
    out = []
    for p in made_of[i]:
        out += [x for x in sent_for(p, made_of, depth + 1) if x not in out]
    return out


def senders(root, ids):
    """id -> the Fortran files that send it."""
    found = collections.defaultdict(set)
    built = []  # (pattern, file) of the ids made of pieces
    known = set(ids)
    for top in ('science/gungho/source', 'science/shared', 'interfaces', 'applications/lfric_atm/source'):
        for d, _, names in os.walk(os.path.join(root, top)):
            if 'jedi' in d or 'unit-test' in d or '/build' in d:
                continue
            for n in names:
                if not re.search(r'\.[xf]90$', n, re.I):
                    continue
                s = open(os.path.join(d, n), errors='replace').read()
                s = re.sub(r'(?m)^\s*!.*$', '', s)
                s = re.sub(r'&[ \t]*(![^\n]*)?\n(\s*\n)*\s*&?', '', s)
                for line in s.split('\n'):
                    if not re.search(r'write_field|init_diag|samp|write_\w*diagnostic|field_name\s*=|field_is_active', line):
                        continue
                    for m in re.finditer(r'''(?:(?:'[^']*'|"[^"]*"|\w+(?:\([^'"()]*(?:\([^()]*\))?[^'"()]*\))?)\s*//\s*)+(?:'[^']*'|"[^"]*"|\w+(?:\([^'"()]*(?:\([^()]*\))?[^'"()]*\))?)''', line):
                        parts = [x.strip() for x in m[0].split('//')]
                        if any('__' in x and x[0] in '\'"' or x.strip('\'"') == 'height_' for x in parts):
                            built.append((re.compile(''.join(re.escape(x[1:-1]) if x[0] in '\'"' else r'\w*?' for x in parts) + r'\Z'), n))
                    for lit in re.findall(r'''['"]([A-Za-z]\w+)['"]''', line):
                        if lit in known:
                            found[lit].add(n)
                        for k in ('init_' + lit, lit + '1', lit + '2', lit + '3', 'init_' + lit + '1', 'init_' + lit + '2', 'init_' + lit + '3'):
                            if k in known and 'write_' in line and 'diagnostic' in line:
                                found[k].add(n)
    for i in ids:
        for pattern, n in built:
            if pattern.match(i):
                found[i].add(n)
    # the fields sent under their own names: the derived fields on W3 and Wtheta, the mixing ratios, the winds
    driver = 'gungho_diagnostics_driver_mod.F90'
    p = os.path.join(root, 'science/gungho/source/driver/create_physics_prognostics_mod.F90')
    s = re.sub(r'&\s*\n\s*', '', open(p).read())
    for m in re.finditer(r"make_spec\(\s*'(\w+)',\s*main%derived,\s*(W3|Wtheta)\b", s):
        if m[1] in known:
            found[m[1]].add(driver)
    for i in MIXING_RATIOS + ['u_in_w2h', 'v_in_w2h', 'w_in_wth']:
        for k in (i, 'init_' + i):
            if k in known:
                found[k].add(driver)
    return found


def suite_requests(root):
    out = collections.defaultdict(set)
    d = os.path.join(root, 'rose-stem/app/lfric_atm/file')
    for p in sorted(glob.glob(d + '/file_def_diags*.xml')) + [d + '/file_def_initial_diags.xml']:
        name = re.sub(r'^file_def_(diags_)?|\.xml$', '', os.path.basename(p))
        for m in re.finditer(r'<field\b([^>]*)>', without_comments(open(p).read())):
            out[attribute(m[1], 'field_ref') or attribute(m[1], 'id')].add(name)
    return out


def seconds(text, dt):
    m = re.match(r'([\d.]+)(ts|s|mi|h|d|mo|y)\Z', text)
    return float(m[1]) * {'ts': dt, 's': 1, 'mi': 60, 'h': 3600, 'd': 86400, 'mo': 2592000, 'y': 31104000}[m[2]] if m else -1.0


def files_of(path, dt, files, made_of, depth=0):
    if not os.path.exists(path) or depth > 8:
        return
    s = without_comments(open(path, errors='replace').read())
    for m in re.finditer(r'<\w+_definition\b([^>]*)>', s):
        if attribute(m[1], 'src'):
            files_of(os.path.join(os.path.dirname(path), attribute(m[1], 'src')), dt, files, made_of, depth + 1)
    made_of.update(definitions([path])[1] if '<field_definition' in s and '<file ' not in s else {})
    for m in re.finditer(r'<file\b([^>]*[^/])>(.*?)</file>', s, re.S):
        if attribute(m[1], 'enabled').lower() in ('.false.', 'false') or attribute(m[1], 'mode') == 'read':
            continue
        fields = [attribute(x[1], 'field_ref') or attribute(x[1], 'id') for x in re.finditer(r'<field\b([^>]*)>', m[2])]
        files.append((attribute(m[1], 'id'), seconds(attribute(m[1], 'output_freq'), dt), fields))


def check_tables():
    """Stops on a row that the port could only fail on: a field name that neither atm_sites.inc nor the port's sources have, an unverified id that is
    not in the table, or an output that conv_gr.cpp refuses in the middle of a run and unverified_diagnostics.inc does not refuse at its start."""
    app = os.path.dirname(TABLE)
    names = set()
    for p in glob.glob(os.path.join(app, '*.cpp')) + [os.path.join(app, 'atm_sites.inc')]:
        names.update(re.findall(r'"([^"\n]+)"', without_line_comments(open(p).read())))
    wrong = ['diagnostic_table.inc: no field %s (%s, %s)' % (f, i, s)
             for i, s, f in re.findall(r'^\{"([^"]+)", "([^"]*)", "([^"]*)"\}', open(TABLE).read(), re.M) if f and f not in names]
    have, behind = ported(), unverified()
    wrong += ['unverified_diagnostics.inc: %s is not in diagnostic_table.inc' % i for i in sorted(unverified('comorph') - set(have))]
    conv = open(os.path.join(app, '..', '..', 'interfaces', 'physics_schemes_interface', 'kernel', 'conv_gr.cpp')).read()
    outputs = re.findall(r'"(\w+)_data"', re.search(r'unverified_outputs\[\] = \{(.*?)\};', conv, re.S)[1])
    wrong += ['unverified_diagnostics.inc: no convection__%s, which conv_gr.cpp refuses' % n for n in outputs
              if 'convection__' + n in have and 'convection__' + n not in behind]
    if wrong:
        sys.exit('\n'.join(wrong))


def without_line_comments(text):
    return re.sub(r'(?m)//.*$', '', text)


def refused_cases(directory, have):
    bad = 0
    count = 0
    for d, sub, names in os.walk(directory, followlinks=False):
        sub[:] = [x for x in sub if x not in ('src', 'build', 'install', 'data-incoming')]
        if 'configuration.nml' not in names or 'iodef.xml' not in names:
            continue
        n = open(os.path.join(d, 'configuration.nml')).read()

        def get(key, default=''):
            m = re.search(r'^\s*' + key + r'\s*=\s*(.*?),?\s*$', n, re.M | re.I)
            return m[1].strip() if m else default

        true = lambda key, default='.false.': get(key, default).lower() in ('.true.', 't', '.t.')
        count += 1
        if not (true('use_xios_io', '.true.') and true('write_diag', '.true.')):
            continue
        dt = float(get('dt', '1').replace('d', 'e'))
        steps = int(get('timestep_end').strip("'")) - int(get('timestep_start', "'1'").strip("'")) + 1
        active = re.findall(r"'([^']+)'", get('diag_active_files'))
        files, made_of = [], {}
        files_of(os.path.join(d, 'iodef.xml'), dt, files, made_of)
        missing = set()
        out = not_with(get)
        for name, period, fields in files:
            if name == 'lfric_diag' and name in active:
                period = int(get('diagnostic_frequency', '1')) * dt
            if period <= 0 or (name not in active and period > steps * dt):
                continue
            for f in fields:
                for i in sent_for(f, made_of):
                    if i.startswith('init_') and not true('write_initial', '.true.'):
                        continue
                    if re.sub('^init_', '', i) in MIXING_RATIOS and get('moisture_formulation', "'dry'").strip("'") == 'dry':
                        continue
                    if not [s for s in have.get(i, []) if s not in out]:
                        missing.add('%s (%s)' % (f, name))
        print('%-60s %s' % (os.path.relpath(d, directory), 'REFUSED: ' + ', '.join(sorted(missing)) if missing else 'accepted'))
        bad += bool(missing)
    print('%d cases, %d refused' % (count, bad))
    if count == 0:
        sys.exit('no case (a directory with configuration.nml and iodef.xml) under ' + directory)
    return bad


def main():
    a = argparse.ArgumentParser()
    a.add_argument('source')
    a.add_argument('--unwritten', action='store_true')
    a.add_argument('--cases')
    a.add_argument('--suite-file')
    a = a.parse_args()
    check_tables()
    have = ported()
    if a.cases:
        sys.exit(1 if refused_cases(a.cases, have) else 0)
    meta = os.path.join(a.source, 'applications/lfric_atm/metadata')
    ids, made_of = definitions([os.path.join(meta, f) for f in ('field_def_diags.xml', 'field_def_initial_diags.xml', 'field_def_lbc_diags.xml')])
    asked = suite_requests(a.source)
    # (the prognostics are sent by their ids in the dictionary)
    dictionary = definitions([os.path.join(meta, 'lfric_dictionary.xml')])[0]
    ids += [i for i in dictionary if i not in ids and (i in have or i in asked or i in MIXING_RATIOS + ['theta', 'rho', 'exner'])]
    sent = senders(a.source, ids)
    unknown = sorted(set(have) - set(ids))
    if unknown:
        sys.exit('in the port\'s table but in no field definition: ' + ' '.join(unknown))
    behind = unverified()

    def status(i):
        parts = sent_for(i, made_of)
        lacking = [p for p in parts if p not in have]
        if i in made_of:
            return ('from XML' + (' (U)' if behind & set(parts) else ''), 'of ' + ', '.join(parts)) if not lacking else ('refused', 'XML, of ' + ', '.join(parts) + '; not written: ' + ', '.join(lacking))
        return ('written' + (' (U)' if i in behind else ''), ', '.join(dict.fromkeys(have[i]))) if not lacking else ('refused', '')

    rows = [(i, *status(i), ', '.join(sorted(sent[i])) or ('the XML' if i in made_of else 'no sender'), ', '.join(sorted(asked[i])) if i in asked else '')
            for i in ids]
    rows += [(i, 'refused', 'in no field definition', '', ', '.join(sorted(asked[i]))) for i in sorted(set(asked) - set(ids))
             if i not in have]
    if a.suite_file:
        for r in rows:
            if r[1] != 'refused' and a.suite_file in r[4].split(', '):
                print(r[0])
        return
    if a.unwritten:
        for r in rows:
            if r[1] == 'refused' and r[4]:
                print('| %s | %s | %s | %s |' % (r[0], r[2], r[3], r[4]))
        return
    n = collections.Counter(r[1] for r in rows)
    asked_n = collections.Counter(r[1] for r in rows if r[4])
    print('| port | ids | asked for by a suite file |\n|---|---|---|')
    for k in ('written', 'written (U)', 'from XML', 'from XML (U)', 'refused'):
        print('| %s | %d | %d |' % (k, n[k], asked_n[k]))
    group = None
    for r in sorted(rows, key=lambda r: r[0].split('__')[0] if '__' in r[0] else ''):
        g = r[0].split('__')[0] if '__' in r[0] else '(no section)'
        if g != group:
            group = g
            print('\n### %s\n\n| id | port | note | sent by | suite files |\n|---|---|---|---|---|' % g)
        print('| %s | %s | %s | %s | %s |' % r)


if __name__ == '__main__':
    main()
