#!/usr/bin/env python3
"""Compares what the port takes for an option the namelist leaves out with what the Fortran has for it, and shows which existing
namelists leave out an option where the two could differ.

The Fortran's configuration modules (*_config_mod.f90, generated from the metadata) initialise a logical to .false., and an enumeration,
integer, real or character to a missing-data value (emdi, imdi, rmdi, cmdi). A fallback in the port is right only if it is that value, or if

  * the option is in required_options of gungho_model.cpp: the run stops when it is left out and used, or
  * it is in SAME below: with a missing-data value the Fortran does what the port does with its fallback (each with the reason).

Fallbacks are found in the port's sources: get_logical and get_string (and their local wrappers) with a last argument, a value or a variable,
`raw(...) ? get_...(...) : x`, and `if (raw(...)) variable = ...`, whose fallback is the variable's initial value. It also reports an option
the port asks for by a name or group the Fortran does not have (JULES_OWN and OTHER_GROUP hold the known ones), since such a read always
gives the fallback.

usage: option_defaults.py <Fortran working dir>[,<another>] [<namelist or directory> ...]
       option_defaults.py --against <git revision> <Fortran working dir>[,...] [<namelist or directory> ...]
Without namelists it looks at the reference cases. It fails on an unexplained fallback, and on a namelist that would now stop the run.
With --against it also lists every option whose fallback differs from that revision's, with the namelists that leave it out, and fails if
one of them uses it (CHANGED_USED holds when the option is used; without an entry it always is).
"""
import glob
import io
import os
import re
import subprocess
import sys
import tarfile

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import option_audit as oa  # noqa: E402

TABLE = "lfric_apps/applications/gungho_model/gungho_model.cpp"
MISSING = {"", "imdi", "rmdi", "emdi", "RMDI", "lfric::RMDI", "-32768.0 * 32768.0", "-1073741824.0", "-32768", "-2147483647", "0x0"}
NO_EFFECT = "no effect on the results"
ONLY_EQUALS = "the Fortran only asks whether it equals another value"
READ_BEFORE = "read before without a fallback, so a run without it has stopped (config.cpp)"
SAME = {
    ("aerosol", "activation_scheme"): "the Fortran asks for 'jones' only",
    ("base_mesh", "geometry"): READ_BEFORE, ("base_mesh", "topology"): READ_BEFORE, ("base_mesh", "prime_mesh_name"): READ_BEFORE,
    ("convection", "cv_scheme"): ONLY_EQUALS,
    ("formulation", "moisture_formulation"): "read before without a fallback (gungho_model.cpp)",
    ("initial_temperature", "perturb"): "the Fortran asks for 'random' only",
    ("initial_wind", "profile"): "gravity_wave: read only to refuse the other profiles; its start has no wind",
    ("logging", "run_log_level"): NO_EFFECT,
    ("physics", "gw_segment"): NO_EFFECT, ("physics", "sw_inc_segment_limit"): NO_EFFECT, ("physics", "lw_inc_segment_limit"): NO_EFFECT,
    ("radiation", "n_horiz_ang"): "used with topography 'horizon' only, where it is read without a fallback",
    ("radiation", "n_horiz_layer"): "used with topography 'horizon' only, where it is read without a fallback",
    ("section_choice", "aerosol"): ONLY_EQUALS, ("section_choice", "chemistry"): ONLY_EQUALS, ("section_choice", "cloud"): ONLY_EQUALS,
    ("section_choice", "convection"): ONLY_EQUALS, ("section_choice", "electric"): ONLY_EQUALS,
    ("section_choice", "microphysics"): ONLY_EQUALS, ("section_choice", "spectral_gwd"): ONLY_EQUALS,
    ("transport", "scheme"): "read again without a fallback (gungho_model.cpp)",
    ("transport", "cfl_mol_1d_stab"): "transport.cpp stops when it is used and left out",
    ("transport", "cfl_mol_2d_stab"): "transport.cpp stops when it is used and left out",
    ("boundaries", "inner_width_ns"): "read without a fallback when rim_width_ns > 0, the only use",
    ("boundaries", "outer_width_ns"): "read without a fallback when rim_width_ns > 0, the only use",
    ("jules_vegetation", "can_rad_mod"): "JULES keeps its own default (no case matches)",
    ("jules_vegetation", "photo_model"): "JULES keeps its own default (no case matches)",
    ("jules_vegetation", "stomata_model"): "JULES keeps its own default (no case matches)",
}
for _gas in "cfc11 cfc12 cfc113 ch4 co co2 cs h2 h2o hcfc22 hcn he hfc134a k li n2 n2o na nh3 o2 o3 rb so2 tio vo".split():
    SAME[("radiative_gases", _gas + "_rad_opt")] = "where the fallback is used the Fortran asks for 'ancil' or 'prognostic' only"
for _k in ("sst_source", "sea_ice_source", "snow_source"):
    SAME[("initialization", _k)] = "the Fortran asks for 'start_dump' and 'surf' only, and otherwise reads the ancillary (snow: the dump's)"
CHANGED_USED = {
    ("blayer", "adv_turb_field"): ["physics", "blayer:bl_scheme=HoC"],
    ("physics", "sample_physics_scalars"): ["physics"], ("physics", "sample_physics_winds"): ["physics"],
    ("boundaries", "normal_only"): ["boundaries:limited_area=.true."],
    ("vapour_relax", "variable"): ["physics", "section_choice:external_forcing=.true.", "external_forcing:vapour_relaxation=.true."],
    ("transport", "cfl_mol_1d_stab"): ["dynamics"], ("transport", "cfl_mol_2d_stab"): ["dynamics"],
}
# a changed fallback that cannot change a run which finished before
CHANGED_SAFE = {(g, "fail_on_non_converged"): "only a solver that misses its tolerance looks at it, and that stopped the run before"
                for g in ("solver", "mixed_solver", "helmholtz_solver")}
# not options of LFRic: JULES' or the UM's own switches, which LFRic leaves at (or sets to) the fallback
JULES_OWN = {("jules_sea_seaice", "alphac"), ("jules_sea_seaice", "l_cice_alb"), ("jules_sea_seaice", "l_ssice_albedo"),
             ("jules_surface", "l_anthrop_heat_use_wrr"), ("jules_urban", "l_moruses_macdonald"), ("jules_urban", "l_urban_empirical"),
             ("convection", "adv_conv_prog_dq"), ("convection", "adv_conv_prog_dtheta")}


def fortran_options(dirs):
    out = {}
    for d in dirs:
        for f in glob.glob(os.path.join(d, "**", "*_config_mod.f90"), recursive=True):
            group, opts = oa.options_of(f)
            text = open(f, errors="replace").read()
            for o in opts if group else ():
                m = re.search(r"protected\s*::\s*%s(?:\([^)]*\))?\s*=\s*(\S+)" % o, text, re.I)
                out[(group, o)] = (opts[o]["type"], m.group(1) if m else "unset")
    return out


def group_variables(text):
    """name -> group, for `const char* g = "group"` (one per file, as the module mirrors have it)."""
    names = {}
    for m in re.finditer(r'const char\* (\w+) = "(\w+)"', text):
        names.setdefault(m.group(1), set()).add(m.group(2))
    return {k: next(iter(v)) for k, v in names.items() if len(v) == 1}


def initial_value(sources, path, variable):
    name = re.sub(r"\.clear$", "", variable).split("::")[-1].split(".")[-1]
    near = [path] + [p for p in sources if p.endswith(("gungho_model.hpp", "config.hpp", "chemistry_config_mod.hpp"))]
    found = []
    for p in near:
        for m in re.finditer(r"(?:^|[,\s])%s\s*(?:=\s*([^;,]+)|(;)|(?:\(\w+\))?\s*\{)" % re.escape(name), sources[p]):
            value = (m.group(1) or "").strip()
            if "get_" not in value and "nml" not in value and "raw(" not in value:
                found.append(value)
    return found


def fallbacks(sources):
    """(group, option) -> {(fallback, file:line)}; and the reads whose names are not literals."""
    out, open_reads = {}, []

    def add(g, k, value, path, text, at):
        out.setdefault((g.lower(), k.lower()), set()).add((value, "%s:%d" % (os.path.basename(path), text.count("\n", 0, at) + 1)))

    for path, text in sources.items():
        if os.path.basename(path).startswith("namelist."):
            continue
        groups = group_variables(text)
        name = r'(?:"(\w+)"|(\w+))'
        for m in re.finditer(r'(?:get_string|get_logical|\bstr|\bcfg\.[sb])\(\s*%s,\s*%s,\s*(?:"([^"]*)"|(true|false))\)' % (name, name), text):
            g, k = m.group(1) or groups.get(m.group(2)), m.group(3)
            value = m.group(5) if m.group(5) is not None else m.group(6)
            if g and k:
                add(g, k, value, path, text, m.start())
            elif value not in ("", "false", "none", "off"):
                open_reads.append("%s:%d %s" % (os.path.basename(path), text.count("\n", 0, m.start()) + 1, m.group(0)))
        # a fallback that is a variable (the prime mesh's name, say)
        for m in re.finditer(r'(?:get_string|get_logical|\bstr|\bcfg\.[sb])\(\s*%s,\s*"(\w+)",\s*([A-Za-z_][\w.]*)(?:\(\))?\)' % name, text):
            g = m.group(1) or groups.get(m.group(2))
            if g and m.group(4) not in ("true", "false"):
                add(g, m.group(3), re.sub(r"\.c_str$", "", m.group(4)), path, text, m.start())
        for m in re.finditer(r'raw\(\s*%s,\s*"(\w+)"\)\s*\?\s*[^:;]*?get_\w+\([^)]*\)\s*:\s*([^;,)]+)' % name, text):
            g = m.group(1) or groups.get(m.group(2))
            if g:
                add(g, m.group(3), m.group(4).strip(), path, text, m.start())
        for m in re.finditer(r'\bcfg\.i\("(\w+)", "(\w+)", (\w+)\)', text):
            add(m.group(1), m.group(2), m.group(3), path, text, m.start())
        for m in re.finditer(r'if \((?:[^()]*\|\| )?\w+\.raw\(\s*%s,\s*"(\w+)"\)\)\s*\{?\s*([\w.:]+)' % name, text):
            g, var = m.group(1) or groups.get(m.group(2)), m.group(4)
            if not g:
                continue
            values = {""} if var in ("if", "const") else set(initial_value(sources, path, var)) or {""}
            for value in values:
                add(g, m.group(3), value, path, text, m.start())
    return out, open_reads


def required(source):
    body = source[source.index("required_options[] = {"):]
    body = body[:body.index("};")]
    return [(g, k, w.split()) for g, k, w in re.findall(r'\{"(\w+)", "(\w+)",\s*"([^"]*)"\}', body)]


def holds(nml, cond):
    cond = {"physics": "formulation:use_physics=.true.", "dynamics": "formulation:use_wavedynamics=.true."}.get(cond, cond)
    group, key, differs, value = re.match(r"(\w+):(\w+)(!?)=(.*)", cond).groups()
    return (value in nml.get((group, key), {""})) != bool(differs)


def sources_at(revision):
    data = subprocess.run(["git", "-C", oa.ROOT, "archive", revision, "lfric_apps", "lfric_core", "jules", "casim", "socrates", "ukca"],
                          check=True, stdout=subprocess.PIPE).stdout
    out = {}
    with tarfile.open(fileobj=io.BytesIO(data)) as tar:
        for m in tar:
            path = os.path.join(oa.ROOT, m.name)
            if m.isfile() and m.name.endswith((".cpp", ".hpp", ".inc")) and not any(s in path for s in oa.SKIP_DIRS):
                out[m.name] = re.sub(r"//[^\n]*", "", tar.extractfile(m).read().decode(errors="replace"))
    return out


def application(nml):
    groups = {g for g, _ in nml}
    return "gravity_wave" if "gravity_wave_constants" in groups else "gungho_model" if "formulation" in groups else "simple_diffusion"


def namelists(paths):
    files = []
    for p in paths:
        files += [p] if os.path.isfile(p) else glob.glob(os.path.join(p, "**", "*.nml"), recursive=True)
    for f in sorted(files):
        nml = oa.read_nml(f)
        if any(g == "timestepping" for g, _ in nml):  # (not a mesh generator's)
            yield f, nml


def main():
    args, before = sys.argv[1:], None
    if args[:1] == ["--against"]:
        before, args = args[1], args[2:]
    if not args:
        sys.exit(__doc__)
    options = fortran_options(args[0].split(","))
    sources = oa.port_sources()
    needed = required(sources[TABLE])
    needs = {(g, k) for g, k, _ in needed}
    found, open_reads = fallbacks(sources)
    errors, differs = [], {}
    for key, uses in sorted(found.items()):
        name = "&%s %s" % key
        if key not in options:
            if key not in JULES_OWN:
                errors.append("%s: no such option in the Fortran (%s)" % (name, ", ".join(sorted(u for _, u in uses))))
            continue
        kind, default = options[key]
        same = {"", "0", "false"} if kind == "logical" else MISSING
        bad = {(v, u) for v, u in uses if v not in same}
        if not bad:
            continue
        differs[key] = bad
        if key not in needs and key not in SAME:
            errors.append("%s: the port takes %s, the Fortran has %s" % (name, ", ".join("%s (%s)" % b for b in sorted(bad)), default))
    for g, k, conditions in needed:
        for cond in [None] + conditions:
            key = (g, k) if cond is None else re.match(r"(\w+):(\w+)", cond).groups() if ":" in cond else None
            if key and key not in options:
                errors.append("required_options, &%s %s: the Fortran has no option &%s %s" % (g, k, *key))
    for key, conditions in CHANGED_USED.items():
        for g, k in [key] + [re.match(r"(\w+):(\w+)", c).groups() for c in conditions if ":" in c]:
            if (g, k) not in options:
                errors.append("CHANGED_USED: the Fortran has no option &%s %s" % (g, k))
    for key in sorted(set(SAME) - set(found)):
        if key[0] != "radiative_gases":  # (their names are put together in the port)
            errors.append("&%s %s of SAME: the port has no fallback for it any more" % key)
    print("%d options read with a fallback; %d of them with another value than the Fortran's: %d required when used, %d the same in effect"
          % (len(found), len(differs), len([k for k in differs if k in needs]), len([k for k in differs if k not in needs and k in SAME])))
    if open_reads:
        print("not resolved:\n  " + "\n  ".join(open_reads))

    cases = list(namelists(args[1:] or [os.path.join(oa.APPS, "reference")]))
    waves = [c for c in cases if application(c[1]) == "gravity_wave"]
    models = [c for c in cases if application(c[1]) == "gungho_model"]
    stops, safe = [], {}
    for f, nml in models:
        for g, k, conditions in needed:
            if (g, k) not in nml and all(holds(nml, c) for c in conditions):
                stops.append("%s: &%s %s is left out and used" % (f, g, k))
        for key in differs:
            if key not in nml:
                safe[key] = safe.get(key, 0) + 1
    print("%d gungho_model namelists" % len(models))
    for key, n in sorted(safe.items()):
        print("  %3d leave out &%s %s: %s" % (n, *key, "required_options says when it is used" if key in needs else SAME.get(key, "?")))
    # gravity_wave reads its own file and config.cpp only, and has no table of required options
    # (nor has simple_diffusion, which reads config.cpp's options only)
    others = [c for c in cases if application(c[1]) == "simple_diffusion"]
    for label, some, files in (("gravity_wave", waves, ("gravity_wave.cpp", "config.cpp")), ("simple_diffusion", others, ("config.cpp",))):
        print("%d %s namelists" % (len(some), label))
        for key, uses in sorted(differs.items()):
            if any(u.startswith(files) for _, u in uses):
                n = sum(key not in nml for _, nml in some)
                if n:
                    print("  %3d leave out &%s %s: the port takes %s" % (n, *key, " or ".join(sorted({v for v, _ in uses}))))

    if before:
        old = fallbacks(sources_at(before))[0]
        print("fallbacks changed since " + before)
        for key in sorted(set(old) & set(options)):
            files = {u.split(":")[0] for _, u in old[key]}
            plain = {"none": "", "off": ""}  # (no option takes one of them for anything but "not chosen")
            values = {(plain.get(v, v), u.split(":")[0]) for v, u in old[key]}
            now = {(plain.get(v, v), u.split(":")[0]) for v, u in found.get(key, ())}
            if {v for v, _ in values} <= {v for v, _ in now}:
                continue
            for label, some in (("gungho_model", models), ("gravity_wave", waves)):
                if label == "gravity_wave" and "gravity_wave.cpp" not in files or label != "gravity_wave" and files == {"gravity_wave.cpp"}:
                    continue
                left = [(f, nml) for f, nml in some if key not in nml]
                used = [f for f, nml in left if all(holds(nml, c) for c in CHANGED_USED.get(key, ()))]
                print("  &%s %s, %s: %s -> %s; %d leave it out, %d of them use it" % (
                    *key, label, sorted({v for v, _ in values}), sorted({v for v, _ in now}) or "none", len(left), len(used)))
                if key in CHANGED_SAFE:
                    print("      safe: " + CHANGED_SAFE[key])
                    continue
                stops += ["%s: &%s %s is left out, and its fallback changed" % (f, *key) for f in used]
    for s in errors + stops:
        print("ERROR " + s)
    sys.exit(1 if errors or stops else 0)


if __name__ == "__main__":
    main()
