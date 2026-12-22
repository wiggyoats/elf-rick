#!/usr/bin/env python3
"""Generates the device (CUDA) copy of the UM explicit boundary layer column code (bl_exp).

The host code (the UM boundary-layer files bdy_expl2, ex_coef, kmkhz_9c, excf_nl_9c, ..., conv_diag, the parcel routines,
buoy_tq, and imp_mix / tr_mix / bl_exp_code in interfaces/physics_schemes_interface/kernel/bl_exp.cpp) is the translation of
the Fortran and stays exactly as it is: the CPU build never sees the generated file. This script copies the same function
bodies into one header, namespace lfric::physics::bdev, with the changes a CUDA thread needs and nothing else (the same
method as the microphysics' generator):

  * every function is KOKKOS_INLINE_FUNCTION (host + device, no separate objects);
  * A1/A2/A3 and V1/V2/V3 (support/farray_dev.hpp: the Fortran-style arrays over the per-thread arena of
    support/dev_arena.hpp) replace the host's, svec / std::vector become dvec;
  * `throw std::runtime_error(...)` becomes BDEV_FAIL() (traps; device_options_ok() in bl_exp.cpp tests every one of these
    options before a launch, so none is reachable: a new refusal in the files below needs its condition there);
  * std::exp / log / cos / tanh become lfric::dlibm (glibc's algorithms ported to the device, bit for bit);
  * module variables resolve to a replica namespace lfric::physics::bdev::<module>: constants are the host's constexprs,
    run-time variables are __constant__ copies that bdev::upload() fills from the host's before a launch.

usage: gen_bl_device.py [<lfric_apps>]   (writes science/physics_schemes/um/bl_device_gen.hpp)
       gen_bl_device.py --check          (fails when the committed file differs)
"""
import os
import re
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import bl_device_traps  # noqa: E402

UM = "science/physics_schemes/um"
KERNEL = "interfaces/physics_schemes_interface/kernel"
OUT = UM + "/bl_device_gen.hpp"

FILES = [UM + "/" + f for f in [
    "btq_int.cpp", "buoy_tq.cpp", "ex_flux_tq.cpp", "kmkh.cpp", "ex_coef.cpp", "excfnl_cci.hpp",
    "excfnl_compin.hpp", "excf_nl_9c.cpp", "kmkhz_9c.cpp", "bdy_expl2.cpp", "atmos_physics2_save_restore.cpp",
    "cumulus_test_5a.cpp", "cv_parcel_neutral_dil.cpp", "lift_cond_lev_5a.cpp", "mean_w_layer.cpp",
    "parcel_ascent_5a.cpp", "conv_diag_comp-6a.cpp", "conv_diag-6a.cpp", "qsat_mod.cpp", "bdy_impl3.cpp"]] + [
    KERNEL + "/bl_exp.cpp", KERNEL + "/bl_imp.cpp"]

# kernel files: the functions taken (from <first marker, or the first function> to the end of the last function named)
KERNEL_FUNCS = {KERNEL + "/bl_exp.cpp": ("// imp_mix (UM)", "bl_exp_code"), KERNEL + "/bl_imp.cpp": (None, "bl_imp_code")}

# replica namespaces: module name -> header (relative to lfric_apps or lfric_core)
MODULE_DIRS = [UM + "/modules", UM, "../lfric_core/support", "../jules/jules/modules", "../jules/jules/host"]


def skip_ws_comments(t, i):
    """Index after whitespace and comments starting at i."""
    n = len(t)
    while i < n:
        if t[i].isspace():
            i += 1
        elif t.startswith("//", i):
            j = t.find("\n", i)
            i = n if j < 0 else j + 1
        elif t.startswith("/*", i):
            j = t.find("*/", i + 2)
            i = n if j < 0 else j + 2
        else:
            break
    return i


def scan(t, i, openc, closec):
    """Index just after the group opened at t[i] == openc (comments and literals skipped)."""
    depth = 0
    n = len(t)
    while i < n:
        c = t[i]
        if t.startswith("//", i):
            j = t.find("\n", i)
            i = n if j < 0 else j
            continue
        if t.startswith("/*", i):
            i = t.find("*/", i + 2) + 2
            continue
        if c == '"' or c == "'":
            q = c
            i += 1
            while t[i] != q:
                i += 2 if t[i] == "\\" else 1
            i += 1
            continue
        if c == openc:
            depth += 1
        elif c == closec:
            depth -= 1
            if depth == 0:
                return i + 1
        i += 1
    raise ValueError("unbalanced " + openc)


def replace_throws(t):
    out = []
    i = 0
    while True:
        m = re.compile(r"throw\s+std::runtime_error\s*\(").search(t, i)
        if not m:
            out.append(t[i:])
            break
        out.append(t[i:m.start()])
        j = scan(t, m.end() - 1, "(", ")")
        k = skip_ws_comments(t, j)
        assert t[k] == ";", "throw not followed by ;"
        out.append("BDEV_FAIL()")
        i = k  # keeps the ;
    return "".join(out)


def strip_namespaces(t):
    t = re.sub(r"^namespace lfric::physics \{\s*$", "", t, flags=re.M)
    t = re.sub(r"^\}  // namespace lfric::physics\s*$", "", t, flags=re.M)
    t = re.sub(r"^namespace \{\s*$", "", t, flags=re.M)
    t = re.sub(r"^\}  // namespace\s*$", "", t, flags=re.M)
    t = re.sub(r"^#include .*$", "", t, flags=re.M)
    t = re.sub(r"^#pragma once.*$", "", t, flags=re.M)
    return t


def split_toplevel(t):
    """Yields (kind, text) for the top-level items of t: 'func' (signature, body) pieces or 'other'."""
    items = []
    i = 0
    n = len(t)
    while True:
        i = skip_ws_comments(t, i)
        if i >= n:
            break
        # the item runs to a ';' at depth 0 or to the end of a { } block that follows a ')'
        j = i
        depth_p = 0
        while j < n:
            c = t[j]
            if t.startswith("//", j):
                j = t.find("\n", j)
                continue
            if t.startswith("/*", j):
                j = t.find("*/", j + 2) + 2
                continue
            if c == '"' or c == "'":
                j = scan(t, j, c, c)
                continue
            if c == "(":
                depth_p += 1
            elif c == ")":
                depth_p -= 1
            elif c == ";" and depth_p == 0:
                items.append(("other", t[i:j + 1]))
                i = j + 1
                break
            elif c == "{" and depth_p == 0:
                sig = t[i:j]
                k = scan(t, j, "{", "}")
                body = t[j:k]
                if re.search(r"\)\s*(const)?\s*$", sig.strip()) or re.search(r"\)\s*$", re.sub(r"/\*.*?\*/", "", sig, flags=re.S).strip()):
                    items.append(("func", (sig, body)))
                else:
                    items.append(("other", t[i:k]))
                i = k
                break
            j += 1
        else:
            raise ValueError("unterminated item at %d: %r" % (i, t[i:i + 80]))
    return items


def parse_vars(path):
    """Namespace-scope variables of a module header: name -> is_constexpr (functions and types are skipped)."""
    t = open(path).read()
    t = re.sub(r"/\*.*?\*/", "", t, flags=re.S)
    t = re.sub(r"//[^\n]*", "", t)
    m = re.search(r"namespace\s+[\w:]+\s*\{", t)
    body = t[m.end():]
    names = {}
    i = 0
    n = len(body)
    stmts = []
    cur = i
    depth = 0
    while i < n:
        c = body[i]
        if c == '"':
            i = scan(body, i, '"', '"')
            continue
        if c == "{":
            if depth == 0:
                # a function or aggregate: does the text since cur contain '=' before this brace?
                pre = body[cur:i]
                if "=" not in pre.split("(")[0] and "(" in pre:
                    j = scan(body, i, "{", "}")
                    i = j
                    cur = i
                    continue
            depth += 1
        elif c == "}":
            depth -= 1
        elif c == ";" and depth == 0:
            stmts.append(body[cur:i])
            cur = i + 1
        i += 1
    for s in stmts:
        s = s.strip()
        if not s or s.startswith(("using ", "namespace", "struct ", "template", "enum", "class", "typedef", "static_assert",
                                  "#")):
            continue
        is_c = s.startswith("constexpr") or s.startswith("inline constexpr") or s.startswith("const ")
        if not (is_c or s.startswith("inline ") or s.startswith("extern ")):
            continue
        # skip function declarations (a '(' before any '=' and not a reference-to-array declarator '(&')
        head = s.split("=")[0]
        if "(" in head and "(&" not in head:
            continue
        s = re.sub(r"^extern\s+", "", s)
        decl = re.sub(r"^(inline\s+)?(constexpr\s+|const\s+)?", "", s)
        decl = re.sub(r"^(inline\s+)?(constexpr\s+|const\s+)?", "", decl)
        # drop initialisers: split declarators at depth-0 commas
        parts = []
        depth = 0
        cur2 = ""
        for ch in decl:
            if ch in "([{":
                depth += 1
            elif ch in ")]}":
                depth -= 1
            if ch == "," and depth == 0:
                parts.append(cur2)
                cur2 = ""
            else:
                cur2 += ch
        parts.append(cur2)
        for p in parts:
            p = p.split("=")[0].strip()
            mm = re.search(r"\(&\s*(\w+)\s*\)", p)
            if mm:
                names[mm.group(1)] = False  # a reference to an array: a run-time variable
                continue
            mm = re.search(r"(\w+)\s*(\[[^\]]*\])*\s*$", p)
            if mm:
                nm = mm.group(1)
                # constexpr arrays live in host memory: they too need a device copy
                names[nm] = is_c and "[" not in p
    return names


def find_module(mod, apps):
    for d in MODULE_DIRS:
        p = os.path.join(apps, d, mod + ".hpp")
        if os.path.exists(p):
            return p
    return None


def header_rel(p, apps):
    p = os.path.normpath(p)
    a = os.path.normpath(apps)
    if p.startswith(a + os.sep):
        return os.path.relpath(p, a)
    core = os.path.normpath(os.path.join(apps, "..", "lfric_core"))
    return os.path.relpath(p, core)


PRELUDE = r'''// GENERATED by tools/gen_bl_device.py from the host boundary layer sources; do not edit. See that script.
//
// The device copy of the UM explicit boundary layer column code (bl_exp): the same function bodies as the host translation,
// in namespace lfric::physics::bdev, callable from a CUDA thread (one column per thread, seg_len = 1). CUDA builds only.
#pragma once

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <cmath>
#include <cfloat>
#include <cstddef>
#include <limits>
#include <type_traits>

#include "support/dev_arena.hpp"
#include "support/device_libm.hpp"
#include "support/device_libm_tanh.hpp"
#include "support/farray_dev.hpp"
#include "support/fortran.hpp"
#include "science/physics_schemes/um/modules/bl_option_mod.hpp"
#include "science/physics_schemes/um/qsat_inline.hpp"
@MODULE_INCLUDES@

#ifdef KOKKOS_ENABLE_CUDA

#pragma nv_diag_suppress 20091  // (a __constant__ replica named in the host pass of a host-device function: never run there)

#define BDEV_FAIL() ::lfric::physics::devarena::fail()

namespace lfric::physics::bdev {

using lfric::physics::fipow;
using lfric::physics::fmax2;
using lfric::physics::fmin2;
using lfric::physics::frpow;
using lfric::physics::fsign;
using lfric::physics::fint;

// bl_option_mod::alpha_cd (a host function): alpha_cd(1) = 2.0, alpha_cd(2:bl_levels) = 1.5
KOKKOS_INLINE_FUNCTION double alpha_cd_dev(int k) { return k == 1 ? 2.0 : 1.5; }

// BL_diag (bl_diags_mod's BLDiag)
struct BLDiag {
  bool l_tke = false, l_elm3d = false, l_gradrich = false, l_weight1d = false;
  bool l_request_tke = false;
  A2<double> tke, elm3d, gradrich, weight1d;
};

'''

# patches: (file, old, new): applied to the host text before the generic transformation; each must match exactly once
PATCHES = [
    # random parameters (l_rp2) write a module variable: not on the device (bl_exp.cpp runs the host code when l_rp2 is on)
    (UM + "/ex_coef.cpp", "    ritrans = one / g0;\n", "    BDEV_FAIL();\n"),
    (UM + "/qsat_mod.cpp",
     re.compile(r"\nnamespace \{\n// qsat_mix_real32_1D.*\Z", re.S), "\n"),
]


def apply_patches(path, text):
    for (p, pat, new) in PATCHES:
        if p != path:
            continue
        if isinstance(pat, str):
            assert text.count(pat) == 1, (p, pat)
            text = text.replace(pat, new)
        else:
            ms = list(pat.finditer(text))
            assert len(ms) == 1, (p, pat.pattern[:60], len(ms))
            text = pat.sub(new, text, count=1)
    return text


def generic(t, rel=""):
    t = replace_throws(t)
    t = re.sub(r"\bsvec<", "dvec<", t)
    t = re.sub(r"\bstd::vector<", "dvec<", t)
    t = re.sub(r"(?<![\w])(bl_option_mod::)?alpha_cd\(", "alpha_cd_dev(", t)
    t = re.sub(r"(\w+)\.get\(\)", r"\1.data()", t)
    for fn in ("exp", "log", "sin", "cos", "acos", "asin", "pow", "tanh"):
        t = re.sub(r"std::%s\(" % fn, "lfric::dlibm::%s(" % fn, t)
    return t


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    apps = os.path.abspath(args[0] if args else os.path.join(os.path.dirname(__file__), ".."))
    parts = []  # (rel, sig, body)
    for rel in FILES:
        text = open(os.path.join(apps, rel)).read()
        text = apply_patches(rel, text)
        if rel in KERNEL_FUNCS:
            # from the first function (or marker) to the end of the kernel's column function
            marker, fn = KERNEL_FUNCS[rel]
            m = re.search(r"^void %s\(" % fn, text, re.M)
            a = text.index(marker) if marker else m.start()
            pend = scan(text, text.index("(", m.start()), "(", ")")
            bstart = text.index("{", pend)
            bend = scan(text, bstart, "{", "}")
            text = text[a:bend]
        text = strip_namespaces(text)
        text = generic(text, rel)
        for kind, item in split_toplevel(text):
            if kind == "func":
                sig, body = item
                sig = sig.strip()
                sig = re.sub(r"^(inline|static)\s+", "", sig)
                parts.append((rel, sig, body))
            else:
                other = item.strip()
                if other.startswith(("using", "constexpr", "inline constexpr", "const ", "static constexpr")):
                    parts.append((rel, None, other))
                else:
                    raise SystemExit("unhandled top-level item in %s: %r" % (rel, other[:100]))
    # identical top-level constants of different files appear once
    seen = set()
    uniq = []
    for p in parts:
        if p[1] is None:
            if p[2] in seen:
                continue
            seen.add(p[2])
        uniq.append(p)
    parts = uniq

    body_all = "\n".join((s or "") + "\n" + b for (_, s, b) in parts)
    mods = {}
    aliases = {}
    for mm in re.finditer(r"namespace (\w+) = (\w+_mod);", body_all):
        aliases[mm.group(1)] = mm.group(2)
    for mm in re.finditer(r"\b(\w+_mod)::(\w+)", body_all):
        mods.setdefault(mm.group(1), set()).add(mm.group(2))
    for al, mod in aliases.items():
        for mm in re.finditer(r"\b%s::(\w+)" % al, body_all):
            mods.setdefault(mod, set()).add(mm.group(1))
    for mm in re.finditer(r"using namespace (\w+_mod)\b", body_all):
        mods.setdefault(mm.group(1), set()).add("*")
    for mm in re.finditer(r"using (\w+_mod)::(\w+)", body_all):
        mods.setdefault(mm.group(1), set()).add(mm.group(2))
    idents = set(re.findall(r"\b\w+\b", body_all))
    # module headers as the sources include them
    inc_of = {}
    for rel in FILES:
        for im in re.finditer(r'#include "([^"]*/(\w+_mod)\.hpp)"', open(os.path.join(apps, rel)).read()):
            inc_of.setdefault(im.group(2), im.group(1))

    replica = []
    uploads = []
    extra_upload = []
    includes = []
    for mod in sorted(mods):
        path = None
        if mod in inc_of:
            for root in (apps, os.path.join(apps, "..", "lfric_core"), os.path.join(apps, "..", "jules"),
                         os.path.join(apps, "..", "socrates"), os.path.join(apps, "..", "ukca"), os.path.join(apps, "..", "casim")):
                cand = os.path.join(root, inc_of[mod])
                if os.path.exists(cand):
                    path = cand
                    break
        if path is None:
            path = find_module(mod, apps)
        if path is None:
            raise SystemExit("module header not found: " + mod)
        includes.append('#include "%s"' % include_name(path, apps))
        if mod == "level_heights_mod":  # eta_theta_levels is a std::vector: a fixed array on the device
            replica.append("namespace level_heights_mod {\n__constant__ double eta_theta_levels[512];\n}  // namespace level_heights_mod")
            extra_upload.append("  {\n    const auto& e = lfric::physics::level_heights_mod::eta_theta_levels;\n"
                                "    cudaMemcpyToSymbolAsync(bdev::level_heights_mod::eta_theta_levels, e.data(), "
                                "std::min<std::size_t>(e.size(), 512) * sizeof(double), 0, cudaMemcpyHostToDevice, stream);\n  }")
            continue
        allv = parse_vars(path)
        if "*" in mods[mod]:
            want = {k: v for k, v in allv.items() if k in idents or k in mods[mod]}
        else:
            want = {k: allv[k] for k in mods[mod] if k in allv}
        missing = [k for k in mods[mod] if k != "*" and k not in allv]
        lines = ["namespace %s {" % mod]
        for nm in sorted(want):
            if want[nm]:
                lines.append("using lfric::physics::%s::%s;" % (mod, nm))
            else:
                lines.append("__constant__ std::remove_cv_t<std::remove_reference_t<decltype(lfric::physics::%s::%s)>> %s;"
                             % (mod, nm, nm))
                uploads.append((mod, nm))
        lines.append("}  // namespace %s" % mod)
        replica.append("\n".join(lines))
        if missing:
            replica.append("// not variables of %s: %s" % (mod, ", ".join(sorted(missing))))

    out = [PRELUDE.replace("@MODULE_INCLUDES@", "\n".join(includes))]
    out.append("// ---- replica of the module variables the device code reads (internal to each translation unit that includes this)\n")
    out.append("namespace {\n" + "\n".join(replica) + "\n}  // namespace")
    out.append("\n// The run-time module variables, copied to the device (call before a launch, on the host).\n"
               "static void upload(cudaStream_t stream) {")
    for mod, nm in uploads:
        out.append("  cudaMemcpyToSymbolAsync(bdev::%s::%s, &lfric::physics::%s::%s, sizeof(lfric::physics::%s::%s), 0, "
                   "cudaMemcpyHostToDevice, stream);" % (mod, nm, mod, nm, mod, nm))
    out.extend(extra_upload)
    out.append("}\n")
    out.append("// ---- forward declarations\n")
    for rel, sig, body in parts:
        if sig:
            out.append("KOKKOS_INLINE_FUNCTION " + sig + ";")
    out.append("")
    cur = None
    for rel, sig, body in parts:
        if rel != cur:
            out.append("\n// ---- from %s\n" % rel)
            cur = rel
        if sig:
            out.append("KOKKOS_INLINE_FUNCTION " + sig + " " + body + "\n")
        else:
            out.append(body)
    out.append("\n}  // namespace lfric::physics::bdev\n\n#endif  // KOKKOS_ENABLE_CUDA\n")
    text = "\n".join(out)
    text = re.sub(r"\n{3,}", "\n\n", text)
    bl_device_traps.check(text, apps)  # stops when device_options_ok() lacks the condition of a trap
    dest = os.path.join(apps, OUT)
    if "--check" in sys.argv:
        if not os.path.exists(dest) or open(dest).read() != text:
            print("bl_device_gen.hpp is out of date: run tools/gen_bl_device.py")
            sys.exit(1)
        print("bl_device_gen.hpp is up to date")
        return
    open(dest, "w").write(text)
    print("wrote", dest, len(text.splitlines()), "lines")


def include_name(path, apps):
    """The include string of a module header: relative to the root of the repository that holds it."""
    p = os.path.normpath(path)
    a = os.path.normpath(apps)
    core = os.path.normpath(os.path.join(apps, "..", "lfric_core"))
    jules = os.path.normpath(os.path.join(apps, "..", "jules"))
    for root in (a, core, jules):
        if p.startswith(root + os.sep):
            return os.path.relpath(p, root)
    raise SystemExit("no root for " + path)


if __name__ == "__main__":
    main()
