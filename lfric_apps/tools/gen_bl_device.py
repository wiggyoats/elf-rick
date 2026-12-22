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

Three more headers are generated the same way, each with its own namespace (TARGETS below), for kernels that run on the
device only with LFRIC_BL2_DEVICE=1:
  * science/physics_schemes/um/bl_imp2_device_gen.hpp   bl_imp2 (lfric::physics::bdev_imp2)
  * science/physics_schemes/um/bl_du_device_gen.hpp     bl_exp_du and bl_imp_du (lfric::physics::bdev_du)
  * interfaces/jules_interface/kernel/sw_rad_tile_device_gen.hpp   sw_rad_tile and the JULES albedos (bdev_sw)
They also hold the functor of each kernel (one member per argument, the maps offset to the column), made from its signature.

usage: gen_bl_device.py [<lfric_apps>]   (writes the headers)
       gen_bl_device.py --check          (fails when a committed file differs)
       gen_bl_device.py --interleaved    (bl_exp and bl_imp with their work arrays interleaved between the threads of a warp,
                                          support/farray_dev_col.hpp; to try it: regenerate without it before committing)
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
    t = re.sub(r"^namespace lfric::physics(::hoc)? \{\s*$", "", t, flags=re.M)
    t = re.sub(r"^\}  // namespace lfric::physics(::hoc)?\s*$", "", t, flags=re.M)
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
    return parse_body(t[m.end():])


def parse_body(body):
    """parse_vars for the text of one namespace (without comments)."""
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
@INTERLEAVED@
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
#include "support/device_mirror_cache.hpp"
#ifdef LFRIC_BDEV_INTERLEAVED  // (opt-in: gen_bl_device.py --interleaved)
#include "support/farray_dev_col.hpp"
#else
#include "support/farray_dev.hpp"
#endif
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
  bool l_zht = false, l_oblen = false;
  A1<double> zht, oblen;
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


def generic(t, rel="", tgt=None):
    t = replace_throws(t)
    if tgt:  # (the newer targets)
        # by value: std::min / max bind references, which a host constexpr cannot give in device code
        t = re.sub(r"\bstd::(min|max)(<int>)?\(", r"d\1\2(", t)
        t = re.sub(r"\bstd::abs\(", "Kokkos::abs(", t)
        t = re.sub(r"^\s*(const )?std::string \w+( = \"[^\"]*\")?;\n", "", t, flags=re.M)  # routinename, errmsg
        t = re.sub(r"^\s*errmsg = \"[^\"]*\";\n", "", t, flags=re.M)
    t = re.sub(r"\bsvec<", "dvec<", t)
    t = re.sub(r"\bstd::vector<", "dvec<", t)
    t = re.sub(r"(?<![\w])(bl_option_mod::)?alpha_cd\(", "alpha_cd_dev(", t)
    t = re.sub(r"(\w+)\.get\(\)", r"\1.data()", t)
    for fn in ("exp", "log", "sin", "cos", "acos", "asin", "pow", "tanh") + (("log10", "erf") if tgt else ()):
        t = re.sub(r"std::%s\(" % fn, "lfric::dlibm::%s(" % fn, t)
    return t


def generate_bl(apps):
    """The text of bl_device_gen.hpp (bl_exp and bl_imp)."""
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
                                "    const std::size_t bytes = std::min<std::size_t>(e.size(), 512) * sizeof(double);\n"
                                "    const bool changed = shadow[@K@].changed(e.data(), bytes);\n"
                                "    if (changed || !cached)\n"
                                "      shadow[@K@].sent(cudaMemcpyToSymbolAsync(bdev::level_heights_mod::eta_theta_levels, e.data(), bytes, 0, "
                                "cudaMemcpyHostToDevice, stream));\n  }")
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

    check_bodies(OUT, parts, set(uploads))
    check_interleavable(parts)
    out = [PRELUDE.replace("@INTERLEAVED@", "\n#define LFRIC_BDEV_INTERLEAVED 1\n" if "--interleaved" in sys.argv else "")
           .replace("@MODULE_INCLUDES@", "\n".join(includes))]
    out.append("// ---- replica of the module variables the device code reads (internal to each translation unit that includes this)\n")
    out.append("namespace {\n" + "\n".join(replica) + "\n}  // namespace")
    out.append("\n" + UPLOAD_HELPERS)
    out.append("// The run-time module variables, copied to the device (call before a launch, on the host). cached: only those that\n"
               "// changed since the last upload.\n"
               "static void upload(cudaStream_t stream, const bool cached = false) {\n"
               "  static devphys::UploadShadow shadow[%d];" % (len(uploads) + len(extra_upload)))
    for k, (mod, nm) in enumerate(uploads):
        out.append("  LFRIC_BDEV_UP(%d, bdev::%s::%s, lfric::physics::%s::%s)" % (k, mod, nm, mod, nm))
    out.extend(e.replace("@K@", str(len(uploads) + i)) for i, e in enumerate(extra_upload))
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
    return text


# ---- checks of the device code (as gen_conv_device.py's). A mistake of these kinds is not a compile error: nvcc only warns
# about a call of a host function (20011, 20014) and drops the device code after it, so a column runs on into whatever follows.

# what the generated bodies may call besides the functions of the header itself and their own arrays and lambdas
CALLS = set("""fipow frpow fmax2 fmin2 fsign fint fext uninit_value dmin dmax alpha_cd_dev qsat_wat_mix_point qsat_wat_point
BDEV_FAIL int double bool sizeof static_cast if for while switch return Kokkos::abs std::size_t int32_t A1 A2 A3
std::numeric_limits<double>::epsilon std::numeric_limits<double>::max std::numeric_limits<double>::min std::numeric_limits<double>::signaling_NaN ptr""".split())
CALLS |= {"lfric::dlibm::" + f for f in ("exp", "log", "log10", "pow", "sin", "cos", "acos", "asin", "tanh", "erf")}
# types, constexpr functions, and the functions for which CUDA's headers have device versions with the host's rounding
STD_NAMES = {"abs", "fabs", "sqrt", "max", "min", "size_t", "numeric_limits", "isnan"}
CALLS |= {"std::" + f for f in ("abs", "fabs", "sqrt", "max", "min", "isnan")}
METHODS = {"assign", "data", "size", "lb", "ub", "view", "allocated", "empty",
           "tke", "elm3d", "gradrich", "weight1d", "zht", "oblen"}  # (the arrays of BLDiag)
ARRAY_TYPES = r"(?:A[123]|V[123]|dvec)<\w+>"


def func_name(sig):
    return re.search(r"(\w+)\s*\(", sig).group(1)


def declared_arrays(b):
    """The arrays and views a function body (or signature) declares, `A2<double> a(...), b(...);` included."""
    names = set(re.findall(ARRAY_TYPES + r"\s*&?\s*(\w+)", b))
    for m in re.finditer(ARRAY_TYPES + r"\s+(?=\w)", b):
        depth, i, cur = 0, m.end(), ""
        while i < len(b) and depth >= 0 and not (b[i] == ";" and depth == 0):
            depth += {"(": 1, "{": 1, "[": 1, ")": -1, "}": -1, "]": -1}.get(b[i], 0)
            if b[i] == "," and depth == 0:
                names.update(re.findall(r"^\s*(\w+)", cur))
                cur = ""
            else:
                cur += b[i]
            i += 1
        names.update(re.findall(r"^\s*(\w+)", cur))
    return names


def check_bodies(name, parts, runtime, functions=(), traps=None):
    """Stops the generation when a device function calls something not known to be callable on the device, names a host-only
    facility, or writes a run-time module variable (constant memory there; `runtime`: (module, variable) pairs). `functions`:
    callables of the replica namespaces. `traps`: function -> number of BDEV_FAIL() in it, each of which has a condition in
    the runner's device_options_ok() that sends the call to the host code; another one stops the generation."""
    errors = []
    defined = {func_name(s) for (_, s, _) in parts if s} | set(functions)
    found = {}
    for rel, sig, body in parts:
        if not sig:
            continue
        fn = func_name(sig)
        b = strip_comments(sig + "\n" + body)
        where = "%s (%s)" % (fn, rel)
        n = b.count("BDEV_FAIL()")
        if n:
            found[fn] = found.get(fn, 0) + n
        for nm in sorted(set(re.findall(r"\bstd::(\w+)", b)) - STD_NAMES):
            errors.append("%s: std::%s is not for device code" % (where, nm))
        for kw in ("static", "thread_local", "throw", "new", "delete", "try", "goto", "printf", "fprintf", "malloc", "free", "memcpy"):
            if re.search(r"\b%s\b" % kw, b):
                errors.append("%s: `%s` in device code" % (where, kw))
        if '"' in b:
            errors.append("%s: a string in device code" % where)
        local = declared_arrays(b) | set(re.findall(r"\bauto\s*&?\s*(\w+)\s*=\s*\[", b))
        for m in re.finditer(r"(?<![\w:])((?:\w+(?:<\w+>)?::)*)(\w+)\s*(?:<[\w:]+>)?\s*\(", b):
            q, nm = m.groups()
            if b[m.start() - 1] == ".":
                if nm not in METHODS:
                    errors.append("%s: unknown method .%s()" % (where, nm))
            elif not (q + nm in CALLS or (not q and (nm in local or nm in defined)) or (not q and b[m.start() - 1] == "]")):
                errors.append("%s: call of %s%s, not known to run on the device" % (where, q, nm))
        alias = {m.group(1): m.group(2) for m in re.finditer(r"\bnamespace (\w+) = (\w+);", b)}
        seen = {m.group(2): m.group(1) for m in re.finditer(r"\busing (\w+)::(\w+);", b)}
        for m in re.finditer(r"\busing namespace (\w+);", b):
            for mod, v in runtime:
                if mod == m.group(1):
                    seen.setdefault(v, mod)
        write = r"\s*(\[[^\]]*\]\s*)?([-+*/%|&]?=(?!=)|\+\+|--)"
        # (a local constant of the same name hides the module's: `const double g = planet_constants_mod::g;`)
        for m in re.finditer(r"\bconst (?:double|int|bool) ([^;]*);", b):
            for v in re.findall(r"(?:^|,)\s*(\w+) =", m.group(1)):
                seen.pop(v, None)
        for v, mod in seen.items():
            if (mod, v) in runtime and re.search(r"(?<![\w.:&])" + v + write, b):
                errors.append("%s: writes the module variable %s::%s" % (where, mod, v))
        for m in re.finditer(r"\b(\w+)::(\w+)" + write, b):
            if (alias.get(m.group(1), m.group(1)), m.group(2)) in runtime:
                errors.append("%s: writes the module variable %s::%s" % (where, m.group(1), m.group(2)))
    if traps is not None and found != traps:
        errors.append("the traps are %s, not %s: give each new one its condition in device_options_ok() of the kernel file, then "
                      "list it" % (found, traps))
    if errors:
        raise SystemExit("gen_bl_device.py: the device code of %s would be wrong:\n  %s" % (name, "\n  ".join(sorted(set(errors)))))


def check_interleavable(parts):
    """Stops when bl_exp's or bl_imp's code uses a pointer to an array element in a way that farray_dev_col.hpp's interleaved
    storage would break: anything but building a view from it or giving it to a qsat routine for one point."""
    errors = []
    for rel, sig, body in parts:
        if not sig or func_name(sig).startswith("qsat"):
            continue
        where = "%s (%s)" % (func_name(sig), rel)
        # (a lambda's own pointer parameters: they take the model's fields; an array could only reach one through data() or &)
        b = re.sub(r"\[[&=]?\]\s*\([^)]*\)", "[]()", strip_comments(body))
        i, kept = 0, ""
        for m in re.finditer(r"\bqsat(?:_wat)?(?:_mix)?(?=\()|\bV[123]<\w+>\s*\w*(?=\{)", b):
            if m.start() < i:
                continue
            end = scan(b, m.end(), b[m.end()], {"(": ")", "{": "}"}[b[m.end()]])
            if m.group(0).startswith("qsat"):
                count = b[m.end() + 1:end - 1].split(",")[-1].strip()
                if count not in ("1", "n", "npnts"):
                    errors.append("%s: a qsat call for %s points" % (where, count))
            kept += b[i:m.start()]
            i = end
        kept += b[i:]
        for m in re.finditer(r"&\w+(\.\w+)?\(|\.data\(\)|\.p\b|\b(double|int)\s*\*", kept):
            errors.append("%s: `%s...` makes a raw pointer to an array" % (where, kept[m.start():m.start() + 40].split("\n")[0]))
        if not func_name(sig).endswith("_code") and re.search(r"\b(double|int|int32_t)\s*\*", strip_comments(sig)):
            errors.append("%s: a raw pointer argument" % where)
    if errors:
        raise SystemExit("gen_bl_device.py: not possible with interleaved arrays:\n  " + "\n  ".join(sorted(set(errors))))


# ---- the newer targets (LFRIC_BL2_DEVICE=1)

JULES = "../jules/jules"
SW_KERNEL = "interfaces/jules_interface/kernel"
HOC = "science/physics_schemes/hoc/gen"

VEC_MAX = 64  # elements of the device copy of a std::vector module variable (fits() checks the host's)


def between(start, stop, new):
    """A patch that replaces everything from `start` up to (not including) `stop`."""
    return (re.compile(re.escape(start) + r".*?(?=" + re.escape(stop) + ")", re.S), new, 1)


NO_MORUSES = "if (!jules_urban_mod::l_moruses_albedo_surft[n - 1]) {"

TARGETS = [
    {
        "out": UM + "/bl_imp2_device_gen.hpp",
        "ns": "bdev_imp2",
        "what": "bl_imp2 (the implicit boundary layer's second part) with the PC2, Smith and bimodal cloud schemes or none. "
                "Smith's ls_arcld and ls_cld take their array bounds from atm_fields_bounds_mod: the host sets them to the "
                "whole domain, the device copy gets the bounds of one column (bl_imp2.cpp says why that is the same)",
        "files": [UM + "/qsat_mod.cpp", UM + "/bdy_impl4.cpp", UM + "/bl_lsp.cpp", UM + "/pc2_bl_inhom_ice.cpp",
                  UM + "/pc2_bl_forced_cu.cpp", UM + "/pc2_delta_hom_turb.cpp", UM + "/bm_ql_mean.cpp", UM + "/bm_ez_diagnosis.cpp",
                  UM + "/bm_entrain_parcel.cpp", UM + "/bm_cld.cpp", UM + "/bm_ctl.cpp", HOC + "/ls_cld_c.cpp",
                  HOC + "/ls_cld.cpp", HOC + "/ls_arcld.cpp", KERNEL + "/bl_imp2.cpp"],
        "kernel_funcs": {KERNEL + "/bl_imp2.cpp": (None, "bl_imp2_code")},
        "support": ["support/device_libm_erf.hpp"],
        "params": [("bool", "cloud_um"), ("bool", "scheme_pc2"), ("bool", "fric_heating"), ("bool", "leonard_term"),
                   ("int", "outer_iterations"), ("int", "lowest_level")],
        "prelude": "enum LowestLevel { lowest_level_constant, lowest_level_flux, lowest_level_gradient };  // as bl_imp2.cpp's\n"
                   "using lg = unsigned char;  // f2c_rt.hpp, with ptr\n"
                   "template <class T>\nKOKKOS_INLINE_FUNCTION T* ptr(A2<T>& a) { return a.v.data(); }\n"
                   "template <class T>\nKOKKOS_INLINE_FUNCTION T* ptr(A3<T>& a) { return a.v.data(); }\n"
                   "template <class T>\nKOKKOS_INLINE_FUNCTION T* ptr(V2<T> a) { return a.p; }\n",
        "patches": {
            UM + "/qsat_mod.cpp": [(re.compile(r"\nnamespace \{\n// qsat_mix_real32_1D.*\Z", re.S), "\n", 1)],
            KERNEL + "/bl_imp2.cpp": [
                # (the runner uploads the bounds of one column)
                (re.compile(r"        atm_fields_bounds_mod::set_bounds_all\([^;]*;\n"), "", 2),
                ("        hoc::ls_arcld(", "        ls_arcld(", 1),
                (re.compile(r"\bcfg\."), "prm.", None)],
            UM + "/bm_ctl.cpp": [
                ("    std::vector<int> idx;\n", "    dvec<int> idx(n, 0);\n    int n_idx = 0;\n", 1),
                ("      if (lcld[i - 1]) idx.push_back(i);\n    const int qc_points = int(idx.size());\n",
                 "      if (lcld[i - 1]) idx[n_idx++] = i;\n    const int qc_points = n_idx;\n", 1)],
            # ice_fraction_method = cloud_top_temp: the host code refuses it a few lines above
            HOC + "/ls_cld.cpp": [
                between("  if ((ice_fraction_method == cloud_top_temp)) {\n    { const int _e1 ", "  { const int _e9 = levels;", ""),
                between("    if ((ice_fraction_method == cloud_top_temp)) {\n      if (l_mixing_ratio) {", "    { const int _e27 ", ""),
                ("  cfl_max = decltype(cfl_max)();\n", "", 1)],
        },
        "traps": {"pc2_bl_forced_cu": 1, "bl_imp2_code": 1, "bm_ctl": 3, "ls_cld": 1, "ls_arcld": 2},
        "functors": [("bl_imp2_code", "BlImp2Columns")],
    },
    {
        "out": UM + "/bl_du_device_gen.hpp",
        "ns": "bdev_du",
        "what": "bl_exp_du and bl_imp_du (the wind stress and the implicit wind increments on the cell faces), one cell per "
                "thread. A cell does the faces its face selector gives it, one after the other as on the host; the runners "
                "check that no two cells write the same dof before they launch",
        "files": ["science/physics_schemes/um/modules/sci_face_selector_support_mod.hpp", UM + "/ex_flux_uv.cpp",
                  KERNEL + "/bl_exp_du.cpp", KERNEL + "/bl_imp_du.cpp"],
        "kernel_funcs": {KERNEL + "/bl_exp_du.cpp": (None, "bl_exp_du_code"),
                         KERNEL + "/bl_imp_du.cpp": ("// matrix_sweep of the Fortran module.", "bl_imp_du_code")},
        "params": [("bool", "fric_heating"), ("bool", "bl_mix_w"), ("int", "outer_iterations")],
        "prelude": "",
        "patches": {
            "science/physics_schemes/um/modules/sci_face_selector_support_mod.hpp": [
                (re.compile(r"^(namespace lfric::physics::sci_face_selector_support_mod \{|\}  // namespace lfric::physics::\w+)$",
                            re.M), "", 2)],
            KERNEL + "/bl_imp_du.cpp": [
                ("  using sci_face_selector_support_mod::face_from_face_selector;\n", "", 1),
                (re.compile(r"\bg_(fric_heating|bl_mix_w|outer_iterations)\b"), r"prm.\1", 3)],
        },
        "traps": {},
        "functors": [("bl_exp_du_code", "BlExpDuCells"), ("bl_imp_du_code", "BlImpDuCells")],
    },
    {
        "out": SW_KERNEL + "/sw_rad_tile_device_gen.hpp",
        "ns": "bdev_sw",
        "what": "sw_rad_tile (the shortwave albedos of the surface tiles) and the JULES albedo routines it calls; the urban "
                "canyon albedo (l_urban2t) and random parameters (l_rp2) are cut out (sw_rad_tile.cpp runs them on the host)",
        "files": [JULES + "/calc_direct_albsoil_mod.cpp", JULES + "/set_soil_alb_components.cpp", JULES + "/tilepts_jls.cpp",
                  JULES + "/albpft_jls_mod.cpp", JULES + "/albsnow_ts_jls_mod.cpp", JULES + "/jin11_osa_mod.cpp",
                  JULES + "/jules_land_albedo_jls_mod.cpp", JULES + "/jules_ssi_albedo_jls_mod.cpp",
                  SW_KERNEL + "/sw_rad_tile.cpp"],
        "kernel_funcs": {JULES + "/jules_ssi_albedo_jls_mod.cpp": (None, "jules_ssi_albedo"),
                         SW_KERNEL + "/sw_rad_tile.cpp": (None, "sw_rad_tile_code")},
        "params": [("double", "alpham"), ("double", "alphac"), ("double", "dtice")],
        "prelude": "using lg = unsigned char;  // f2c_rt.hpp\n",
        # the tables of Jin et al. (2011), which the host holds in an anonymous namespace
        "tables": ("jules/jin11_tables.inc", JULES + "/jin11_tables.inc", "jin11_host"),
        # V2 / V3 views of module arrays: functions over the device copy of the array
        "views": {"jules_snow_mod": {
            "cnr_g": ("cnr_g_data", "KOKKOS_INLINE_FUNCTION double cnr_g(int i, int j) { return cnr_g_data[(i - 1) + 2 * (j - 1)]; }"),
            "cnr_om": ("cnr_om_data", "KOKKOS_INLINE_FUNCTION double cnr_om(int i, int j, int k) "
                                      "{ return cnr_om_data[(i - 1) + 3 * (j - 1) + 6 * (k - 1)]; }")}},
        "sizes": [("jules_snow_mod", "cansnowtile")],
        "includes": ["jules/host/water_constants_mod.hpp"],  # constants only, used from the host's namespace
        "patches": {
            JULES + "/tilepts_jls.cpp": [
                # (sw_rad_tile.cpp checks that no tile is an elevated ice or rock one)
                (" || std::find(elev_ice.begin(), elev_ice.end(), n) != elev_ice.end()", "", 1),
                ("std::find(elev_rock.begin(), elev_rock.end(), n) != elev_rock.end()", "false", 1),
                (re.compile(r"  using jules_surface_types_mod::elev_(ice|rock);\n"), "", 2)],
            JULES + "/albpft_jls_mod.cpp": [
                ("      namespace rp = stochastic_physics_run_mod;\n", "", 1),
                ("      const bool rp2b = rp::l_rp2 && rp::i_rp_scheme == rp::i_rp2b;\n", "", 1),
                (re.compile(r"rp2b \? rp::\w+\[n - 1\] : "), "", 4)],
            JULES + "/jules_land_albedo_jls_mod.cpp": [
                (NO_MORUSES, "{", 2),
                ("  bool any_moruses = false;\n  for (bool b : jules_urban_mod::l_moruses_albedo_surft) any_moruses = any_moruses || b;\n",
                 "", 1),
                between("  if (any_moruses) {", "  if (l_albedo_obs) {\n    // Average", ""),
                ("  using jules_surface_types_mod::urban_canyon;\n", "", 1),
                ("int(cansnowtile.size())", "jules_snow_mod::cansnowtile_size", 1),
                # the optional arguments (their defaults are in the host's header)
                ("V2<double>{&albudif.v[std::size_t(n - 1) * land_pts * 2], 1, land_pts, 1});",
                 "V2<double>{&albudif.v[std::size_t(n - 1) * land_pts * 2], 1, land_pts, 1}, nullptr, nullptr);", 1)],
            JULES + "/jules_ssi_albedo_jls_mod.cpp": [
                (re.compile(r"\b(alpham|alphac|dtice)\b"), r"prm.\1", None)],
            SW_KERNEL + "/sw_rad_tile.cpp": [
                (re.compile(r"const std::vector<double>& (wavelength_short|wavelength_long|weight_blue)"), r"const double* \1", 3),
                (re.compile(r"\b(wavelength_short|wavelength_long)\.data\(\)"), r"\1", 2),
                ("  std::unique_ptr<bool[]> l_lice_point_a(new bool[lf]()), l_lice_surft_a(new bool[ntype]());\n",
                 "  dvec<bool> l_lice_point_a(lf, false), l_lice_surft_a(ntype, false);\n", 1),
                ("if (l_urban2t_cfg)", "if (false)", 1)],
        },
        "traps": {"albpft": 2, "Jin11_check_inputs": 1, "Jin11_lin_interp_real": 1, "Jin11_regr_eq4": 1, "Jin11_get_r0": 2,
                  "Jin11_osa": 1, "jules_land_albedo": 4, "jules_ssi_albedo": 2},
        "functors": [("sw_rad_tile_code", "SwRadTileColumns")],
    },
]

PRELUDE2 = r'''// GENERATED by tools/gen_bl_device.py from the host sources; do not edit. See that script.
//
// The device copy of @WHAT@.
// The same function bodies as the host's, in namespace lfric::physics::@NS@, callable from a CUDA thread. CUDA builds only,
// and used only with LFRIC_BL2_DEVICE=1.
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
#include "support/device_mirror_cache.hpp"
#include "support/farray_dev.hpp"
#include "support/fortran.hpp"
@MODULE_INCLUDES@

#ifdef KOKKOS_ENABLE_CUDA

#pragma nv_diag_suppress 20091  // (a __constant__ replica named in the host pass of a host-device function: never run there)

// A call of a host function is only a warning (20011, 20014), but the device code after it is dropped. The generator refuses
// the calls it does not know (check_bodies); -DLFRIC_BDEV_STRICT also makes the compiler's warnings errors.
#ifdef LFRIC_BDEV_STRICT
#pragma nv_diag_error 20011, 20014
#endif

#ifndef BDEV_FAIL
#define BDEV_FAIL() ::lfric::physics::devarena::fail()
#endif

namespace lfric::physics::@NS@ {

// (declared here so that they hide the host's types of the same names)
using bdev::A1;
using bdev::A2;
using bdev::A3;
using bdev::V1;
using bdev::V2;
using bdev::V3;
using bdev::dvec;
using bdev::fext;
using bdev::uninit_value;

using lfric::physics::fint;
using lfric::physics::fipow;
using lfric::physics::fmax2;
using lfric::physics::fmin2;
using lfric::physics::frpow;
using lfric::physics::fsign;

// std::min and std::max by value
template <class T>
KOKKOS_INLINE_FUNCTION T dmin(T a, T b) { return b < a ? b : a; }
template <class T>
KOKKOS_INLINE_FUNCTION T dmax(T a, T b) { return a < b ? b : a; }

'''

UPLOAD_HELPERS = r'''// Uploads one variable to its __constant__ copy; with caching, only when its bytes differ from the last ones uploaded.
#ifndef LFRIC_BDEV_UP
#define LFRIC_BDEV_UP(k, sym, host)                                                                        \
  {                                                                                                        \
    const bool changed_ = shadow[k].changed(&(host), sizeof(host));                                        \
    if (changed_ || !cached)                                                                               \
      shadow[k].sent(cudaMemcpyToSymbolAsync(sym, &(host), sizeof(host), 0, cudaMemcpyHostToDevice, stream)); \
  }
#endif
'''


def strip_comments(t):
    t = re.sub(r"/\*.*?\*/", "", t, flags=re.S)
    return re.sub(r"//[^\n]*", "", t)


def header_modules(path):
    """The module namespaces of a header: name -> (its full name, {variable: (is_constexpr, element type of a std::vector or
    None)}). The HoC mirrors sit one level deeper."""
    res = {}

    def walk(t, prefix):
        i = 0
        while True:
            m = re.compile(r"\bnamespace\s+([\w:]+)\s*\{").search(t, i)
            if not m:
                return
            end = scan(t, m.end() - 1, "{", "}")
            body = t[m.end():end - 1]
            full = (prefix + "::" if prefix else "") + m.group(1)
            if full == "lfric::physics":
                walk(body, full)
            elif re.match(r"lfric::physics::(hoc::)?\w+_mod$|lfric::physics::\w+$", full):
                d = res.setdefault(full.split("::")[-1], (full, {}))[1]
                body = re.sub(r"(\w)\{\}(?=\s*[,;])", r"\1", body)
                names = parse_body(body)
                vec = {}
                for s in re.finditer(r"\binline\s+std::vector<(\w+)>\s+([^;{]*);", body):
                    for part in re.sub(r"\([^)]*\)", "", s.group(2)).split(","):
                        vec[part.split("=")[0].strip()] = s.group(1)
                for k, c in names.items():
                    d[k] = (c, vec.get(k))
            i = end

    walk(re.sub(r"^#.*$", "", strip_comments(open(path).read()), flags=re.M), "")
    return res


def resolve(inc, apps):
    for root in ("", "../lfric_core", "../jules", "../socrates"):
        p = os.path.join(apps, root, inc)
        if os.path.exists(p):
            return p
    return None


def parameters(sig):
    """The parameters of a function signature: [(type, name or None)]."""
    s = strip_comments(sig)
    a = s.index("(")
    inner = s[a + 1:scan(s, a, "(", ")") - 1]
    out = []
    for p in inner.split(","):
        p = " ".join(p.split())
        m = re.match(r"^(.*?[\*&\s])(\w+)$", p)
        if m and m.group(2) not in ("int32_t", "double", "int", "bool"):
            out.append((m.group(1).strip(), m.group(2)))
        else:
            out.append((p, None))
    return out


def functor(sig, fn, name):
    """The functor that calls fn for one column (cell): one member per parameter; seg_len is 1 and the maps are offset."""
    ps = parameters(sig)
    members, args, named_ptrs = [], [], []
    ndf = {n for (_, n) in ps if n and n.startswith("ndf_")}
    prev_ndf = None
    unnamed = 0
    for ty, n in ps:
        if n == "seg_len":
            args.append("1")
            continue
        if n is None:
            args.append("nullptr" if ty.endswith("*") else "0")
            unnamed += 1
            continue
        members.append("  %s %s = %s;" % (ty, n, "nullptr" if ty.endswith("*") else "0"))
        if n in ndf:
            prev_ndf = n
        if ty.endswith("*"):
            named_ptrs.append(n)
        if n.startswith("map_"):
            # (bl_exp_du and bl_imp_du do not name ndf: the runner gives it)
            d = "ndf_" + n[4:]
            if d not in ndf:
                members.append("  int32_t %s = 0;" % d)
            args.append("%s + std::size_t(col) * %s" % (n, d))
        else:
            args.append(n)
    o = ["// One thread per column: %s for column first + c alone, the same call the host makes for it." % fn,
         "struct %s {" % name, "  int32_t first = 0;  // zero-based"] + members
    o.append("  KOKKOS_INLINE_FUNCTION void operator()(const int c) const {\n    const int32_t col = first + c;\n    %s(%s);\n  }"
             % (fn, ",\n        ".join(args)))
    o.append("};")
    return "\n".join(o)


def generate(apps, tgt):
    """The text of one of TARGETS."""
    parts = []
    sources = {}
    for rel in tgt["files"]:
        text = open(os.path.join(apps, rel)).read()
        sources[rel] = text
        if rel in tgt["kernel_funcs"]:
            marker, fn = tgt["kernel_funcs"][rel]
            m = re.search(r"^void %s\(" % fn, text, re.M)
            a = text.index(marker) if marker else m.start()
            pend = scan(text, text.index("(", m.start()), "(", ")")
            text = text[a:scan(text, text.index("{", pend), "{", "}")]
        for pat, new, count in tgt["patches"].get(rel, []):
            if isinstance(pat, str):
                n, text = text.count(pat), text.replace(pat, new)
            else:
                text, n = pat.subn(new, text)
            if (count is not None and n != count) or n == 0:
                raise SystemExit("%s: a patch matched %d times: %r" % (rel, n, pat))
        text = generic(strip_namespaces(text), rel, tgt)
        for kind, item in split_toplevel(text):
            if kind == "func":
                sig, body = item
                parts.append((rel, re.sub(r"^(inline|static)\s+", "", sig.strip()), body))
            elif item.strip().startswith(("using", "constexpr", "inline constexpr", "const ", "static constexpr")):
                if (rel, None, item.strip()) not in parts:
                    parts.append((rel, None, item.strip()))
            else:
                raise SystemExit("unhandled top-level item in %s: %r" % (rel, item.strip()[:100]))
    body_all = strip_comments("\n".join((s or "") + "\n" + b for (_, s, b) in parts))

    # the module headers the sources include, and the namespaces in them
    headers = []
    for rel in tgt["files"]:
        for inc in re.findall(r'^#include "([^"]+)"', sources[rel], re.M):
            if ("/modules/" in inc or "/host/" in inc) and inc not in headers:
                headers.append(inc)
    known, where, path = {}, {}, {}
    for inc in headers:
        p = resolve(inc, apps)
        if p is None:
            raise SystemExit("header not found: " + inc)
        for ns, (full, names) in header_modules(p).items():
            if path.setdefault(ns, full) != full:
                raise SystemExit("two modules %s: %s and %s" % (ns, path[ns], full))
            known.setdefault(ns, {}).update(names)
            where.setdefault(ns, []).append(inc)
    used = {}
    alias = {m.group(1): m.group(2) for m in re.finditer(r"\bnamespace (\w+) = (\w+);", body_all)}
    for m in re.finditer(r"(?<![\w:])(\w+)::(\w+)", body_all):
        ns = alias.get(m.group(1), m.group(1))
        if ns in known:
            used.setdefault(ns, set()).add(m.group(2))
    idents = set(re.findall(r"\b\w+\b", body_all))
    for m in re.finditer(r"\busing namespace (\w+);", body_all):
        if m.group(1) not in known:
            raise SystemExit("using namespace of an unknown module: " + m.group(1))
        used.setdefault(m.group(1), set()).update(k for k in known[m.group(1)] if k in idents)

    views = tgt.get("views", {})
    sizes = tgt.get("sizes", [])
    replica, ups, fits, includes = [], [], [], []

    def constant(ns, nm):
        host = "%s::%s" % (path[ns], nm)
        replica.append("__constant__ std::remove_cv_t<std::remove_reference_t<decltype(%s)>> %s;" % (host, nm))
        ups.append(("%s::%s::%s" % (tgt["ns"], ns, nm), host))

    for ns in sorted(used):
        for inc in where[ns]:
            if inc not in includes:
                includes.append(inc)
        replica.append("namespace %s {" % ns)
        for nm in sorted(used[ns]):
            if nm in views.get(ns, {}):
                data, fn = views[ns][nm]
                constant(ns, data)
                replica.append(fn)
                continue
            if (ns, nm[:-5]) in sizes and nm.endswith("_size"):
                replica.append("__constant__ int %s;" % nm)
                ups.append(("%s::%s::%s" % (tgt["ns"], ns, nm), "SIZE lfric::physics::%s::%s" % (ns, nm[:-5])))
                continue
            if nm not in known[ns]:
                raise SystemExit("%s::%s is not a variable of the module's header" % (ns, nm))
            is_c, elem = known[ns][nm]
            if elem:
                replica.append("__constant__ %s %s[%d];" % (elem, nm, VEC_MAX))
                ups.append(("%s::%s::%s" % (tgt["ns"], ns, nm), "VECTOR %s lfric::physics::%s::%s" % (elem, ns, nm)))
                fits.append("lfric::physics::%s::%s.size() <= %d" % (ns, nm, VEC_MAX))
            elif is_c:
                replica.append("using %s::%s;" % (path[ns], nm))
            else:
                constant(ns, nm)
        replica.append("}  // namespace %s" % ns)

    if any("qsat_wat" in f or "qsat_mod" in f for f in tgt["files"]):
        includes.append(UM + "/qsat_inline.hpp")
    includes.extend(tgt.get("includes", []) + tgt.get("support", []))
    pre = PRELUDE2.replace("@WHAT@", tgt["what"]).replace("@NS@", tgt["ns"])
    runtime = {tuple(u[0].split("::")[1:]) for u in ups if u[0].count("::") == 2}
    check_bodies(tgt["out"], parts, runtime, [v for d in views.values() for v in d], tgt["traps"])
    out = [pre.replace("@MODULE_INCLUDES@", "\n".join('#include "%s"' % i for i in includes)) + tgt["prelude"]]
    if "tables" in tgt:
        inc, tpath, hostns = tgt["tables"]
        out.append("namespace %s {\n#include \"%s\"\n}  // namespace %s\n" % (hostns, inc, hostns))
        for nm, n in re.findall(r"^inline constexpr double (\w+)\[(\d+)\]", open(os.path.join(apps, tpath)).read(), re.M):
            replica.append("__constant__ double %s[%s];" % (nm, n))
            ups.append(("%s::%s" % (tgt["ns"], nm), "%s::%s" % (hostns, nm)))
    out.append("// Values that the host keeps in the kernel's own file: the runner passes them to upload().\nstruct Params {")
    out.extend("  %s %s;" % p for p in tgt["params"])
    out.append("};\n")
    out.append("// ---- replica of the module variables the device code reads (internal to each translation unit that includes this)\n")
    out.append("namespace {\n" + "\n".join(replica) + "\n__constant__ Params prm;\n}  // namespace\n")
    if fits:
        out.append("// Whether the module's std::vectors fit their device copies.\ninline bool fits() {\n  return %s;\n}\n"
                   % " &&\n         ".join(fits))
    out.append(UPLOAD_HELPERS)
    out.append("// The run-time module variables, copied to the device (call before a launch, on the host).\n"
               "static void upload(cudaStream_t stream, const bool cached, const Params& params) {\n"
               "  static devphys::UploadShadow shadow[%d];" % (len(ups) + 1))
    for k, (sym, host) in enumerate(ups):
        if host.startswith("VECTOR "):
            _, elem, v = host.split(" ")
            out.append("  {\n    %s h[%d] = {};\n    for (std::size_t i = 0; i < %s.size(); ++i) h[i] = %s[i];\n"
                       "    LFRIC_BDEV_UP(%d, %s, h)\n  }" % (elem, VEC_MAX, v, v, k, sym))
        elif host.startswith("SIZE "):
            out.append("  {\n    const int h = int(%s.size());\n    LFRIC_BDEV_UP(%d, %s, h)\n  }" % (host[5:], k, sym))
        else:
            out.append("  LFRIC_BDEV_UP(%d, %s, %s)" % (k, sym, host))
    out.append("  LFRIC_BDEV_UP(%d, %s::prm, params)\n}\n" % (len(ups), tgt["ns"]))
    out.append("// ---- forward declarations\n")
    out.extend("KOKKOS_INLINE_FUNCTION " + sig + ";" for (_, sig, _) in parts if sig)
    out.append("")
    cur = None
    for rel, sig, body in parts:
        if rel != cur:
            out.append("\n// ---- from %s\n" % rel.replace("../", ""))
            cur = rel
        out.append("KOKKOS_INLINE_FUNCTION " + sig + " " + body + "\n" if sig else body)
    for fn, name in tgt["functors"]:
        sig = [s for (_, s, _) in parts if s and re.match(r"void %s\(" % fn, s)]
        assert len(sig) == 1, fn
        out.append(functor(sig[0], fn, name) + "\n")
    out.append("\n}  // namespace lfric::physics::%s\n\n#endif  // KOKKOS_ENABLE_CUDA\n" % tgt["ns"])
    return re.sub(r"\n{3,}", "\n\n", "\n".join(out))


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    apps = os.path.abspath(args[0] if args else os.path.join(os.path.dirname(__file__), ".."))
    stale = False
    for rel, text in [(OUT, generate_bl(apps))] + [(t["out"], generate(apps, t)) for t in TARGETS]:
        dest = os.path.join(apps, rel)
        name = os.path.basename(rel)
        if "--check" in sys.argv:
            same = os.path.exists(dest) and open(dest).read() == text
            stale = stale or not same
            print(name + (" is up to date" if same else " is out of date: run tools/gen_bl_device.py"))
        else:
            open(dest, "w").write(text)
            print("wrote", dest, len(text.splitlines()), "lines")
    sys.exit(1 if stale else 0)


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
