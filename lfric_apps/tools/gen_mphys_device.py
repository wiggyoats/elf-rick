#!/usr/bin/env python3
"""Generates the device (CUDA) copy of the UM microphysics column code.

The host code (science/physics_schemes/um/lsp_*.cpp, ls_ppn.cpp, ls_ppnc.cpp, mphys_air_density_mod.cpp and mphys_code in
interfaces/physics_schemes_interface/kernel/mphys.cpp) is the translation of the Fortran and stays exactly as it is: the
CPU build never sees the generated file. This script copies the same function bodies into one header, namespace
lfric::physics::mdev, with the changes a CUDA thread needs and nothing else:

  * every function is KOKKOS_INLINE_FUNCTION (host + device, no separate objects: the device code has to be in the
    translation unit of the kernel);
  * the device runs one column per thread, so the point counts (points, ni, seg_len, ip) are the constant 1: the loops over
    points disappear and no arithmetic changes;
  * svec / std::vector work arrays over the points become pvec (support/dev_column.hpp: in the thread's registers or stack), those
    over the levels lvec (an arena interleaved between the threads of a warp), and the pointers to the latter lptr. The structs
    LsPpnArgs and LsPpncArgs get device versions with those pointer types (LEVEL and point fields: POINT_FIELDS);
  * the work arrays mphys_code fills with signalling NaNs (to catch a read before a write on the host) are left unset;
  * `throw std::runtime_error(...)` becomes LFRIC_MDEV_FAIL() (traps). REFUSALS below has the condition the host tests for each
    one before it launches (device_options_ok, generated with the code); the script stops, with --check too, when a refusal has
    none (tools/device_traps.py);
  * std::exp / log / sin / acos become lfric::dlibm (glibc's algorithms ported to the device);
  * the module variables (`mphys_inputs_mod::l_mcr_qgraup`, `using namespace lsprec_mod`) resolve to a replica namespace
    lfric::physics::mdev::<module>: constants are the host's constexprs, run-time variables are __constant__ copies that
    mdev::upload() fills from the host's before a launch (only those that changed). The generated code names no host variable, so a variable the
    replica lacks is a compile error, never a silent read of a host global.
  * ls_ppnc runs its single "segment" of one point inline (no threads, no thread_local scratch);
  * a function with one call site is forced inline, so that its caller's pvecs need no address.

The script also stops when the device code calls anything not known to run on the device (nvcc only warns, and drops the code after
the call), writes a module variable, or names one that has no replica (tools/device_checks.py).

usage: gen_mphys_device.py [<lfric_apps>]   (writes science/physics_schemes/um/mphys_device_gen.hpp)
       gen_mphys_device.py --check          (fails when the committed file differs)
"""
import os
import re
import sys

from device_checks import check_bodies, stop_on, undefined_modules, unknown_namespaces
from device_traps import SAME, RunDevice, Traps, Unreachable

UM = "science/physics_schemes/um"
KERNEL = "interfaces/physics_schemes_interface/kernel"
OUT = UM + "/mphys_device_gen.hpp"

FILES = [UM + "/" + f for f in [
    "lsp_accretion.cpp", "lsp_autoc.cpp", "lsp_capture.cpp", "lsp_combine_precfrac.cpp", "lsp_deposition.cpp",
    "lsp_evap.cpp", "lsp_evap_precfrac.cpp", "lsp_evap_snow.cpp", "lsp_fall.cpp", "lsp_fall_precfrac.cpp",
    "lsp_froude_moist.cpp", "lsp_graup_autoc.cpp", "lsp_ice-lspice3d.cpp", "lsp_init.cpp", "lsp_melting.cpp",
    "lsp_moments.cpp", "lsp_nucleation.cpp", "lsp_orogwater.cpp", "lsp_riming.cpp", "lsp_sedim_eulexp.cpp",
    "lsp_settle.cpp", "lsp_subgrid.cpp", "lsp_taper_ndrop.cpp", "lsp_tidy.cpp", "lsp_update_precfrac.cpp",
    "ls_ppn.cpp", "ls_ppnc.cpp", "mphys_air_density_mod.cpp", "qsat_mod.cpp"]] + [KERNEL + "/mphys.cpp"]

# replica namespaces: module name -> header (relative to lfric_apps or lfric_core)
MODULE_DIRS = [UM + "/modules", UM, "../lfric_core/support"]

WTRAC = "free_tracers_inputs_mod::l_wtrac"
QRAIN = "!l_mcr_qrain"
# the refusals of the host code: message -> (condition in the code, what tests it before a launch); see device_traps.py. The names not
# qualified are of mphys_inputs_mod.
REFUSALS = {
    "lsp_accretion: .not. l_warm_new not ported": ("!l_warm_new", SAME),
    "lsp_accretion: .not. l_inhomog not ported": ("!mphys_constants_mod::l_inhomog", SAME),
    "lsp_accretion: .not. l_fsd_generator not ported": ("!l_fsd_generator", SAME),
    "lsp_autoc: .not. l_warm_new not ported": ("!l_warm_new", SAME),
    "lsp_autoc: .not. l_inhomog not ported": ("!mphys_constants_mod::l_inhomog", SAME),
    "lsp_autoc: l_auto_debias not ported": ("l_auto_debias", SAME),
    "lsp_autoc: .not. l_fsd_generator not ported": ("!l_fsd_generator", SAME),
    "lsp_capture: l_wtrac not ported": (WTRAC, SAME),
    "lsp_capture: .not. l_mcr_qrain not ported": (QRAIN, SAME),
    "lsp_capture: .not. l_psd not ported": ("!l_psd", SAME),
    "lsp_deposition: l_wtrac not ported": (WTRAC, SAME),
    "lsp_deposition: .not. l_psd not ported": ("else", "!l_psd"),
    "lsp_evap: .not. l_mcr_qrain not ported": (QRAIN, SAME),
    "lsp_evap_snow: l_wtrac not ported": (WTRAC, SAME),
    "lsp_fall_ice: l_crystals not ported": ("mphys_bypass_mod::l_crystals", SAME),
    "lsp_fall_ice: l_mcr_qcf2 not ported": ("l_mcr_qcf2", SAME),
    "lsp_fall_ice: not generic PSD not ported": ("!l_psd || !l_diff_icevt", SAME),
    "lsp_fall_ice: falliceshear_method not ported":
        ("else", "cloud_inputs_mod::falliceshear_method != cloud_inputs_mod::original_but_wrong && "
                 "cloud_inputs_mod::falliceshear_method != cloud_inputs_mod::real_shear"),
    "lsp_fall_rain: .not. l_warm_new not ported": ("!l_warm_new", SAME),
    "lsp_ice: l_crystals not ported": ("l_crystals", "mphys_bypass_mod::l_crystals"),
    "lsp_ice: l_mcr_qcf2 not ported": ("l_mcr_qcf2", SAME),
    "lsp_ice: graupel_option /= gr_srcols not ported": ("l_mcr_qgraup && graupel_option != gr_srcols", SAME),
    "lsp_ice: .not. l_mcr_qrain not ported": (QRAIN, SAME),
    "lsp_ice: sediment_loc /= all_sed_start not ported": ("sediment_loc != all_sed_start", SAME),
    "lsp_ice: .not. l_shape_rime not ported": ("!l_shape_rime", SAME),
    "lsp_ice: .not. l_fix_mcr_frac_ice not ported": ("!science_fixes_mod::l_fix_mcr_frac_ice", SAME),
    "lsp_ice: .not. l_mr_physics not ported": ("!gen_phys_inputs_mod::l_mr_physics", SAME),
    "lsp_init: l_crystals not ported": ("mphys_bypass_mod::l_crystals", SAME),
    "lsp_init: l_mcr_qcf2 not ported": ("l_mcr_qcf2", SAME),
    "lsp_init: .not. l_mcr_qrain not ported": (QRAIN, SAME),
    "lsp_init: .not. l_mr_physics not ported": ("!gen_phys_inputs_mod::l_mr_physics", SAME),
    "lsp_init: .not. (l_diff_icevt .and. l_psd) not ported": ("!(l_diff_icevt && l_psd)", "!l_psd || !l_diff_icevt"),
    "lsp_melting: l_wtrac not ported": (WTRAC, SAME),
    "lsp_nucleation: l_het_freezing_rain not ported": ("l_het_freezing_rain", SAME),
    "lsp_riming: l_wtrac not ported": (WTRAC, SAME),
    "lsp_settle: i_fix_mphys_drop_settle /= second_fix not ported":
        ("science_fixes_mod::i_fix_mphys_drop_settle != science_fixes_mod::second_fix", SAME),
    "lsp_taper_ndrop: l_droplet_tpr not ported": ("l_droplet_tpr", SAME),
    "lsp_taper_ndrop: l_autoconv_murk not ported": ("l_autoconv_murk", SAME),
    "lsp_taper_ndrop: l_mcr_arcl not ported": ("l_mcr_arcl", SAME),
    "lsp_taper_ndrop: fixed droplet numbers not ported":
        ("!(l_use_sulphate_autoconv || l_ukca_aie2 || l_glomap_clim_aie2)", Unreachable("l_ukca_aie2 is constexpr true there")),
    "lsp_tidy: l_mcr_qcf2 not ported": ("l_mcr_qcf2", SAME),
    "lsp_tidy: l_wtrac not ported": (WTRAC, SAME),
    "ls_ppn: l_wtrac not ported": (WTRAC, SAME),
    "ls_ppn: l_mcr_qcf2 not ported": ("l_mcr_qcf2", SAME),
    "ls_ppn: .not. l_mcr_qrain not ported": (QRAIN, SAME),
    "ls_ppn: rainfrac(i_jul,j_jul) outside the array": ("j_jul != 1", Unreachable("one column: land_index is 1 and ni is 1")),
    "ls_ppnc: l_wtrac not ported": (WTRAC, SAME),
    "ls_ppnc: l_mcr_qcf2 not ported": ("l_mcr_qcf2", SAME),
    "ls_ppnc: .not. l_fsd_generator not ported": ("!l_fsd_generator", SAME),
    "ls_ppnc: .not. l_mcr_qrain not ported": (QRAIN, SAME),
    "mphys: diagnostic output fields not ported:":
        ("superc_liq_wth || superc_rain_wth || sfwater || sfrain || sfsnow",
         RunDevice("""  for (const char* d : {"superc_liq_data", "superc_rain_data", "sfwater_data", "sfrain_data", "sfsnow_data",
                        "refl_tot_data", "refl_1km_data"})
    if (r.get(d).count() > 1) return false;""")),
    "mphys: murk_prognostic without a murk field":
        ("murk_inputs_mod::l_murk_advect && murk == nullptr",
         RunDevice("""if (murk_inputs_mod::l_murk_advect && r.get("murk_data").count() <= 1) return false;""")),
    "mphys: .not. l_mcr_qrain not ported": (QRAIN, SAME),
    "mphys: .not. cld_fsd_hill not ported": ("!l_fsd_generator", SAME),
    "mphys: i_cld_off not ported": ("cloud_inputs_mod::i_cld_vn == cloud_inputs_mod::i_cld_off", SAME),
}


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
        out.append("LFRIC_MDEV_FAIL()")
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


PRELUDE = r'''// GENERATED by tools/gen_mphys_device.py from the host microphysics sources; do not edit. See that script.
//
// The device copy of the UM large-scale precipitation column code: the same function bodies as the host translation, in
// namespace lfric::physics::mdev, callable from a CUDA thread (one column per thread, ni = 1). CUDA builds only.
#pragma once

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cfloat>
#include <cstddef>
#include <limits>
#include <type_traits>

#include "support/dev_column.hpp"
#include "support/device_libm.hpp"
#include "support/device_libm_sincosf.hpp"
#include "support/fortran.hpp"
#include "science/physics_schemes/um/ls_ppn.hpp"
#include "science/physics_schemes/um/ls_ppnc.hpp"
#include "science/physics_schemes/um/lsp_ice-lspice3d.hpp"
#include "science/physics_schemes/um/modules/lsprec_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_diags_mod.hpp"
#include "science/physics_schemes/um/modules/cloud_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/mphys_bypass_mod.hpp"
#include "science/physics_schemes/um/modules/science_fixes_mod.hpp"
#include "science/physics_schemes/um/modules/gen_phys_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/free_tracers_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/murk_inputs_mod.hpp"
#include "science/physics_schemes/um/modules/timestep_mod.hpp"
#include "science/physics_schemes/um/modules/planet_constants_mod.hpp"
#include "science/physics_schemes/um/modules/extrusion_config_mod.hpp"
#include "science/physics_schemes/um/modules/conversions_mod.hpp"
#include "science/physics_schemes/um/modules/qsat_data_real32_mod.hpp"
#include "science/physics_schemes/um/modules/qsat_data_real64_mod.hpp"

#ifdef KOKKOS_ENABLE_CUDA

#pragma nv_diag_suppress 20091  // (a __constant__ replica named in the host pass of a host-device function: never run there)

#define LFRIC_MDEV_FAIL() ::lfric::physics::devarena::fail()

namespace lfric::physics::mdev {

using lfric::physics::devarena::lptr;
using lfric::physics::devarena::lvec;
using lfric::physics::devarena::no_fill;
using lfric::physics::devarena::pvec;

// jules_hydrology_mod's l_var_rainfrac (set from the namelist by mphys.cpp, which also copies it here)
__constant__ bool jules_hydrology_l_var_rainfrac;

// Fortran intrinsics at real32 and real64 (the host's fortran32.hpp and fortran.hpp, device-callable). Both precisions
// are declared here so that this namespace's names do not hide the other's.
KOKKOS_INLINE_FUNCTION float fipow(float x, int m) {
  unsigned n = m < 0 ? -unsigned(m) : unsigned(m);
  float y = (n % 2) ? x : 1.0f;
  while (n >>= 1) {
    x = x * x;
    if (n % 2) y = y * x;
  }
  return m < 0 ? 1.0f / y : y;
}
KOKKOS_INLINE_FUNCTION double fipow(double x, int m) { return lfric::physics::fipow(x, m); }
KOKKOS_INLINE_FUNCTION float frpow(float x, float y) {
  volatile float e = y;
  return lfric::dlibm::pow(x, static_cast<float>(e));
}
KOKKOS_INLINE_FUNCTION double frpow(double x, double y) { return lfric::physics::frpow(x, y); }
KOKKOS_INLINE_FUNCTION float fsign(float a, float b) { return std::signbit(b) ? -std::fabs(a) : std::fabs(a); }
KOKKOS_INLINE_FUNCTION double fsign(double a, double b) { return lfric::physics::fsign(a, b); }
KOKKOS_INLINE_FUNCTION int fsign(int a, int b) { return lfric::physics::fsign(a, b); }
KOKKOS_INLINE_FUNCTION float fmax2(float a, float b) { return (b > a || std::isnan(a)) ? b : a; }
KOKKOS_INLINE_FUNCTION float fmin2(float a, float b) { return (b < a || std::isnan(a)) ? b : a; }
KOKKOS_INLINE_FUNCTION double fmax2(double a, double b) { return (b > a || std::isnan(a)) ? b : a; }
KOKKOS_INLINE_FUNCTION double fmin2(double a, double b) { return (b < a || std::isnan(a)) ? b : a; }

'''

# patches: (file, old, new) applied to the host text before the generic transformation; each must match exactly once
PATCHES = [
    # ls_ppn: the microphysics constants are set on the host before the launch (mphys.cpp run)
    (UM + "/ls_ppn.cpp",
     re.compile(r"  using namespace mphys_constants_mod;\n  if \(l_calc_mp_const.*?lsprec_mod::lsprec_set_reals\(\);\n  \}\n\n", re.S),
     ""),
    # ls_ppnc: one segment, inline, with its work arrays in the thread's arena
    (UM + "/ls_ppnc.cpp",
     re.compile(r"  const int precip_segment_size = .*?    const int i1 = jj;\n    const int i2 = std::min\(jj \+ precip_segment_size - 1, a.n\);\n    const int ip = i2 - i1 \+ 1;\n", re.S),
     "  {\n    const int jj = 1;\n    const int i1 = jj;\n    constexpr int ip = 1;  // a.n: the caller comes here with n > 0 points of ni = 1\n"),
    (UM + "/ls_ppnc.cpp",
     re.compile(r"    // Per-thread scratch, re-zeroed on every use [^\n]*\n    static thread_local PpncWork w;\n    for \(std::vector<float>\* v : \{(.*?)\}\) v->assign\(ip, 0.0f\);\n    if \(w.diag.size\(\) != 33\) w.diag.assign\(33, std::vector<float>\(\)\);\n    for \(auto& d : w.diag\) d.assign\(ip, 0.0f\);\n    w.bland_store.assign\(std::size_t\(ip\) \+ 1, 0\);\n", re.S),
     "    PpncWork w;  // (one element each, zero on construction)\n"),
    (UM + "/ls_ppnc.cpp",
     re.compile(r"    for \(std::size_t m = 0; m < sizeof\(dg\) / sizeof\(dg\[0\]\); \+\+m\) \*dg\[m\] = diag\[m\].data\(\);\n"),
     "    for (std::size_t m = 0; m < sizeof(dg) / sizeof(dg[0]); ++m) *dg[m] = w.diag[m].data();\n"),
    (UM + "/ls_ppnc.cpp",
     re.compile(r"    const std::pair<double\*, float\*> rates\[\] = \{\{a.praut, l.praut\}, \{a.pracw, l.pracw\}, \{a.piacw, l.piacw\},\n                                                \{a.psacw, l.psacw\}\};\n    for \(const auto& \[lev, cmp\] : rates\)\n      if \(lev\)\n        for \(int i = 1; i <= ip; \+\+i\) cmp\[i - 1\] = float\(lev\[a.ix\[i \+ i1 - 1 - 1\] - 1\]\);\n"),
     "    // (the process-rate diagnostics are not run on the device: the host checks)\n"),
    (UM + "/ls_ppnc.cpp",
     re.compile(r"  \}\);\n\}\n"),
     "  }\n}\n"),
    (UM + "/ls_ppnc.cpp", re.compile(r"struct PpncWork \{.*?\n\};\n", re.S), ""),
    # the radar reflectivity is not made on the device: run_device sends a call that wants it to the host
    (UM + "/lsp_ice-lspice3d.cpp",
     re.compile(r"\n  // Radar reflectivity [^\n]*\n  if \(a.dbz_tot\)\n    mphys_reflec\([^;]*;\n"), ""),
    (UM + "/ls_ppn.cpp", "        c.dbz_tot = a.dbz_tot ? a.dbz_tot + o : nullptr;\n", ""),
    (UM + "/ls_ppnc.cpp", re.compile(r"    if \(a.dbz_tot\) \{\n.*?\n    \}\n", re.S), ""),
    (UM + "/ls_ppnc.cpp", "      if (a.dbz_tot) a.dbz_tot[c] = double(l.dbz_tot[j]);\n", ""),
    (KERNEL + "/mphys.cpp",
     re.compile(r"  // the radar reflectivity \(dBZ\)[^\n]*\n  std::vector<double> dbz_tot[^\n]*\n  a.dbz_tot = [^\n]*\n"), ""),
    (KERNEL + "/mphys.cpp", re.compile(r"  if \(refl_tot\)\n    for .*?          break;\n        \}\n", re.S), ""),
    # one column per thread
    (UM + "/ls_ppn.cpp", "  const int ni = a.ni, nz = a.nz;\n", "  constexpr int ni = 1;  // a.ni\n  const int nz = a.nz;\n"),
    (UM + "/lsp_ice-lspice3d.cpp", "  const int points = a.points;\n", "  constexpr int points = 1;  // a.points\n"),
    # mphys_code: rhcpt is over the levels, the other arrays of its declaration over the points
    (KERNEL + "/mphys.cpp", ", rhcpt(nlayers, snan);", ";\n  std::vector<double> rhcpt(nlayers, snan);"),
    # mphys_code: the process-rate diagnostics are not run on the device
    (KERNEL + "/mphys.cpp",
     re.compile(r"  const std::pair<bool, std::pair<double\*, const std::vector<double>\*>> rate_out\[\] = \{.*?\n  for \(const auto& \[on, f\] : rate_out\)\n    if \(on\)\n      for \(int i = 1; i <= seg_len; \+\+i\)\n        for \(int k = 1; k <= nlayers; \+\+k\) f.first\[Mw\(i\) \+ k - 1\] = \(\*f.second\)\[K1\(i, k\)\];\n", re.S),
     ""),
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
    t = re.sub(r"std::unique_ptr<bool\[\]>\s+(\w+)\(new bool\[(\w+)\]\(\)\),\s*(\w+)\(new bool\[(\w+)\]\(\)\);",
               r"dvec<bool> \1(\2), \3(\4);", t)
    t = re.sub(r"std::unique_ptr<bool\[\]>\s+(\w+)\(new bool\[(\w+)\]\(\)\);", r"dvec<bool> \1(\2);", t)
    t = re.sub(r"\b(ls_ppn|ls_ppnc|lsp_ice)\(", r"\1_dev(", t)  # (not ambiguous with the host's through ADL on LsPpncArgs)
    t = re.sub(r"(\w+)\.get\(\)", r"\1.data()", t)
    for fn in ("exp", "log", "sin", "cos", "acos", "asin", "pow"):
        t = re.sub(r"std::%s\(" % fn, "lfric::dlibm::%s(" % fn, t)
    return storage(t)


# ---- storage: which work arrays, pointers and struct fields run over the levels

POINT_COUNTS = {"points", "ni", "seg_len"}
LEVEL_COUNTS = {"n", "n1", "n0", "nlayers", "std::size_t(3) * n1"}
level_words = []  # the levels' worth of 8-byte words of each lvec (3 for f_arr)


def split_commas(s):
    """The parts of s at commas outside any bracket."""
    parts, depth, cur = [], 0, ""
    for ch in s:
        if ch in "([{":
            depth += 1
        elif ch in ")]}":
            depth -= 1
        if ch == "," and depth == 0:
            parts.append(cur)
            cur = ""
        else:
            cur += ch
    parts.append(cur)
    return parts


def storage(t):
    """dvec<T> declarations -> pvec<T, N> or lvec<T>, by the lengths of the arrays declared."""

    def decl(m):
        ty, body = m.group(1), m.group(2)
        kinds = set()
        for d in split_commas(body):
            dm = re.fullmatch(r"\s*\w+(?:\((.*)\))?\s*", d, re.S)
            assert dm, "unhandled declarator %r" % d
            if dm.group(1) is None:
                kinds.add(1)
                continue
            size = split_commas(dm.group(1))[0].strip()
            c = re.fullmatch(r"[\w:]+ \? (\w+) : 0", size)
            if c:
                size = c.group(1)
            if size in POINT_COUNTS:
                kinds.add(1)
            elif size == "points + 1":
                kinds.add(2)
            elif size in LEVEL_COUNTS:
                kinds.add("level")
                level_words.append(3 if "(3)" in size else 1)
            else:
                raise SystemExit("unknown array length %r in %r" % (size, m.group(0)[:80]))
        if "level" in kinds:
            assert kinds == {"level"}, "levels and points in one declaration: %r" % m.group(0)[:80]
            return "lvec<%s> %s;" % (ty, re.sub(r"\bsnan\b", "no_fill", body))
        return "pvec<%s, %d> %s;" % (ty, max(kinds), body)

    t = re.sub(r"\bdvec<(\w+)>\s+(\w[^;&{}]*);", decl, t)
    t = re.sub(r"\bdvec<(\w+)>&", r"pvec<\1, 1>&", t)
    assert "dvec<" not in t, "a dvec is left: " + t[t.index("dvec<") - 40:][:120]
    return t


# host + device functions the generated code may call besides its own
HELPERS = set("""qsat_mix qsat_wat_mix fipow frpow fsign fmax2 fmin2 LFRIC_MDEV_FAIL PpncWork lfric::dlibm::exp lfric::dlibm::log lfric::dlibm::pow
lfric::dlibm::sin lfric::dlibm::acos""".split())
ARRAY_TYPES = [r"pvec<\w+, \d>", r"lvec<\w+>", r"lptr<(?:const )?\w+>"]

# the fields of the argument structs that hold one value per point (every other double* field runs over the levels)
POINT_FIELDS = {
    "LsPpnArgs": {"cos_theta_latitude", "lsrain", "lssnow", "lsgraup_mean", "ls_rainfrac", "hmteff", "zb"},
    "LsPpncArgs": {"lsrain", "lssnow", "lssnow2", "lsgraup", "droplet_flux", "hmteff", "zb", "cos_theta_latitude", "vfall",
                   "vfall2", "vfall_rain", "vfall_graup", "frac_ice_above", "cttemp", "rainfrac", "rainfrac_impr",
                   "precfrac_fall"},
}
# the functions called with pointers to arrays over the levels: their double* parameters, except the ones listed
LEVEL_FUNCTIONS = {"mphys_air_density": set(), "lsp_taper_ndrop": set(), "lsp_froude_moist": {"hmteff", "zb"}}


def level_struct(name, text):
    """The device version of struct `name` of the header text."""
    a = text.index("struct %s {" % name)
    body = text[text.index("{", a) + 1:scan(text, text.index("{", a), "{", "}") - 1]
    body = re.sub(r"//[^\n]*", "", body)
    out, seen = ["struct %s {" % name], set()
    for st in body.split(";"):
        st = st.strip()
        if not st:
            continue
        m = re.fullmatch(r"(const\s+)?(double|int|bool)\b(.*)", st, re.S)
        assert m, "unhandled field: " + st
        for d in split_commas(m.group(3)):
            dm = re.fullmatch(r"\s*(\*?)\s*(\w+)\s*=\s*(\w+)\s*", d)
            assert dm, "unhandled field: " + d
            star, nm, init = dm.groups()
            seen.add(nm)
            const = "const " if m.group(1) else ""
            if star and m.group(2) == "double" and nm not in POINT_FIELDS[name]:
                out.append("  lptr<%sdouble> %s;" % (const, nm))
            else:
                out.append("  %s%s%s %s = %s;" % (const, m.group(2), star, nm, init))
    assert POINT_FIELDS[name] <= seen, "no such fields: %s" % (POINT_FIELDS[name] - seen)
    return "\n".join(out + ["};\n"])


def one_point(sig, body):
    """Makes the point count parameter of a function the constant 1, and gives level arrays their pointer type."""
    name = re.search(r"(\w+)\s*\($", sig[:sig.index("(") + 1]).group(1)
    if name in LEVEL_FUNCTIONS:
        points = LEVEL_FUNCTIONS[name]
        sig = re.sub(r"\b(const )?double\* (\w+)",
                     lambda m: m.group(0) if m.group(2) in points else "lptr<%sdouble> %s" % (m.group(1) or "", m.group(2)), sig)
    m = re.search(r"(\(|, )(int|int32_t) (points|ni|seg_len|npnts)\b", sig)
    if m:
        ty, nm = m.group(2), m.group(3)
        sig = sig[:m.start()] + "%s%s /*%s = 1*/" % (m.group(1), ty, nm) + sig[m.end():]
        assert body[0] == "{"
        body = "{\n  constexpr %s %s = 1;" % (ty, nm) + body[1:]
    return name, sig, body


def check_calls(names, body_all):
    """Every call of a function whose point count became a constant passes a count that is 1 here."""
    body_all = re.sub(r"//[^\n]*", "", body_all)
    for nm, pos in names.items():
        for m in re.finditer(r"(?<![\w:])%s\(" % nm, body_all):
            args = split_commas(body_all[m.end():scan(body_all, m.end() - 1, "(", ")") - 1])
            arg = args[pos].strip()
            assert arg in ("points", "ni", "seg_len", "npnts") or re.match(r"int(32_t)? /\*\w+ = 1\*/", arg), \
                "%s called with point count %r" % (nm, arg)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    apps = os.path.abspath(args[0] if args else os.path.join(os.path.dirname(__file__), ".."))
    parts = []  # (sig, body)
    traps = Traps(REFUSALS)
    decls = []
    for rel in FILES:
        text = open(os.path.join(apps, rel)).read()
        text = apply_patches(rel, text)
        if rel.endswith("qsat_mod.cpp"):
            # only the real32 routine of the saturation tables (the others are double and not used here)
            a = text.index("void qsat_mix_real32(")
            b = scan(text, text.index("{", scan(text, text.index("(", a), "(", ")")), "{", "}")
            text = text[a:b]
        elif rel.endswith("mphys.cpp"):
            # only mphys_code
            m = re.search(r"^void mphys_code\(", text, re.M)
            start = m.start()
            # the body starts at the first "{" after the parameter list's closing ")"
            pend = scan(text, text.index("(", start), "(", ")")
            bstart = text.index("{", pend)
            bend = scan(text, bstart, "{", "}")
            text = text[start:bend]
        traps.collect(rel, text)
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
                if other.startswith("using namespace"):
                    parts.append((rel, None, other))
                elif other.startswith(("constexpr", "inline constexpr", "using ")):
                    parts.append((rel, None, other))
                else:
                    raise SystemExit("unhandled top-level item in %s: %r" % (rel, other[:100]))
    traps.finish(open(os.path.join(apps, KERNEL + "/mphys.cpp")).read())
    # the PpncWork struct of ls_ppnc.cpp is global (outside the namespace): provide the device version
    work_struct = None
    src = open(os.path.join(apps, UM + "/ls_ppnc.cpp")).read()
    m = re.search(r"struct PpncWork \{\n  std::vector<float> (.*?);\n", src, re.S)
    names = [x.strip() for x in m.group(1).split(",")]
    work_struct = ("struct PpncWork {\n  pvec<float, 1> " + ", ".join(names) + ";\n  pvec<float, 1> diag[33];\n"
                   "  pvec<char, 2> bland_store;\n};\n")
    for st, hdr in (("LsPpnArgs", "ls_ppn.hpp"), ("LsPpncArgs", "ls_ppnc.hpp")):  # (hide the host's in this namespace)
        work_struct += "\n// %s with the device's pointers to the arrays over the levels\n" % st
        work_struct += level_struct(st, open(os.path.join(apps, UM, hdr)).read())

    # one point per thread
    counts = {}
    for i, (rel, sig, body) in enumerate(parts):
        if sig:
            name, sig, body = one_point(sig, body)
            parts[i] = (rel, sig, body)
            m = re.search(r"/\*\w+ = 1\*/", sig)
            if m:
                counts[name] = sig[sig.index("("):m.start()].count(",")
    check_calls(counts, "\n".join((s or "") + b for (_, s, b) in parts))

    # modules referenced
    body_all = "\n".join((s or "") + "\n" + b for (_, s, b) in parts)
    mods = {}
    for mm in re.finditer(r"\b(\w+_mod)::(\w+)", body_all):
        mods.setdefault(mm.group(1), set()).add(mm.group(2))
    for mm in re.finditer(r"using namespace (\w+_mod)\b", body_all):
        mods.setdefault(mm.group(1), set()).add("*")
    for mm in re.finditer(r"using (\w+_mod)::(\w+)", body_all):
        mods.setdefault(mm.group(1), set()).add(mm.group(2))

    replica = []
    uploads = []
    constants = set()
    for mod in sorted(mods):
        path = find_module(mod, apps)
        if path is None:
            raise SystemExit("module header not found: " + mod)
        allv = parse_vars(path)
        want = allv if "*" in mods[mod] else {k: allv[k] for k in mods[mod] if k in allv}
        missing = [k for k in mods[mod] if k != "*" and k not in allv]
        # names that are not variables (functions, types) are left to normal lookup: they fail to compile if used
        constants |= {(mod, k) for k in want if want[k]}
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

    stop_on(check_bodies(parts, set(uploads), HELPERS, {"assign", "data"}, ARRAY_TYPES) +
            undefined_modules(parts, set(uploads), constants) +
            unknown_namespaces(parts, set(mods) | {"std", "numeric_limits", "lfric", "dlibm"}), "gen_mphys_device.py")

    out = [PRELUDE]
    out.append("// ---- replica of the module variables the device code reads\n")
    out.append("\n".join(replica))
    out.append("\n// The run-time module variables, copied to the device when they changed (call before a launch, on the host). static:\n"
               "// the __constant__ replicas belong to the translation unit, so this function must too.\n"
               "[[maybe_unused]] static void upload(cudaStream_t stream, const bool& l_var_rainfrac) {\n"
               "  static devarena::ConstantCache cache;\n  cache.begin(stream);")
    for mod, nm in uploads:
        out.append("  cache.update(mdev::%s::%s, lfric::physics::%s::%s);" % (mod, nm, mod, nm))
    out.append("  cache.update(mdev::jules_hydrology_l_var_rainfrac, l_var_rainfrac);\n  cache.end();\n}\n")
    out.append("// The 8-byte words per column of the interleaved arena: every lvec of the code below, as if all were alive at once.\n"
               "constexpr std::size_t column_words(int nlayers) { return std::size_t(%d) * (nlayers + 1) + devarena::detail::col_header; }\n"
               % sum(level_words))
    out.append("// ---- work arrays of ls_ppnc\n" + work_struct)
    out.append("// ---- forward declarations\n")
    out.append("KOKKOS_INLINE_FUNCTION void qsat_wat_mix(float* qs, const float* t, const float* p, int npnts);\n"
               "KOKKOS_INLINE_FUNCTION void qsat_mix(float* qs, const float* t, const float* p, int npnts);")
    calls = re.sub(r"//[^\n]*", "", "\n".join(b for (_, s, b) in parts if s))
    for i, (rel, sig, body) in enumerate(parts):
        if sig:
            name = re.search(r"(\w+)\s*\($", sig[:sig.index("(") + 1]).group(1)
            once = len(re.findall(r"(?<![\w:])%s\(" % name, calls)) <= 1
            parts[i] = (rel, ("KOKKOS_FORCEINLINE_FUNCTION " if once else "KOKKOS_INLINE_FUNCTION ") + sig, body)
            out.append(parts[i][1] + ";")
    out.append("")
    cur = None
    for rel, sig, body in parts:
        if rel != cur:
            out.append("\n// ---- from %s\n" % rel)
            cur = rel
        if sig:
            out.append(sig + " " + body + "\n")
        else:
            out.append(body)
    out.append("""
// qsat_mod's real32 entry points over the device copies of the tables
KOKKOS_INLINE_FUNCTION void qsat_wat_mix(float* qs, const float* t, const float* p, int npnts) {
  qsat_mix_real32(qs, t, p, npnts, qsat_data_real32_mod::es_wat);
}
KOKKOS_INLINE_FUNCTION void qsat_mix(float* qs, const float* t, const float* p, int npnts) {
  qsat_mix_real32(qs, t, p, npnts, qsat_data_real32_mod::es);
}
""")
    out.append("\n}  // namespace lfric::physics::mdev\n\nnamespace lfric::physics::mdev_host {\n")
    out.append(traps.emit("device_options_ok", ["mphys_inputs_mod"]))
    out.append("}  // namespace lfric::physics::mdev_host\n\n#endif  // KOKKOS_ENABLE_CUDA\n")
    text = "\n".join(out)
    text = re.sub(r"\n{3,}", "\n\n", text)
    dest = os.path.join(apps, OUT)
    if "--check" in sys.argv:
        if not os.path.exists(dest) or open(dest).read() != text:
            print("mphys_device_gen.hpp is out of date: run tools/gen_mphys_device.py")
            sys.exit(1)
        print("mphys_device_gen.hpp is up to date")
        return
    open(dest, "w").write(text)
    print("wrote", dest, len(text.splitlines()), "lines")


if __name__ == "__main__":
    main()
