#!/usr/bin/env python3
"""Generates the device (CUDA) copy of the UM convection column code (conv_gr).

The host code (conv_gr_code in interfaces/physics_schemes_interface/kernel/conv_gr.cpp and the translated convection scheme
under science/physics_schemes/um: glue_conv_6a and everything it calls) is the translation of the Fortran and stays exactly
as it is: the CPU build never sees the generated file. This script copies the same function bodies into one header,
namespace lfric::physics::cdev, with the changes a CUDA thread needs and nothing else (the approach of
gen_mphys_device.py):

  * every function is KOKKOS_INLINE_FUNCTION (host + device, no separate objects: the device code has to be in the
    translation unit of the kernel);
  * the Fortran array types (V1..V3 views, A1..A3 owning arrays) are device copies (cdev namespace) whose storage is the
    bump arena of the thread (support/dev_arena.hpp);
  * `throw std::runtime_error(...)` becomes LFRIC_CDEV_FAIL() (traps; the host checks the options that reach one before it
    launches);
  * std::exp / log / log10 / pow become lfric::dlibm (glibc's algorithms ported to the device, bit for bit);
  * the module variables (`cv_run_mod::l_mom`, `using namespace ...`) resolve to a replica namespace
    lfric::physics::cdev::<module>: constants are the host's constexprs, run-time variables are __constant__ copies that
    cdev::upload() fills from the host's before a launch. The generated code names no host variable, so a variable the
    replica lacks is a compile error, never a silent read of a host global;
  * conv_gr_code runs one column per thread (ncells = 1, the maps offset to the column): the columns are independent;
  * the UKCA tracer convection (and so UKCA's plume scavenging) is not on the device (the host checks).

It also writes the device runner for conv_gr: the functor that calls conv_gr_code for one column and the function that
mirrors the record's arrays, launches the columns and copies the outputs back (all from conv_gr.cpp's own signature and
call).

usage: gen_conv_device.py [<lfric_apps>]   (writes science/physics_schemes/um/conv_device_gen.hpp)
       gen_conv_device.py --check          (fails when the committed file differs)
       CDEV_STAGES=1 gen_conv_device.py    (debug header: stage markers the host prints after 30 s, and a read-back of the
                                            uploaded module variables; regenerate without it before committing)

Beyond the generation it checks the device code (check_bodies, check_host_writes) and stops with an error when a module
variable has no replica, is written by the device code or set after the upload, or when the code calls anything not known
to run on the device. nvcc only warns about such a call and drops everything after it.
"""
import os
import re
import sys

UM = "science/physics_schemes/um"
KERNEL = "interfaces/physics_schemes_interface/kernel"
OUT = UM + "/conv_device_gen.hpp"

FILES = [UM + "/" + f for f in """calc_3d_cca-cal3dcca.cpp calc_w_eqn.cpp chg_phse-chgphs3c.cpp cloud_w_mod-6a.cpp
cmt_heating_mod-6a.cpp con_rad_mod-6a.cpp convec2_mod-6a.cpp cor_engy_mod-6a.cpp correct_small_q_conv.cpp
crs_frzl-crsfrz3c.cpp dd_all_call-ddacall6a.cpp dd_call-ddcall6a.cpp dd_env-ddenv6a.cpp dd_init-ddinit6a.cpp
ddraught-6a.cpp det_rate_mod-6a.cpp devap-devap3a.cpp downd-downd6a.cpp environ_mod-6a.cpp
evap_bcb_nodd_all-evpuda6a.cpp evap_bcb_nodd-evapud6a.cpp evp-evp3a.cpp flag_wet-flagw3c.cpp flx_init-flxini6a.cpp
glue_conv-6a.cpp init_conv6a_mod.cpp layer_cn_mod-6a.cpp layer_dd-layerd6a.cpp lift_par_mod-6a.cpp
lift_undil_par_mod-6a.cpp mid_conv_mod-6a.cpp mix_ipert_mod-6a.cpp parcel_mod-6a.cpp pc2_environ_mod-6a.cpp
pevp_bcb-5a.cpp qsat_mod.cpp satcal-5a.cpp shallow_base_stress-shbsstrs4a.cpp shallow_cmt_incr-shcmtinc4a.cpp
shallow_conv_mod-6a.cpp shallow_grad_stress-sgrdstrs4a.cpp termdd-termdd2a.cpp thetar_mod-6a.cpp thp_det_mod-6a.cpp
tridiag-tridia4a.cpp water_loading_mod-6a.cpp""".split()] + [KERNEL + "/conv_gr.cpp"]

MODULE_DIRS = [UM + "/modules", UM, "../lfric_core/support", "../jules/jules/host", "../jules/jules/modules"]


def skip_ws_comments(t, i):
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
        out.append("LFRIC_CDEV_FAIL()")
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
                j += 1
                while t[j] != c:
                    j += 2 if t[j] == "\\" else 1
                j += 1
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
                if re.search(r"\)\s*(const)?\s*$", sig.strip()):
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
            i += 1
            while body[i] != '"':
                i += 2 if body[i] == "\\" else 1
            i += 1
            continue
        if c == "{":
            if depth == 0:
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
        head = s.split("=")[0]
        if "(" in head and "(&" not in head:
            continue
        s = re.sub(r"^extern\s+", "", s)
        decl = re.sub(r"^(inline\s+)?(constexpr\s+|const\s+)?", "", s)
        decl = re.sub(r"^(inline\s+)?(constexpr\s+|const\s+)?", "", decl)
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
                names[mm.group(1)] = False
                continue
            mm = re.search(r"(\w+)\s*(\[[^\]]*\])*\s*$", p)
            if mm:
                nm = mm.group(1)
                names[nm] = is_c and "[" not in p
    return names


def find_module(mod, apps):
    for d in MODULE_DIRS:
        p = os.path.join(apps, d, mod + ".hpp")
        if os.path.exists(p):
            return p
    return None


PRELUDE = r'''// GENERATED by tools/gen_conv_device.py from the host convection sources; do not edit. See that script.
//
// The device copy of the UM convection (conv_gr_code and the 6A scheme it calls): the same function bodies as the host
// translation, in namespace lfric::physics::cdev, callable from a CUDA thread (one column per thread, ncells = 1). CUDA
// builds only.
#pragma once

#include <Kokkos_Core.hpp>

#include <cmath>
#include <cfloat>
#include <cstring>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <algorithm>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

#include "support/dev_arena.hpp"
#include "support/device_libm.hpp"
#include "support/device_physics.hpp"
#include "support/fortran.hpp"
#include "support/kcap.hpp"
#include "science/physics_schemes/um/qsat_inline.hpp"
@@INCLUDES@@
#ifdef KOKKOS_ENABLE_CUDA

#pragma nv_diag_suppress 20091  // (a __constant__ replica named in the host pass of a host-device function: never run there)

// Calling a host function from this code is only a warning in nvcc (20011, 20014), but the device code it generates for
// the call is "unreachable": everything after the call is dropped and the thread runs on into whatever block follows. The
// generator refuses the calls it does not know; -DLFRIC_CDEV_STRICT also makes the compiler's own warnings errors.
#ifdef LFRIC_CDEV_STRICT
#pragma nv_diag_error 20011, 20014
#endif

#define LFRIC_CDEV_FAIL() ::lfric::physics::cdev_fail(__LINE__)

@@STAGES@@#ifdef LFRIC_CDEV_STAGES
#include <unistd.h>
namespace lfric::physics {
__device__ volatile int* cdev_stage_p = nullptr;
KOKKOS_INLINE_FUNCTION void cdev_stage(int n) {
#ifdef __CUDA_ARCH__
  const int t = int(blockIdx.x) * blockDim.x + threadIdx.x;
  if (t < 4096 && cdev_stage_p) cdev_stage_p[t] = n;
#endif
}
}
#define LFRIC_CDEV_TRACE(n) ::lfric::physics::cdev_stage(__LINE__)
#define LFRIC_CDEV_STAGE(n) ::lfric::physics::cdev_stage(n)
#endif

namespace lfric::physics {
// Stops the kernel at a path the device copy does not do (the host has checked the options that reach one); says where.
KOKKOS_INLINE_FUNCTION void cdev_fail(int line) {
#ifdef __CUDA_ARCH__
  printf("conv_gr device code: unsupported path at conv_device_gen.hpp line %d\n", line);
#endif
  devarena::fail();
}
}  // namespace lfric::physics

namespace lfric::physics::cdev {

using lg = unsigned char;

// A character argument (std::string on the host, whose constructor is a host function): the literal it was built from.
struct Str {
  const char* p;
  KOKKOS_INLINE_FUNCTION bool operator==(const char* o) const {
    const char* a = p;
    while (*a != '\0' && *a == *o) { ++a; ++o; }
    return *a == *o;
  }
};
'''

FARRAY = r'''
// ---- Fortran arrays on the device: the host's farray.hpp types with the arena as storage

template <class T>
KOKKOS_INLINE_FUNCTION T uninit_value() {
  if constexpr (std::numeric_limits<T>::is_integer) return T(31173);
  else if constexpr (std::numeric_limits<T>::has_signaling_NaN) return std::numeric_limits<T>::signaling_NaN();
  else return T();
}

KOKKOS_INLINE_FUNCTION int fext(int lo, int hi) { return hi >= lo ? hi - lo + 1 : 0; }

// An array in the thread's arena; moves and copies as a Fortran allocatable does.
template <class T>
class Buf {
 public:
  KOKKOS_INLINE_FUNCTION Buf() {}
  KOKKOS_INLINE_FUNCTION Buf(std::size_t n, T init) { assign(n, init); }
  KOKKOS_INLINE_FUNCTION Buf(const Buf& o) { copy_from(o); }
  KOKKOS_INLINE_FUNCTION Buf(Buf&& o) : p_(o.p_), n_(o.n_) { o.p_ = nullptr; o.n_ = 0; }
  KOKKOS_INLINE_FUNCTION Buf& operator=(const Buf& o) {
    if (this != &o) { free_(); copy_from(o); }
    return *this;
  }
  KOKKOS_INLINE_FUNCTION Buf& operator=(Buf&& o) {
    if (this != &o) { free_(); p_ = o.p_; n_ = o.n_; o.p_ = nullptr; o.n_ = 0; }
    return *this;
  }
  KOKKOS_INLINE_FUNCTION ~Buf() { free_(); }
  KOKKOS_INLINE_FUNCTION void assign(std::size_t n, T v) {
    free_();
    n_ = n;
    if (n > 0) {
      p_ = static_cast<T*>(devarena::detail::alloc(n * sizeof(T)));
      for (std::size_t i = 0; i < n; ++i) p_[i] = v;
    }
  }
  KOKKOS_INLINE_FUNCTION T* data() { return p_; }
  KOKKOS_INLINE_FUNCTION const T* data() const { return p_; }
  KOKKOS_INLINE_FUNCTION T& operator[](std::size_t i) { return p_[i]; }
  KOKKOS_INLINE_FUNCTION const T& operator[](std::size_t i) const { return p_[i]; }
  KOKKOS_INLINE_FUNCTION std::size_t size() const { return n_; }
  KOKKOS_INLINE_FUNCTION bool empty() const { return n_ == 0; }

 private:
  KOKKOS_INLINE_FUNCTION void copy_from(const Buf& o) {
    n_ = o.n_;
    p_ = nullptr;
    if (n_ > 0) {
      p_ = static_cast<T*>(devarena::detail::alloc(n_ * sizeof(T)));
      for (std::size_t i = 0; i < n_; ++i) p_[i] = o.p_[i];
    }
  }
  KOKKOS_INLINE_FUNCTION void free_() {
    if (p_) devarena::detail::release(p_, n_ * sizeof(T));
    p_ = nullptr;
    n_ = 0;
  }
  T* p_ = nullptr;
  std::size_t n_ = 0;
};

template <class T>
struct V1 {
  T* p = nullptr;
  int lo = 1;
  int n = 0;
  KOKKOS_INLINE_FUNCTION T& operator()(int i) const { return p[i - lo]; }
  KOKKOS_INLINE_FUNCTION int lb(int = 1) const { return lo; }
  KOKKOS_INLINE_FUNCTION int ub(int = 1) const { return lo + n - 1; }
  KOKKOS_INLINE_FUNCTION int size(int = 0) const { return n; }
  KOKKOS_INLINE_FUNCTION V1 view() const { return *this; }
};

template <class T>
struct V2 {
  T* p = nullptr;
  int lo1 = 1, n1 = 1, lo2 = 1;
  int n2 = 0;
  KOKKOS_INLINE_FUNCTION T& operator()(int i, int k) const { return p[(i - lo1) + std::size_t(k - lo2) * n1]; }
  KOKKOS_INLINE_FUNCTION int lb(int d = 1) const { return d == 1 ? lo1 : lo2; }
  KOKKOS_INLINE_FUNCTION int ub(int d = 1) const { return d == 1 ? lo1 + n1 - 1 : lo2 + n2 - 1; }
  KOKKOS_INLINE_FUNCTION int size(int d = 0) const { return d == 0 ? n1 * n2 : (d == 1 ? n1 : n2); }
  KOKKOS_INLINE_FUNCTION V2 view() const { return *this; }
};

template <class T>
struct V3 {
  T* p = nullptr;
  int lo1 = 1, n1 = 1, lo2 = 1, n2 = 1, lo3 = 1;
  int n3 = 0;
  KOKKOS_INLINE_FUNCTION T& operator()(int i, int j, int k) const {
    return p[(i - lo1) + std::size_t(j - lo2) * n1 + std::size_t(k - lo3) * n1 * n2];
  }
  KOKKOS_INLINE_FUNCTION int lb(int d = 1) const { return d == 1 ? lo1 : (d == 2 ? lo2 : lo3); }
  KOKKOS_INLINE_FUNCTION int ub(int d = 1) const { return d == 1 ? lo1 + n1 - 1 : (d == 2 ? lo2 + n2 - 1 : lo3 + n3 - 1); }
  KOKKOS_INLINE_FUNCTION int size(int d = 0) const { return d == 0 ? n1 * n2 * n3 : (d == 1 ? n1 : (d == 2 ? n2 : n3)); }
  KOKKOS_INLINE_FUNCTION V3 view() const { return *this; }
};

template <class T>
struct A1 {
  Buf<T> v;
  int lo = 1;
  KOKKOS_INLINE_FUNCTION A1() {}
  KOKKOS_INLINE_FUNCTION A1(int lo_, int hi, T init = uninit_value<T>()) : v(fext(lo_, hi), init), lo(lo_) { alloc_flag = true; }
  KOKKOS_INLINE_FUNCTION T& operator()(int i) { return v[i - lo]; }
  KOKKOS_INLINE_FUNCTION const T& operator()(int i) const { return v[i - lo]; }
  KOKKOS_INLINE_FUNCTION operator V1<T>() { return {v.data(), lo, int(v.size())}; }
  KOKKOS_INLINE_FUNCTION V1<T> view() { return {v.data(), lo, int(v.size())}; }
  KOKKOS_INLINE_FUNCTION int lb(int = 1) const { return lo; }
  KOKKOS_INLINE_FUNCTION int ub(int = 1) const { return lo + int(v.size()) - 1; }
  KOKKOS_INLINE_FUNCTION int size(int = 0) const { return int(v.size()); }
  KOKKOS_INLINE_FUNCTION bool allocated() const { return !v.empty() || alloc_flag; }
  bool alloc_flag = false;
};

template <class T>
struct A2 {
  Buf<T> v;
  int lo1 = 1, n1 = 1, lo2 = 1;
  int n2z = 0;
  bool alloc_flag = false;
  KOKKOS_INLINE_FUNCTION A2() {}
  KOKKOS_INLINE_FUNCTION A2(int lo1_, int hi1, int lo2_, int hi2, T init = uninit_value<T>())
      : v(std::size_t(fext(lo1_, hi1)) * fext(lo2_, hi2), init), lo1(lo1_), n1(fext(lo1_, hi1)), lo2(lo2_),
        n2z(fext(lo2_, hi2)) { alloc_flag = true; }
  KOKKOS_INLINE_FUNCTION T& operator()(int i, int k) { return v[(i - lo1) + std::size_t(k - lo2) * n1]; }
  KOKKOS_INLINE_FUNCTION int n2() const { return n1 > 0 ? int(v.size()) / n1 : n2z; }
  KOKKOS_INLINE_FUNCTION operator V2<T>() { return {v.data(), lo1, n1, lo2, n2()}; }
  KOKKOS_INLINE_FUNCTION V2<T> view() { return {v.data(), lo1, n1, lo2, n2()}; }
  KOKKOS_INLINE_FUNCTION int lb(int d = 1) const { return d == 1 ? lo1 : lo2; }
  KOKKOS_INLINE_FUNCTION int ub(int d = 1) const { return d == 1 ? lo1 + n1 - 1 : lo2 + n2() - 1; }
  KOKKOS_INLINE_FUNCTION int size(int d = 0) const { return d == 0 ? int(v.size()) : (d == 1 ? n1 : n2()); }
  KOKKOS_INLINE_FUNCTION bool allocated() const { return !v.empty() || alloc_flag; }
};

template <class T>
struct A3 {
  Buf<T> v;
  int lo1 = 1, n1 = 1, lo2 = 1, n2 = 1, lo3 = 1;
  int n3z = 0;
  bool alloc_flag = false;
  KOKKOS_INLINE_FUNCTION A3() {}
  KOKKOS_INLINE_FUNCTION A3(int lo1_, int hi1, int lo2_, int hi2, int lo3_, int hi3, T init = uninit_value<T>())
      : v(std::size_t(fext(lo1_, hi1)) * fext(lo2_, hi2) * fext(lo3_, hi3), init), lo1(lo1_), n1(fext(lo1_, hi1)),
        lo2(lo2_), n2(fext(lo2_, hi2)), lo3(lo3_), n3z(fext(lo3_, hi3)) { alloc_flag = true; }
  KOKKOS_INLINE_FUNCTION T& operator()(int i, int j, int k) { return v[(i - lo1) + std::size_t(j - lo2) * n1 + std::size_t(k - lo3) * n1 * n2]; }
  KOKKOS_INLINE_FUNCTION int n3() const { return n1 * n2 > 0 ? int(v.size()) / (n1 * n2) : n3z; }
  KOKKOS_INLINE_FUNCTION operator V3<T>() { return {v.data(), lo1, n1, lo2, n2, lo3, n3()}; }
  KOKKOS_INLINE_FUNCTION V3<T> view() { return {v.data(), lo1, n1, lo2, n2, lo3, n3()}; }
  KOKKOS_INLINE_FUNCTION int lb(int d = 1) const { return d == 1 ? lo1 : (d == 2 ? lo2 : lo3); }
  KOKKOS_INLINE_FUNCTION int ub(int d = 1) const { return d == 1 ? lo1 + n1 - 1 : (d == 2 ? lo2 + n2 - 1 : lo3 + n3() - 1); }
  KOKKOS_INLINE_FUNCTION int size(int d = 0) const { return d == 0 ? int(v.size()) : (d == 1 ? n1 : (d == 2 ? n2 : n3())); }
  KOKKOS_INLINE_FUNCTION bool allocated() const { return !v.empty() || alloc_flag; }
};

template <class T> KOKKOS_INLINE_FUNCTION T* ptr(V1<T> a) { return a.p; }
template <class T> KOKKOS_INLINE_FUNCTION T* ptr(V2<T> a) { return a.p; }
template <class T> KOKKOS_INLINE_FUNCTION T* ptr(V3<T> a) { return a.p; }
template <class T> KOKKOS_INLINE_FUNCTION T* ptr(A1<T>& a) { return a.v.data(); }
template <class T> KOKKOS_INLINE_FUNCTION T* ptr(A2<T>& a) { return a.v.data(); }
template <class T> KOKKOS_INLINE_FUNCTION T* ptr(A3<T>& a) { return a.v.data(); }

// UKCA's plume scavenging works on tracers: not on the device (the host runs conv_gr itself when tracers are convected)
template <class... Args>
KOKKOS_INLINE_FUNCTION void ukca_plume_scav(Args&&...) { LFRIC_CDEV_FAIL(); }
'''

# patches: (file, pattern, replacement) applied to the host text before the generic transformation; each must match once
PATCHES = [
    # the module variable is __constant__ on the device: the host sets it (conv_gr.cpp) before the launch
    (KERNEL + "/conv_gr.cpp", re.compile(r"  l_wtrac_conv = false;\n"), ""),
    # conv_gr_code: the UKCA tracers are not on the device (the host checks glomap_mode)
    (KERNEL + "/conv_gr.cpp",
     re.compile(r"  // tot_tracer\(ncells, 1, ntra_lev, ntra_fld\).*?\n  \[\[maybe_unused\]\] int ukca_errcode = uninit_value<int>\(\);\n", re.S),
     "  Buf<double> tot_tracer;\n  auto TT = [&](int i, int k, int n) -> double& {\n"
     "    return tot_tracer[std::size_t(i - 1) + std::size_t(ncells) * (std::size_t(k - 1) + std::size_t(ntra_lev) * (n - 1))];\n  };\n"
     "  [[maybe_unused]] int ukca_errcode = uninit_value<int>();\n"),
    (KERNEL + "/conv_gr.cpp",
     re.compile(r"  if \(\(outer == outer_iterations\)\) \{\n    if \(\(glomap_mode == glomap_mode_dust_and_clim\)\) \{.*?\n  \} else \{\n    l_tracer = false;\n  \}\n", re.S),
     "  if ((outer == outer_iterations) && (glomap_mode == glomap_mode_dust_and_clim || glomap_mode == glomap_mode_ukca)) LFRIC_CDEV_FAIL();\n"
     "  ukca_errcode = 1;\n  l_tracer = false;\n"),
    (KERNEL + "/conv_gr.cpp",
     re.compile(r"  if \(\(\(outer == outer_iterations\) && l_tracer\)\) \{\n    ntra_fld = int\(tracers.size\(\)\);.*?\n  \} else \{\n    ntra_fld = 1;\n    ntra_lev = 1;\n  \}\n", re.S),
     "  ntra_fld = 1;\n  ntra_lev = 1;\n"),
    (KERNEL + "/conv_gr.cpp",
     re.compile(r"  tot_tracer\.assign\(std::size_t\(ncells\) \* ntra_lev \* ntra_fld, 0\.0\);\n"),
     "  tot_tracer.assign(std::size_t(ncells) * ntra_lev * ntra_fld, 0.0);\n"),
    (KERNEL + "/conv_gr.cpp",
     re.compile(r"  if \(\(\(outer == outer_iterations\) && l_tracer\)\) \{\n    // tot_tracer\(i,1,:,n\) = real.*?\n    \}\n  \}\n", re.S),
     ""),
    (KERNEL + "/conv_gr.cpp",
     re.compile(r"  if \(\(\(outer == outer_iterations\) && l_tracer\)\) \{\n    // <tracer n>.*?\n    \}\n  \}\n(?=\})", re.S),
     ""),
]


def apply_patches(path, text):
    for (p, pat, new) in PATCHES:
        if p != path:
            continue
        ms = list(pat.finditer(text))
        assert len(ms) == 1, (p, pat.pattern[:70], len(ms))
        text = pat.sub(lambda m: new, text, count=1)
    return text


def segments_inline(text):
    """The Kokkos::parallel_for over the segments becomes a loop (one segment of one column)."""
    m = re.search(r"    Kokkos::parallel_for\(\"conv_gr_segments\",\n.*?\[&\]\(const int i\) \{\n", text, re.S)
    assert m, "segment loop"
    start = m.start()
    # the call's closing paren
    po = text.index("(", start)
    pe = scan(text, po, "(", ")")
    assert text[pe:pe + 1] == ";"
    # the lambda body: from the '{' ending the match to its matching '}' just before the ')'
    bo = m.end() - 2
    be = scan(text, bo, "{", "}")
    body = text[bo + 1:be - 1]
    return text[:start] + "    for (int i = 1; i <= num_seg; ++i) {\n" + body + "    }\n" + text[pe + 1:]


def generic(t, rel=""):
    t = replace_throws(t)
    t = re.sub(r"\bstd::vector<", "Buf<", t)
    t = re.sub(r'\bstd::string\(("[^"\\]*")\)', r"Str{\1}", t)
    t = re.sub(r"\bstd::string (?=\w+\s*[,)])", "Str ", t)
    t = re.sub(r"^\s*const std::string routinename = [^;]*;\n", "", t, flags=re.M)
    t = re.sub(r"^\s*std::string cmessage;\n", "", t, flags=re.M)
    for fn in ("exp", "log", "log10", "sin", "cos", "acos", "asin", "pow"):
        t = re.sub(r"std::%s\(" % fn, "lfric::dlibm::%s(" % fn, t)
    return t


# ---- checks: what the device code may name. A mistake here is not a compile error (see LFRIC_CDEV_STRICT in the prelude).

# host + device functions and the other callables the generated bodies may use besides the functions of the header itself
HELPERS = set("""fipow frpow fmax2 fmin2 fsign fint fmod_int uninit_value ptr ukca_plume_scav LFRIC_CDEV_FAIL
qsat_wat_mix_point qsat_wat_point Str A1 A2 A3 V1 V2 V3 Buf int double static_cast sizeof if for while switch return
lfric::dlibm::exp lfric::dlibm::log lfric::dlibm::log10 lfric::dlibm::pow lfric::dlibm::sin lfric::dlibm::cos
lfric::dlibm::acos lfric::dlibm::asin std::abs std::sqrt std::ceil std::max std::min std::size_t
std::numeric_limits<double>::epsilon std::numeric_limits<double>::min""".split())
# std names allowed: types, constexpr functions, and the functions CUDA's own headers give device overloads that round as
# the host's (abs, sqrt, ceil)
STD_NAMES = {"abs", "sqrt", "ceil", "max", "min", "size_t", "numeric_limits"}
METHODS = {"assign", "data", "size", "lb", "ub", "view", "allocated", "empty"}


def strip_comments(t):
    t = re.sub(r"/\*.*?\*/", "", t, flags=re.S)
    return re.sub(r"//[^\n]*", "", t)


def func_name(sig):
    return re.search(r"(\w+)\s*\(", sig).group(1)


def check_bodies(parts, runtime):
    """Errors in the device functions: calls of functions that are not known to be callable on the device, std:: names,
    static storage, and assignments to a run-time module variable (constant memory on the device; on the host a write by
    one column seen by the others)."""
    errors = []
    defined = {func_name(s) for (_, s, _) in parts if s}
    for rel, sig, body in parts:
        if not sig:
            continue
        fn = func_name(sig)
        b = strip_comments(sig + "\n" + body)
        where = "%s (%s)" % (fn, rel)
        for nm in sorted(set(re.findall(r"\bstd::(\w+)", b)) - STD_NAMES):
            errors.append("%s: std::%s is not for device code" % (where, nm))
        for kw in ("static", "thread_local", "throw", "new", "delete", "try", "goto"):
            if re.search(r"(?<![\w])%s(?![\w])" % kw, b):
                errors.append("%s: `%s` in device code" % (where, kw))
        if re.search(r"\b(printf|fprintf|malloc|free|memcpy|Kokkos)\b", b):
            errors.append("%s: host-only facility in device code" % where)
        # names this function declares and then uses with ( ): arrays, views, lambdas, function-style initialisers
        local = set(re.findall(r"\b(?:A[123]|V[123]|Buf)<[^<>]*>\s*&?\s*(\w+)", b))
        local |= set(re.findall(r"\bauto\s*&?\s*(\w+)\s*=\s*\[", b))
        for m in re.finditer(r"((?:\w+(?:<\w+>)?::)*)(\w+)\s*(?:<[\w:]+>)?\s*\(", b):
            q, nm = m.groups()
            if b[m.start() - 1] == ".":
                if nm not in METHODS:
                    errors.append("%s: unknown method .%s()" % (where, nm))
                continue
            if q + nm in HELPERS or (not q and (nm in local or nm in defined)):
                continue
            errors.append("%s: call of %s%s, not known to run on the device" % (where, q, nm))
        # module variables written
        used = {}
        for m in re.finditer(r"using (\w+)::(\w+);", b):
            used[m.group(2)] = m.group(1)
        for m in re.finditer(r"using namespace (\w+);", b):
            for (mod, v) in runtime:
                if mod == m.group(1):
                    used.setdefault(v, mod)
        for v, mod in used.items():
            if (mod, v) in runtime and re.search(r"(?<![\w.:&])%s\s*(\[[^\]]*\]\s*)?([-+*/%%|&]?=(?!=)|\+\+|--)" % v, b):
                errors.append("%s: writes the module variable %s::%s" % (where, mod, v))
        for (mod, v) in runtime:
            if re.search(r"\b%s::%s\s*(\[[^\]]*\]\s*)?([-+*/%%|&]?=(?!=)|\+\+|--)" % (mod, v), b):
                errors.append("%s: writes the module variable %s::%s" % (where, mod, v))
    return sorted(set(errors))


def check_host_writes(text, runtime):
    """The upload copies the host's values just before the launch, so the kernel file may set a replicated variable only in
    init_conv_gr (called first) or in run() ahead of run_device()."""
    errors = []
    t = strip_comments(text)
    m = re.search(r"^void init_conv_gr\(", t, re.M)
    a = t.index("{", m.start())
    b = scan(t, a, "{", "}")
    runs = re.search(r"^void run\(", t, re.M).start()
    dev = t.index("conv_dev::run_device(", runs)
    rest = [t[:m.start()], t[b:runs], t[dev:]]
    for (mod, v) in runtime:
        for r in rest:
            if re.search(r"\b%s::%s\s*[-+*/|&]?=(?!=)" % (mod, v), r):
                errors.append("conv_gr.cpp writes %s::%s outside init_conv_gr and after the upload" % (mod, v))
    return errors


def main():
    stages = bool(os.environ.get("CDEV_STAGES"))
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    apps = os.path.abspath(args[0] if args else os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
    parts = []  # (rel, sig, body)
    conv_gr_sig = None
    conv_gr_text = None
    for rel in FILES:
        text = open(os.path.join(apps, rel)).read()
        if rel.endswith("qsat_mod.cpp"):
            # only the real64 routines
            a = text.index("namespace {\nconstexpr double zerodegc")
            b = text.index("namespace {\n// qsat_mix_real32_1D")
            text = text[a:b]
        elif rel.endswith("conv_gr.cpp"):
            conv_gr_text = text
            m = re.search(r"^void conv_gr_code\(", text, re.M)
            pend = scan(text, text.index("(", m.start()), "(", ")")
            bstart = text.index("{", pend)
            bend = scan(text, bstart, "{", "}")
            text = apply_patches(rel, text[m.start():bend])
            text = segments_inline(text)
        text = strip_namespaces(text)
        text = generic(text, rel)
        for kind, item in split_toplevel(text):
            if kind == "func":
                sig, body = item
                sig = sig.strip()
                sig = re.sub(r"^(inline|static)\s+", "", sig)
                parts.append((rel, sig, body))
                if rel.endswith("conv_gr.cpp"):
                    conv_gr_sig = sig
            else:
                other = item.strip()
                if other.startswith(("namespace {", "}")) or not other:
                    continue
                if other.startswith(("using namespace", "constexpr", "inline constexpr", "using ", "const ")):
                    parts.append((rel, None, other))
                else:
                    raise SystemExit("unhandled top-level item in %s: %r" % (rel, other[:100]))

    # modules referenced
    body_all = "\n".join((s or "") + "\n" + b for (_, s, b) in parts)
    mods = {}
    for mm in re.finditer(r"\b(\w+_mod)::(\w+)", body_all):
        mods.setdefault(mm.group(1), set()).add(mm.group(2))
    for mm in re.finditer(r"using namespace (\w+_mod)\b", body_all):
        mods.setdefault(mm.group(1), set()).add("*")
    for mm in re.finditer(r"using (\w+_mod)::(\w+)", body_all):
        mods.setdefault(mm.group(1), set()).add(mm.group(2))
    mods.setdefault("umprintmgr", set()).update(re.findall(r"umprintmgr::(\w+)", body_all))

    replica = []
    uploads = []
    includes = []
    for mod in sorted(mods):
        path = find_module(mod, apps)
        if path is None:
            raise SystemExit("module header not found: " + mod)
        rel_inc = os.path.relpath(path, apps)
        if rel_inc.startswith(".."):
            rel_inc = os.path.relpath(path, os.path.join(apps, "..", "lfric_core"))
        includes.append('#include "%s"' % rel_inc.replace("../", ""))
        allv = parse_vars(path)
        want = allv if "*" in mods[mod] else {k: allv[k] for k in mods[mod] if k in allv}
        missing = sorted(k for k in mods[mod] if k != "*" and k not in allv)
        if missing:
            raise SystemExit("not a variable or constant of %s that parse_vars finds (%s), so it would have no replica: %s"
                             % (mod, path, ", ".join(missing)))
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

    errors = check_bodies(parts, set(uploads)) + check_host_writes(conv_gr_text, set(uploads))
    if errors:
        raise SystemExit("gen_conv_device.py: the device code would be wrong:\n  " + "\n  ".join(errors))

    # the conv_gr runner, from conv_gr.cpp's signature and call
    sig = conv_gr_sig
    po = sig.index("(")
    params = split_params(sig[po + 1:sig.rindex(")")])
    call = conv_gr_text[conv_gr_text.index("  conv_gr_code(\n") + len("  conv_gr_code(\n"):]
    call = call[:call.index(");\n}")]
    exprs = [e.strip() for e in call.split(",\n")]
    assert len(exprs) == len(params), (len(exprs), len(params))
    unsupported = sorted(set(re.findall(r"if \(\(!\((\w+_p) == nullptr\)\)\) \{\n\s+throw std::runtime_error", conv_gr_text)))
    runner = make_runner(params, exprs, unsupported)
    if not stages:  # the watchdog and the stage read-back are only in the debug header
        runner = re.sub(r"#ifdef LFRIC_CDEV_STAGES\n.*?\n#endif\n", "", runner, flags=re.S)

    prelude = PRELUDE.replace("@@INCLUDES@@", "\n".join(sorted(set(includes))) + "\n")
    if stages:
        prelude = prelude.replace("@@STAGES@@", "#define LFRIC_CDEV_STAGES 1\n")
    else:
        prelude = re.sub(r"@@STAGES@@#ifdef LFRIC_CDEV_STAGES\n.*?\n#endif\n\n", "", prelude, flags=re.S)
    out = [prelude]
    out.append("// ---- replica of the module variables the device code reads\n")
    out.append("\n".join(replica))
    out.append("\n// The run-time module variables, copied to the device (call before a launch, on the host, after the last cudaDeviceSetLimit).\n"
               "// static: one copy per translation unit, as the replicas (nvcc makes __constant__ variables internal; an inline function\n"
               "// would be merged by the linker and fill only one unit's replicas).\n"
               "static void upload(cudaStream_t stream) {\n"
               "  const auto check = [](const cudaError_t err, const char* name) {\n"
               "    if (err != cudaSuccess)\n"
               "      throw std::runtime_error(std::string(\"conv_gr device: cannot upload \") + name + \": \" + cudaGetErrorString(err));\n"
               "  };")
    for mod, nm in uploads:
        out.append("  check(cudaMemcpyToSymbolAsync(cdev::%s::%s, &lfric::physics::%s::%s, sizeof(lfric::physics::%s::%s), 0, "
                   "cudaMemcpyHostToDevice, stream), \"%s::%s\");" % (mod, nm, mod, nm, mod, nm, mod, nm))
    out.append("}\n")
    if stages:
        out.append("// Debug: reads every replica back and reports the ones that differ from the host's.\n"
                   "static void verify_upload() {\n  cudaDeviceSynchronize();")
        for mod, nm in uploads:
            out.append("  { std::remove_cv_t<std::remove_reference_t<decltype(lfric::physics::%s::%s)>> d{}; cudaMemcpyFromSymbol(&d, cdev::%s::%s, sizeof(d)); "
                       "if (std::memcmp(&d, &lfric::physics::%s::%s, sizeof(d)) != 0) std::fprintf(stderr, \"upload mismatch: %s::%s\\n\"); }" % (mod, nm, mod, nm, mod, nm, mod, nm))
        out.append("}\n")
    out.append(FARRAY)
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
            if not stages:
                out.append("KOKKOS_INLINE_FUNCTION " + sig + " " + body + "\n")
            else:
                fname = func_name(sig)
                ls = body.split("\n")
                for ix in range(1, len(ls)):
                    if re.match(r"^ {2,6}(for \(|\{ const int|if \(|[a-z_0-9]+ = )", ls[ix]) and re.search(r"[;{}]\s*$|^\s*//", ls[ix - 1]):
                        ls[ix] = re.match(r"^ *", ls[ix]).group(0) + "LFRIC_CDEV_STAGE(__LINE__);" + ls[ix]
                body = "\n".join(ls)
                out.append("KOKKOS_INLINE_FUNCTION " + sig + " {\n  LFRIC_CDEV_TRACE(\"" + fname + "\");" + body[1:] + "\n")
        else:
            out.append(body)
    out.append("\n}  // namespace lfric::physics::cdev\n")
    out.append(runner)
    out.append("\n#endif  // KOKKOS_ENABLE_CUDA\n")
    text = "\n".join(out)
    text = re.sub(r"\n{3,}", "\n\n", text)
    dest = os.path.join(apps, OUT)
    if "--check" in sys.argv:
        if not os.path.exists(dest) or open(dest).read() != text:
            print("conv_device_gen.hpp is out of date: run tools/gen_conv_device.py")
            sys.exit(1)
        print("conv_device_gen.hpp is up to date")
        return
    open(dest, "w").write(text)
    print("wrote", dest, len(text.splitlines()), "lines")


def split_params(s):
    out = []
    depth = 0
    cur = ""
    for ch in s:
        if ch in "(<[":
            depth += 1
        elif ch in ")>]":
            depth -= 1
        if ch == "," and depth == 0:
            out.append(cur.strip())
            cur = ""
        else:
            cur += ch
    out.append(cur.strip())
    return out


MAPS = {"map_w3_p": "ndf_w3", "map_wth_p": "ndf_wth", "map_2d_p": "ndf_2d", "map_tile_p": "ndf_tile"}


def make_runner(params, exprs, unsupported):
    """The device functor and the function that launches it (see conv_gr.cpp's run())."""
    members = []
    unsup_names = []
    callargs = []
    setup = []
    outs = []
    ptrs = 0
    for prm, ex in zip(params, exprs):
        m = re.match(r"(int|double|lg)\s*(\*?)\s*(\w+)$", prm)
        assert m, prm
        ty, star, nm = m.groups()
        members.append("  %s%s %s;" % (ty, "*" if star else "", nm))
        if nm == "ncells":
            callargs.append("1")
            setup.append("  f.ncells = 1;")
            continue
        if nm in MAPS:
            callargs.append("%s + std::size_t(c) * %s" % (nm, MAPS[nm]))
        else:
            callargs.append(nm)
        if not star:
            mm = re.match(r'r\.(i4s|r8s)\("(\w+)"\)$', ex)
            assert mm, (nm, ex)
            setup.append('  f.%s = r.%s("%s");' % (nm, mm.group(1), mm.group(2)))
            continue
        c = "double" if ty == "double" else "int32_t"
        assert ty in ("double", "int"), prm
        mm = re.match(r'r\.(r8|i4)\("(\w+)"\)$', ex)
        opt = re.match(r'r\.get\("(\w+)"\)\.count\(\) == 1 \? nullptr : r\.(r8|i4)\("(\w+)"\)$', ex)
        if mm:
            name, optional = mm.group(2), False
        elif opt:
            name, optional = opt.group(1), True
            if nm in unsupported:
                unsup_names.append(name)
        else:
            raise SystemExit("unrecognised argument expression: " + ex)
        v = "m%d" % ptrs
        ptrs += 1
        if optional:
            setup.append('  const bool has_%s = r.get("%s").count() != 1;' % (v, name))
            setup.append('  devphys::Mirror %s;' % v)
            setup.append('  if (has_%s) %s = devphys::mirror(r, "%s", slot++);' % (v, v, name))
            setup.append("  f.%s = has_%s ? %s.ptr<%s>() : nullptr;" % (nm, v, v, "double" if ty == "double" else "int32_t"))
            outs.append("  if (has_%s) %s.out();" % (v, v))
        else:
            setup.append('  const auto %s = devphys::mirror(r, "%s", slot++);' % (v, name))
            setup.append("  f.%s = %s.ptr<%s>();" % (nm, v, "double" if ty == "double" else "int32_t"))
            outs.append("  %s.out();" % v)
    s = []
    s.append("""
// ---- the device runner of conv_gr (generated from conv_gr_code's signature and conv_gr.cpp's call)

namespace lfric::physics::conv_dev {

// True when the record has none of the optional output arrays the host code does not support either (it throws).
inline bool supported_arrays([[maybe_unused]] kcap::Record& r) {%s
  return true;
}

// One thread per column (ncells = 1, the maps offset to the column). In a named namespace: nvcc kernels take no types
// from an unnamed one.
struct Device {""" % "".join('\n  if (r.get("%s").count() != 1) return false;' % n for n in unsup_names))
    s.extend(members)
    s.append("""  int first;  // the first column of the launch
  KOKKOS_INLINE_FUNCTION void operator()(const int c0) const {
    const int c = c0 + first;
    cdev::conv_gr_code(%s);
  }
};

// Mirrors the record's arrays, launches the columns and copies the outputs back. `slice` is the arena of one column in
// bytes; the columns run in batches that fit `max_arena_bytes`.
inline void run_device(kcap::Record& r, const std::size_t slice, const std::size_t max_arena_bytes) {
  Device f;
  f.first = 0;
  int slot = 0;
%s
  const int ncol = r.i4s("ncell_2d_no_halos");
  const bool report = std::getenv("LFRIC_CONV_ARENA_REPORT") != nullptr;
  if (report) std::fprintf(stderr, "conv_gr device: %%d columns, arena %%zu bytes each, mirrored\\n", ncol, slice);
  const int batch = int(std::max<std::size_t>(1, std::min<std::size_t>(std::size_t(ncol), max_arena_bytes / slice)));
  void* arena = devphys::scratch(slot, std::size_t(batch) * slice);
  // The driver raises the per-thread stack to what the kernel needs by itself (about 13 kB; the call graph has no recursion).
  // A fixed limit reserves it for every thread the device can hold, so it is only set on request, before the upload.
  if (const char* e = std::getenv("LFRIC_CONV_STACK_BYTES")) {
    static const cudaError_t set = cudaDeviceSetLimit(cudaLimitStackSize, std::strtoull(e, nullptr, 10));
    if (set != cudaSuccess) throw std::runtime_error("conv_gr device: LFRIC_CONV_STACK_BYTES refused");
  }
  cdev::upload(Kokkos::DefaultExecutionSpace().cuda_stream());
#ifdef LFRIC_CDEV_STAGES
  cdev::verify_upload();
#endif
#ifdef LFRIC_CDEV_STAGES
  volatile int* hstage = nullptr;
  {
    void* hp = nullptr;
    cudaHostAlloc(&hp, 4096 * sizeof(int), cudaHostAllocMapped);
    hstage = static_cast<volatile int*>(hp);
    for (int i = 0; i < 4096; ++i) hstage[i] = 0;
    void* dp = nullptr;
    cudaHostGetDevicePointer(&dp, hp, 0);
    cudaMemcpyToSymbol(cdev_stage_p, &dp, sizeof(dp));
  }
#endif
  if (report) std::fprintf(stderr, "conv_gr device: launching %%d columns per batch\\n", batch);
  for (int first = 0; first < ncol; first += batch) {
    f.first = first;
    devarena::column_launch(f, std::min(batch, ncol - first), arena, slice);
#ifdef LFRIC_CDEV_STAGES
    {
      cudaStream_t st = Kokkos::DefaultExecutionSpace().cuda_stream();
      for (int w = 0; cudaStreamQuery(st) == cudaErrorNotReady; ++w) {
        usleep(100000);
        if (w > 300) {
          std::fprintf(stderr, "conv_gr device: still running after 30 s; stages:");
          for (int i = 0; i < std::min(batch, 64); ++i) std::fprintf(stderr, " %%d", int(hstage[i]));
          std::fprintf(stderr, "\\n");
          std::_Exit(3);
        }
      }
    }
#endif
    devphys::wait();
    if (std::getenv("LFRIC_CONV_ARENA_REPORT")) {  // the arena's peak use of the columns of this batch (SliceHead::peak)
      std::size_t peak = 0;
      for (int i = 0; i < std::min(batch, ncol - first); ++i)
        peak = std::max(peak, reinterpret_cast<const std::size_t*>(static_cast<const char*>(arena) + std::size_t(i) * slice)[2]);
      std::fprintf(stderr, "conv_gr device: arena peak %%zu of %%zu bytes per column\\n", peak, slice);
    }
  }
%s
}

}  // namespace lfric::physics::conv_dev
""" % (", ".join(callargs), "\n".join(setup), "\n".join(outs)))
    return "\n".join(s)


if __name__ == "__main__":
    main()
