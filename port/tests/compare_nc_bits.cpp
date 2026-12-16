// Compares the data of two NetCDF files bit for bit: the same variables, types and shapes, and every value's bytes equal
// (so NaNs compare by their bit patterns, which the text of ncdump cannot do). The attributes are compared separately by
// compare_nc.sh (its header mode).
//
//   compare_nc_bits REFERENCE.nc PORT.nc [--skip VAR] [--port-nan VAR:DIM=INDEX ...]
//
// --skip VAR            leaves a variable out (the UGRID topology variable Mesh2d, which XIOS never writes a value of)
// --port-nan VAR:DIM=I  the slice of VAR at index I along dimension DIM is not compared with the reference's (the reference
//                       holds something unrepeatable there: UPSTREAM_ISSUES N35), but every value of it in the port's file
//                       must be a NaN
#include <netcdf.h>

#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <set>
#include <string>
#include <vector>

namespace {

struct Var {
  std::string name;
  nc_type type = 0;
  std::vector<int> dimids;
  std::vector<std::size_t> shape;
  std::size_t count = 1, elem = 0;
};

int check(int rc, const char* what) {
  if (rc != NC_NOERR) {
    std::fprintf(stderr, "NetCDF error in %s: %s\n", what, nc_strerror(rc));
    std::exit(2);
  }
  return rc;
}

std::vector<Var> variables(int nc) {
  int nvars = 0;
  check(nc_inq_nvars(nc, &nvars), "nc_inq_nvars");
  std::vector<Var> out;
  for (int v = 0; v < nvars; ++v) {
    Var x;
    char name[NC_MAX_NAME + 1];
    int ndims = 0;
    int dimids[NC_MAX_VAR_DIMS];
    check(nc_inq_var(nc, v, name, &x.type, &ndims, dimids, nullptr), "nc_inq_var");
    x.name = name;
    for (int d = 0; d < ndims; ++d) {
      std::size_t len = 0;
      check(nc_inq_dimlen(nc, dimids[d], &len), "nc_inq_dimlen");
      x.dimids.push_back(dimids[d]);
      x.shape.push_back(len);
      x.count *= len;
    }
    check(nc_inq_type(nc, x.type, nullptr, &x.elem), "nc_inq_type");
    out.push_back(std::move(x));
  }
  return out;
}

bool is_nan(const unsigned char* p, std::size_t elem) {
  if (elem == 4) {
    float f;
    std::memcpy(&f, p, 4);
    return f != f;
  }
  if (elem == 8) {
    double d;
    std::memcpy(&d, p, 8);
    return d != d;
  }
  return false;
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 3) {
    std::fprintf(stderr, "usage: compare_nc_bits REFERENCE.nc PORT.nc [--skip VAR] [--port-nan VAR:DIM=INDEX]\n");
    return 2;
  }
  std::set<std::string> skip;
  struct Slice {
    std::string var, dim;
    std::size_t index;
  };
  std::vector<Slice> slices;
  for (int a = 3; a + 1 < argc + 1; ++a) {
    const std::string opt = argv[a];
    if (a + 1 >= argc) {
      std::fprintf(stderr, "option %s needs a value\n", opt.c_str());
      return 2;
    }
    const std::string val = argv[++a];
    if (opt == "--skip") {
      skip.insert(val);
    } else if (opt == "--port-nan") {
      const auto colon = val.find(':'), eq = val.find('=');
      if (colon == std::string::npos || eq == std::string::npos || eq < colon) {
        std::fprintf(stderr, "bad --port-nan %s (VAR:DIM=INDEX)\n", val.c_str());
        return 2;
      }
      slices.push_back({val.substr(0, colon), val.substr(colon + 1, eq - colon - 1), std::stoul(val.substr(eq + 1))});
    } else {
      std::fprintf(stderr, "unknown option %s\n", opt.c_str());
      return 2;
    }
  }
  int ref = 0, port = 0;
  check(nc_open(argv[1], NC_NOWRITE, &ref), argv[1]);
  check(nc_open(argv[2], NC_NOWRITE, &port), argv[2]);
  const std::vector<Var> vr = variables(ref), vp = variables(port);
  int bad = 0;
  if (vr.size() != vp.size()) {
    std::printf("NetCDF bits: DIFFERENT, %zu variables in the reference, %zu in the port\n", vr.size(), vp.size());
    return 1;
  }
  std::size_t compared = 0, ignored = 0;
  for (std::size_t v = 0; v < vr.size(); ++v) {
    const Var& r = vr[v];
    const Var& p = vp[v];
    if (r.name != p.name || r.type != p.type || r.shape != p.shape) {
      std::printf("NetCDF bits: variable %zu differs in name, type or shape (%s, %s)\n", v, r.name.c_str(), p.name.c_str());
      ++bad;
      continue;
    }
    if (skip.count(r.name) || r.count == 0) continue;
    std::vector<unsigned char> br(r.count * r.elem), bp(p.count * p.elem);
    check(nc_get_var(ref, int(v), br.data()), "nc_get_var (reference)");
    check(nc_get_var(port, int(v), bp.data()), "nc_get_var (port)");
    // the elements to leave out of the comparison
    std::vector<char> left_out(r.count, 0);
    bool any_slice = false;
    for (const Slice& s : slices) {
      if (s.var != r.name) continue;
      int dimpos = -1;
      for (std::size_t d = 0; d < r.dimids.size(); ++d) {
        char dn[NC_MAX_NAME + 1];
        check(nc_inq_dimname(ref, r.dimids[d], dn), "nc_inq_dimname");
        if (s.dim == dn) dimpos = int(d);
      }
      if (dimpos < 0 || s.index >= r.shape[std::size_t(dimpos)]) {
        std::printf("NetCDF bits: no dimension %s (index %zu) in %s\n", s.dim.c_str(), s.index, s.var.c_str());
        return 2;
      }
      std::size_t inner = 1;
      for (std::size_t d = std::size_t(dimpos) + 1; d < r.shape.size(); ++d) inner *= r.shape[d];
      const std::size_t len = r.shape[std::size_t(dimpos)];
      for (std::size_t i = 0; i < r.count; ++i)
        if ((i / inner) % len == s.index) left_out[i] = 1;
      any_slice = true;
    }
    std::size_t differ = 0, first = 0, not_nan = 0;
    for (std::size_t i = 0; i < r.count; ++i) {
      const unsigned char* a = &br[i * r.elem];
      const unsigned char* b = &bp[i * r.elem];
      if (left_out[i]) {
        ++ignored;
        if (!is_nan(b, r.elem)) ++not_nan;
      } else if (std::memcmp(a, b, r.elem) != 0) {
        if (differ++ == 0) first = i;
      }
    }
    if (differ) {
      std::printf("NetCDF bits: %s differs in %zu of %zu values (the first at flat index %zu)\n", r.name.c_str(), differ, r.count, first);
      ++bad;
    }
    if (not_nan) {
      std::printf("NetCDF bits: %s holds %zu values that are not NaN in the left-out slice of the port's file\n", r.name.c_str(), not_nan);
      ++bad;
    }
    if (any_slice) std::printf("NetCDF bits: %s: %zu left-out values, all NaN in the port's file\n", r.name.c_str(), ignored);
    ++compared;
  }
  nc_close(ref);
  nc_close(port);
  if (bad) {
    std::printf("NetCDF bits: DIFFERENT\n");
    return 1;
  }
  std::printf("NetCDF bits: IDENTICAL (%zu variables, %zu values left out)\n", compared, ignored);
  return 0;
}
