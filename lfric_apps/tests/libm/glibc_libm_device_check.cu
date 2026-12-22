// Checks the device build of lfric::glibc_libm against the installed (host) libm, bit for bit.
//   nvcc -O2 --fmad=false -std=c++20 -arch=sm_86 -I lfric_core/support glibc_libm_device_check.cu -o dcheck
//   gpu_run.py -- ./dcheck <exp|log|pow|sin|cos|acos|asin|tan|atan|atan2|log10|tanh|expm1|erf|all> <millions of random samples> [sweep]
// Run through gpu_run.py (it is a GPU job).
#include <cuda_runtime.h>
#include "glibc_libm_check_common.hpp"

__global__ void kern(int fn, const double* a, const double* b, double* out, long n) {
  const long i = blockIdx.x * static_cast<long>(blockDim.x) + threadIdx.x;
  if (i >= n) return;
  double r;
  switch (fn) {
    case 0: r = g::exp(a[i]); break;
    case 1: r = g::log(a[i]); break;
    case 2: r = g::pow(a[i], b[i]); break;
    case 3: r = g::sin(a[i]); break;
    case 4: r = g::cos(a[i]); break;
    case 5: r = g::acos(a[i]); break;
    case 6: r = g::asin(a[i]); break;
    case 7: r = g::tan(a[i]); break;
    case 8: r = g::atan(a[i]); break;
    case 9: r = g::atan2(a[i], b[i]); break;
    case 10: r = g::log10(a[i]); break;
    case 11: r = g::tanh(a[i]); break;
    case 12: r = g::expm1(a[i]); break;
    default: r = g::erf(a[i]); break;
  }
  out[i] = r;
}

static const char* names[] = {"exp", "log", "pow", "sin", "cos", "acos", "asin", "tan", "atan", "atan2", "log10", "tanh", "expm1", "erf"};

struct Dev {
  double *a, *b, *o;
  long cap;
  Dev(long c) : cap(c) {
    cudaMallocManaged(&a, c * 8);
    cudaMallocManaged(&b, c * 8);
    cudaMallocManaged(&o, c * 8);
  }
  ~Dev() { cudaFree(a); cudaFree(b); cudaFree(o); }
};

static long run_batch(Dev& d, int fn, const std::string& f, long n, long* printed) {
  kern<<<(n + 255) / 256, 256>>>(fn, d.a, d.b, d.o, n);
  if (cudaDeviceSynchronize() != cudaSuccess) { std::printf("CUDA error %s\n", cudaGetErrorString(cudaGetLastError())); std::exit(2); }
  long bad = 0;
  for (long i = 0; i < n; ++i) {
    const double x = ref(f, d.a[i], d.b[i]);
    if (!same(x, d.o[i])) {
      ++bad;
      if ((*printed)++ < 5) std::printf("MISMATCH %s(%a, %a): libm %a device %a\n", f.c_str(), d.a[i], d.b[i], x, d.o[i]);
    }
  }
  return bad;
}

int main(int argc, char** argv) {
  const std::string which = argc > 1 ? argv[1] : "all";
  const long millions = argc > 2 ? std::atol(argv[2]) : 10;
  const bool sweep = argc > 3 && std::string(argv[3]) == "sweep";
  const long B = 1 << 22;
  Dev d(B);
  int rc = 0;
  for (int fn = 0; fn < 14; ++fn) {
    const std::string f = names[fn];
    if (which != "all" && which != f) continue;
    long bad = 0, printed = 0, tot = 0;
    // boundaries
    {
      long cnt = 0;
      for (double v : boundaries(f))
        for (long dd = -20000; dd <= 20000; ++dd) {
          const double bs[] = {0.3, 2.0, -3.0, 0.2857142857142857, 100.5};
          for (int k = 0; k < (f == "pow" || f == "atan2" ? 5 : 1); ++k) {
            d.a[cnt] = ulpstep(v, dd);
            d.b[cnt] = (f == "pow" || f == "atan2") ? bs[k] : 0.0;
            if (++cnt == B) { bad += run_batch(d, fn, f, cnt, &printed); tot += cnt; cnt = 0; }
          }
        }
      if (cnt) { bad += run_batch(d, fn, f, cnt, &printed); tot += cnt; }
    }
    // random
    Rng r{0xabcdef12345ull + fn};
    for (long done = 0; done < millions * 1000000; done += B) {
      for (long i = 0; i < B; ++i) gen(f, r, done + i, d.a[i], d.b[i]);
      bad += run_batch(d, fn, f, B, &printed);
      tot += B;
    }
    // sweep over all 2^32 top-bit patterns (not pow)
    if (sweep && f != "pow" && f != "atan2") {
      Rng r2{static_cast<std::uint64_t>(4242 + fn)};
      std::uint64_t hi = 0;
      while (hi < (1ull << 32)) {
        long n = 0;
        for (; n < B && hi < (1ull << 32); ++n, ++hi) { d.a[n] = fromb(hi << 32 | (r2.next() & 0xffffffffull)); d.b[n] = 0.3; }
        bad += run_batch(d, fn, f, n, &printed);
        tot += n;
      }
    }
    std::printf("%s: %ld inputs on the device, %ld mismatches\n", f.c_str(), tot, bad);
    if (bad) rc = 1;
  }
  return rc;
}
