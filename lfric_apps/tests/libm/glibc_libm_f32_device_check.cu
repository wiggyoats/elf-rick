// Checks the device build of lfric::glibc_libm's single-precision routines (expf, logf, powf, tanf, sinf, acosf) against the installed
// (host) libm, bit for bit: every one of the 2^32 inputs for expf, logf, tanf, sinf and acosf; for powf random pairs and every x for
// a set of exponents.
//   nvcc -O2 --fmad=false -std=c++20 -arch=sm_86 -I lfric_core/support glibc_libm_f32_device_check.cu -o dfcheck
//   gpu_run.py -- ./dfcheck <expf|logf|tanf|sinf|acosf|powf|all> [host threads] [powf random pairs in millions]
// Run through gpu_run.py (it is a GPU job).
#include <cuda_runtime.h>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <thread>
#include <vector>
#include "glibc_libm.hpp"
#include "glibc_libm_sincosf.hpp"

namespace g = lfric::glibc_libm;
static inline std::uint32_t bitsf(float x) { std::uint32_t u; std::memcpy(&u, &x, 4); return u; }
static inline float fromf(std::uint32_t u) { float x; std::memcpy(&x, &u, 4); return x; }
static bool samef(float a, float b) { return bitsf(a) == bitsf(b) || (std::isnan(a) && std::isnan(b)); }
struct Rng {
  std::uint64_t s;
  std::uint64_t next() { s += 0x9e3779b97f4a7c15ull; std::uint64_t z = s; z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ull; z = (z ^ (z >> 27)) * 0x94d049bb133111ebull; return z ^ (z >> 31); }
  double u01() { return (next() >> 11) * 0x1p-53; }
};

__global__ void kern(int fn, const float* a, const float* b, float* out, long n) {
  const long i = blockIdx.x * static_cast<long>(blockDim.x) + threadIdx.x;
  if (i >= n) return;
  float r;
  switch (fn) {
    case 0: r = g::expf(a[i]); break;
    case 1: r = g::logf(a[i]); break;
    case 2: r = g::tanf(a[i]); break;
    case 3: r = g::sinf(a[i]); break;
    case 4: r = g::acosf(a[i]); break;
    default: r = g::powf(a[i], b[i]); break;
  }
  out[i] = r;
}

static float ref(int fn, float a, float b) {
  switch (fn) {
    case 0: return std::exp(a);
    case 1: return std::log(a);
    case 2: return std::tan(a);
    case 3: return std::sin(a);
    case 4: return std::acos(a);
    default: return std::pow(a, b);
  }
}

static const long B = 1 << 24;
static int nthreads = 8;
static float *da, *db, *dout;

static long run_batch(int fn, const char* name, long n, std::atomic<long>& printed) {
  kern<<<(n + 255) / 256, 256>>>(fn, da, db, dout, n);
  if (cudaDeviceSynchronize() != cudaSuccess) { std::printf("CUDA error %s\n", cudaGetErrorString(cudaGetLastError())); std::exit(2); }
  std::atomic<long> bad{0};
  std::vector<std::thread> th;
  for (int t = 0; t < nthreads; ++t)
    th.emplace_back([&, t] {
      const long lo = n * t / nthreads, hi = n * (t + 1) / nthreads;
      for (long i = lo; i < hi; ++i) {
        const float x = ref(fn, da[i], db[i]);
        if (!samef(x, dout[i])) {
          ++bad;
          if (printed++ < 5) std::printf("MISMATCH %s(%a, %a): libm %a device %a\n", name, da[i], db[i], x, dout[i]);
        }
      }
    });
  for (auto& t : th) t.join();
  return bad;
}

int main(int argc, char** argv) {
  const std::string which = argc > 1 ? argv[1] : "all";
  nthreads = argc > 2 ? std::atoi(argv[2]) : 8;
  const long millions = argc > 3 ? std::atol(argv[3]) : 2000;
  cudaMallocManaged(&da, B * 4);
  cudaMallocManaged(&db, B * 4);
  cudaMallocManaged(&dout, B * 4);
  const char* names[] = {"expf", "logf", "tanf", "sinf", "acosf", "powf"};
  int rc = 0;
  for (int fn = 0; fn < 6; ++fn) {
    if (which != "all" && which != names[fn]) continue;
    long bad = 0, tot = 0;
    std::atomic<long> printed{0};
    if (fn < 5) {
      for (std::uint64_t u = 0; u < (1ull << 32);) {
        long n = 0;
        for (; n < B && u < (1ull << 32); ++n, ++u) { da[n] = fromf(static_cast<std::uint32_t>(u)); db[n] = 0; }
        bad += run_batch(fn, names[fn], n, printed);
        tot += n;
      }
    } else {
      Rng r{0xabcdef12345ull};
      auto genx = [&](int m) -> float {
        switch (m) {
          case 0: return static_cast<float>(r.u01() * 10);
          case 1: return static_cast<float>(std::exp((r.u01() - 0.5) * 80));
          case 2: return fromf(static_cast<std::uint32_t>(r.next()) & 0x7fffffffu);
          case 3: return static_cast<float>(-r.u01() * 10);
          case 4: return fromf(static_cast<std::uint32_t>(r.next()));
          case 5: return static_cast<float>(1 + (r.u01() - 0.5) * 0.02);
          case 6: return fromf(static_cast<std::uint32_t>(r.next() % 0x00800000u));
          default: return static_cast<float>(std::ldexp(r.u01() + 0.5, static_cast<int>(r.next() % 260) - 130));
        }
      };
      auto geny = [&](int m) -> float {
        switch (m) {
          case 0: return static_cast<float>((r.u01() - 0.5) * 2000);
          case 1: return static_cast<float>((r.u01() - 0.5) * 20);
          case 2: return static_cast<float>(static_cast<long>(r.next() % 81) - 40);
          case 3: return static_cast<float>((r.u01() - 0.5) * 3);
          case 4: return fromf(static_cast<std::uint32_t>(r.next()));
          case 5: return 0.2857142857142857f;
          case 6: return static_cast<float>(static_cast<long>(r.next() % 9) - 4) + 0.5f;
          default: return static_cast<float>(std::ldexp(r.u01() + 0.5, static_cast<int>(r.next() % 80) - 40));
        }
      };
      for (long done = 0; done < millions * 1000000; done += B) {
        for (long i = 0; i < B; ++i) { da[i] = genx(static_cast<int>((done + i) % 8)); db[i] = geny(static_cast<int>(((done + i) / 8) % 8)); }
        bad += run_batch(fn, names[fn], B, printed);
        tot += B;
      }
      const float ys[] = {0.5f, 2.0f, -1.0f, 0.2857142857142857f, 1.4f, -0.3f, 3.0f, 0.25f, 1.0f / 3, 7.0f, -2.5f, 100.0f, -100.5f, 0.0f, INFINITY, -INFINITY, NAN};
      for (float yv : ys)
        for (std::uint64_t u = 0; u < (1ull << 32);) {
          long n = 0;
          for (; n < B && u < (1ull << 32); ++n, ++u) { da[n] = fromf(static_cast<std::uint32_t>(u)); db[n] = yv; }
          bad += run_batch(fn, names[fn], n, printed);
          tot += n;
        }
    }
    std::printf("%s: %ld inputs on the device, %ld mismatches\n", names[fn], tot, bad);
    if (bad) rc = 1;
  }
  return rc;
}
