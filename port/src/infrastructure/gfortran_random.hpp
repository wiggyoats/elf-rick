// A generator that reproduces gfortran's RANDOM_NUMBER / RANDOM_SEED(put=...)
// sequence for REAL(8), single-threaded.
//
// LFRic initialises fields with the Fortran intrinsic, so matching the Fortran
// results needs the same stream. gfortran (GCC 7 onwards) uses xoshiro256**,
// XORs a user-supplied seed with fixed keys, and maps the top 53 bits of each
// 64-bit output to [0,1). See libgfortran/intrinsics/random.c.
#pragma once

#include <array>
#include <cstdint>

namespace lfric {

class GfortranRandom {
 public:
  // Equivalent to: allocate(seed(n)); seed = seed_value; call random_seed(put=seed)
  // where n is the size reported by gfortran (8 default integers).
  explicit GfortranRandom(std::int32_t seed_value) {
    const auto half = static_cast<std::uint32_t>(seed_value);
    const std::uint64_t word = (static_cast<std::uint64_t>(half) << 32) | half;
    static constexpr std::array<std::uint64_t, 4> xor_keys = {
        0xbd0c5b6e50c2df49ULL, 0xd46061cd46e1df38ULL, 0xbb4f4d4ed6103544ULL, 0x114a583d0756ad39ULL};
    for (int i = 0; i < 4; ++i) s_[i] = word ^ xor_keys[i];
  }

  // Equivalent to: call random_number(x) for real(real64) :: x
  double next() {
    const std::uint64_t v = next_u64() & (~std::uint64_t{0} << (64 - 53));
    return static_cast<double>(v) * 0x1.0p-64;
  }

 private:
  static std::uint64_t rotl(std::uint64_t x, int k) { return (x << k) | (x >> (64 - k)); }
  std::uint64_t next_u64() {
    const std::uint64_t result = rotl(s_[1] * 5, 7) * 9;
    const std::uint64_t t = s_[1] << 17;
    s_[2] ^= s_[0];
    s_[3] ^= s_[1];
    s_[1] ^= s_[2];
    s_[0] ^= s_[3];
    s_[2] ^= t;
    s_[3] = rotl(s_[3], 45);
    return result;
  }
  std::array<std::uint64_t, 4> s_{};
};

}  // namespace lfric
