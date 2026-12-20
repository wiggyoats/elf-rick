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
  explicit GfortranRandom(std::int32_t seed_value)
      : GfortranRandom(std::array<std::int32_t, 8>{seed_value, seed_value, seed_value, seed_value, seed_value,
                                                   seed_value, seed_value, seed_value}) {}

  // Equivalent to: call random_seed(put=seed) with seed(1:8). libgfortran copies
  // the values in reverse order into the 32 bytes of state, so seed(8-2i) is the
  // low half of 64-bit word i and seed(7-2i) the high half (little-endian), and
  // each word is XORed with gfortran's key.
  explicit GfortranRandom(const std::array<std::int32_t, 8>& seed) { put(seed); }

  void put(const std::array<std::int32_t, 8>& seed) {
    static constexpr std::array<std::uint64_t, 4> xor_keys = {
        0xbd0c5b6e50c2df49ULL, 0xd46061cd46e1df38ULL, 0xbb4f4d4ed6103544ULL, 0x114a583d0756ad39ULL};
    for (int i = 0; i < 4; ++i) {
      const std::uint64_t lo = static_cast<std::uint32_t>(seed[7 - 2 * i]);
      const std::uint64_t hi = static_cast<std::uint32_t>(seed[6 - 2 * i]);
      s_[i] = ((hi << 32) | lo) ^ xor_keys[i];
    }
  }

  // Equivalent to: call random_seed(get=seed): the inverse of put (the state words XORed with the keys, high and low halves in
  // reverse order), so that put(get()) leaves the generator where it is.
  std::array<std::int32_t, 8> get() const {
    static constexpr std::array<std::uint64_t, 4> xor_keys = {
        0xbd0c5b6e50c2df49ULL, 0xd46061cd46e1df38ULL, 0xbb4f4d4ed6103544ULL, 0x114a583d0756ad39ULL};
    std::array<std::int32_t, 8> seed{};
    for (int i = 0; i < 4; ++i) {
      const std::uint64_t w = s_[i] ^ xor_keys[i];
      seed[7 - 2 * i] = static_cast<std::int32_t>(static_cast<std::uint32_t>(w & 0xffffffffULL));
      seed[6 - 2 * i] = static_cast<std::int32_t>(static_cast<std::uint32_t>(w >> 32));
    }
    return seed;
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
