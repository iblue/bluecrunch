//  SIMD
#include <malloc.h>
#include <pmmintrin.h>
#include <string.h>

#include "bigfloat.h"
#include "fft.h"

// Takes modulo a 64 bit unsigned integer. a must be an integer, its sign is
// ignored.
uint64_t bigfloat_modu(bigfloat_t a, uint64_t m) {
  uint64_t base = 1 % m;  // (2^32)^i mod m
  uint64_t result = 0;

  for(size_t i=0;i<a->len;i++) {
    __uint128_t product = (__uint128_t)(a->coef[i] % m) * base;
    result = (result + product) % m;
    base   = ((__uint128_t)base << 32) % m;
  }

  return result;
}
