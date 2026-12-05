#define _USE_MATH_DEFINES
#include <math.h>
#include <stdint.h>
#include <stdio.h>

//  SIMD
#include <malloc.h>
#include <pmmintrin.h>
#include <string.h>

#include "fft.h"
#include "bigfloat.h"

// Drops the lowest words, keeping at most the given number
static void keep_words(bigfloat_t x, size_t words) {
  if(x->len <= words) {
    return;
  }
  size_t drop = x->len - words;
  memmove(x->coef, x->coef + drop, words * sizeof(uint32_t));
  x->len  = words;
  x->exp += drop;
}

void bigfloat_div(bigfloat_t target, const bigfloat_t a, const bigfloat_t b, size_t p) {
  //  Division (Karp-Markstein): a quotient to half the precision, then one
  //  correction from its residual. The reciprocal is only needed to half the
  //  precision and no product is longer than about 1.5p words, instead of a
  //  full precision reciprocal followed by a product of 2p words.
  //
  //    r = 1/b, q = a*r              (half precision)
  //    a/b = q + r*(a - b*q)

  if(p == 0) {
    //  Default value
    p = a->len + b->len;
  }

  size_t half = p/2 + 2;

  bigfloat_t rcp, q, residual, correction;
  bigfloat_new(rcp);
  bigfloat_new(q);
  bigfloat_new(residual);
  bigfloat_new(correction);

  bigfloat_rcp(rcp, b, half);
  bigfloat_mul(q, a, rcp, half);
  keep_words(q, half + BIGFLOAT_EXTRA_PRECISION);

  bigfloat_mul(residual, b, q, p);
  bigfloat_sub(residual, a, residual, p);

  bigfloat_mul(correction, residual, rcp, half);
  bigfloat_free(residual);
  bigfloat_free(rcp);

  bigfloat_add(target, q, correction, p);
  bigfloat_free(correction);
  bigfloat_free(q);
}
