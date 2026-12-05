// Right-angle (negacyclic) convolution.
//
// A real sequence of 2M points is folded into M complex numbers,
// z[j] = (a[j] + i*a[j+M]) * psi^j with psi = exp(i*pi/(2M)). The cyclic
// convolution of two such sequences, computed with an FFT of length M, holds
// the negacyclic convolution of the real ones. As long as the operands have no
// more than 2M points together nothing wraps around, so it is the ordinary
// product, at half the transform length of one point per complex number.
#include <math.h>
#include <stdint.h>
#include <x86intrin.h>
#include "fft.h"
#include "xalloc.h"

#ifndef M_PI
#define M_PI       3.14159265358979323846
#endif

// Points per unit of the carry propagation. A multiple of 32, so that every
// chunk starts at a word boundary.
#define CARRY_CHUNK ((size_t)32*4096)

// Below this length a task is not worth its overhead
#define PARALLEL_THRESHOLD 32768

// Two complex products at once
static inline __attribute__((always_inline)) __m256d cmul2(__m256d a, __m256d b) {
  __m256d br = _mm256_movedup_pd(b);        // [br0, br0, br1, br1]
  __m256d bi = _mm256_permute_pd(b, 0xF);   // [bi0, bi0, bi1, bi1]
  __m256d as = _mm256_permute_pd(a, 0x5);   // [ai0, ar0, ai1, ar1]
  return _mm256_addsub_pd(_mm256_mul_pd(a, br), _mm256_mul_pd(as, bi));
}

// The weights psi^j are the product of two small tables, psi^j =
// hi[j / block] * lo[j % block], instead of one table as long as the transform.
void rac_weights_init(rac_weights *w, size_t M) {
  int shift = 0;
  while(((size_t)1 << (2*shift+2)) <= M) {
    shift++;
  }

  w->block  = (size_t)1 << (shift > 0 ? shift : 1); // at least a pair
  w->blocks = (M + w->block - 1) / w->block;
  w->lo     = (complex double*)xmalloc_aligned(w->block * sizeof(complex double));
  w->hi     = (complex double*)xmalloc_aligned(w->blocks * sizeof(complex double));

  double step = M_PI / (2.0 * M);
  for(size_t j = 0; j < w->block; j++) {
    w->lo[j] = cos(step*j) + I*sin(step*j);
  }
  for(size_t k = 0; k < w->blocks; k++) {
    size_t j = k * w->block;
    w->hi[k] = cos(step*j) + I*sin(step*j);
  }
}

void rac_weights_free(rac_weights *w) {
  _mm_free(w->lo);
  _mm_free(w->hi);
}

// Point j of a number, in balanced form: values in [-2^(bits-1), 2^(bits-1)]
// instead of [0, 2^bits), which keeps the convolution sums centred around zero
// and the rounding errors small.
//
// A raw point (bits [j*bits, (j+1)*bits) of the number) with its top bit set is
// taken as negative and carries one into the next point. The carry only depends
// on that top bit, so every point can still be computed on its own: no chain.
// The topmost point may carry out, so a number has one point more than its bits
// need.
static inline __attribute__((always_inline)) double point(const uint32_t *W, size_t WL, size_t j, int bits) {
  // Read one bit below the point too: the top bit of the point below
  size_t offset = j * bits;
  size_t from   = j ? offset - 1 : 0;
  size_t word   = from >> 5;

  if(word >= WL) {
    return 0;
  }

  uint64_t value = W[word];
  if(word + 1 < WL) {
    value |= (uint64_t)W[word+1] << 32;
  }

  uint32_t window = (uint32_t)(value >> (from & 31));
  if(!j) {
    window <<= 1; // nothing below the first point
  }

  int32_t carry = window & 1;
  int32_t raw   = (window >> 1) & ((1u << bits) - 1);
  int32_t top   = raw >> (bits - 1);

  return raw - (top << bits) + carry;
}

// Loads a number of WL words into the M (even) complex values of Z
void rac_load(complex double *Z, size_t M, const uint32_t *W, size_t WL, int bits, const rac_weights *w) {
  #pragma omp taskloop if(M >= PARALLEL_THRESHOLD)
  for(size_t k = 0; k < w->blocks; k++) {
    size_t start = k * w->block;
    size_t end   = start + w->block < M ? start + w->block : M;
    __m256d hi = _mm256_broadcast_pd((const __m128d*)&w->hi[k]);

    for(size_t j = start; j < end; j += 2) {
      __m256d z = _mm256_set_pd(
          point(W, WL, j+1+M, bits), point(W, WL, j+1, bits),
          point(W, WL, j+M,   bits), point(W, WL, j,   bits));
      __m256d weight = cmul2(_mm256_load_pd((const double*)&w->lo[j - start]), hi);
      _mm256_store_pd((double*)&Z[j], cmul2(z, weight));
    }
  }
}

// Undoes the weights and the scaling of the inverse transform, in place.
// Afterwards point j of the product is the real part of Z[j], point j+M its
// imaginary part. Returns how far the points are from integers. Points too large
// for a double to have a fractional part count as an error of 1, they would
// otherwise look perfect.
double rac_unweight(complex double *Z, size_t M, const rac_weights *w) {
  double error = 0, size = 0;

  #pragma omp taskloop if(M >= PARALLEL_THRESHOLD) reduction(max:error, size)
  for(size_t k = 0; k < w->blocks; k++) {
    size_t start = k * w->block;
    size_t end   = start + w->block < M ? start + w->block : M;
    const __m256d conjugate = _mm256_set_pd(-0.0, 0.0, -0.0, 0.0);
    const __m256d absolute  = _mm256_set1_pd(-0.0);
    const __m256d scale     = _mm256_set1_pd(1. / M);
    __m256d hi = _mm256_broadcast_pd((const __m128d*)&w->hi[k]);
    __m256d max_error = _mm256_setzero_pd();
    __m256d max_size  = _mm256_setzero_pd();

    for(size_t j = start; j < end; j += 2) {
      __m256d weight = cmul2(_mm256_load_pd((const double*)&w->lo[j - start]), hi);
      weight = _mm256_mul_pd(_mm256_xor_pd(weight, conjugate), scale);

      __m256d x = cmul2(_mm256_load_pd((double*)&Z[j]), weight);
      _mm256_store_pd((double*)&Z[j], x);

      __m256d r = _mm256_round_pd(x, _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
      max_error = _mm256_max_pd(max_error, _mm256_andnot_pd(absolute, _mm256_sub_pd(x, r)));
      max_size  = _mm256_max_pd(max_size,  _mm256_andnot_pd(absolute, x));
    }

    double e[4], s[4];
    _mm256_storeu_pd(e, max_error);
    _mm256_storeu_pd(s, max_size);
    for(int i = 0; i < 4; i++) {
      if(e[i] > error) error = e[i];
      if(s[i] > size)  size  = s[i];
    }
  }

  return size >= 0x1p50 ? 1 : error;
}

// Rounds the points of the product and carries them into WL words
void rac_carry(const complex double *Z, size_t M, uint32_t *W, size_t WL, int bits) {
  const double *values = (const double*)Z;
  const int64_t mask = ((int64_t)1 << bits) - 1;
  size_t points = (32*WL + bits - 1) / bits;
  size_t chunks = (points + CARRY_CHUNK - 1) / CARRY_CHUNK;
  size_t chunk_words = CARRY_CHUNK / 32 * bits;
  int64_t *carries = (int64_t*)xmalloc(chunks * sizeof(int64_t));

  // Every chunk on its own, starting without a carry
  #pragma omp taskloop if(chunks > 1)
  for(size_t c = 0; c < chunks; c++) {
    size_t first = c * CARRY_CHUNK;
    size_t last  = first + CARRY_CHUNK < points ? first + CARRY_CHUNK : points;
    size_t word  = c * chunk_words;
    int64_t  carry  = 0;
    uint64_t buffer = 0;
    int      fill   = 0;

    for(size_t j = first; j < last; j++) {
      // real parts first, then the imaginary parts
      double x = j < M ? values[2*j] : values[2*(j-M)+1];
      carry += _mm_cvtsd_si64(_mm_set_sd(x)); // round to nearest
      buffer |= (uint64_t)(carry & mask) << fill;
      carry >>= bits;
      fill += bits;

      if(fill >= 32) {
        if(word < WL) {
          W[word] = (uint32_t)buffer;
        }
        word++;
        buffer >>= 32;
        fill -= 32;
      }
    }

    carries[c] = carry;
  }

  // Then add what each chunk carried out to the words above it
  for(size_t c = 0; c + 1 < chunks; c++) {
    int64_t carry = carries[c];
    for(size_t i = (c+1) * chunk_words; carry != 0 && i < WL; i++) {
      int64_t sum = (int64_t)W[i] + carry;
      W[i]  = (uint32_t)sum;
      carry = sum >> 32;
    }
  }

  free(carries);
}
