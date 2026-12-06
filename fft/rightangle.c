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
#include "intrinsic.h"
#include "xalloc.h"

#ifndef M_PI
#define M_PI       3.14159265358979323846
#endif

// Points per unit of the carry propagation. A multiple of 32, so that every
// chunk starts at a word boundary.
#define CARRY_CHUNK ((size_t)32*4096)

// Below this length a task is not worth its overhead
#define PARALLEL_THRESHOLD 32768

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

// Four points j to j+3 (j a multiple of 4) at once. Their bits, including the
// one below each point, lie within 16 bytes: a byte shuffle brings every point
// into its own 32 bit lane and a multiplication followed by a constant shift
// does what a per lane shift would. j*bits is 0 or 4 mod 8, which gives two
// patterns of byte positions and shifts.
typedef struct {
  __m128i shuffle[2], multiplier[2];
  __m128i raw_mask;
  int bits;
} unpacker;

static void unpacker_init(unpacker *u, int bits) {
  u->bits     = bits;
  u->raw_mask = _mm_set1_epi32((1 << bits) - 1);

  for(int phase = 0; phase < 2; phase++) {
    uint8_t  bytes[16];
    uint32_t factors[4];
    int first = phase ? 3 : 7; // position of the bit below point j

    for(int i = 0; i < 4; i++) {
      int position = first + i*bits;
      for(int b = 0; b < 4; b++) {
        bytes[4*i + b] = (position >> 3) + b;
      }
      factors[i] = 1u << (31 - bits - (position & 7));
    }

    u->shuffle[phase]    = _mm_loadu_si128((const __m128i*)bytes);
    u->multiplier[phase] = _mm_loadu_si128((const __m128i*)factors);
  }
}

static inline __attribute__((always_inline)) __m256d four_points(
    const unpacker *u, const uint32_t *W, size_t WL, size_t j) {
  int bits = u->bits;
  size_t offset = j * bits;
  size_t from   = (offset - 1) >> 3; // first byte, if j > 0

  // Near the ends of the number, one by one
  if(offset == 0 || from + 16 > 4*WL) {
    return _mm256_set_pd(point(W, WL, j+3, bits), point(W, WL, j+2, bits),
                         point(W, WL, j+1, bits), point(W, WL, j,   bits));
  }

  int phase = (offset >> 2) & 1;
  __m128i v = _mm_loadu_si128((const __m128i*)((const uint8_t*)W + from));
  v = _mm_shuffle_epi8(v, u->shuffle[phase]);
  v = _mm_mullo_epi32(v, u->multiplier[phase]);
  v = _mm_srli_epi32(v, 31 - bits); // bits+1 bits: bit below, then the point

  __m128i carry = _mm_and_si128(v, _mm_set1_epi32(1));
  __m128i raw   = _mm_and_si128(_mm_srli_epi32(v, 1), u->raw_mask);
  __m128i top   = _mm_srli_epi32(raw, bits - 1);
  __m128i value = _mm_add_epi32(_mm_sub_epi32(raw, _mm_slli_epi32(top, bits)), carry);

  return _mm256_cvtepi32_pd(value);
}

// Loads a number of WL words into the M (even) complex values of Z
void rac_load(complex double *Z, size_t M, const uint32_t *W, size_t WL, int bits, const rac_weights *w) {
  unpacker u;
  unpacker_init(&u, bits);

  #pragma omp taskloop if(M >= PARALLEL_THRESHOLD)
  for(size_t k = 0; k < w->blocks; k++) {
    size_t start = k * w->block;
    size_t end   = start + w->block < M ? start + w->block : M;
    __m256d hi = _mm256_broadcast_pd((const __m128d*)&w->hi[k]);

    size_t j = start;

    // Four complex values at a time. Points j go to the real parts, points j+M
    // to the imaginary parts. (M is a multiple of 4 if the blocks are.)
    for(; M % 4 == 0 && j + 4 <= end; j += 4) {
      __m256d re = four_points(&u, W, WL, j);
      __m256d im = four_points(&u, W, WL, j+M);
      __m256d low  = _mm256_unpacklo_pd(re, im); // [re0, im0, re2, im2]
      __m256d high = _mm256_unpackhi_pd(re, im); // [re1, im1, re3, im3]

      __m256d weight = cmul2(_mm256_load_pd((const double*)&w->lo[j - start]), hi);
      _mm256_store_pd((double*)&Z[j], cmul2(_mm256_permute2f128_pd(low, high, 0x20), weight));
      weight = cmul2(_mm256_load_pd((const double*)&w->lo[j+2 - start]), hi);
      _mm256_store_pd((double*)&Z[j+2], cmul2(_mm256_permute2f128_pd(low, high, 0x31), weight));
    }

    for(; j < end; j += 2) {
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
//
// The points are cut into chunks that are carried independently and joined
// afterwards. Within a chunk every point depends on the carry of the one before,
// a chain of two instructions per point, so four chunks at a time go through
// the same loop: their chains run side by side.

// Point j of the product: real parts first, then the imaginary parts
static inline __attribute__((always_inline)) double product_point(const double *values, size_t M, size_t j) {
  return j < M ? values[2*j] : values[2*(j-M)+1];
}

// Chunk c (points first to last) alone, starting without a carry
static int64_t carry_chunk(const double *values, size_t M, uint32_t *W, size_t WL, int bits,
    size_t first, size_t last, size_t word) {
  const int64_t mask = ((int64_t)1 << bits) - 1;
  int64_t  carry  = 0;
  uint64_t buffer = 0;
  int      fill   = 0;

  for(size_t j = first; j < last; j++) {
    carry += _mm_cvtsd_si64(_mm_set_sd(product_point(values, M, j))); // round to nearest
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
  return carry;
}

// Four full chunks starting at points first, first + CARRY_CHUNK, ... Each lies
// entirely in the real or entirely in the imaginary parts (M is a multiple of
// CARRY_CHUNK), and ends within the number, so no checks are needed.
static void carry_chunks4(const double *values, size_t M, uint32_t *W, int bits,
    size_t first, size_t chunk_words, int64_t *carries) {
  const int64_t mask = ((int64_t)1 << bits) - 1;
  const double *source[4];
  uint32_t     *target[4];
  int64_t  carry[4]  = {0, 0, 0, 0};
  uint64_t buffer[4] = {0, 0, 0, 0};
  int      fill = 0;

  for(int k = 0; k < 4; k++) {
    size_t start = first + k*CARRY_CHUNK;
    source[k] = start < M ? values + 2*start : values + 2*(start - M) + 1;
    target[k] = W + (start / CARRY_CHUNK) * chunk_words;
  }

  for(size_t t = 0; t < CARRY_CHUNK; t++) {
    for(int k = 0; k < 4; k++) {
      carry[k]  += _mm_cvtsd_si64(_mm_set_sd(source[k][2*t]));
      buffer[k] |= (uint64_t)(carry[k] & mask) << fill;
      carry[k] >>= bits;
    }
    fill += bits;

    if(fill >= 32) {
      for(int k = 0; k < 4; k++) {
        *target[k]++ = (uint32_t)buffer[k];
        buffer[k] >>= 32;
      }
      fill -= 32;
    }
  }

  for(int k = 0; k < 4; k++) {
    carries[k] = carry[k];
  }
}

void rac_carry(const complex double *Z, size_t M, uint32_t *W, size_t WL, int bits) {
  const double *values = (const double*)Z;
  size_t points = (32*WL + bits - 1) / bits;
  size_t chunks = (points + CARRY_CHUNK - 1) / CARRY_CHUNK;
  size_t chunk_words = CARRY_CHUNK / 32 * bits;
  int64_t *carries = (int64_t*)xmalloc(chunks * sizeof(int64_t));

  // Full chunks in groups of four, the others one by one
  size_t full   = points / CARRY_CHUNK;
  size_t groups = M % CARRY_CHUNK == 0 ? full / 4 : 0;
  size_t units  = groups + (chunks - 4*groups);

  #pragma omp taskloop if(units > 1)
  for(size_t u = 0; u < units; u++) {
    if(u < groups) {
      carry_chunks4(values, M, W, bits, 4*u*CARRY_CHUNK, chunk_words, carries + 4*u);
    } else {
      size_t c     = 4*groups + (u - groups);
      size_t first = c * CARRY_CHUNK;
      size_t last  = first + CARRY_CHUNK < points ? first + CARRY_CHUNK : points;
      carries[c] = carry_chunk(values, M, W, WL, bits, first, last, c * chunk_words);
    }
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
