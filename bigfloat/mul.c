//  SIMD
#include <malloc.h>
#include <pmmintrin.h>
#include <string.h>
#include <stdlib.h>
#include <stdio.h>

#include "bigfloat.h"
#include "fft.h"
#include "mul.h"

#include <math.h>
#include "xalloc.h"

// Karatsuba hands over to the basecase below this size (AL*BL)
#define BASECASE_THRESH 400

#define max(a,b) ({ __typeof__(a) _a = (a); __typeof__(b) _b = (b); _a > _b ? _a : _b; })
#define min(a,b) ({ __typeof__(a) _a = (a); __typeof__(b) _b = (b); _a < _b ? _a : _b; })

#define CHECKPRIME (0x9f063b05)

uint32_t checksum(uint32_t *AT, size_t AL) {
  uint64_t base = 1;
  uint64_t prime = CHECKPRIME;
  uint64_t sum = 0;
  for(size_t i=0;i<AL;i++) {
    uint64_t v = AT[i];
    uint64_t product = (v*base) % prime;
    base = (base << 32)%prime;
    sum = sum + product;
    sum %= prime;
  }

  return (uint32_t)sum;
}

uint32_t checksum_mul(uint32_t a, uint32_t b) {
  uint64_t av = a;
  uint64_t bv = b;
  uint64_t p  = (av*bv)%CHECKPRIME;
  return (uint32_t)p;
}

uint32_t checksum_add(uint32_t a, uint32_t b) {
  uint64_t av = a;
  uint64_t bv = b;
  uint64_t p  = (av+bv)%CHECKPRIME;
  return (uint32_t)p;
}

uint32_t checksum_sub(uint32_t a, uint32_t b) {
  uint64_t av = a;
  uint64_t bv = b;
  uint64_t p;
  if(av > bv) {
    p = av-bv;
  } else {
    p = av+CHECKPRIME-bv;
  }
  p  = p%CHECKPRIME;
  return (uint32_t)p;
}

// Multiplies by a uint32_t inline.
void bigfloat_mului(bigfloat_t a, uint32_t b) {
  // Make sure there is enough mem for the result (because we modify the coef
  // pointer and the realloc goes BOOM). If there is not enough mem, the result
  // will be truncated or just be dead wrong.
  //bigfloat_realloc(a, a->len+1);
  a->coef[a->len-1] = 0;

  uint32_t carry = 0;
  for(size_t i=0;i<a->len;i++) {
    uint64_t product = (uint64_t)a->coef[i] * (uint64_t)b + carry;

    uint32_t lower = product & 0xffffffff;
    carry = product >> 32;

    a->coef[i] = lower;
  }
}

// Multiplies by a uint32_t with target.
void bigfloat_mulu(bigfloat_t target, const bigfloat_t a, uint32_t b) {
  // Make sure there is enough mem for the result (because we modify the coef
  // pointer and the realloc goes BOOM). If there is not enough mem, the result
  // will be truncated or just be dead wrong.
  //bigfloat_realloc(a, a->len+1);

  uint32_t carry = 0;
  for(size_t i=0;i<target->len;i++) {
    uint64_t product = carry;

    if(i < a->len) {
      product += (uint64_t)a->coef[i] * (uint64_t)b;
    }

    uint32_t lower = product & 0xffffffff;
    carry = product >> 32;

    target->coef[i] = lower;
  }
}

// Rounding errors of an FFT multiplication above this are not trusted
#define FFT_MAX_ROUNDING_ERROR (0.375)

// Widest point (in bits) for which the worst rounding error of a transform of the
// given length stays around 0.1 or below. Measured with random operands up to
// length 3*2^25 and extrapolated above. With balanced points the error grows
// slowly with the length. Operands that are far from random can need narrower
// points, _fft_mul notices and retries.
static int fft_max_bits(size_t length) {
  if(length <= 2048)      return 21;
  if(length <= 16384)     return 20;
  if(length <= 262144)    return 19;
  if(length <= 2097152)   return 18;
  if(length <= 16777216)  return 17;
  if(length <= 100663296) return 16;

  int bits = 15;
  for(size_t limit = 402653184; length > limit && bits > 7; limit *= 4) {
    bits--;
  }
  return bits;
}

// Points of `bits` bits in a number of the given length. Balanced points need one
// more for the carry out of the top.
static size_t fft_points(size_t words, int bits) {
  return (32*words + bits-1) / bits + 1;
}

// Transform length to compute the words [from, upto) of an AL by BL word
// product. Every complex value holds two points.
//
// The convolution is negacyclic: whatever does not fit the transform wraps
// around and is subtracted at the bottom. For the whole product (from = 0)
// everything has to fit. Otherwise only the operands and the words up to `upto`
// have to, and what wraps has to stay below word `from`.
static size_t fft_plan_length(size_t AL, size_t BL, size_t from, size_t upto, int bits) {
  size_t pa = fft_points(AL, bits);
  size_t pb = fft_points(BL, bits);
  size_t points = pa + pb;

  if(from >= 4) {
    size_t wraps = AL + BL > from ? AL + BL - from + 3 : 3; // words that may wrap
    size_t needed = pa > pb ? pa : pb;
    size_t below  = (32*upto + bits-1) / bits;
    size_t above  = (32*wraps + bits-1) / bits + 1;
    if(below > needed) needed = below;
    if(above > needed) needed = above;
    if(needed < points) points = needed;
  }

  size_t length = fft_length((points + 1) / 2);
  return length < 4 ? 4 : length; // the loops handle values in pairs
}

// Picks the bits per point and the transform length
static size_t fft_plan(size_t AL, size_t BL, size_t from, size_t upto, int *bits_per_point) {
  for(int bits = 21; ; bits--) {
    size_t length = fft_plan_length(AL, BL, from, upto, bits);

    if(bits <= fft_max_bits(length) || bits == 7) {
      *bits_per_point = bits;
      return length;
    }
  }
}

// Transform length needed for a product of the given number of words
size_t fft_mul_length(size_t product_words) {
  int bits_per_point;
  return fft_plan(product_words/2, product_words - product_words/2, 0, product_words, &bits_per_point);
}

// The points of a number, weighted, not transformed yet
static complex double* fft_points_of(const uint32_t *W, size_t WL, size_t length, int bits, const rac_weights *weights) {
  complex double *T = (complex double*)xmalloc_aligned(length * sizeof(complex double));
  rac_load(T, length, W, WL, bits, weights);
  return T;
}

// Ta holds the convolution, unweighted, with the given distance of its points to
// integers: carry it into the CL words of CT if that is small enough. If it is too
// high, CT is untouched.
static void fft_finish(complex double *Ta, size_t length, int bits, double error, uint32_t *CT, size_t CL) {
  if(error <= FFT_MAX_ROUNDING_ERROR) {
    // Convert including carryout
    rac_carry(Ta, length, CT, CL, bits);
  }
}

// Words [0, CL) of A*B, of which those from `from` on have to be right
static int fft_mul(uint32_t *CT, size_t CL, uint32_t *AT, size_t AL, uint32_t *BT, size_t BL, size_t from) {
  int bits_per_point;
  size_t length = fft_plan(AL, BL, from, CL, &bits_per_point);

  // If the arguments are the same, we skip one conversion.
  char needB = (AT != BT || AL != BL);

  while(1) {
    rac_weights weights;
    rac_weights_init(&weights, length);

    complex double *Ta = NULL;
    complex double *Tb = NULL;

    if(needB) {
      #pragma omp taskgroup
      {
        #pragma omp task shared(Ta, weights)
        Ta = fft_points_of(AT, AL, length, bits_per_point, &weights);
        Tb = fft_points_of(BT, BL, length, bits_per_point, &weights);
      }
    } else {
      Ta = fft_points_of(AT, AL, length, bits_per_point, &weights);
    }

    double error = fft_convolve_unweight(Ta, needB ? Tb : Ta, length, 0, &weights);
    _mm_free(Tb);
    fft_finish(Ta, length, bits_per_point, error, CT, CL);

    rac_weights_free(&weights);
    _mm_free(Ta);

    if(error <= FFT_MAX_ROUNDING_ERROR) {
      return bits_per_point;
    }

    // The points were too wide for these operands: do it again with narrower ones.
    if(bits_per_point == 7) {
      fprintf(stderr, "FFT multiplication too imprecise (%zu words)\n", CL);
      abort();
    }
    fprintf(stderr, "Warning: FFT rounding error %.3f with %d bits per point (%zu words), retrying\n",
      error, bits_per_point, CL);
    bits_per_point--;
    length = fft_plan_length(AL, BL, from, CL, bits_per_point);
  }
}

size_t fft_mul_plan(size_t AL, size_t BL, size_t from, size_t upto, int *bits_per_point) {
  return fft_plan(AL, BL, from, upto, bits_per_point);
}

void fft_cache(fft_cached *cached, const uint32_t *BT, size_t BL, size_t length, int bits) {
  rac_weights weights;
  rac_weights_init(&weights, length);
  cached->values = fft_points_of(BT, BL, length, bits, &weights);
  fft_forward(cached->values, length);
  cached->length = length;
  cached->bits   = bits;
  rac_weights_free(&weights);
}

void fft_cache_free(fft_cached *cached) {
  _mm_free(cached->values);
  cached->values = NULL;
}

int fft_mul_cached(uint32_t *CT, size_t CL, const uint32_t *AT, size_t AL, const fft_cached *b) {
  rac_weights weights;
  rac_weights_init(&weights, b->length);
  complex double *Ta = fft_points_of(AT, AL, b->length, b->bits, &weights);
  double error = fft_convolve_unweight(Ta, b->values, b->length, 1, &weights);
  fft_finish(Ta, b->length, b->bits, error, CT, CL);
  rac_weights_free(&weights);
  _mm_free(Ta);
  return error <= FFT_MAX_ROUNDING_ERROR;
}

// Multiplies C = A*B using FFT where C = CL integers in CT, etc.
// CT, CL = target ptr and length
// AT, AL = source 1 ptr and length
// BT, BL = source 2 ptr and length
int _fft_mul(uint32_t *CT, size_t CL, uint32_t *AT, size_t AL, uint32_t *BT, size_t BL) {
  return fft_mul(CT, CL, AT, AL, BT, BL, 0);
}

// The words [from, upto) of A*B, in CT[from..upto) of the upto words of CT.
// They may be one unit too small in word `from` (a borrow from what wrapped
// around), the words below are garbage. With a shorter transform than the whole
// product needs.
void bigfloat_mul_middle(uint32_t *CT, size_t upto, uint32_t *AT, size_t AL, uint32_t *BT, size_t BL, size_t from) {
  // Words of the operands at and above `upto` do not reach the result
  if(AL > upto) AL = upto;
  if(BL > upto) BL = upto;

  if(AL*BL < FFT_THRESH) {
    // The basecase writes the whole product
    uint32_t full[AL + BL];
    _basecase_mul(full, AL + BL, AT, AL, BT, BL);
    for(size_t i = 0; i < upto; i++) {
      CT[i] = i < AL + BL ? full[i] : 0;
    }
  } else {
    fft_mul(CT, upto, AT, AL, BT, BL, from);
  }
}

// The schoolbook product in limbs of 64 bits: a quarter of the multiplications,
// and the carry runs through one add with carry per limb instead of a shift
// and a mask per 32 bits. The operands are copied (a last odd word padded
// with zero), on the stack as long as they are small.
#define BASECASE64_STACK 4096 // limbs

// CT (zeroed, CL words) gets the first CL words of the product
static void _basecase_mul64(uint32_t *CT, size_t CL, const uint32_t *AT, size_t AL, const uint32_t *BT, size_t BL) {
  size_t an = (AL + 1) / 2;
  size_t bn = (BL + 1) / 2;
  uint64_t stack[BASECASE64_STACK];
  uint64_t *scratch = 2 * (an + bn) <= BASECASE64_STACK ? stack : (uint64_t*) xmalloc(2 * (an + bn) * sizeof(uint64_t));
  uint64_t *a = scratch, *b = a + an, *c = b + bn;

  a[an-1] = 0;
  b[bn-1] = 0;
  memcpy(a, AT, AL * sizeof(uint32_t));
  memcpy(b, BT, BL * sizeof(uint32_t));

  // Rows of the shorter operand
  const uint64_t *rows = an <= bn ? a : b, *columns = an <= bn ? b : a;
  size_t rn = an <= bn ? an : bn, cn = an <= bn ? bn : an;

  uint64_t carry = 0;
  for(size_t j = 0; j < cn; j++) { // first row: nothing to add
    unsigned __int128 t = (unsigned __int128)rows[0] * columns[j] + carry;
    c[j]  = (uint64_t)t;
    carry = (uint64_t)(t >> 64);
  }
  c[cn] = carry;

  for(size_t i = 1; i < rn; i++) {
    uint64_t row = rows[i];
    carry = 0;
    for(size_t j = 0; j < cn; j++) {
      unsigned __int128 t = (unsigned __int128)row * columns[j] + c[i+j] + carry;
      c[i+j] = (uint64_t)t;
      carry  = (uint64_t)(t >> 64);
    }
    c[i+cn] = carry;
  }

  size_t words = 2 * (an + bn);
  memcpy(CT, c, (CL < words ? CL : words) * sizeof(uint32_t));

  if(scratch != stack) {
    free(scratch);
  }
}

void _basecase_mul(uint32_t *CT, size_t CL, uint32_t *AT, size_t AL, uint32_t *BT, size_t BL) {
  char inplaceOverride = (CT == AT || CT == BT);

  if(inplaceOverride) {
    uint32_t* PT = xmalloc(CL*sizeof(uint32_t));
    _basecase_mul(PT, CL, AT, AL, BT, BL);
    memcpy(CT, PT, CL*sizeof(uint32_t));
    free(PT);
    return;
  }

  // Zero target
  for(size_t i=0;i<CL;i++) {
    CT[i] = 0;
  }

  if(AL == 0 || BL == 0 || CL == 0) {
    return;
  }

  _basecase_mul64(CT, CL, AT, AL, BT, BL);
}

void debug_print(const char* name, uint32_t* T, size_t L) {
  printf("%s = COEF {len = %ld, coef = ", name, L);
  printf("{ ");
  for(size_t i=0; i<L; i++) {
    printf("0x%08x", T[i]);
    if(i != L - 1) {
      printf(", ");
    }
  }
  printf(" }}\n");
}

void static inline _ll_add(uint32_t *CT, size_t CL, uint32_t *AT, size_t AL, uint32_t *BT, size_t BL) {
#ifdef DEBUG
  uint32_t CA = checksum(AT, AL);
  uint32_t CB = checksum(BT, BL);
#endif

  uint32_t carry = 0;
  for (size_t i = 0; i<CL; i++) {
    uint64_t word = (uint64_t)carry;
    if(i<AL) {
      word += (uint64_t)AT[i];
    }
    if(i<BL) {
      word += (uint64_t)BT[i];
    }
    carry = 0;
    if (word >= 0x100000000){
      word -= 0x100000000;
      carry = 1;
    }
    CT[i] = word;
  }

#ifdef DEBUG
  if(checksum(CT, CL) != checksum_add(CA, CB)) {
    printf("Checksum Error in _ll_add\n");
    debug_print("A", AT, AL);
    debug_print("B", BT, BL);
    debug_print("C", CT, CL);
    abort();
  }
#endif
}

// CT -= AT. The result must not be negative.
void static inline _ll_sub_inplace(uint32_t *CT, size_t CL, uint32_t *AT, size_t AL) {
#ifdef DEBUG
  uint32_t CCb = checksum(CT, CL);
  uint32_t CA  = checksum(AT, AL);
#endif

  uint64_t borrow = 0;
  size_t i;
  for(i = 0; i < AL; i++) {
    uint64_t diff = (uint64_t)CT[i] - AT[i] - borrow;
    CT[i]  = (uint32_t)diff;
    borrow = diff >> 63;
  }
  for(; borrow && i < CL; i++) {
    borrow = (CT[i] == 0);
    CT[i]--;
  }

  // if we are at the end and there is still carry, we fucked up.
  if(borrow) {
    printf("Carry Error\n");
    abort();
  }

#ifdef DEBUG
  if(checksum(CT, CL) != checksum_sub(CCb, CA)) {
    printf("Checksum Error in _ll_sub_inplace\n");
    debug_print("C", CT, CL);
    abort();
  }
#endif
}

void _karatzuba_mul(uint32_t *CT, size_t CL, uint32_t *AT, size_t AL, uint32_t *BT, size_t BL) {
  if(AL*BL < BASECASE_THRESH) {
    _basecase_mul(CT, CL, AT, AL, BT, BL);
    return;
  }

#ifdef DEBUG
  uint32_t AC = checksum(AT, AL);
  uint32_t BC = checksum(BT, BL);
  uint32_t CC_should = checksum_mul(AC, BC);
#endif

  char inplaceOverride = (CT == AT || CT == BT);

  if(inplaceOverride) {
    uint32_t* PT = xmalloc(CL*sizeof(uint32_t));
    _karatzuba_mul(PT, CL, AT, AL, BT, BL);
    memcpy(CT, PT, CL*sizeof(uint32_t));
    free(PT);
    return;
  }

  // Zero target (FIXME: Needed?)
  //memset(CT, 0, sizeof(uint32_t)*CL);

  // Karatzuba algorithm:
  //
  // 1. Split A and B in two halfes: (AHi, ALo), (BHi, BLo).
  size_t SL = max(AL, BL)/2; // This is the split length.

  uint32_t* AHi  = AT+SL;
  size_t    AHiL = AL>SL ? AL-SL : 0;
  uint32_t* ALo  = AT;
  size_t    ALoL = AL>SL ? SL : AL;

  uint32_t* BHi  = BT+SL;
  size_t    BHiL = BL>SL ? BL-SL : 0;
  uint32_t* BLo  = BT;
  size_t    BLoL = BL>SL ? SL : BL;

#ifdef DEBUG
  printf("DEBUG: Karatzuba AL=%ld, BL=%ld, CL=%ld, SL=%ld\n", AL, BL, CL, SL);

  debug_print("A",   AT,  AL);
  debug_print("AHi", AHi, AHiL);
  debug_print("ALo", ALo, ALoL);

  debug_print("B",   BT,  BL);
  debug_print("BHi", BHi, BHiL);
  debug_print("BLo", BLo, BLoL);
#endif

  // Target also composed of two halfes, we call them Z0, Z2;
  uint32_t* Z2  = CT+SL*2;
  size_t    Z2L = CL-SL*2; //assert(CL>=SL*2);
  uint32_t* Z0  = CT;
  size_t    Z0L = SL*2;

#ifdef DEBUG
  printf("Z0L = %ld, Z2L = %ld (SL = %ld)\n", Z0L, Z2L, SL);
  if(CL<SL*2) {
    printf("Error\n");
    abort();
  }
#endif


  // Compute:
  // Z2 = AHi*BHi
  // Z0 = ALo*BLo
  // Z1 = (AHi+ALo)*(BHi+BLo) - Z2 - Z0
  // Result = Z2 * B^(2*SL) + Z1 * B^(SL) + Z0
  //
  // We save Z2 and Z0 directly in CT with some index shifts
  // Then we compute Z1 in scrach space and add it with some shifts.

  // Z2 = AHi*BHi. Save in upper half of CL
  _karatzuba_mul(Z2, Z2L, AHi, AHiL, BHi, BHiL);
#ifdef DEBUG
  debug_print("Z2 (AHi*BHi)", Z2, Z2L);
#endif
  // Z0 = ALo*BLo. Save in lower half of CL
  _karatzuba_mul(Z0, Z0L, ALo, ALoL, BLo, BLoL);
#ifdef DEBUG
  debug_print("Z0 (ALo*BLo)", Z0, Z0L);
#endif

// We allocate the buffers in once piece in production mode, because malloc is expensive.
#ifdef DEBUG
  size_t    T0L = max(AHiL, ALoL)+1;  // AHi+ALo (AHi: len AL-SL, ALo: len SL, SL<AL-SL)
  uint32_t* T0 = xmalloc(T0L*sizeof(uint32_t));
  size_t    T1L = max(BHiL, BLoL)+1; // equiv to A
  uint32_t* T1 = xmalloc(T1L*sizeof(uint32_t));
  size_t    T2L = T0L+T1L;  // will contain T0*T1
  uint32_t* T2 = xmalloc(T2L*sizeof(uint32_t));
#else
  size_t    T0L = max(AHiL, ALoL)+1;  // AHi+ALo (AHi: len AL-SL, ALo: len SL, SL<AL-SL)
  size_t    T1L = max(BHiL, BLoL)+1; // equiv to A
  size_t    T2L = T0L+T1L;  // will contain T0*T1
  uint32_t* T = __builtin_alloca((T0L+T1L+T2L)*sizeof(uint32_t));
  uint32_t* T0 = T;
  uint32_t* T1 = T0+T0L;
  uint32_t* T2 = T1+T1L;
#endif

#ifdef DEBUG
  printf("DEBUG: lens T0=%ld, T1=%ld, T2=%ld\n", T0L, T1L, T2L);
#endif

  // T0 = AHi+ALo
  _ll_add(T0, T0L, AHi, AHiL, ALo, ALoL);

  // T1 = BHi+BLo
  _ll_add(T1, T1L, BHi, BHiL, BLo, BLoL);

  // T2 = T0*T1
  _karatzuba_mul(T2, T2L, T0, T0L, T1, T1L);

#ifdef DEBUG
  debug_print("T2 (T0*T1)", T2, T2L);
#endif

  // T2 -= Z0
#ifdef DEBUG
  printf("T2L = %ld, Z0L = %ld\n", T2L, Z0L);
#endif
  // Z0 <= T2, so words of Z0 beyond the length of T2 are zero.
  if(T2L<Z0L) {
    Z0L = T2L;
#ifdef DEBUG
  printf("[adjusted] T2L = %ld, Z0L = %ld\n", T2L, Z0L);
#endif
  }
  _ll_sub_inplace(T2, T2L, Z0, Z0L);

  // T2 -= Z2
  // FIXME: Optimize. If AL<SL || BL<SL, AHi = 0 || BHi = 0, therefore Z2 = 0
  // and this can be skipped. Leave in for debugging for now.
#ifdef DEBUG
  printf("T2L = %ld, Z2L = %ld\n", T2L, Z2L);
#endif
  if(T2L<Z2L) {
    Z2L = T2L;
#ifdef DEBUG
  printf("[adjusted] T2L = %ld, Z2L = %ld\n", T2L, Z2L);
#endif
  }
  _ll_sub_inplace(T2, T2L, Z2, Z2L);

  // CT += T2*Base^SL (Base^SL is implemented via shift of CT index)
  {
    uint32_t carry = 0;
    for (size_t i = 0; i<CL-SL; i++){
      uint64_t word = (uint64_t)CT[i+SL] + (uint64_t)carry;
      if(i<T2L) {
        word += (uint64_t)T2[i];
      }
      carry = 0;
      if (word >= 0x100000000){
        word -= 0x100000000;
        carry = 1;
      }
      CT[i+SL] = word;
    }
  }

#ifdef DEBUG
  debug_print("C", CT, CL);
#endif

#ifdef DEBUG
  free(T2);
  free(T1);
  free(T0);
#else
  //alloca allocates on stack
  //free(T);
#endif

#ifdef DEBUG
  if(CC_should != checksum(CT, CL)) {
    fprintf(stderr, "Karatzuba Internal Multiplication error (CL=%ld)\n", CL);
    abort();
  }
#endif
}

// Hands the CL words of a finished product to the target
static void _set_product(bigfloat_t target, uint32_t *CT, size_t CL, int64_t exp, int sign) {
  free(target->coef);
  target->coef = CT;
  target->len  = CL;
  target->exp  = exp;
  target->sign = sign;

  //  Check top words and correct length.
  if(target->coef[target->len - 1] == 0) {
    target->len--;
  }
  if(target->len > 1000) { // bigger cleanup for larger factors
    while (target->coef[target->len - 1] == 0) {
      target->len--;
    }
  }
}

void bigfloat_mul(bigfloat_t target, const bigfloat_t a, const bigfloat_t b, size_t p) {
    //  Multiplication

    //  The target precision is p.
    //  If (p = 0), then no truncation is done. The entire operation is done
    //  at maximum precision with no data loss.
    #ifdef DEBUG
    printf("mul a*b = t\n");
    bigfloat_print("a", a);
    bigfloat_print("b", b);
    #endif

    //  Either operand is zero.
    if (bigfloat_iszero(a) || bigfloat_iszero(b)) {
      bigfloat_zero(target);
      return;
    }

    if (p == 0) {
      //  Default value. No trunction.
      p = a->len + b->len;
    } else {
      //  Increase precision
      p += BIGFLOAT_EXTRA_PRECISION;
    }

    //  Collect operands.
    int64_t Aexp = a->exp;
    int64_t Bexp = b->exp;
    size_t AL = a->len;
    size_t BL = b->len;
    uint32_t *AT = a->coef;
    uint32_t *BT = b->coef;

    //  Perform precision truncation.
    if (AL > p) {
      size_t chop = AL - p;
      AL = p;
      Aexp += chop;
      AT += chop;
    }

    if (BL > p) {
      size_t chop = BL - p;
      BL = p;
      Bexp += chop;
      BT += chop;
    }

    //  Compute basic fields.
    int     sign = a->sign == b->sign; // Sign is positive if signs are equal.
    int64_t exp  = Aexp + Bexp;        // Add the exponents.
    size_t  CL   = AL + BL;            // Add the lenghts for now. May need to correct later.

    //  Allocate mantissa. Always a new one: the target may be one of the
    //  operands, whose words are still needed while the product is built.
    uint32_t *CT = (uint32_t*) xmalloc(sizeof(uint32_t)*CL);

    if(CL == 2) {
      // Fast path for really small multiplications
      uint64_t r = (uint64_t)AT[0]*BT[0];
      CT[0] = r & 0xffffffff;
      CT[1] = r >> 32;
    } else if(AL*BL < FFT_THRESH) {
      _basecase_mul(CT, CL, AT, AL, BT, BL);
    } else {
#ifdef DEBUG
      uint32_t AC = checksum(AT, AL);
      uint32_t BC = checksum(BT, BL);
      uint32_t CC_should = checksum_mul(AC, BC);
      int bits = _fft_mul(CT, CL, AT, AL, BT, BL);
      if(CC_should != checksum(CT, CL)) {
        fprintf(stderr, "FFT Multiplication error (CL=%zu in %d bits)\n", CL, bits);
        abort();
      }
#else
      _fft_mul(CT, CL, AT, AL, BT, BL);
#endif
    }

    _set_product(target, CT, CL, exp, sign);

    #ifdef DEBUG
    bigfloat_print("t", target);
    #endif
}

void bigfloat_mul_sub_small(bigfloat_t target, const bigfloat_t a, const bigfloat_t b, const bigfloat_t c,
    int64_t low, int64_t high) {
  // Only the words of the product between low and high are needed: below them is
  // precision nobody asked for, above them product and c cancel.
  int64_t e0   = a->exp + b->exp;       // position of word 0 of the product
  int64_t from = low > e0 ? low - e0 : 0;
  int64_t upto = high - e0 + 2;         // two words more to tell the sign
  if(upto <= from) {
    upto = from + 2;
  }

  uint32_t *D = (uint32_t*) xmalloc(upto * sizeof(uint32_t));
  bigfloat_mul_middle(D, upto, a->coef, a->len, b->coef, b->len, from);

  // D = |a*b| - |c| modulo 2^(32*upto)
  uint64_t borrow = 0;
  for(int64_t i = from; i < upto; i++) {
    int64_t pos = e0 + i - c->exp;
    uint32_t word = pos >= 0 && pos < (int64_t)c->len ? c->coef[pos] : 0;
    uint64_t difference = (uint64_t)D[i] - word - borrow;
    D[i]   = (uint32_t)difference;
    borrow = difference >> 63;
  }

  // Small and negative differences come out with the top bits set
  int negative = D[upto-1] >> 31;
  if(negative) {
    uint64_t carry = 1;
    for(int64_t i = from; i < upto; i++) {
      carry += (uint32_t)~D[i];
      D[i]   = (uint32_t)carry;
      carry >>= 32;
    }
  }

  int sign = (a->sign == b->sign) ^ negative;

  size_t len = upto - from;
  while(len > 0 && D[from + len - 1] == 0) {
    len--;
  }

  if(len == 0) {
    bigfloat_zero(target);
  } else {
    free(target->coef);
    target->coef = (uint32_t*) xmalloc(len * sizeof(uint32_t));
    memcpy(target->coef, D + from, len * sizeof(uint32_t));
    target->len  = len;
    target->exp  = e0 + from;
    target->sign = sign;
  }
  free(D);
}

void bigfloat_mul2(bigfloat_t t1, const bigfloat_t a1, bigfloat_t t2, const bigfloat_t a2, const bigfloat_t b) {
  size_t BL = b->len;

  // Only worth it if both products go through the FFT
  if(a1->len * BL < FFT_THRESH || a2->len * BL < FFT_THRESH) {
    bigfloat_mul(t1, a1, b, 0);
    bigfloat_mul(t2, a2, b, 0);
    return;
  }

  size_t AL = a1->len > a2->len ? a1->len : a2->len;
  int bits;
  size_t length = fft_plan(AL, BL, 0, AL + BL, &bits);

  fft_cached cached;
  fft_cache(&cached, b->coef, BL, length, bits);

  uint32_t *C1 = (uint32_t*) xmalloc(sizeof(uint32_t)*(a1->len + BL));
  uint32_t *C2 = (uint32_t*) xmalloc(sizeof(uint32_t)*(a2->len + BL));
  int ok1 = 0, ok2 = 0;

  #pragma omp taskgroup
  {
    #pragma omp task shared(ok1, cached)
    ok1 = fft_mul_cached(C1, a1->len + BL, a1->coef, a1->len, &cached);
    ok2 = fft_mul_cached(C2, a2->len + BL, a2->coef, a2->len, &cached);
  }
  fft_cache_free(&cached);

  if(ok1) {
    _set_product(t1, C1, a1->len + BL, a1->exp + b->exp, a1->sign == b->sign);
  } else {
    free(C1);
    bigfloat_mul(t1, a1, b, 0); // takes care of too imprecise transforms
  }
  if(ok2) {
    _set_product(t2, C2, a2->len + BL, a2->exp + b->exp, a2->sign == b->sign);
  } else {
    free(C2);
    bigfloat_mul(t2, a2, b, 0);
  }
}
