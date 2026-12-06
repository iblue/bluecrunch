// Four step FFT (Bailey), see docs/baileys.txt.
//
// A transform of length M = n1*n2 is done as n2 transforms of length n1 on the
// columns of an n1 x n2 matrix, a multiplication with roots of unity of order M
// and n1 transforms of length n2 on the rows. No transposes: the result has the
// same order as the radix 2 decimation in frequency in fft.c, which is all the
// pointwise multiplication and the inverse care about.
//
// Four neighbouring columns (and later four neighbouring rows) are copied into a
// small buffer and transformed side by side, one per SIMD lane, with real and
// imaginary parts in separate registers. The butterflies then need no shuffling,
// the buffer stays in the cache and the main array is only passed over twice.
// Copying also avoids the cache conflicts of walking a column with a large power
// of two stride.
#include <math.h>
#include <omp.h>
#include <stdint.h>
#include <x86intrin.h>
#include "fft.h"
#include "xalloc.h"

#ifndef M_PI
#define M_PI       3.14159265358979323846
#endif

#define LANES 4
#define ROW (2*LANES)       // doubles per buffer row: 4 real, then 4 imaginary
#define LEAF_MAX 4096       // longest sequence transformed in the buffer
#define LENGTHS 125         // as in table.c
#define PARALLEL_VALUES 32768 // values a task should at least work on

size_t _table_select(size_t length);

// Everything needed for one transform length
typedef struct {
  // Radix 4 or 2 stage with blocks of this length: w^j, w^2j, w^3j (j < length/4)
  // or w^j (j < length/2)
  complex double *stage;

  // Four step decomposition of this length
  size_t n1, n2;
  complex double *lo, *hi;  // w_M^k = hi[k >> shift] * lo[k % (1 << shift)]
  int shift;
  double *steps;            // row r: w_M^(s*reversed(r)) for the lanes s
  uint32_t *reversed;       // bit reversal of the row numbers
} fourstep_plan;

static fourstep_plan plans[LENGTHS];

////////////////////////////////////////////////////////////////////////////////
// Four complex numbers

typedef struct {
  __m256d re, im;
} cvec;

static inline __attribute__((always_inline)) cvec cv_load(const double *p) {
  cvec r = {_mm256_load_pd(p), _mm256_load_pd(p + LANES)};
  return r;
}

static inline __attribute__((always_inline)) void cv_store(double *p, cvec a) {
  _mm256_store_pd(p, a.re);
  _mm256_store_pd(p + LANES, a.im);
}

static inline __attribute__((always_inline)) cvec cv_add(cvec a, cvec b) {
  cvec r = {_mm256_add_pd(a.re, b.re), _mm256_add_pd(a.im, b.im)};
  return r;
}

static inline __attribute__((always_inline)) cvec cv_sub(cvec a, cvec b) {
  cvec r = {_mm256_sub_pd(a.re, b.re), _mm256_sub_pd(a.im, b.im)};
  return r;
}

// a + i*b and a - i*b
static inline __attribute__((always_inline)) cvec cv_add_i(cvec a, cvec b) {
  cvec r = {_mm256_sub_pd(a.re, b.im), _mm256_add_pd(a.im, b.re)};
  return r;
}

static inline __attribute__((always_inline)) cvec cv_sub_i(cvec a, cvec b) {
  cvec r = {_mm256_add_pd(a.re, b.im), _mm256_sub_pd(a.im, b.re)};
  return r;
}

// a * (wr + i*wi)
static inline __attribute__((always_inline)) cvec cv_mul(cvec a, __m256d wr, __m256d wi) {
#ifdef __FMA__
  cvec r = {_mm256_fmsub_pd(a.re, wr, _mm256_mul_pd(a.im, wi)),
            _mm256_fmadd_pd(a.re, wi, _mm256_mul_pd(a.im, wr))};
#else
  cvec r = {_mm256_sub_pd(_mm256_mul_pd(a.re, wr), _mm256_mul_pd(a.im, wi)),
            _mm256_add_pd(_mm256_mul_pd(a.re, wi), _mm256_mul_pd(a.im, wr))};
#endif
  return r;
}

// a * (wr - i*wi)
static inline __attribute__((always_inline)) cvec cv_mul_conj(cvec a, __m256d wr, __m256d wi) {
#ifdef __FMA__
  cvec r = {_mm256_fmadd_pd(a.re, wr, _mm256_mul_pd(a.im, wi)),
            _mm256_fmsub_pd(a.im, wr, _mm256_mul_pd(a.re, wi))};
#else
  cvec r = {_mm256_add_pd(_mm256_mul_pd(a.re, wr), _mm256_mul_pd(a.im, wi)),
            _mm256_sub_pd(_mm256_mul_pd(a.im, wr), _mm256_mul_pd(a.re, wi))};
#endif
  return r;
}

#define BROADCAST_RE(w) _mm256_broadcast_sd((const double*)&(w))
#define BROADCAST_IM(w) _mm256_broadcast_sd((const double*)&(w) + 1)

////////////////////////////////////////////////////////////////////////////////
// Stages on the buffer: n rows, the same operation on all lanes

static void radix4_forward(double *buf, size_t n, size_t block, const complex double *w) {
  size_t q = block / 4;
  size_t step = q * ROW;

  for(size_t s = 0; s < n; s += block) {
    for(size_t j = 0; j < q; j++) {
      double *p = buf + (s+j)*ROW;
      cvec a = cv_load(p),          b = cv_load(p + step);
      cvec c = cv_load(p + 2*step), d = cv_load(p + 3*step);

      cvec t0 = cv_add(a, c), t1 = cv_add(b, d);
      cvec t2 = cv_sub(a, c), t3 = cv_sub(b, d);

      cvec x1 = cv_sub(t0, t1);
      cvec x2 = cv_add_i(t2, t3);
      cvec x3 = cv_sub_i(t2, t3);

      if(j != 0) {
        x1 = cv_mul(x1, BROADCAST_RE(w[3*j+1]), BROADCAST_IM(w[3*j+1]));
        x2 = cv_mul(x2, BROADCAST_RE(w[3*j]),   BROADCAST_IM(w[3*j]));
        x3 = cv_mul(x3, BROADCAST_RE(w[3*j+2]), BROADCAST_IM(w[3*j+2]));
      }

      cv_store(p,          cv_add(t0, t1));
      cv_store(p + step,   x1);
      cv_store(p + 2*step, x2);
      cv_store(p + 3*step, x3);
    }
  }
}

static void radix4_inverse(double *buf, size_t n, size_t block, const complex double *w) {
  size_t q = block / 4;
  size_t step = q * ROW;

  for(size_t s = 0; s < n; s += block) {
    for(size_t j = 0; j < q; j++) {
      double *p = buf + (s+j)*ROW;
      cvec a = cv_load(p),          b = cv_load(p + step);
      cvec c = cv_load(p + 2*step), d = cv_load(p + 3*step);

      if(j != 0) {
        b = cv_mul_conj(b, BROADCAST_RE(w[3*j+1]), BROADCAST_IM(w[3*j+1]));
        c = cv_mul_conj(c, BROADCAST_RE(w[3*j]),   BROADCAST_IM(w[3*j]));
        d = cv_mul_conj(d, BROADCAST_RE(w[3*j+2]), BROADCAST_IM(w[3*j+2]));
      }

      cvec t0 = cv_add(a, b), t1 = cv_sub(a, b);
      cvec t2 = cv_add(c, d), t3 = cv_sub(c, d);

      cv_store(p,          cv_add(t0, t2));
      cv_store(p + step,   cv_sub_i(t1, t3));
      cv_store(p + 2*step, cv_sub(t0, t2));
      cv_store(p + 3*step, cv_add_i(t1, t3));
    }
  }
}

static void radix2_forward(double *buf, size_t n, size_t block, const complex double *w) {
  size_t half = block / 2;

  for(size_t s = 0; s < n; s += block) {
    for(size_t j = 0; j < half; j++) {
      double *p = buf + (s+j)*ROW;
      cvec a = cv_load(p), b = cv_load(p + half*ROW);
      cvec d = cv_sub(a, b);
      if(j != 0) {
        d = cv_mul(d, BROADCAST_RE(w[j]), BROADCAST_IM(w[j]));
      }
      cv_store(p, cv_add(a, b));
      cv_store(p + half*ROW, d);
    }
  }
}

static void radix2_inverse(double *buf, size_t n, size_t block, const complex double *w) {
  size_t half = block / 2;

  for(size_t s = 0; s < n; s += block) {
    for(size_t j = 0; j < half; j++) {
      double *p = buf + (s+j)*ROW;
      cvec a = cv_load(p), b = cv_load(p + half*ROW);
      if(j != 0) {
        b = cv_mul_conj(b, BROADCAST_RE(w[j]), BROADCAST_IM(w[j]));
      }
      cv_store(p, cv_add(a, b));
      cv_store(p + half*ROW, cv_sub(a, b));
    }
  }
}

// 3 point DFT on every block of three rows. inverse is 0 or 1.
static inline __attribute__((always_inline)) void radix3(double *buf, size_t n, int inverse) {
  const __m256d half = _mm256_set1_pd(0.5);
  const __m256d sine = _mm256_set1_pd(0.8660254037844386467637231707529361834714);

  for(size_t s = 0; s < n; s += 3) {
    double *p = buf + s*ROW;
    cvec a = cv_load(p), b = cv_load(p + ROW), c = cv_load(p + 2*ROW);
    cvec t = cv_add(b, c), u = cv_sub(b, c);
    cvec m = {_mm256_sub_pd(a.re, _mm256_mul_pd(t.re, half)), _mm256_sub_pd(a.im, _mm256_mul_pd(t.im, half))};
    cvec v = {_mm256_mul_pd(u.re, sine), _mm256_mul_pd(u.im, sine)};

    cv_store(p, cv_add(a, t));
    cv_store(p +   ROW, inverse ? cv_sub_i(m, v) : cv_add_i(m, v));
    cv_store(p + 2*ROW, inverse ? cv_add_i(m, v) : cv_sub_i(m, v));
  }
}

// Transforms the n rows of the buffer, n = 2^k or 3*2^k
static void batch_forward(double *buf, size_t n) {
  size_t block = n;
  for(; block % 4 == 0; block /= 4) {
    radix4_forward(buf, n, block, plans[_table_select(block)].stage);
  }
  if(block % 2 == 0) {
    radix2_forward(buf, n, block, plans[_table_select(block)].stage);
    block /= 2;
  }
  if(block == 3) {
    radix3(buf, n, 0);
  }
}

static void batch_inverse(double *buf, size_t n) {
  size_t blocks[32];
  int count = 0;
  size_t block = n;
  for(; block % 4 == 0; block /= 4) {
    blocks[count++] = block;
  }

  // What is left over was done last, so it is undone first
  size_t rest = block % 2 == 0 ? block / 2 : block;
  if(rest == 3) {
    radix3(buf, n, 1);
  }
  if(block % 2 == 0) {
    radix2_inverse(buf, n, block, plans[_table_select(block)].stage);
  }

  while(count > 0) {
    block = blocks[--count];
    radix4_inverse(buf, n, block, plans[_table_select(block)].stage);
  }
}

////////////////////////////////////////////////////////////////////////////////
// Moving between the matrix (interleaved) and the buffer (separated)

// Four neighbouring values <-> one buffer row
static inline __attribute__((always_inline)) cvec cv_gather(const complex double *src) {
  __m256d a = _mm256_loadu_pd((const double*)src);
  __m256d b = _mm256_loadu_pd((const double*)(src + 2));
  __m256d lo = _mm256_permute2f128_pd(a, b, 0x20);
  __m256d hi = _mm256_permute2f128_pd(a, b, 0x31);
  cvec r = {_mm256_unpacklo_pd(lo, hi), _mm256_unpackhi_pd(lo, hi)};
  return r;
}

static inline __attribute__((always_inline)) void cv_scatter(complex double *dst, cvec v) {
  __m256d lo = _mm256_unpacklo_pd(v.re, v.im);
  __m256d hi = _mm256_unpackhi_pd(v.re, v.im);
  _mm256_storeu_pd((double*)dst,       _mm256_permute2f128_pd(lo, hi, 0x20));
  _mm256_storeu_pd((double*)(dst + 2), _mm256_permute2f128_pd(lo, hi, 0x31));
}

// Four rows of length n (n even), n2 apart <-> the buffer
static void load_rows(double *buf, const complex double *T, size_t n) {
  for(size_t i = 0; i < n; i += 2) {
    __m256d x0 = _mm256_loadu_pd((const double*)(T       + i));
    __m256d x1 = _mm256_loadu_pd((const double*)(T +   n + i));
    __m256d x2 = _mm256_loadu_pd((const double*)(T + 2*n + i));
    __m256d x3 = _mm256_loadu_pd((const double*)(T + 3*n + i));
    __m256d a = _mm256_permute2f128_pd(x0, x2, 0x20);
    __m256d b = _mm256_permute2f128_pd(x1, x3, 0x20);
    __m256d c = _mm256_permute2f128_pd(x0, x2, 0x31);
    __m256d d = _mm256_permute2f128_pd(x1, x3, 0x31);
    cvec first  = {_mm256_unpacklo_pd(a, b), _mm256_unpackhi_pd(a, b)};
    cvec second = {_mm256_unpacklo_pd(c, d), _mm256_unpackhi_pd(c, d)};
    cv_store(buf + i*ROW,     first);
    cv_store(buf + (i+1)*ROW, second);
  }
}

static void store_rows(complex double *T, const double *buf, size_t n) {
  for(size_t i = 0; i < n; i += 2) {
    cvec first  = cv_load(buf + i*ROW);
    cvec second = cv_load(buf + (i+1)*ROW);
    __m256d a = _mm256_unpacklo_pd(first.re,  first.im);
    __m256d b = _mm256_unpackhi_pd(first.re,  first.im);
    __m256d c = _mm256_unpacklo_pd(second.re, second.im);
    __m256d d = _mm256_unpackhi_pd(second.re, second.im);
    _mm256_storeu_pd((double*)(T       + i), _mm256_permute2f128_pd(a, c, 0x20));
    _mm256_storeu_pd((double*)(T +   n + i), _mm256_permute2f128_pd(b, d, 0x20));
    _mm256_storeu_pd((double*)(T + 2*n + i), _mm256_permute2f128_pd(a, c, 0x31));
    _mm256_storeu_pd((double*)(T + 3*n + i), _mm256_permute2f128_pd(b, d, 0x31));
  }
}

////////////////////////////////////////////////////////////////////////////////
// The four steps

// The factors of buffer row r for the columns c0 to c0+3:
// w_M^((c0+s)*reversed(r)) = w_M^(c0*reversed(r)) * steps[r][s]
static inline __attribute__((always_inline)) cvec row_factors(const fourstep_plan *plan, size_t r, size_t c0) {
  size_t k = c0 * plan->reversed[r];
  complex double base = plan->hi[k >> plan->shift] * plan->lo[k & (((size_t)1 << plan->shift) - 1)];
  return cv_mul(cv_load(plan->steps + r*ROW), BROADCAST_RE(base), BROADCAST_IM(base));
}

// Columns c0 to c0+3: transform and multiply with the roots of unity
static void columns_forward(complex double *T, const fourstep_plan *plan, size_t c0) {
  double buf[plan->n1*ROW] __attribute__((aligned(64)));

  for(size_t r = 0; r < plan->n1; r++) {
    cv_store(buf + r*ROW, cv_gather(T + r*plan->n2 + c0));
  }

  batch_forward(buf, plan->n1);

  cv_scatter(T + c0, cv_load(buf)); // row 0: all factors are 1
  for(size_t r = 1; r < plan->n1; r++) {
    cvec f = row_factors(plan, r, c0);
    cv_scatter(T + r*plan->n2 + c0, cv_mul(cv_load(buf + r*ROW), f.re, f.im));
  }
}

static void columns_inverse(complex double *T, const fourstep_plan *plan, size_t c0) {
  double buf[plan->n1*ROW] __attribute__((aligned(64)));

  cv_store(buf, cv_gather(T + c0));
  for(size_t r = 1; r < plan->n1; r++) {
    cvec f = row_factors(plan, r, c0);
    cv_store(buf + r*ROW, cv_mul_conj(cv_gather(T + r*plan->n2 + c0), f.re, f.im));
  }

  batch_inverse(buf, plan->n1);

  for(size_t r = 0; r < plan->n1; r++) {
    cv_scatter(T + r*plan->n2 + c0, cv_load(buf + r*ROW));
  }
}

// The last pass of a right angle convolution: columns_inverse, and in the same
// visit the points are unweighted (see rac_unweight) and their distance to the
// nearest integer and their size are taken. Saves a trip through memory.
static void columns_inverse_unweight(complex double *T, const fourstep_plan *plan, size_t c0,
    const rac_weights *w, __m256d *max_error, __m256d *max_size) {
  double buf[plan->n1*ROW] __attribute__((aligned(64)));

  cv_store(buf, cv_gather(T + c0));
  for(size_t r = 1; r < plan->n1; r++) {
    cvec f = row_factors(plan, r, c0);
    cv_store(buf + r*ROW, cv_mul_conj(cv_gather(T + r*plan->n2 + c0), f.re, f.im));
  }

  batch_inverse(buf, plan->n1);

  const __m256d scale    = _mm256_set1_pd(1. / ((double)plan->n1 * (double)plan->n2));
  const __m256d absolute = _mm256_set1_pd(-0.0);
  __m256d error = *max_error, size = *max_size;

  for(size_t r = 0; r < plan->n1; r++) {
    size_t j = r*plan->n2 + c0; // a multiple of 4, and the blocks are multiples of 4
    const complex double *hi = &w->hi[j / w->block];
    cvec weight = cv_mul(cv_gather(w->lo + j % w->block), BROADCAST_RE(*hi), BROADCAST_IM(*hi));
    cvec x = cv_mul_conj(cv_load(buf + r*ROW), _mm256_mul_pd(weight.re, scale), _mm256_mul_pd(weight.im, scale));
    cv_scatter(T + j, x);

    __m256d rr = _mm256_round_pd(x.re, _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
    __m256d ri = _mm256_round_pd(x.im, _MM_FROUND_TO_NEAREST_INT | _MM_FROUND_NO_EXC);
    error = _mm256_max_pd(error, _mm256_andnot_pd(absolute, _mm256_sub_pd(x.re, rr)));
    error = _mm256_max_pd(error, _mm256_andnot_pd(absolute, _mm256_sub_pd(x.im, ri)));
    size  = _mm256_max_pd(size,  _mm256_andnot_pd(absolute, x.re));
    size  = _mm256_max_pd(size,  _mm256_andnot_pd(absolute, x.im));
  }
  *max_error = error;
  *max_size  = size;
}

// Four rows of length n
static void rows_forward(complex double *T, size_t n) {
  double buf[n*ROW] __attribute__((aligned(64)));
  load_rows(buf, T, n);
  batch_forward(buf, n);
  store_rows(T, buf, n);
}

static void rows_inverse(complex double *T, size_t n) {
  double buf[n*ROW] __attribute__((aligned(64)));
  load_rows(buf, T, n);
  batch_inverse(buf, n);
  store_rows(T, buf, n);
}

// Four rows of length n of a convolution: transform both, multiply, transform
// back, all while they are in the buffers. b is only read. If it is already
// transformed (ready) it is used as it is, and a == b squares.
static void rows_convolve(complex double *a, const complex double *b, size_t n, int ready) {
  double x[n*ROW] __attribute__((aligned(64)));
  load_rows(x, a, n);
  batch_forward(x, n);

  if(a == b) {
    for(size_t i = 0; i < n; i++) {
      cvec v = cv_load(x + i*ROW);
      cv_store(x + i*ROW, cv_mul(v, v.re, v.im));
    }
  } else {
    double y[n*ROW] __attribute__((aligned(64)));
    load_rows(y, b, n);
    if(!ready) {
      batch_forward(y, n);
    }
    for(size_t i = 0; i < n; i++) {
      cvec v = cv_load(y + i*ROW);
      cv_store(x + i*ROW, cv_mul(cv_load(x + i*ROW), v.re, v.im));
    }
  }

  batch_inverse(x, n);
  store_rows(a, x, n);
}

// Number of tasks for a loop over `items`, with about `per_task` of them each.
//
// Do not ask for more than a few per thread: libgomp runs a whole taskloop in
// the creating thread once it would queue more than 64 tasks per thread, which
// a grainsize clause does for any long transform.
static inline size_t tasks_for(size_t items, size_t per_task) {
  size_t tasks = items / per_task;
  size_t most  = 8 * (size_t)omp_get_num_threads();
  if(tasks > most) tasks = most;
  return tasks ? tasks : 1;
}

// Groups of four sequences of the given length that make a task worthwhile
static inline size_t grain(size_t length) {
  size_t groups = PARALLEL_VALUES / (LANES * length);
  return groups ? groups : 1;
}

void fourstep_forward(complex double *T, size_t M) {
  const fourstep_plan *plan = &plans[_table_select(M)];
  size_t n1 = plan->n1;
  size_t n2 = plan->n2;

  #pragma omp taskloop if(M >= 2*PARALLEL_VALUES) num_tasks(tasks_for(n2/LANES, grain(n1)))
  for(size_t c = 0; c < n2; c += LANES) {
    columns_forward(T, plan, c);
  }

  if(n2 <= LEAF_MAX) {
    #pragma omp taskloop if(M >= 2*PARALLEL_VALUES) num_tasks(tasks_for(n1/LANES, grain(n2)))
    for(size_t r = 0; r < n1; r += LANES) {
      rows_forward(T + r*n2, n2);
    }
  } else {
    #pragma omp taskloop num_tasks(tasks_for(n1, 1))
    for(size_t r = 0; r < n1; r++) {
      fourstep_forward(T + r*n2, n2);
    }
  }
}

void fourstep_inverse(complex double *T, size_t M) {
  const fourstep_plan *plan = &plans[_table_select(M)];
  size_t n1 = plan->n1;
  size_t n2 = plan->n2;

  if(n2 <= LEAF_MAX) {
    #pragma omp taskloop if(M >= 2*PARALLEL_VALUES) num_tasks(tasks_for(n1/LANES, grain(n2)))
    for(size_t r = 0; r < n1; r += LANES) {
      rows_inverse(T + r*n2, n2);
    }
  } else {
    #pragma omp taskloop num_tasks(tasks_for(n1, 1))
    for(size_t r = 0; r < n1; r++) {
      fourstep_inverse(T + r*n2, n2);
    }
  }

  #pragma omp taskloop if(M >= 2*PARALLEL_VALUES) num_tasks(tasks_for(n2/LANES, grain(n1)))
  for(size_t c = 0; c < n2; c += LANES) {
    columns_inverse(T, plan, c);
  }
}

// a = inverse(forward(a) * forward(b)), without writing the transforms back to
// memory between the steps: the rows are transformed, multiplied and
// transformed back in one visit. If ready, b already is its transform.
// Otherwise b is used up. a == b squares.
//
// With weights, the result is unweighted in the last pass (weights are used
// by the outermost call only) and its error is returned, as rac_unweight does.
static double convolve(complex double *a, complex double *b, size_t M, int ready, const rac_weights *weights) {
  const fourstep_plan *plan = &plans[_table_select(M)];
  size_t n1 = plan->n1;
  size_t n2 = plan->n2;
  int transform_b = !ready && a != b;

  #pragma omp taskloop if(M >= 2*PARALLEL_VALUES) num_tasks(tasks_for(n2/LANES, grain(n1)))
  for(size_t c = 0; c < n2; c += LANES) {
    columns_forward(a, plan, c);
    if(transform_b) {
      columns_forward(b, plan, c);
    }
  }

  if(n2 <= LEAF_MAX) {
    #pragma omp taskloop if(M >= 2*PARALLEL_VALUES) num_tasks(tasks_for(n1/LANES, grain(n2)))
    for(size_t r = 0; r < n1; r += LANES) {
      rows_convolve(a + r*n2, b + r*n2, n2, ready);
    }
  } else {
    #pragma omp taskloop num_tasks(tasks_for(n1, 1))
    for(size_t r = 0; r < n1; r++) {
      convolve(a + r*n2, b + r*n2, n2, ready, NULL);
    }
  }

  double error = 0, size = 0;
  if(weights) {
    #pragma omp taskloop if(M >= 2*PARALLEL_VALUES) num_tasks(tasks_for(n2/LANES, grain(n1))) reduction(max:error, size)
    for(size_t c = 0; c < n2; c += LANES) {
      __m256d max_error = _mm256_setzero_pd(), max_size = _mm256_setzero_pd();
      columns_inverse_unweight(a, plan, c, weights, &max_error, &max_size);
      double e[4], s[4];
      _mm256_storeu_pd(e, max_error);
      _mm256_storeu_pd(s, max_size);
      for(int i = 0; i < 4; i++) {
        if(e[i] > error) error = e[i];
        if(s[i] > size)  size  = s[i];
      }
    }
    // Points too large for a double to have a fractional part count as an error of 1
    return size >= 0x1p50 ? 1 : error;
  }

  #pragma omp taskloop if(M >= 2*PARALLEL_VALUES) num_tasks(tasks_for(n2/LANES, grain(n1)))
  for(size_t c = 0; c < n2; c += LANES) {
    columns_inverse(a, plan, c);
  }
  return 0;
}

void fourstep_convolve(complex double *a, complex double *b, size_t M, int ready) {
  convolve(a, b, M, ready, NULL);
}

double fourstep_convolve_unweight(complex double *a, complex double *b, size_t M, int ready, const rac_weights *weights) {
  return convolve(a, b, M, ready, weights);
}

////////////////////////////////////////////////////////////////////////////////
// Plans

static inline complex double root(size_t k, size_t order) {
  double angle = 2 * M_PI * (double)k / (double)order;
  return cos(angle) + I*sin(angle);
}

static void build_plan(size_t M) {
  fourstep_plan *plan = &plans[_table_select(M)];

  // Twiddle factors of a stage with blocks of this length
  if(M <= LEAF_MAX && !plan->stage) {
    if(M % 4 == 0) {
      plan->stage = (complex double*)xmalloc_aligned(3 * (M/4) * sizeof(complex double));
      for(size_t j = 0; j < M/4; j++) {
        plan->stage[3*j]   = root(j,   M);
        plan->stage[3*j+1] = root(2*j, M);
        plan->stage[3*j+2] = root(3*j, M);
      }
    } else {
      plan->stage = (complex double*)xmalloc_aligned((M/2) * sizeof(complex double));
      for(size_t j = 0; j < M/2; j++) {
        plan->stage[j] = root(j, M);
      }
    }
  }

  if(M < FOURSTEP_MIN || plan->n1) {
    return;
  }

  // n1 near the square root of M, a power of two. n2 gets the factor 3.
  int bits = 63 - __builtin_clzl(M % 3 == 0 ? M/3 : M);
  size_t n1 = (size_t)1 << (bits / 2);
  if(n1 > LEAF_MAX) {
    n1 = LEAF_MAX;
  }
  plan->n1 = n1;
  plan->n2 = M / n1;

  int log_n1 = __builtin_ctzl(n1);
  plan->reversed = (uint32_t*)xmalloc(n1 * sizeof(uint32_t));
  plan->steps    = (double*)xmalloc_aligned(n1 * ROW * sizeof(double));
  for(size_t r = 0; r < n1; r++) {
    size_t reversed = 0;
    for(int b = 0; b < log_n1; b++) {
      reversed |= ((r >> b) & 1) << (log_n1 - 1 - b);
    }
    plan->reversed[r] = reversed;
    for(size_t s = 0; s < LANES; s++) {
      complex double w = root(s * reversed, M);
      plan->steps[r*ROW + s]         = creal(w);
      plan->steps[r*ROW + LANES + s] = cimag(w);
    }
  }

  plan->shift = (64 - __builtin_clzl(M)) / 2;
  size_t block = (size_t)1 << plan->shift;
  plan->lo = (complex double*)xmalloc_aligned(block * sizeof(complex double));
  plan->hi = (complex double*)xmalloc_aligned(((M + block - 1) / block) * sizeof(complex double));
  for(size_t j = 0; j < block; j++) {
    plan->lo[j] = root(j, M);
  }
  for(size_t k = 0; k*block < M; k++) {
    plan->hi[k] = root(k*block, M);
  }
}

// Plans for every length up to max_length
void fourstep_ensure(size_t max_length) {
  for(size_t k = 2; k <= max_length; k *= 2) {
    build_plan(k);
    // 3*k/2 = 3, 6, 12, ...
    if(3*(k/2) <= max_length) {
      build_plan(3*(k/2));
    }
  }
}

void fourstep_free() {
  for(size_t i = 0; i < LENGTHS; i++) {
    _mm_free(plans[i].stage);
    _mm_free(plans[i].lo);
    _mm_free(plans[i].hi);
    _mm_free(plans[i].steps);
    free(plans[i].reversed);
    plans[i] = (fourstep_plan){0};
  }
}
