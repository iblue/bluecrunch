#include <complex.h>
#include <math.h>
#include <x86intrin.h>
#include <stdint.h>
#include <stdio.h> // fprintf
#include <assert.h>
#include "fft.h"
#include "intrinsic.h"

#ifndef M_PI
#define M_PI       3.14159265358979323846
#endif

// Twiddle factors of a transform of the given length (at least 4). The table
// holds the first half of the roots and is indexed by that half length.
static inline complex double* twiddles_for(size_t length) {
  return twiddle_table[table_select(length/2)];
}

// e^(2 pi i * i / N)
static inline complex double omega(int i, int N) {
  return N == 2 ? 1 : twiddles_for(N)[i];
}

static inline size_t div_ceil(size_t dividend, size_t divisor) {
  return (dividend + (divisor - 1))/divisor;
}

void tft_forward1(complex double *T, size_t length, int k) {
  // (Bit reversed) 2-point DFT
  if(k==1) {
    dft_2p(T);
    return;
  }

  size_t m_s = 1 << k;
  size_t j = div_ceil(length, m_s)*m_s - 1;

  size_t iteration_half_length = div_ceil(j, 2);
  size_t shift_half_length     = 1 << (k-1);

  //  Get local twiddle table.
  complex double* local_table = twiddles_for(m_s);

  for (size_t n = 0; n < iteration_half_length; n+=2){
    //  Grab Twiddle Factors
    __m256d twiddles = _mm256_load_pd((double*)&local_table[n]); // tmp = [r0,i0,r1,i1]
    dual_fft_forward_butterfly(twiddles, (__m256d*)(T+n), (__m256d*)(T+n+shift_half_length));
  }

  size_t shift = 1 << (k-1);

  if(shift == length) {
    fft_forward(T, shift); // Calculate the left side completely.
    return;
  }

  if(shift < length) {
    fft_forward(T, shift); // Calculate the left side completely.
    tft_forward1(T + shift, length - shift, k - 1); // Calculate the right side partially
    return;
  }

  if(shift > length) {
    tft_forward(T, length, k-1); // Calculate left side partially
    return;
  }
}

void tft_inverse1(complex double *T, size_t head, size_t tail, size_t last, size_t s) {
  size_t left_middle  = (last - head)/2 + head;
  size_t right_middle = left_middle + 1;

  if(head > tail) {
    return;
  } else if(tail >= left_middle) {
    // Recursion end:
    if(last-head==1) {
      if(tail-head==0) {
        T[head] = 2*T[head] - T[last];
        return;
      } else {
        fprintf(stderr, "Not implemented\n");
        return;
      }
    }

    // Push up the self-contained region T[head] to T[left_middle]
    if(left_middle > head) {
      fft_inverse(T+head, left_middle - head + 1);
    }

    // Push down T[tail+1] .. T[last] from T[tail+1-left_middle] .. T[left_middle]
    for(size_t i=tail+1;i<=last;i++) {
      complex double b = T[i];
      complex double c = T[head+i-left_middle-1];

      T[i]  = c - b;
      T[i] *= omega(i-left_middle-1, last-head+1);
    }

    tft_inverse1(T, right_middle, tail, last, s+1);

    size_t half_length = (last-head+1) / 2;

    // Push up (in pairs) (T[head], T[head+m_s]) ... (T[left_middle], T[left_middle+m_s])
    if(half_length == 1) {
      dft_2p(T+head);
    } else for(size_t n=0; n < half_length; n+=2) {
      complex double* local_table = twiddles_for(last-head+1);
      __m256d twiddle = _mm256_load_pd((double*)&local_table[n]);
      dual_fft_inverse_butterfly(twiddle, (__m256d*)(T+head+n), (__m256d*)(T+head+n+half_length));
    }
  } else if(tail < left_middle) {
    // Push down T[tail+1] to T[left_middle]
    assert(tail+1 <= left_middle); // FIXME?
    for(size_t i=tail+1;i<=left_middle;i++) {
      complex double a = T[i];
      complex double b = T[i+last-left_middle];
      T[i]  = (a+b)/2;
    }

    tft_inverse1(T, head, tail, left_middle, s+1);

    // Push up T[head] to T[left_middle]
    for(size_t i=head;i<=left_middle;i++) {
      complex double b = T[i+last-left_middle];
      T[i] *= 2;
      T[i] -= b;
    }
  }
}

void tft_inverse(complex double *T, size_t len, int k) {
  size_t n = 1 << k;
  size_t l = len;

  assert(len >= 2);

  // If 2^k normal sized FFT, use FFT algoritmn, because it's faster.
  if(n == l) {
    fft_inverse(T, n);
    return;
  }

  // Clear unused
  for(size_t i=l;i<n;i++) {
    T[i] = 0;
  }

  tft_inverse1(T, 0, l-1, n-1, 1);

  // Clear unused
  for(size_t i=l;i<n;i++) {
    T[i] = 0;
  }
}

void tft_forward(complex double *T, size_t length, int k) {
  tft_forward1(T, length, k);

  // Clear unused
  size_t n = 1 << k;
  size_t l = length;
  for(size_t i=l;i<n;i++) {
    T[i] = 0;
  }
}
