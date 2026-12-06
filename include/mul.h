#include <stddef.h>
#include <stdint.h>

void _basecase_mul(uint32_t *CT, size_t CL, uint32_t *AT, size_t AL, uint32_t *BT, size_t BL);
void _karatzuba_mul(uint32_t *CT, size_t CL, uint32_t *AT, size_t AL, uint32_t *BT, size_t BL);
int _fft_mul(uint32_t *CT, size_t CL, uint32_t *AT, size_t AL, uint32_t *BT, size_t BL);

// Transform length _fft_mul needs for a product of the given number of words
size_t fft_mul_length(size_t product_words);

// The words [from, upto) of A*B in CT[from..upto), possibly one too small in
// word `from`; CT[0..from) is garbage. Cheaper than the whole product.
void bigfloat_mul_middle(uint32_t *CT, size_t upto, uint32_t *AT, size_t AL, uint32_t *BT, size_t BL, size_t from);

// Below this size (AL*BL) schoolbook multiplication (in 64 bit limbs) is used
// instead of the FFT. On their own the two meet at about 270x270 words (and
// with 64 words against a long operand, the schoolbook stays ahead to 120000),
// but the FFT products of the binary splitting share transforms, so the
// whole program is fastest a good deal lower: 25000 was best of 9000, 25000
// and 70000, at 10M digits on one core.
#ifndef FFT_THRESH
#define FFT_THRESH 25000
#endif

// A number transformed once to be multiplied several times
typedef struct {
  _Complex double *values;
  size_t length;
  int bits;
} fft_cached;

// Transform length and bits per point for the words [from, upto) of an AL by BL
// word product
size_t fft_mul_plan(size_t AL, size_t BL, size_t from, size_t upto, int *bits_per_point);

void fft_cache(fft_cached *cached, const uint32_t *B, size_t BL, size_t length, int bits);
void fft_cache_free(fft_cached *cached);

// CT = words [0, CL) of A times the cached number, as planned by fft_mul_plan.
// Returns 0 and leaves CT alone if the rounding error is too high: multiply the
// ordinary way then, which retries with narrower points.
int fft_mul_cached(uint32_t *CT, size_t CL, const uint32_t *A, size_t AL, const fft_cached *b);
