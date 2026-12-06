#include <x86intrin.h>
#include <stdint.h>
#include <complex.h>

// A transform of length n uses the first n/2 roots of unity, stored under the
// index of that half length. Up to FULL_TABLE_MAX of them are stored in full.
// Longer sets would take more memory than the transforms themselves leave over,
// there factor n is hi[n >> shift] * lo[n % (1 << shift)] instead.
#define FULL_TABLE_MAX ((size_t)1 << 16)

typedef struct {
  complex double *lo, *hi;
  int shift;
} twiddle_split;

extern complex double* twiddle_table[125];
extern twiddle_split twiddle_splits[125];
extern int twiddle_table_size;

// Transforms of at least this length use the four step algorithm (fourstep.c)
#define FOURSTEP_MIN 1024

void fourstep_forward(complex double*, size_t);
void fourstep_inverse(complex double*, size_t);
void fourstep_convolve(complex double*, complex double*, size_t, int ready);
void fourstep_ensure(size_t max_length);
void fourstep_free();

// Generate twiddle table
void fft_ensure_table(size_t);
size_t table_select(size_t length);
void fft_free_table();

// Forward and inverse FFT transforms
size_t fft_length(size_t source_length);
void fft_forward(complex double*, size_t);
void fft_inverse(complex double*, size_t);

// a = inverse(forward(a) * forward(b)). b is used up, a == b squares.
void fft_convolve(complex double *a, complex double *b, size_t length);
// The same with b already transformed by fft_forward, b is not changed
void fft_convolve_transformed(complex double *a, complex double *b, size_t length);

// Pointwise multiply an array of complex data points.
void fft_pointwise(complex double*, complex double*, size_t);

// Convert data back and forth between words and complex FFT points
size_t int_to_fft(    complex double*, size_t, const uint32_t*, size_t, int);
void fft_to_int(const complex double*, size_t,       uint32_t*, size_t, int);

// Right-angle convolution: a product of 2M points with a transform of length M
typedef struct {
  complex double *lo, *hi; // weight tables
  size_t block, blocks;
} rac_weights;

void rac_weights_init(rac_weights*, size_t M);
void rac_weights_free(rac_weights*);
void rac_load(complex double*, size_t M, const uint32_t*, size_t, int, const rac_weights*);
double rac_unweight(complex double*, size_t M, const rac_weights*);

// fft_convolve (b is used up) or fft_convolve_transformed (ready), and then
// rac_unweight, which for long transforms is done in the last pass of the
// transform. Returns the error of rac_unweight.
double fft_convolve_unweight(complex double *a, complex double *b, size_t length, int ready, const rac_weights*);
double fourstep_convolve_unweight(complex double*, complex double*, size_t, int ready, const rac_weights*);
void rac_carry(const complex double*, size_t M, uint32_t*, size_t, int);

// Truncated FFT
void tft_forward(complex double*, size_t, int);
void tft_inverse(complex double*, size_t, int);
//void tft_pointwise(complex double *a, complex double *b, size_t len);

// Baileys FFT
void baileys_forward(complex double*, size_t);

// Forward and inverse FFT transforms
void fftnew_forward(complex double*, size_t);
void fftnew_inverse(complex double*, size_t);
