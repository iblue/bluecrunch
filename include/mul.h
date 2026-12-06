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
