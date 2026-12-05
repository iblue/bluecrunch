// Allocation that does not return on failure. There is nothing to recover when
// a computation runs out of memory, but it should say so instead of crashing.
#include <stdio.h>
#include <stdlib.h>
#include <mm_malloc.h>

static inline void *xcheck(void *ptr, size_t bytes) {
  if(ptr == NULL && bytes != 0) {
    fprintf(stderr, "\nOut of memory: could not allocate %zu bytes\n", bytes);
    exit(EXIT_FAILURE);
  }
  return ptr;
}

static inline void *xmalloc(size_t bytes) {
  return xcheck(malloc(bytes), bytes);
}

static inline void *xrealloc(void *ptr, size_t bytes) {
  return xcheck(realloc(ptr, bytes), bytes);
}

// 32 byte aligned, for AVX. Release with _mm_free.
static inline void *xmalloc_aligned(size_t bytes) {
  return xcheck(_mm_malloc(bytes, 32), bytes);
}
