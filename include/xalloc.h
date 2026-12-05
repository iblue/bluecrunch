// Allocation that does not return on failure. There is nothing to recover when
// a computation runs out of memory, but it should say so instead of crashing.
#include <stdio.h>
#include <stdlib.h>
#include <mm_malloc.h>
#ifdef __linux__
#include <sys/mman.h>
#endif

#define HUGE_PAGE_SIZE ((size_t)2 << 20)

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
//
// Large arrays are aligned to and advised for huge pages: FFT work arrays are
// allocated and released for every multiplication, and faulting them in 4 KiB
// at a time costs more than some of the passes over them.
static inline void *xmalloc_aligned(size_t bytes) {
#if defined(__linux__) && defined(MADV_HUGEPAGE)
  if(bytes >= 2*HUGE_PAGE_SIZE) {
    void *ptr = xcheck(_mm_malloc(bytes, HUGE_PAGE_SIZE), bytes);
    madvise(ptr, bytes, MADV_HUGEPAGE); // only a hint, failure is harmless
    return ptr;
  }
#endif
  return xcheck(_mm_malloc(bytes, 32), bytes);
}
