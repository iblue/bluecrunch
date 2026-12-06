#define _GNU_SOURCE // sched_getaffinity
#include <ctype.h>
#include <errno.h>
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h> // abort
#include <string.h>
#include <unistd.h>
#include <sched.h>
#include <malloc.h>
#include <pmmintrin.h>

#include <omp.h>

#include "fft.h"
#include "bigfloat.h"
#include "mul.h"
#include "bench.h"
#include "xalloc.h"

////////////////////////////////////////////////////////////////////////////////
////////////////////////////////////////////////////////////////////////////////
//  Helpers
void dump_to_file(const char *path, const char* str, size_t len){
    FILE *file = fopen(path, "wb");

    if (file == NULL) {
      fprintf(stderr, "Cannot create file %s: %s\n", path, strerror(errno));
      exit(EXIT_FAILURE);
    }

    // fclose flushes, so it can fail even if fwrite did not
    size_t written = fwrite(str, 1, len, file);
    if (fclose(file) != 0 || written != len) {
      fprintf(stderr, "Cannot write file %s: %s\n", path, strerror(errno));
      exit(EXIT_FAILURE);
    }
}

//  Returns the # of terms needed to reach a precision of p.
//
//  The taylor series converges to log(x!) / log(2) decimal digits after
//  x terms. So to find the number of terms needed to reach a precision of p
//  we need to solve this question for x:
//      p = log(x!) / log(4294967296)
//
//  This function solves this equation via binary search.
size_t e_terms(size_t p) {
  double sizeL = p * logl(4294967296) + 1;

  size_t a = 0;
  size_t b = 1;

  //  Double up
  while (lgammal(b) < sizeL) {
    b *= 2;
  }

  //  Binary search
  while (b - a > 1) {
    size_t m = (a + b) / 2;

    if (lgammal(m) < sizeL) {
      a = m;
    } else {
      b = m;
    }
  }

  return b + 2;
}

// Ranges of up to this many terms are summed directly
#define BSR_BASECASE (32)

// P/Q = sum of a!/k! for k in (a, b], one term at a time: appending the term k
// to a range takes P to P*k + 1 and Q to Q*k. Doing the short ranges like this
// saves the allocations of the bottom levels of the recursion.
static void e_basecase(bigfloat_t P, bigfloat_t Q, uint32_t a, uint32_t b) {
  // Every factor is below 2^32, so it adds one word at most
  size_t capacity = b - a + 1;
  bigfloat_alloc(P, capacity);
  bigfloat_alloc(Q, capacity);

  uint32_t *p = P->coef;
  uint32_t *q = Q->coef;
  size_t plen = 0;
  size_t qlen = 1;
  q[0] = 1;

  for(uint64_t k = (uint64_t)a + 1; k <= b; k++) {
    uint64_t carry = 1; // the "+ 1"
    for(size_t i=0;i<plen;i++) {
      carry += (uint64_t)p[i] * k;
      p[i]   = (uint32_t)carry;
      carry >>= 32;
    }
    if(carry) {
      p[plen++] = (uint32_t)carry;
    }

    carry = 0;
    for(size_t i=0;i<qlen;i++) {
      carry += (uint64_t)q[i] * k;
      q[i]   = (uint32_t)carry;
      carry >>= 32;
    }
    if(carry) {
      q[qlen++] = (uint32_t)carry;
    }
  }

  P->len = plen;
  Q->len = qlen;
}

void e_BSR(bigfloat_t P, bigfloat_t Q, uint32_t a, uint32_t b) {
#ifdef DEBUG
  double tstart = wall_clock();
#endif

  if (b - a <= BSR_BASECASE){
    e_basecase(P, Q, a, b);
    return;
  }

  uint32_t m = (a + b) / 2;

  bigfloat_t P0, Q0, P1, Q1;
  bigfloat_new(P0);
  bigfloat_new(Q0);
  bigfloat_new(P1);
  bigfloat_new(Q1);

  if (b - a < 1000) {
    //  No more threads.
    e_BSR(P0, Q0, a, m);
    e_BSR(P1, Q1, m, b);
  } else {
    #pragma omp taskgroup
    {
      #pragma omp task shared(P0, Q0)
      e_BSR(P0, Q0, a, m);
      e_BSR(P1, Q1, m, b);
    }
  }

  bigfloat_t tmp;
  bigfloat_new(tmp);
  bigfloat_mul2(tmp, P0, Q, Q0, Q1); // P0*Q1 and Q0*Q1
  bigfloat_free(P0);
  bigfloat_free(Q0);
  bigfloat_free(Q1);
  bigfloat_add(P, tmp, P1, 0);
  bigfloat_free(tmp);
  bigfloat_free(P1);

#ifdef DEBUG
  double tend = wall_clock();
  if(b-a > 100000) {
    printf("BSR: %d %d %d -> %f secs\n", a, m, b, tend - tstart);
  }
#endif
}

void e(size_t digits){
  //  The leading 2 doesn't count.
  digits++;

  size_t p = (digits + 8) / 9;
  size_t terms = e_terms(p);

  //  Limit Exceeded
  if ((uint32_t)terms != terms) {
    fprintf(stderr, "Limit Exceeded");
    abort();
  }

  task_start(1, "Summing");
  bigfloat_t P, Q;
  bigfloat_new(P);
  bigfloat_new(Q);
  e_BSR(P, Q, 0, (uint32_t)terms);
  task_end(1);


  task_start(1, "Dividing");
  bigfloat_t one;
  bigfloat_new(one);
  bigfloat_set(one, 1);
  bigfloat_t tmp;
  bigfloat_new(tmp);
  bigfloat_div(tmp, P, Q, p);
  bigfloat_free(Q);
  bigfloat_add(P, tmp, one, p);
  bigfloat_free(tmp);
  bigfloat_free(one);
  task_end(1);

  size_t output_len = digits+2; // comma, first '2'
  // We add 1 byte for the null terminator and 21 for overflows
  // We write 9 bytes at a time and stop when shit gets too large.
  // So just malloc a bit more and truncate, because I'm lazy.
  char *out = (char*) xmalloc(output_len+22);
  size_t len;
  double hex_seconds = 0;

  // Writing the hex file takes one core and a second per gigabyte, while the
  // conversion keeps all the others busy: do both at once. The conversion
  // does not change P.
  task_start(1, "Converting to decimal (writing the hex digits alongside)");
  fflush(stdout);
  bigfloat_t dec;
  bigfloat_new(dec);
  #pragma omp taskgroup
  {
    #pragma omp task shared(out, hex_seconds, P, output_len)
    {
      double start = wall_clock();
      size_t hex_len = bigfloat_to_string(out, P, output_len, 16);
      dump_to_file("e-hex.txt", out, hex_len);
      hex_seconds = wall_clock() - start;
    }
    bigfloat_radix(dec, P);
  }
  task_end(1);
  printf("  Hex digits written meanwhile [%f seconds]\n", hex_seconds);

  task_start(1, "Writing decimal digits");
  len = bigfloat_to_string(out, dec, output_len, 10);
  dump_to_file("e.txt", out, len);
  bigfloat_free(P);
  bigfloat_free(dec);
  free(out);
  task_end(1);
}

// Cores of the machine, without the second thread of each. The transforms keep
// the execution units of a core busy already, so the extra threads of SMT only
// add memory traffic and spinning: on 8 cores with 16 threads 100M digits take
// 14% longer and twice the CPU time. 0 if it cannot be found out.
static int physical_cores(void) {
#ifdef __linux__
  cpu_set_t allowed;
  if(sched_getaffinity(0, sizeof(allowed), &allowed) != 0) {
    return 0;
  }

  int cores = 0;
  for(int cpu = 0; cpu < CPU_SETSIZE; cpu++) {
    if(!CPU_ISSET(cpu, &allowed)) {
      continue;
    }

    // The siblings sharing this core: "0,8" or "0-1". The lowest one stands for it.
    char path[128];
    snprintf(path, sizeof(path), "/sys/devices/system/cpu/cpu%d/topology/thread_siblings_list", cpu);
    FILE *file = fopen(path, "r");
    int first = cpu;
    if(file) {
      if(fscanf(file, "%d", &first) != 1) {
        first = cpu;
      }
      fclose(file);
    }

    // (or this one, if the lowest is not ours to use)
    if(first == cpu || first < 0 || first >= CPU_SETSIZE || !CPU_ISSET(first, &allowed)) {
      cores++;
    }
  }
  return cores;
#else
  return 0;
#endif
}

// Large buffers are allocated and freed all the time. By default glibc hands
// them back to the system every time, and mapping and zeroing the pages again
// takes a tenth of the run time. Keep them instead, which needs up to a fifth
// more memory: only if there is plenty of it.
static void keep_memory_mapped(size_t digits) {
#ifdef __GLIBC__
  double needed   = 14.0 * digits; // bytes, generously
  double physical = (double)sysconf(_SC_PHYS_PAGES) * sysconf(_SC_PAGE_SIZE);

  if(needed < physical / 2) {
    mallopt(M_MMAP_MAX, 0);
    mallopt(M_TRIM_THRESHOLD, -1);
    mallopt(M_ARENA_MAX, 1);
    mallopt(M_TOP_PAD, 256 << 20);
  }
#endif
}

int main(int argc, char *argv[]) {
  if(argc != 2) {
    printf("Usage %s <number of digits> - Computes Eulers constant\n", argv[0]);
    exit(0);
  }

#ifdef DEBUG
  omp_set_num_threads(1);
#endif

  // Only a plain positive number. strtoull alone would accept "1e6" as 1 and
  // wrap "-5" around.
  char *end;
  errno = 0;
  size_t digits = strtoull(argv[1], &end, 10);
  if(!isdigit((unsigned char)argv[1][0]) || *end != '\0' || errno != 0 || digits == 0) {
    fprintf(stderr, "Invalid number of digits: '%s'\n", argv[1]);
    exit(1);
  }

  //  Size the twiddle tables for the largest product: one and a half times the
  //  working precision of digits/9 words (in the division and in the top level
  //  of the radix conversion).
  size_t p       = digits / 9 + 2;
  size_t fft_len = fft_mul_length(p + p/2 + 16);

  keep_memory_mapped(digits);

  // One thread per core, unless the user said otherwise
  if(getenv("OMP_NUM_THREADS") == NULL) {
    int cores = physical_cores();
    if(cores > 0) {
      omp_set_num_threads(cores);
    }
  }

  printf("Configuration:\n");
  printf("Digits:           %ld\n", digits);
  printf("Threads:          %d\n", omp_get_max_threads());
  printf("CPU Features:     Using AVX\n");
  printf("Output File:      ./e.txt\n");
  printf("Max FFT required: %ld\n", fft_len);
  printf("\n");

  task_start(0, "Starting calculation");

  // One team for the whole computation. A single thread runs the program, the
  // others pick up the tasks it creates.
  #pragma omp parallel
  #pragma omp single
  {
    task_start(1, "Precomputing twiddle factors");
    fft_ensure_table(fft_len);
    task_end(1);

    // Calculate e
    e(digits);

    task_start(1, "Deallocating twiddle factors");
    fft_free_table();
    task_end(1);
  }

  task_end(0);
}
