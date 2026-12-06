#define _USE_MATH_DEFINES
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h> // abort

//  SIMD
#include <malloc.h>
#include <pmmintrin.h>
#include <string.h>

#include "fft.h"
#include "bigfloat.h"

size_t int_to_str(uint32_t val, char* str) {
  static const char hex[] = "0123456789abcdef";
  for (int i=7;i>=0;i--){
    str[i] = hex[val % 16];
    val /= 16;
  }
  return 8;
}

// "000102...99"
static const char digit_pairs[201] =
  "0001020304050607080910111213141516171819"
  "2021222324252627282930313233343536373839"
  "4041424344454647484950515253545556575859"
  "6061626364656667686970717273747576777879"
  "8081828384858687888990919293949596979899";

size_t int_to_str10(uint32_t val, char* str) {
  for (int i=7;i>0;i-=2){ // two digits at a time
    uint32_t rest = val / 100;
    memcpy(str+i, digit_pairs + 2*(val - 100*rest), 2);
    val = rest;
  }
  str[0] = '0' + val % 10;
  return 9;
}

// Skipps leading zeros
size_t int_to_str_trimmed(uint32_t val, char* str) {
  if(val == 2) {
    str[0] = '2';
    return 1;
  } else {
    fprintf(stderr, "Not implemented\n");
    abort();
  }
}

size_t int_to_str_trimmed10(uint32_t val, char* str) {
  // FIXME
  if(val == 2) {
    str[0] = '2';
    return 1;
  } else {
    fprintf(stderr, "Not implemented\n");
    abort();
  }
}

// Returns length of string, fills char* string with value
size_t bigfloat_to_string(char* string, const bigfloat_t value, size_t digits, int base) {
  char* initial_string = string;
  if(value->len == 0) {
    string[0] = '0';
    string[1] = '\0';
    return 1;
  }

  int mag = value->len + value->exp;

  size_t c = value->len-1;

  if(mag == 1) {
    if(base == 10) {
      string += int_to_str_trimmed10(value->coef[c], string);
    } else {
      string += int_to_str_trimmed(value->coef[c], string);
    }
  }

  *string++ = '.';

  // Fraction words to print: enough for `digits` decimal places. In base 16
  // (8 digits per word instead of 9) the same words cover the same precision.
  size_t words = (digits + 8) / 9;
  size_t min_c = c > words ? c - words : 0;

  // The words from c-1 downwards, as many as it takes to reach `digits`. Every
  // word has the same width, so they can be printed in any order.
  size_t width   = base == 10 ? 9 : 8;
  size_t written = string - initial_string;
  size_t count   = 0;
  if(written < digits) {
    count = (digits - written + width - 1) / width;
  }
  if(count > c - min_c) {
    count = c - min_c;
  }

  #pragma omp taskloop if(count > 10000)
  for(size_t i = 0; i < count; i++) {
    if(base == 10) {
      int_to_str10(value->coef[c-1-i], string + i*width);
    } else {
      int_to_str(value->coef[c-1-i], string + i*width);
    }
  }
  string += count * width;

  *string++ = '\0';

  // Truncate if required
  if(string - initial_string > digits) {
    initial_string[digits+1] = '\0';
    return digits-1;
  }

  return string - initial_string-1;
}

