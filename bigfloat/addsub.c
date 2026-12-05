#define _USE_MATH_DEFINES
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

//  SIMD
#include <malloc.h>
#include <pmmintrin.h>
#include <string.h>

#include "bigfloat.h"
#include "xalloc.h"

#define max(a,b) ({ __typeof__(a) _a = (a); __typeof__(b) _b = (b); _a > _b ? _a : _b; })
#define min(a,b) ({ __typeof__(a) _a = (a); __typeof__(b) _b = (b); _a < _b ? _a : _b; })

// Gets word at a given magnitude if set.
uint32_t _bigfloat_word_at(const bigfloat_t target, int64_t mag) {
  if (mag < target->exp) {
    return 0;
  }

  if (mag >= target->exp + (int64_t)target->len) {
    return 0;
  }

  return target->coef[(size_t)(mag - target->exp)];
}

// Compares the absolute values of a and b. Returns:
//  1 if the absolute of a is bigger
// -1 if the absolute of b is bigger
//  0 if the absolutes are equal
int _bigfloat_ucmp(const bigfloat_t a, const bigfloat_t b) {
  // Zero has no words, so its exponent says nothing about its size
  if (a->len == 0 || b->len == 0) {
    return (a->len != 0) - (b->len != 0);
  }

  int64_t a_mag = a->exp + a->len;
  int64_t b_mag = b->exp + b->len;

  if (a_mag > b_mag) {
    return 1;
  }

  if (a_mag < b_mag) {
    return -1;
  }

  int64_t mag = a_mag;

  while(mag >= a->exp || mag >= b->exp) {
    uint32_t a_word = _bigfloat_word_at(a, mag);
    uint32_t b_word = _bigfloat_word_at(b, mag);

    if (a_word < b_word) {
      return -1;
    }

    if (a_word > b_word) {
      return 1;
    }

    mag--;
  }

  return 0;
}

// Word positions covered by a and b: [bot, top). A zero has no words, so its
// exponent takes no part.
static void _bigfloat_span(const bigfloat_t a, const bigfloat_t b, int64_t *top, int64_t *bot) {
  const _bigfloat_struct *x = a->len ? a : b;
  const _bigfloat_struct *y = b->len ? b : a;

  *top = max(x->exp + (int64_t)x->len, y->exp + (int64_t)y->len);
  *bot = min(x->exp, y->exp);
}

void _bigfloat_uadd(bigfloat_t target, const bigfloat_t a, const bigfloat_t b, size_t p) {
  int64_t top, bot;
  _bigfloat_span(a, b, &top, &bot);

  //  Target length
  int64_t TL = top - bot;

  if (p == 0) {
    //  Default value. No trunction.
    p = (size_t)TL;
  } else {
    //  Increase precision
    p += BIGFLOAT_EXTRA_PRECISION;
  }

  //  Perform precision truncation.
  if (TL > (int64_t)p){
    bot = top - p;
    TL = p;
  }

  //  Allocate mantissa. Always a new one: the target may be one of the operands,
  //  which have to stay intact while the result is built.
  uint32_t *coef = (uint32_t*) xmalloc(sizeof(uint32_t)*(TL + 1));

  //  Add
  int64_t start = bot;
  uint32_t carry = 0;
  for (size_t c = 0; bot < top; bot++, c++){
    uint64_t word = (uint64_t)_bigfloat_word_at(a, bot) +
      (uint64_t)_bigfloat_word_at(b, bot) + (uint64_t)carry;
    carry = 0;
    if (word >= 0x100000000){
      word -= 0x100000000;
      carry = 1;
    }
    coef[c] = word;
  }

  //  Compute basic fields.
  target->sign  = a->sign;
  free(target->coef);
  target->coef  = coef;
  target->exp   = start;
  target->len   = (uint32_t)TL;

  //  Carry out
  if (carry != 0) {
    target->coef[target->len++] = 1;
  }
}

void _bigfloat_usub(bigfloat_t target, const bigfloat_t a, const bigfloat_t b, size_t p) {
    int64_t top, bot;
    _bigfloat_span(a, b, &top, &bot);

    //  Truncate precision
    int64_t TL = top - bot;

    if (p == 0) {
        //  Default value. No trunction.
        p = (size_t)TL;
    } else {
        //  Increase precision
        p += BIGFLOAT_EXTRA_PRECISION;
    }

    if (TL > (int64_t)p){
        bot = top - p;
        TL = p;
    }

    //  Always a new mantissa, see _bigfloat_uadd
    uint32_t *coef = (uint32_t*) xmalloc(sizeof(uint32_t)*(TL + 1));

    //  Subtract
    int64_t start = bot;
    int32_t carry = 0;
    for (size_t c = 0; bot < top; bot++, c++) {
        int64_t word = (int64_t)_bigfloat_word_at(a, bot) -
          (int64_t)_bigfloat_word_at(b, bot) - (int64_t)carry;
        carry = 0;
        if (word < 0){
            word += 0x100000000;
            carry = 1;
        }
        coef[c] = word;
    }

    //  Compute basic fields.
    target->sign = a->sign;
    free(target->coef);
    target->coef = coef;
    target->exp  = start;
    target->len  = (uint32_t)TL;

    //  Strip leading zeros
    while (target->len > 0 && target->coef[target->len - 1] == 0) {
      target->len--;
    }

    if (target->len == 0) {
      bigfloat_zero(target);
    }
}

void bigfloat_add(bigfloat_t target, const bigfloat_t a, const bigfloat_t b, size_t p) {
    //  Addition

    //  The target precision is p.
    //  If (p = 0), then no truncation is done. The entire operation is done
    //  at maximum precision with no data loss.

    //  Same sign. Add.
    if (a->sign == b->sign) {
      _bigfloat_uadd(target, a, b, p);
    } else { // Differing signs. Subtract.
      //  this > x
      if (_bigfloat_ucmp(a, b) > 0) {
        _bigfloat_usub(target, a, b, p);
      } else { //  this < x
        _bigfloat_usub(target, b, a, p); // takes the sign of b
      }
    }

  #ifdef DEBUG
  printf("add a+b = t\n");
  bigfloat_print("a", a);
  bigfloat_print("b", b);
  bigfloat_print("t", target);
  #endif
}

void bigfloat_sub(bigfloat_t target, const bigfloat_t a, const bigfloat_t b, size_t p) {
  //  Subtraction

  //  The target precision is p.
  //  If (p = 0), then no truncation is done. The entire operation is done
  //  at maximum precision with no data loss.

  //  Different sign. Add.
  if (a->sign != b->sign) {
    _bigfloat_uadd(target, a, b, p);
  } else { // Differing signs. Subtract.
    //  this > x
    if (_bigfloat_ucmp(a, b) > 0) {
      _bigfloat_usub(target, a, b, p);
    } else { //  this < x
      _bigfloat_usub(target, b, a, p);
      bigfloat_neg(target);
    }
  }

  #ifdef DEBUG
  printf("sub a-b = t\n");
  bigfloat_print("a", a);
  bigfloat_print("b", b);
  bigfloat_print("t", target);
  #endif
}
