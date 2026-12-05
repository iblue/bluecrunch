#include <math.h>
#include <stdint.h>
#include <string.h>
#include <malloc.h>
#include "bigfloat.h"
#include "xalloc.h"


void bigfloat_floor(bigfloat_t target) {
  if(target->coef == NULL) {
    return;
  }

  if(target->exp >= 0) {
    return;
  }

  size_t shift = -target->exp;

  // Nothing left above the point
  if(shift >= target->len) {
    bigfloat_zero(target);
    return;
  }

  target->len -= shift;
  target->exp = 0;
  memmove(target->coef, target->coef+shift, sizeof(uint32_t)*target->len);
  target->coef = (uint32_t*) xrealloc(target->coef, sizeof(uint32_t)*target->len);
}
