#include <malloc.h>
#include <string.h>
#include "bigfloat.h"
#include "xalloc.h"

void bigfloat_top(bigfloat_t view, const bigfloat_t x, size_t words) {
  size_t drop = x->len > words ? x->len - words : 0;
  view->coef = x->coef + drop;
  view->len  = x->len - drop;
  view->exp  = x->exp + drop;
  view->sign = x->sign;
}

void bigfloat_copy(bigfloat_t target, const bigfloat_t source) {
  bigfloat_free(target);

  target->exp  = source->exp;
  target->sign = source->sign;
  target->len  = source->len;
  target->coef = (uint32_t*) xmalloc(target->len*sizeof(uint32_t));
  memcpy(target->coef, source->coef, sizeof(uint32_t)*target->len);
}
