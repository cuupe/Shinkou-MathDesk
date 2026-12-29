#ifndef MD_HP_H
#define MD_HP_H
#include "calc.h"
#include "../vendor/mpdec/mpdecimal.h"
#include <stdint.h>
/* All calls return owned values. Never modify or free arguments. All operations
   set h->err (first error) and propagate nulls; hp_drop is null-safe.
   Intermediate precision is digits+guard. Each call is local to one worker. */
typedef struct { mpd_t *r,*i; } HVal;
typedef HVal *H;
typedef struct { mpd_context_t ctx; int digits,guard; char err[ERRLEN]; mpd_t *pi; } HP;
int hp_init(HP *h,int digits,int guard);
void hp_end(HP *h);
void hp_drop(H x);
H hp_copy(HP *h,H a);
H hp_int(HP *h,int32_t n);
H hp_str(HP *h,const char *real,const char *imag);
H hp_pi(HP *h);
H hp_neg(HP *h,H a);
H hp_add(HP *h,H a,H b);
H hp_sub(HP *h,H a,H b);
H hp_mul(HP *h,H a,H b);
H hp_div(HP *h,H a,H b);
H hp_pow(HP *h,H a,H b);
/* sin cos tan sinh cosh tanh exp ln sqrt abs arg conj re im atan asin acos log10 */
H hp_fn(HP *h,const char *name,H a);
int hp_zero(H a);
int hp_real(H a);
int hp_fmt(HP *h,H a,int digits,char *dst,size_t cap); /* rounded output */
#endif
