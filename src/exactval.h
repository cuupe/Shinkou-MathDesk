#ifndef MD_EXACTVAL_H
#define MD_EXACTVAL_H
#include <stddef.h>
#include <stdint.h>

/* Exact 64-bit signed rational p / q (q > 0, gcd(|p|, q) = 1). */
typedef struct {
    int64_t p;
    int64_t q;
} ERat;

int  erat_make(int64_t p, int64_t q, ERat *out);
int  erat_add(ERat a, ERat b, ERat *out);
int  erat_sub(ERat a, ERat b, ERat *out);
int  erat_mul(ERat a, ERat b, ERat *out);
int  erat_div(ERat a, ERat b, ERat *out);
int  erat_pow(ERat a, int64_t exp, ERat *out);
int  erat_parse_literal(const char *s, ERat *out); /* parses integer, decimal "0.25", or fraction "3/4" */
void erat_fmt(ERat r, char *buf, size_t cap);
double erat_to_double(ERat r);

/* Simplify sqrt(p/q) for positive rational p/q:
   Writes exact string ("3/2", "sqrt(2)", "2*sqrt(3)/5", "sqrt(326)/2").
   Sets *is_rat = 1 if sqrt(p/q) is rational, 0 if irrational radical. */
int exact_simplify_sqrt_rat(ERat r, char *buf, size_t cap, int *is_rat);

/* Exact scalar evaluation result */
typedef struct {
    int ok;              /* 1 if an exact algebraic / symbolic value was proven */
    int is_rational;     /* 1 if exact value is a rational number p/q (or integer) */
    ERat rat;            /* valid when is_rational == 1 */
    double val;          /* high-accuracy double value */
    char exact[256];     /* canonical parseable exact form: "10/21", "sqrt(2)/2", "19/2 + sqrt(2)", "pi/4" */
    char approx[64];     /* clean 15-digit decimal form */
} ExactVal;

/* Algebraically exact evaluator for real expressions with optional x, y, z constant strings.
   Supports exact rationals, integers, decimals, quadratic surds (a + b*sqrt(d)),
   rational multiples of pi/e/ln(2), exact special trig/inverse-trig angles, exact comb/perm/binom/binomcdf,
   exact log2/log10/ln/exp identities, and exact normal/t symmetry points. */
int exact_eval_expr(const char *expr, const char *xs, const char *ys, const char *zs, ExactVal *out);

/* Exact recognition of a double value against rational multiples of classical constants (pi, e, ln(2), sqrt(2), sqrt(3), ...).
   Only used when an independent exact formula/check confirms it (e.g., definite integrals, limits, series). */
int exact_recognize_const(double v, char *sym, size_t cap, int *is_rational);

/* Exact complex evaluation result (Gaussian rational a + b*i or exact pi/sqrt(d) components). */
typedef struct {
    int ok;
    int is_rational;     /* 1 if both real & imag parts are exact rationals */
    char exact[256];     /* e.g. "1/5 + (3/5)*i", "pi*i", "1/2 + (sqrt(3)/2)*i" */
    char mod_exact[128]; /* e.g. "sqrt(10)/5", "5" */
    char arg_exact[128]; /* e.g. "pi/4", "-pi/2", "" if not special angle */
    double re, im;
} ExactComplex;

int exact_eval_complex(const char *expr, const char *z_s, ExactComplex *out);

#endif
