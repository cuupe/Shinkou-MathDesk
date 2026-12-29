#ifndef MATRIX_H
#define MATRIX_H
#include <stddef.h>
#define MAT_MAX 128
const char *matrix_cpu(void);
void matrix_init(void);
/* c += a*b where a is m by k, b is k by n, all row-major. */
void matrix_madd(double *c,const double *a,const double *b,int m,int k,int n);
int matrix_run(const char *op,const char *a,const char *b,char *out,size_t cap,char *err);
int matrix_run_steps(const char *op,const char *a,const char *b,char *out,size_t cap,char *err,char *steps,size_t steps_cap);
/* Runs exact rational matrix arithmetic (up to 16x16) when inputs are exact rationals without overflow;
   fills exact_out (exact fractions), approx_out (clean decimals), and exact-fraction step log.
   Falls back seamlessly to double/AVX2 engine if inputs overflow or exceed 16x16. */
int matrix_run_exact_steps(const char *op,const char *a,const char *b,char *exact_out,size_t ecap,char *approx_out,size_t acap,char *err,char *steps,size_t steps_cap);
#endif
