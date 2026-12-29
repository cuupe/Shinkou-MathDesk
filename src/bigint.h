#ifndef MD_BIGINT_H
#define MD_BIGINT_H
#include <stddef.h>
#include <stdint.h>

/* Bump-allocated arena with memory and step budgets.
   Every allocation is freed in one shot by ra_destroy. */
typedef struct RASlab {
    struct RASlab *next;
    size_t used, cap;
    uint64_t align;
    unsigned char data[];
} RASlab;

typedef struct {
    RASlab *head;
    size_t total_bytes, max_bytes;
    int64_t steps, max_steps;
    int aborted;
} RischArena;

void ra_init(RischArena *a, size_t max_bytes, int64_t max_steps);
void ra_destroy(RischArena *a);
void *ra_alloc(RischArena *a, size_t bytes);
void *ra_calloc(RischArena *a, size_t count, size_t elem_size);
int ra_tick(RischArena *a, int64_t cost);

/* Arbitrary-precision signed integer.
   Inline 2-limb SSO fits |n| < 2^64 with zero arena allocation.
   Larger integers store immutable limbs in RischArena. */
typedef struct {
    int sign;           /* -1, 0, +1 */
    int len;            /* 0 iff sign == 0 */
    uint32_t sso[2];
    const uint32_t *d;  /* NULL iff len <= 2 */
} BigInt;

typedef struct {
    BigInt num;         /* signed; 0 => den = 1 */
    BigInt den;         /* always > 0, gcd(|num|, den) = 1 */
} BigQ;

static inline const uint32_t *bi_limbs(const BigInt *a) {
    return a->d ? a->d : a->sso;
}

BigInt bi_zero(void);
BigInt bi_one(void);
BigInt bi_from_i64(int64_t v);
BigInt bi_from_u64(uint64_t v);
BigInt bi_from_str(RischArena *a, const char *s, int *ok);
int bi_to_str(RischArena *a, BigInt v, char *buf, size_t cap);

int bi_is_zero(BigInt a);
int bi_is_one(BigInt a);
int bi_is_neg_one(BigInt a);
int bi_fits_i64(BigInt a, int64_t *out);
int bi_fits_u64(BigInt a, uint64_t *out);
int bi_cmp_abs(BigInt a, BigInt b);
int bi_cmp(BigInt a, BigInt b);
int bi_eq(BigInt a, BigInt b);
int bi_bitlen(BigInt a);

BigInt bi_neg(BigInt a);
BigInt bi_abs(BigInt a);
BigInt bi_add(RischArena *a, BigInt x, BigInt y);
BigInt bi_sub(RischArena *a, BigInt x, BigInt y);
BigInt bi_mul(RischArena *a, BigInt x, BigInt y);
BigInt bi_mul_u32(RischArena *a, BigInt x, uint32_t m);
void bi_divmod(RischArena *a, BigInt x, BigInt y, BigInt *q, BigInt *r);
BigInt bi_div(RischArena *a, BigInt x, BigInt y);
BigInt bi_mod(RischArena *a, BigInt x, BigInt y);
BigInt bi_gcd(RischArena *a, BigInt x, BigInt y);
BigInt bi_lcm(RischArena *a, BigInt x, BigInt y);
BigInt bi_pow(RischArena *a, BigInt base, int exp);
uint32_t bi_mod_u32(BigInt x, uint32_t p);
int bi_is_perfect_square(RischArena *a, BigInt n, BigInt *root_out);
int bi_is_perfect_power(RischArena *a, BigInt n, int k, BigInt *root_out);

/* Exact reduced rational arithmetic (never overflows). */
BigQ bq_zero(void);
BigQ bq_one(void);
BigQ bq_from_i64(int64_t n);
BigQ bq_from_frac(RischArena *a, int64_t n, int64_t d);
BigQ bq_make(RischArena *a, BigInt num, BigInt den);
BigQ bq_from_literal(RischArena *a, const char *s, int *ok);
int bq_fmt(RischArena *a, BigQ q, char *buf, size_t cap);

int bq_is_zero(BigQ q);
int bq_is_one(BigQ q);
int bq_is_neg_one(BigQ q);
int bq_is_int(BigQ q);
int bq_to_i64(BigQ q, int64_t *out);
int bq_eq(BigQ x, BigQ y);
int bq_cmp(RischArena *a, BigQ x, BigQ y);

BigQ bq_neg(BigQ x);
BigQ bq_abs(BigQ x);
BigQ bq_inv(RischArena *a, BigQ x);
BigQ bq_add(RischArena *a, BigQ x, BigQ y);
BigQ bq_sub(RischArena *a, BigQ x, BigQ y);
BigQ bq_mul(RischArena *a, BigQ x, BigQ y);
BigQ bq_div(RischArena *a, BigQ x, BigQ y);
BigQ bq_pow(RischArena *a, BigQ base, int exp);

/* Exact BigQ linear algebra.
   Matrix is stored row-major: mat[r * cols + c].
   bq_rref transforms mat in place to RREF, returning rank,
   and stores pivot column index for each pivot row in piv_col[0..rank-1]. */
int bq_rref(RischArena *a, BigQ *mat, int rows, int cols, int *piv_col);
/* Solve A * x = b (A is rows x ncols, b is length rows).
   Returns 1 if consistent (writing one solution into x[0..ncols-1]),
   0 if inconsistent, -1 if arena aborted. */
int bq_solve_linear(RischArena *a, const BigQ *A, const BigQ *b, int rows, int ncols, BigQ *x);
/* Compute basis of nullspace of A (rows x ncols).
   Returns nullity k (>=0), storing k basis vectors (each length ncols) in
   basis[i * ncols + j] (caller allocates at least ncols * ncols BigQs).
   Returns -1 if arena aborted. */
int bq_nullspace(RischArena *a, const BigQ *A, int rows, int ncols, BigQ *basis);

#endif
