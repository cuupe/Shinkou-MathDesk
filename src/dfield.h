#ifndef MD_DFIELD_H
#define MD_DFIELD_H
#include "bigint.h"

#define DF_MAX_LEVELS 32

typedef enum {
    DF_Q = 0,         /* Level 0: Q */
    DF_CONST_TRANS,   /* Transcendental constant parameter (y, z, pi, e, ...), D = 0 */
    DF_CONST_ALG,     /* Algebraic constant (i, sqrt(d), ...), D = 0 */
    DF_VAR,           /* Base integration variable x, Dx = 1 */
    DF_LOG,           /* Logarithmic extension t = ln(u), Dt = Du/u in F_{L-1} */
    DF_EXP,           /* Hyperexponential extension t = exp(v), Dt = eta*t, eta = Dv in F_{L-1} */
    DF_ALG            /* Algebraic extension M(t) = 0, M monic irreducible in F_{L-1}[t] */
} DFKind;

typedef struct DFElem DFElem;
typedef struct DPoly DPoly;

/* Univariate polynomial in t_level with coefficients in F_{level-1}.
   deg == -1 represents the zero polynomial. */
struct DPoly {
    int level;
    int deg;
    DFElem *c;
};

/* Element of F_level.
   level == 0: rational q.
   level > 0, transcendental: reduced fraction num/den (den monic, gcd(num,den)=1).
   level > 0, algebraic: polynomial num of deg < deg(minpoly); den unused. */
struct DFElem {
    int level;
    BigQ q;
    DPoly num;
    DPoly den;
};

typedef struct {
    DFKind kind;
    char name[64];
    char expr_str[512];
    DFElem arg;       /* DF_LOG: u in F_{L-1}; DF_EXP: v in F_{L-1} */
    DFElem dt;        /* DF_LOG: Du/u in F_{L-1}; DF_EXP: eta=Dv in F_{L-1}; DF_ALG: Dt in F_L */
    DPoly minpoly;    /* DF_CONST_ALG / DF_ALG: monic irreducible in F_{L-1}[t_L] */
    int abslog;       /* DF_LOG: whether original used ln(abs(u)) */
    int is_imag_exp;  /* DF_EXP: 1 if exponent is i * real_expr */
    int is_atan_log;  /* DF_LOG: 1 if constructed from atan(...) */
    int is_complex_exp; /* DF_CONST_TRANS: 1 if exp(re_arg + i*im_arg) */
    char re_arg[192];
    char im_arg[192];
} DFGen;

typedef struct {
    RischArena *ar;
    int nlevels;      /* 1 + number of adjoined generators */
    int var_level;    /* level of DF_VAR (0 if not yet added; levels < var_level have D=0) */
    int imag_level;   /* level of i (i^2 + 1 = 0), 0 if not adjoined */
    DFGen gen[DF_MAX_LEVELS];
} DFTower;

/* Square-free factor item */
typedef struct {
    DPoly poly;
    int mult;
} DFSqFreeItem;

/* Bivariate polynomial in (c, t) over K = F_{base_level}:
   stored as polynomial in t whose coefficients are univariate polynomials in c (over K). */
typedef struct {
    int base_level;
    int deg;          /* -1 for zero */
    DFElem *c;        /* coeffs in F_{base_level} of polynomial in parameter c */
} DParamPoly;         /* element of K[c] */

typedef struct {
    int base_level;
    int deg_t;        /* -1 for zero */
    DParamPoly *c;    /* c[j] in K[c] is coeff of t^j */
} DBiPoly;            /* element of K[c][t] */

/* Univariate polynomial over Q (for exact Q[z] factoring & integer root finding) */
typedef struct {
    int deg;
    BigQ *c;
} BQPoly;

/* Tower lifecycle */
void df_tower_init(DFTower *T, RischArena *ar);
int df_is_alg_level(const DFTower *T, int L);
int df_is_const_level(const DFTower *T, int L);
int df_add_const_trans(DFTower *T, const char *name, const char *expr_str);
int df_add_const_alg(DFTower *T, const char *name, const char *expr_str, DPoly minpoly);
int df_add_imag(DFTower *T);
int df_add_var(DFTower *T, const char *name);
int df_add_log(DFTower *T, const char *name, const char *expr_str, DFElem u, DFElem dt, int abslog);
int df_add_exp(DFTower *T, const char *name, const char *expr_str, DFElem v, DFElem eta);
int df_add_alg(DFTower *T, const char *name, const char *expr_str, DPoly minpoly);

/* Field element constructors & predicates */
DFElem df_zero(const DFTower *T, int L);
DFElem df_one(const DFTower *T, int L);
DFElem df_from_q(const DFTower *T, int L, BigQ q);
DFElem df_from_i64(const DFTower *T, int L, int64_t v);
DFElem df_gen(const DFTower *T, int L);
DFElem df_from_poly(const DFTower *T, int L, DPoly p);
DFElem df_from_frac(const DFTower *T, int L, DPoly num, DPoly den);

int df_is_zero(DFElem a);
int df_is_one(DFElem a);
int df_eq(const DFTower *T, DFElem a, DFElem b);
int df_is_poly(const DFTower *T, DFElem a);

/* Lifting and lowering across tower levels */
DFElem df_lift(const DFTower *T, DFElem a, int target_level);
int df_can_lower(const DFTower *T, DFElem a);
DFElem df_lower(const DFTower *T, DFElem a);
int df_project(const DFTower *T, DFElem a, int target_level, DFElem *out);
int df_is_const(const DFTower *T, DFElem a);
int df_to_q(const DFTower *T, DFElem a, BigQ *out);

/* Field arithmetic & derivation */
DFElem df_neg(const DFTower *T, DFElem a);
DFElem df_add(const DFTower *T, DFElem a, DFElem b);
DFElem df_sub(const DFTower *T, DFElem a, DFElem b);
DFElem df_mul(const DFTower *T, DFElem a, DFElem b);
DFElem df_inv(const DFTower *T, DFElem a);
DFElem df_div(const DFTower *T, DFElem a, DFElem b);
DFElem df_pow(const DFTower *T, DFElem a, int exp);
DFElem df_deriv(const DFTower *T, DFElem a);

/* Polynomial operations in F_{L-1}[t_L] */
DPoly dp_zero(int L);
DPoly dp_one(const DFTower *T, int L);
DPoly dp_const(const DFTower *T, int L, DFElem c);
DPoly dp_var(const DFTower *T, int L);
DPoly dp_trim(DPoly p);
int dp_is_zero(DPoly p);
int dp_is_one(DPoly p);
int dp_eq(const DFTower *T, DPoly a, DPoly b);
DFElem dp_lc(const DFTower *T, DPoly p);
DFElem dp_coeff(const DFTower *T, DPoly p, int i);

DPoly dp_neg(const DFTower *T, DPoly a);
DPoly dp_scale(const DFTower *T, DPoly a, DFElem s);
DPoly dp_monic(const DFTower *T, DPoly a);
DPoly dp_add(const DFTower *T, DPoly a, DPoly b);
DPoly dp_sub(const DFTower *T, DPoly a, DPoly b);
DPoly dp_mul(const DFTower *T, DPoly a, DPoly b);
DPoly dp_pow(const DFTower *T, DPoly a, int exp);
void dp_divrem(const DFTower *T, DPoly a, DPoly b, DPoly *q, DPoly *r);
DPoly dp_quo(const DFTower *T, DPoly a, DPoly b);
DPoly dp_rem(const DFTower *T, DPoly a, DPoly b);
int dp_divides(const DFTower *T, DPoly a, DPoly b, DPoly *q_out);
DPoly dp_gcd(const DFTower *T, DPoly a, DPoly b);
DPoly dp_lcm(const DFTower *T, DPoly a, DPoly b);
/* Extended GCD: g = u*a + v*b with g monic */
DPoly dp_xgcd(const DFTower *T, DPoly a, DPoly b, DPoly *u_out, DPoly *v_out);
/* Solve a*u + b*v = c with deg(u) < deg(b) when gcd(a,b)|c; returns 1 on success */
int dp_diophantine(const DFTower *T, DPoly a, DPoly b, DPoly c, DPoly *u_out, DPoly *v_out);

/* Polynomial derivations in F_{L-1}[t_L] */
DPoly dp_deriv_t(const DFTower *T, DPoly p);
DPoly dp_deriv_coeff(const DFTower *T, DPoly p);
DPoly dp_deriv_D(const DFTower *T, DPoly p);

/* Yun's square-free decomposition: returns count of factors (mult >= 1), monic */
int dp_sqfree(const DFTower *T, DPoly p, DFSqFreeItem **out);
/* Canonical normal/special split P = P_normal * P_special (Bronstein §3.5) */
void dp_split(const DFTower *T, DPoly p, DPoly *normal_out, DPoly *special_out);

/* K[c] and K[c][t] Subresultant Resultant (Collins/Brown/Loos, Cohen 3.3.7) */
DParamPoly dpp_zero(int base_level);
DParamPoly dpp_const(const DFTower *T, int base_level, DFElem a);
DParamPoly dpp_var(const DFTower *T, int base_level);
DParamPoly dpp_trim(DParamPoly p);
DParamPoly dpp_add(const DFTower *T, DParamPoly a, DParamPoly b);
DParamPoly dpp_sub(const DFTower *T, DParamPoly a, DParamPoly b);
DParamPoly dpp_mul(const DFTower *T, DParamPoly a, DParamPoly b);
void dpp_divrem(const DFTower *T, DParamPoly a, DParamPoly b, DParamPoly *q, DParamPoly *r);
DParamPoly dpp_gcd(const DFTower *T, DParamPoly a, DParamPoly b);
DParamPoly dpp_monic(const DFTower *T, DParamPoly a);
DParamPoly dpp_deriv(const DFTower *T, DParamPoly a);
int dpp_sqfree(const DFTower *T, DParamPoly p, DParamPoly **factors_out, int **mults_out);

/* Compute Res_t(B(t), A(t) - c * C(t)) in K[c] where A, B, C in F_base[t]. */
DParamPoly dp_rothstein_resultant(const DFTower *T, DPoly B, DPoly A, DPoly C);
/* General resultant Res_t(P(c, t), Q(c, t)) in K[c]. */
DParamPoly dbi_resultant(const DFTower *T, DBiPoly P, DBiPoly Q);

/* Dynamic-splitting GCD in (K[c]/(Q(c)))[t]:
   Splits Q(c) = prod Q_j(c) if needed and returns monic G_j(c, t) = gcd(B(t), A(t)-c*C(t)) mod Q_j(c).
   Returns number of pieces (or -1 on abort). */
typedef struct {
    DParamPoly Q;     /* monic factor of Q(c) in C[c] */
    DBiPoly G;        /* monic in t, coeffs reduced mod Q(c) */
} DSplitGCD;
int dp_modular_gcd_split(const DFTower *T, DPoly B, DPoly A, DPoly C, DParamPoly Q, DSplitGCD **out);

/* Exact linear algebra over Q and over C = F_{var_level-1} */
int df_solve_q_linear(const DFTower *T, int L, DFElem target, const DFElem *basis, int m, BigQ *coeffs_out);
int df_solve_c_linear(const DFTower *T, int L, DFElem target, const DFElem *basis, int m, DFElem *coeffs_out);
int df_c_nullspace(const DFTower *T, int L, const DFElem *vecs, int m, DFElem **basis_out);
int df_c_rref(const DFTower *T, int const_L, DFElem *mat, int rows, int cols, int *piv_col);
int df_c_solve_linear(const DFTower *T, int const_L, const DFElem *A, const DFElem *b, int rows, int ncols, DFElem *x);

/* Integer roots of R(z) in F_L[z] (extracts Q[z] GCD of components and finds all integer roots) */
int dpp_integer_roots(const DFTower *T, DParamPoly R, int positive_only, int **roots_out);

/* Exact univariate factorization over Q[x] (Cantor-Zassenhaus + Hensel + Zassenhaus) */
BQPoly bqp_zero(void);
BQPoly bqp_trim(BQPoly p);
BQPoly bqp_add(RischArena *ar, BQPoly a, BQPoly b);
BQPoly bqp_sub(RischArena *ar, BQPoly a, BQPoly b);
BQPoly bqp_mul(RischArena *ar, BQPoly a, BQPoly b);
void bqp_divrem(RischArena *ar, BQPoly a, BQPoly b, BQPoly *q, BQPoly *r);
BQPoly bqp_gcd(RischArena *ar, BQPoly a, BQPoly b);
BQPoly bqp_monic(RischArena *ar, BQPoly a);
BQPoly bqp_deriv(RischArena *ar, BQPoly a);
/* Factor monic/non-monic P in Q[x] into monic irreducible factors over Q (with multiplicities).
   Returns number of irreducible factors (or -1 on abort). */
int bqp_factor_q(RischArena *ar, BQPoly P, BQPoly **factors_out, int **mults_out);

/* Convert a DParamPoly whose coeffs lie in Q to BQPoly (returns 1 iff all coeffs in Q) */
int dpp_to_bqp(const DFTower *T, DParamPoly P, BQPoly *out);
DParamPoly bqp_to_dpp(const DFTower *T, int base_level, BQPoly P);

/* Formatting helper for debugging & step logs */
int df_fmt(const DFTower *T, DFElem a, char *buf, size_t cap);
int dp_fmt(const DFTower *T, DPoly p, char *buf, size_t cap);

#endif
