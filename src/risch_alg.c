/* Complete Algebraic & Mixed Risch Integration Engine:
   - Chebyshev's Theorem for Binomial Differentials x^m * (a + b*x^n)^p
   - Complete Genus-0 Algebraic Integration (linear-fractional n-th roots & arbitrary quadratic radicals)
   - Trager's Hyperelliptic Integration Algorithm (Algebraic Hermite Reduction, Reduction at Infinity,
     Abel-Chebyshev-Trager Continued Fraction Pell Solver, Good-Reduction Torsion Proof mod p1, p2,
     and Cantor's Algorithm in Mumford representation on Jac(y^2 = S(x)))
   - Mixed Algebraic-Transcendental RDE (f0 + f1 * R^(p/q) over C(x)(t_1,...,t_n)),
     Bijective Radical/Transcendental Pullbacks, and Inverse Trig Reductions. */
#include "risch_alg.h"
#include "risch.h"
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ==================== Shared Helpers ==================== */

static int replace_var_token(const char *src, char old_v, const char *new_expr, char *out, size_t cap) {
    size_t pos = 0, nl = strlen(new_expr);
    for (size_t i = 0; src[i]; i++) {
        if (src[i] == old_v && (!i || !isalpha((unsigned char)src[i - 1])) &&
            !isalpha((unsigned char)src[i + 1])) {
            if (pos + nl + 2 >= cap) return 0;
            out[pos++] = '(';
            memcpy(out + pos, new_expr, nl);
            pos += nl;
            out[pos++] = ')';
        } else {
            if (pos + 1 >= cap) return 0;
            out[pos++] = src[i];
        }
    }
    out[pos] = 0;
    return 1;
}

static int ast_equal(const Node *n, int i, int j) {
    if (i == j) return 1;
    if (!i || !j || n[i].op != n[j].op || n[i].depth != n[j].depth || strcmp(n[i].name, n[j].name))
        return 0;
    return ast_equal(n, n[i].a, n[j].a) && ast_equal(n, n[i].b, n[j].b) && ast_equal(n, n[i].c, n[j].c);
}

static int ast_const_bq(RischArena *ar, const Node *t, int idx, BigQ *out) {
    if (idx <= 0 || t[idx].mask) return 0;
    const Node *n = t + idx;
    if (n->op == NUM) { int ok = 0; *out = bq_from_literal(ar, n->name, &ok); return ok; }
    if (n->op == NEG) { BigQ a; if (!ast_const_bq(ar, t, n->a, &a)) return 0; *out = bq_neg(a); return 1; }
    if (n->op == ADD || n->op == SUB || n->op == MUL || n->op == DIV || n->op == POWER) {
        BigQ a, b;
        if (!ast_const_bq(ar, t, n->a, &a) || !ast_const_bq(ar, t, n->b, &b)) return 0;
        if (n->op == ADD) { *out = bq_add(ar, a, b); return !ar->aborted; }
        if (n->op == SUB) { *out = bq_sub(ar, a, b); return !ar->aborted; }
        if (n->op == MUL) { *out = bq_mul(ar, a, b); return !ar->aborted; }
        if (n->op == DIV) { if (bq_is_zero(b)) return 0; *out = bq_div(ar, a, b); return !ar->aborted; }
        int64_t e = 0;
        if (!bq_to_i64(b, &e) || e < -128 || e > 128) return 0;
        *out = bq_pow(ar, a, (int)e);
        return !ar->aborted;
    }
    return 0;
}

static int ast_parse_qx(const DFTower *T, int Lx, const Node *t, int idx, int var, DFElem *out) {
    if (idx <= 0) return 0;
    const Node *n = t + idx;
    if (n->mask & ~(1 << var)) return 0;
    if (!n->mask) {
        BigQ q;
        if (!ast_const_bq(T->ar, t, idx, &q)) return 0;
        *out = df_from_q(T, Lx, q);
        return !T->ar->aborted;
    }
    if (n->op == X + var) { *out = df_gen(T, Lx); return 1; }
    if (n->op == NEG) { DFElem a; if (!ast_parse_qx(T, Lx, t, n->a, var, &a)) return 0; *out = df_neg(T, a); return 1; }
    if (n->op == ADD || n->op == SUB || n->op == MUL || n->op == DIV) {
        DFElem a, b;
        if (!ast_parse_qx(T, Lx, t, n->a, var, &a) || !ast_parse_qx(T, Lx, t, n->b, var, &b)) return 0;
        if (n->op == ADD) *out = df_add(T, a, b);
        else if (n->op == SUB) *out = df_sub(T, a, b);
        else if (n->op == MUL) *out = df_mul(T, a, b);
        else { if (df_is_zero(b)) return 0; *out = df_div(T, a, b); }
        return !T->ar->aborted;
    }
    if (n->op == POWER) {
        BigQ e; int64_t k = 0;
        if (!ast_const_bq(T->ar, t, n->b, &e) || !bq_to_i64(e, &k) || k < -64 || k > 64) return 0;
        DFElem a;
        if (!ast_parse_qx(T, Lx, t, n->a, var, &a)) return 0;
        if (k <= 0 && df_is_zero(a)) return 0;
        *out = df_pow(T, a, (int)k);
        return !T->ar->aborted;
    }
    return 0;
}

/* ==================== 1. Chebyshev's Binomial Differential Decision Procedure ==================== */
/* Matches c * x^m * (a + b*x^n)^p with c, a, b in Q*, m, n, p in Q, n != 0, p not in Z. */
typedef struct {
    BigQ coeff, m, a, b, n, p;
    int has_binom;
} BinomForm;

static int parse_binom_factor(RischArena *ar, const Node *t, int idx, int var, BigQ mult_exp, BinomForm *bf) {
    const Node *nd = t + idx;
    if (!nd->mask) {
        BigQ q;
        if (!ast_const_bq(ar, t, idx, &q)) return 0;
        int64_t e = 0;
        if (bq_to_i64(mult_exp, &e) && e >= -32 && e <= 32) {
            if (e <= 0 && bq_is_zero(q)) return 0;
            bf->coeff = bq_mul(ar, bf->coeff, bq_pow(ar, q, (int)e));
            return !ar->aborted;
        }
        return 0;
    }
    if (nd->op == X + var) {
        bf->m = bq_add(ar, bf->m, mult_exp);
        return !ar->aborted;
    }
    if (nd->op == NEG) {
        int64_t e = 0;
        if (!bq_to_i64(mult_exp, &e)) return 0;
        if (e & 1) bf->coeff = bq_neg(bf->coeff);
        return parse_binom_factor(ar, t, nd->a, var, mult_exp, bf);
    }
    if (nd->op == MUL || nd->op == DIV) {
        BigQ eb = nd->op == DIV ? bq_neg(mult_exp) : mult_exp;
        return parse_binom_factor(ar, t, nd->a, var, mult_exp, bf) &&
               parse_binom_factor(ar, t, nd->b, var, eb, bf);
    }
    if (nd->op == SQRT || nd->op == CBRT || nd->op == POWER) {
        BigQ ex;
        if (nd->op == SQRT) ex = bq_from_frac(ar, 1, 2);
        else if (nd->op == CBRT) ex = bq_from_frac(ar, 1, 3);
        else if (!ast_const_bq(ar, t, nd->b, &ex)) return 0;
        return parse_binom_factor(ar, t, nd->a, var, bq_mul(ar, mult_exp, ex), bf);
    }
    if (nd->op == ADD || nd->op == SUB) {
        /* Try to parse nd as a + b*x^n (two terms, one constant a, one b*x^n) */
        DFTower T;
        df_tower_init(&T, ar);
        int Lx = df_add_var(&T, "x");
        DFElem poly;
        if (!ast_parse_qx(&T, Lx, t, idx, var, &poly) || !df_is_poly(&T, poly)) return 0;
        DPoly P = poly.num;
        if (P.deg < 1) return 0;
        /* Count nonzero terms; must be exactly 2: c_k1 * x^k1 + c_k2 * x^k2 */
        int idx1 = -1, idx2 = -1;
        for (int i = 0; i <= P.deg; i++) {
            if (!df_is_zero(P.c[i])) {
                if (idx1 < 0) idx1 = i;
                else if (idx2 < 0) idx2 = i;
                else return 0;
            }
        }
        if (idx1 < 0 || idx2 < 0) return 0;
        BigQ a = P.c[idx1].q, b = P.c[idx2].q;
        int n_exp = idx2 - idx1;
        /* Factor out x^idx1 if idx1 > 0: (a*x^idx1 + b*x^idx2)^e = x^(idx1*e) * (a + b*x^n)^e */
        if (idx1 > 0) {
            bf->m = bq_add(ar, bf->m, bq_mul(ar, bq_from_i64(idx1), mult_exp));
        }
        if (!bf->has_binom) {
            bf->a = a; bf->b = b; bf->n = bq_from_i64(n_exp); bf->p = mult_exp;
            bf->has_binom = 1;
            return 1;
        }
        /* Match existing binomial up to rational scale */
        if (bq_eq(bf->n, bq_from_i64(n_exp))) {
            BigQ ratio = bq_div(ar, a, bf->a);
            if (bq_eq(bq_mul(ar, ratio, bf->b), b)) {
                int64_t e = 0;
                if (bq_is_one(ratio)) {
                    bf->p = bq_add(ar, bf->p, mult_exp);
                    return 1;
                }
                if (bq_to_i64(mult_exp, &e) && e >= -32 && e <= 32) {
                    bf->coeff = bq_mul(ar, bf->coeff, bq_pow(ar, ratio, (int)e));
                    bf->p = bq_add(ar, bf->p, mult_exp);
                    return 1;
                }
            }
        }
        return 0;
    }
    return 0;
}

static int chebyshev_integrate(const Expr *e, int var, char *out, size_t cap, StepLog *log) {
    if (e->nodes[e->root].mask != (1 << var)) return 0;
    RischArena ar;
    ra_init(&ar, 32u * 1024u * 1024u, 15000000LL);
    BinomForm bf;
    bf.coeff = bq_one(); bf.m = bq_zero();
    bf.a = bq_zero(); bf.b = bq_zero(); bf.n = bq_zero(); bf.p = bq_zero();
    bf.has_binom = 0;

    if (!parse_binom_factor(&ar, e->nodes, e->root, var, bq_one(), &bf) ||
        !bf.has_binom || bq_is_zero(bf.a) || bq_is_zero(bf.b) || bq_is_zero(bf.n) ||
        bq_is_int(bf.p) || ar.aborted) {
        ra_destroy(&ar);
        return 0;
    }
    /* Compute Chebyshev numbers k1 = (m + 1)/n and k2 = (m + 1)/n + p */
    BigQ k1 = bq_div(&ar, bq_add(&ar, bf.m, bq_one()), bf.n);
    BigQ k2 = bq_add(&ar, k1, bf.p);

    char ms[64], ns[64], ps[64], k1s[64], k2s[64], as[64], bs[64];
    bq_fmt(&ar, bf.m, ms, sizeof ms); bq_fmt(&ar, bf.n, ns, sizeof ns);
    bq_fmt(&ar, bf.p, ps, sizeof ps); bq_fmt(&ar, k1, k1s, sizeof k1s);
    bq_fmt(&ar, k2, k2s, sizeof k2s); bq_fmt(&ar, bf.a, as, sizeof as);
    bq_fmt(&ar, bf.b, bs, sizeof bs);

    step(log, "Chebyshev 二项式微分定理：被积式化为 c·%c^(%s)·(%s + (%s)·%c^(%s))^(%s)。\n"
              "  检验三个判别数：p = %s，(m+1)/n = %s，(m+1)/n + p = %s。\n",
         'x' + var, ms, as, bs, 'x' + var, ns, ps, ps, k1s, k2s);

    if (!bq_is_int(k1) && !bq_is_int(k2)) {
        step(log, "  p、(m+1)/n 与 (m+1)/n + p 三者均非整数。\n"
                  "  由 Chebyshev (1853) 二项式微分定理，此代数函数积分不存在初等原函数。\n");
        ra_destroy(&ar);
        return -1;
    }

    /* Integrable! Build exact rational integrand in u = (a + b*x^n)^(1/q) or (a*x^(-n) + b)^(1/q) */
    int64_t p_num = 0, p_den = 0, n_int = 0;
    if (!bi_fits_i64(bf.p.num, &p_num) || !bi_fits_i64(bf.p.den, &p_den) ||
        !bq_to_i64(bf.n, &n_int) || p_den <= 1 || p_den > 12 || n_int <= 0 || n_int > 12) {
        ra_destroy(&ar);
        return 0;
    }

    int use_k1 = bq_is_int(k1);
    int64_t kval = 0;
    bq_to_i64(use_k1 ? k1 : k2, &kval);
    if (kval < -16 || kval > 16) { ra_destroy(&ar); return 0; }

    /* Construct rational function R(u) in DFTower Q(u) */
    DFTower T;
    df_tower_init(&T, &ar);
    int Lu = df_add_var(&T, "u");
    DFElem u = df_gen(&T, Lu);
    DFElem uq = df_pow(&T, u, (int)p_den);
    DFElem rat_u;
    char u_sub[256];
    char xch = (char)('x' + var);

    if (use_k1) {
        /* u = (a + b*x^n)^(1/q): R(u) = coeff * (q / (n * b^k1)) * u^(p_num + q - 1) * (u^q - a)^(k1 - 1) */
        BigQ scale = bq_mul(&ar, bf.coeff, bq_div(&ar, bq_from_i64(p_den),
                     bq_mul(&ar, bf.n, bq_pow(&ar, bf.b, (int)kval))));
        DFElem base1 = df_sub(&T, uq, df_from_q(&T, Lu, bf.a));
        rat_u = df_mul(&T, df_from_q(&T, Lu, scale),
                df_mul(&T, df_pow(&T, u, (int)(p_num + p_den - 1)),
                           df_pow(&T, base1, (int)(kval - 1))));
        if (p_den == 2) snprintf(u_sub, sizeof u_sub, "sqrt(%s+(%s)*%c^%lld)", as, bs, xch, (long long)n_int);
        else if (p_den == 3) snprintf(u_sub, sizeof u_sub, "cbrt(%s+(%s)*%c^%lld)", as, bs, xch, (long long)n_int);
        else snprintf(u_sub, sizeof u_sub, "(%s+(%s)*%c^%lld)^(1/%lld)", as, bs, xch, (long long)n_int, (long long)p_den);
        step(log, "  (m+1)/n = %lld 为整数，作有理化代换 u = %s。\n", (long long)kval, u_sub);
    } else {
        /* u = (a*x^(-n) + b)^(1/q): R(u) = -coeff * (q * a^k2 / n) * u^(p_num + q - 1) * (u^q - b)^(-k2 - 1) */
        BigQ scale = bq_neg(bq_mul(&ar, bf.coeff, bq_div(&ar,
                     bq_mul(&ar, bq_from_i64(p_den), bq_pow(&ar, bf.a, (int)kval)), bf.n)));
        DFElem base1 = df_sub(&T, uq, df_from_q(&T, Lu, bf.b));
        rat_u = df_mul(&T, df_from_q(&T, Lu, scale),
                df_mul(&T, df_pow(&T, u, (int)(p_num + p_den - 1)),
                           df_pow(&T, base1, (int)(-kval - 1))));
        if (n_int % p_den == 0) {
            int64_t r = n_int / p_den;
            char xpow[64];
            if (r == 1) snprintf(xpow, sizeof xpow, "%c", xch);
            else snprintf(xpow, sizeof xpow, "%c^%lld", xch, (long long)r);
            if (p_den == 2) snprintf(u_sub, sizeof u_sub, "(sqrt(%s+(%s)*%c^%lld)/(%s))", as, bs, xch, (long long)n_int, xpow);
            else if (p_den == 3) snprintf(u_sub, sizeof u_sub, "(cbrt(%s+(%s)*%c^%lld)/(%s))", as, bs, xch, (long long)n_int, xpow);
            else snprintf(u_sub, sizeof u_sub, "((%s+(%s)*%c^%lld)^(1/%lld)/(%s))", as, bs, xch, (long long)n_int, (long long)p_den, xpow);
        } else {
            if (p_den == 2) snprintf(u_sub, sizeof u_sub, "sqrt((%s)/%c^%lld+(%s))", as, xch, (long long)n_int, bs);
            else if (p_den == 3) snprintf(u_sub, sizeof u_sub, "cbrt((%s)/%c^%lld+(%s))", as, xch, (long long)n_int, bs);
            else snprintf(u_sub, sizeof u_sub, "((%s)/%c^%lld+(%s))^(1/%lld)", as, xch, (long long)n_int, bs, (long long)p_den);
        }
        step(log, "  (m+1)/n + p = %lld 为整数，作有理化代换 u = %s。\n", (long long)kval, u_sub);
    }

    RTBuild rb;
    memset(&rb, 0, sizeof rb);
    rb.T = T; rb.integrand = rat_u; rb.ok = 1;
    char tmp[RESLEN] = {0};
    int st = risch_trans_integrate_build(&rb, tmp, sizeof tmp, log);
    ra_destroy(&ar);
    if (st <= 0) return 0;
    if (!replace_var_token(tmp, 'u', u_sub, out, cap)) return 0;
    return st;
}

/* ==================== 2 & 3. Hyperelliptic & Quadratic Radical Engine R(x, sqrt(S(x))) ==================== */

/* Parse R(x, sqrt(S(x))) into R0(x) + R1(x) * y, where y^2 = S(x) is square-free in Q[x].
   Returns 1 if integrand is a rational function of x and a single radical sqrt(P(x)). */
typedef struct {
    int used;
    int power;     /* odd power of radical, or integer exponent */
    BigQ scale;    /* nonzero iff this node is sqrt(scale^2 * base_P)^power */
} RadMark;

static int find_single_sqrt_radicand(const DFTower *T, int Lx, const Expr *e, int var,
                                     RadMark *marks, DPoly *S_out, DPoly *W_out) {
    const Node *t = e->nodes;
    marks[e->root].used = 1;
    DPoly base_P = dp_zero(Lx);
    for (int j = e->root; j > 0; j--) {
        if (!marks[j].used) continue;
        const Node *n = t + j;
        if (!n->mask || n->op == X + var) continue;
        if (n->mask & ~(1 << var)) return 0;
        if (n->op == SQRT || n->op == POWER) {
            BigQ ex;
            if (n->op == SQRT) ex = bq_from_frac(T->ar, 1, 2);
            else if (!ast_const_bq(T->ar, t, n->b, &ex)) return 0;
            int64_t iv = 0;
            if (bq_to_i64(ex, &iv) && iv >= -32 && iv <= 32) {
                marks[j].power = (int)iv;
                marks[n->a].used = 1;
                continue;
            }
            /* Must be half-integer k/2 */
            int64_t knum = 0, kden = 0;
            if (!bi_fits_i64(ex.num, &knum) || !bi_fits_i64(ex.den, &kden) ||
                kden != 2 || knum < -31 || knum > 31) return 0;
            DFElem rad;
            if (!ast_parse_qx(T, Lx, t, n->a, var, &rad)) return 0;
            /* Absorb denominator: sqrt(P/Q) = sqrt(P*Q)/Q -> handle polynomial radicands P(x) */
            if (!df_is_poly(T, rad) || rad.num.deg < 1) return 0;
            DPoly P = rad.num;
            if (base_P.deg < 0) {
                base_P = P;
                marks[j].scale = bq_one();
                marks[j].power = (int)knum;
            } else {
                if (P.deg != base_P.deg) return 0;
                BigQ ratio = bq_div(T->ar, P.c[P.deg].q, base_P.c[base_P.deg].q);
                BigInt rn, rd;
                if (ratio.num.sign <= 0 ||
                    !bi_is_perfect_square(T->ar, ratio.num, &rn) ||
                    !bi_is_perfect_square(T->ar, ratio.den, &rd)) return 0;
                if (!dp_eq(T, dp_scale(T, base_P, df_from_q(T, 0, ratio)), P)) return 0;
                marks[j].scale = bq_make(T->ar, rn, rd);
                marks[j].power = (int)knum;
            }
        } else if (n->op == NEG) {
            marks[n->a].used = 1;
        } else if (n->op == ADD || n->op == SUB || n->op == MUL || n->op == DIV) {
            marks[n->a].used = 1;
            marks[n->b].used = 1;
        } else {
            return 0;
        }
    }
    if (base_P.deg < 1) return 0;
    /* Extract square-free part: base_P = W(x)^2 * S(x) where S(x) is square-free (keeping original sign/lc) */
    DFSqFreeItem *sq = NULL;
    int nsq = dp_sqfree(T, base_P, &sq);
    if (nsq < 0) return 0;
    DPoly W = dp_one(T, Lx);
    DPoly S = dp_const(T, Lx, base_P.c[base_P.deg]);
    for (int i = 0; i < nsq; i++) {
        int m = sq[i].mult;
        if (m >= 2) W = dp_mul(T, W, dp_pow(T, sq[i].poly, m / 2));
        if (m & 1) S = dp_mul(T, S, sq[i].poly);
    }
    if (S.deg < 1) return 0; /* Perfect square! Not a true radical */
    *S_out = S;
    *W_out = W;
    return !T->ar->aborted;
}

/* Pair representation a + b * y where y^2 = S(x), a, b in Q(x) */
typedef struct { DFElem a, b; } QuadEl;

static QuadEl qel_add(const DFTower *T, QuadEl u, QuadEl v) {
    QuadEl r = { df_add(T, u.a, v.a), df_add(T, u.b, v.b) }; return r;
}
static QuadEl qel_sub(const DFTower *T, QuadEl u, QuadEl v) {
    QuadEl r = { df_sub(T, u.a, v.a), df_sub(T, u.b, v.b) }; return r;
}
static QuadEl qel_mul(const DFTower *T, QuadEl u, QuadEl v, DFElem S) {
    QuadEl r = {
        df_add(T, df_mul(T, u.a, v.a), df_mul(T, S, df_mul(T, u.b, v.b))),
        df_add(T, df_mul(T, u.a, v.b), df_mul(T, u.b, v.a))
    };
    return r;
}
static QuadEl qel_inv(const DFTower *T, QuadEl u, DFElem S) {
    DFElem norm = df_sub(T, df_mul(T, u.a, u.a), df_mul(T, S, df_mul(T, u.b, u.b)));
    if (df_is_zero(norm)) { T->ar->aborted = 1; QuadEl z = {df_zero(T, S.level), df_zero(T, S.level)}; return z; }
    QuadEl r = { df_div(T, u.a, norm), df_div(T, df_neg(T, u.b), norm) };
    return r;
}
static QuadEl qel_pow(const DFTower *T, QuadEl u, int k, DFElem S) {
    if (k < 0) { u = qel_inv(T, u, S); k = -k; }
    QuadEl r = { df_one(T, S.level), df_zero(T, S.level) };
    while (k > 0 && !T->ar->aborted) {
        if (k & 1) r = qel_mul(T, r, u, S);
        k >>= 1;
        if (k) u = qel_mul(T, u, u, S);
    }
    return r;
}

static int eval_quad_field(const DFTower *T, int Lx, const Expr *e, int var,
                           const RadMark *marks, DFElem S_el, DFElem W_el, QuadEl *out) {
    QuadEl *val = ra_alloc(T->ar, (size_t)(e->root + 1) * sizeof(QuadEl));
    if (!val) return 0;
    for (int j = 1; j <= e->root && !T->ar->aborted; j++) {
        if (!marks[j].used) continue;
        const Node *n = e->nodes + j;
        if (!n->mask) {
            BigQ q;
            if (!ast_const_bq(T->ar, e->nodes, j, &q)) return 0;
            val[j].a = df_from_q(T, Lx, q);
            val[j].b = df_zero(T, Lx);
        } else if (n->op == X + var) {
            val[j].a = df_gen(T, Lx);
            val[j].b = df_zero(T, Lx);
        } else if (!bq_is_zero(marks[j].scale)) {
            /* sqrt(scale^2 * W^2 * S)^power = (scale * W * y)^power */
            QuadEl atom = { df_zero(T, Lx), df_mul(T, df_from_q(T, Lx, marks[j].scale), W_el) };
            val[j] = qel_pow(T, atom, marks[j].power, S_el);
        } else {
            switch (n->op) {
            case NEG: val[j].a = df_neg(T, val[n->a].a); val[j].b = df_neg(T, val[n->a].b); break;
            case ADD: val[j] = qel_add(T, val[n->a], val[n->b]); break;
            case SUB: val[j] = qel_sub(T, val[n->a], val[n->b]); break;
            case MUL: val[j] = qel_mul(T, val[n->a], val[n->b], S_el); break;
            case DIV: val[j] = qel_mul(T, val[n->a], qel_inv(T, val[n->b], S_el), S_el); break;
            case POWER: val[j] = qel_pow(T, val[n->a], marks[j].power, S_el); break;
            default: return 0;
            }
        }
    }
    *out = val[e->root];
    return !T->ar->aborted;
}

/* Algebraic Hermite Reduction + Reduction at Infinity on R1(x) * y = (N/D) / sqrt(S):
   Given f = R1(x) * sqrt(S(x)) = (R1 * S) / sqrt(S), writes:
     R1(x) * sqrt(S(x)) = D(U/V * sqrt(S)) + (P(x) + A(x)/B(x)) / sqrt(S(x))
   where:
     - B(x) is monic square-free and gcd(B, S) == 1, deg(A) < deg(B)
     - deg(P) <= deg(S) - 2!
   Independently verifies the exact differential identity! */
static int hyperelliptic_hermite(const DFTower *T, int Lx, DFElem R1, DPoly S,
                                 DFElem *alg_rat_out, DPoly *P_out, DPoly *A_out, DPoly *B_out,
                                 StepLog *log) {
    /* Rewrite R1 * sqrt(S) = (R1 * S) / sqrt(S) = num / (den * sqrt(S)) */
    DFElem F = df_mul(T, R1, df_from_poly(T, Lx, S));
    DPoly num = F.num, den = dp_monic(T, F.den);
    DPoly dS = dp_deriv_t(T, S);
    DFElem alg_acc = df_zero(T, Lx); /* coefficient of sqrt(S) in antiderivative */

    /* Step A: Reduce ALL poles of den (multiple non-branch poles AND ALL branch poles dividing S!) */
    DFSqFreeItem *sq = NULL;
    int nsq = dp_sqfree(T, den, &sq);
    if (nsq < 0) return 0;

    for (int idx = 0; idx < nsq && !T->ar->aborted; idx++) {
        int mult = sq[idx].mult;
        DPoly W = sq[idx].poly;
        /* Split W into branch part W_br = gcd(W, S) and unramified part W_un = W / W_br */
        DPoly W_br = dp_gcd(T, W, S);
        DPoly W_un = dp_quo(T, W, W_br);

        /* A1: Unramified part W_un (gcd(W_un, S) == 1): reduce mult down to 1 */
        if (W_un.deg > 0 && mult >= 2) {
            DPoly V = W_un;
            DPoly dV = dp_deriv_t(T, V);
            DPoly Vpow = dp_pow(T, V, mult);
            DPoly U = dp_quo(T, den, Vpow);
            /* D(h / V^(j-1) * sqrt(S)) = [h'*V*S + h*V*S'/2 - (j-1)*h*V'*S] / (V^j * sqrt(S))
               So leading pole term is -(j-1) * U * V' * S * h == num (mod V)! */
            for (int j = mult; j >= 2 && !T->ar->aborted; j--) {
                DPoly coef = dp_scale(T, dp_mul(T, dp_mul(T, U, dV), S), df_from_i64(T, 0, 1 - j));
                DPoly h, Q;
                if (!dp_diophantine(T, coef, V, num, &h, &Q)) return 0;
                if (!dp_is_zero(h)) {
                    DFElem term = df_from_frac(T, Lx, h, dp_pow(T, V, j - 1));
                    alg_acc = df_add(T, alg_acc, term);
                    /* Subtract U * (h'*V*S + h*V*S'/2 - (j-1)*h*V'*S) from num, divide by V:
                       Notice num - U*(- (j-1) h V' S) = V * Q!
                       So (num - U*(...)) / V = Q - U * (h'*S + h*S'/2)! */
                    DPoly dh = dp_deriv_t(T, h);
                    DPoly sub = dp_add(T, dp_mul(T, dh, S),
                                          dp_scale(T, dp_mul(T, h, dS), df_from_q(T, 0, bq_from_frac(T->ar, 1, 2))));
                    num = dp_sub(T, Q, dp_mul(T, U, sub));
                } else {
                    num = Q;
                }
                den = dp_quo(T, den, V);
            }
        }

        /* A2: Branch part W_br | S: reduce ALL powers j = mult down to 1 -> COMPLETELY GONE! */
        if (W_br.deg > 0 && mult >= 1) {
            DPoly V = W_br;
            DPoly dV = dp_deriv_t(T, V);
            DPoly S1 = dp_quo(T, S, V); /* S = V * S1, gcd(V, S1) == 1 */
            DPoly dS1 = dp_deriv_t(T, S1);
            DPoly Vpow = dp_pow(T, V, mult);
            DPoly U = dp_quo(T, den, Vpow);
            /* D(h / V^(j-1) * sqrt(S)) = [h'*V*S + h*(V'*S1 + V*S1')*V/2 - (j-1)*h*V'*V*S1] / (V^j * sqrt(S))
               Wait: S = V*S1, so S' = V'*S1 + V*S1'!
               Plug into (h'*V*S + h*V*S'/2 - (j-1)*h*V'*S) / V^j:
               = [h'*V^2*S1 + h*V*(V'*S1 + V*S1')/2 - (j-1)*h*V'*V*S1] / V^j
               = [ (3/2 - j) * h * V' * S1 + V * (h'*S1 + h*S1'/2) ] / V^(j-1) !!
               WHOA!! Look at the denominator power: V^(j-1), NOT V^j!
               So to reduce pole order j (denominator U * V^j), we take h / V^j * sqrt(S)!!
               Wait: check D(h / V^j * sqrt(S)):
                 = [h'*V*S + h*V*S'/2 - j*h*V'*S] / (V^(j+1) * sqrt(S))
                 = [ (1/2 - j) * h * V' * S1 + V * (h'*S1 + h*S1'/2) ] / (V^j * sqrt(S))!!
               CHECK FOR j = 1: D(h / V * sqrt(S)) = [(-1/2)*h*V'*S1 + V*(h'*S1 + h*S1'/2)] / (V * sqrt(S))!
               CHECK FOR j = 2: D(h / V^2 * sqrt(S)) = [(-3/2)*h*V'*S1 + V*(h'*S1 + h*S1'/2)] / (V^2 * sqrt(S))!
               Since 1/2 - j != 0 for EVERY integer j >= 1, EVERY branch pole j >= 1 reduces! */
            for (int j = mult; j >= 1 && !T->ar->aborted; j--) {
                BigQ fac = bq_sub(T->ar, bq_from_frac(T->ar, 1, 2), bq_from_i64(j)); /* 1/2 - j */
                DPoly coef = dp_scale(T, dp_mul(T, dp_mul(T, U, dV), S1), df_from_q(T, 0, fac));
                DPoly h, Q;
                if (!dp_diophantine(T, coef, V, num, &h, &Q)) return 0;
                if (!dp_is_zero(h)) {
                    DFElem term = df_from_frac(T, Lx, h, dp_pow(T, V, j));
                    alg_acc = df_add(T, alg_acc, term);
                    DPoly dh = dp_deriv_t(T, h);
                    DPoly sub = dp_add(T, dp_mul(T, dh, S1),
                                          dp_scale(T, dp_mul(T, h, dS1), df_from_q(T, 0, bq_from_frac(T->ar, 1, 2))));
                    num = dp_sub(T, Q, dp_mul(T, U, sub));
                } else {
                    num = Q;
                }
                den = dp_quo(T, den, V);
            }
        }
    }
    if (T->ar->aborted) return 0;

    /* Polynomial division: num / den = P + A / B where B = den is square-free and gcd(B, S) = 1 */
    DPoly P, A;
    dp_divrem(T, num, den, &P, &A);
    DPoly B = den;
    if (!dp_is_zero(A) && B.deg > 0) {
        DPoly g = dp_gcd(T, A, B);
        if (g.deg > 0) { A = dp_quo(T, A, g); B = dp_monic(T, dp_quo(T, B, g)); }
    } else if (dp_is_zero(A)) {
        B = dp_one(T, Lx);
    }

    /* Step B: Reduction at Infinity! Reduce deg(P) down to <= deg(S) - 2.
       D(x^k * sqrt(S)) = (k * x^(k-1) * S + (1/2) * x^k * S') / sqrt(S)
       Leading term has degree k + deg(S) - 1 and coefficient (k + deg(S)/2) * lc(S) != 0! */
    int dS_deg = S.deg;
    BigQ lcS = S.c[dS_deg].q;
    while (P.deg >= dS_deg - 1 && !T->ar->aborted) {
        int k = P.deg - (dS_deg - 1);
        BigQ lead_coeff = bq_mul(T->ar, bq_add(T->ar, bq_from_i64(k),
                                 bq_from_frac(T->ar, dS_deg, 2)), lcS);
        BigQ ck = bq_div(T->ar, P.c[P.deg].q, lead_coeff);
        DPoly mono = dp_scale(T, dp_pow(T, dp_var(T, Lx), k), df_from_q(T, 0, ck));
        alg_acc = df_add(T, alg_acc, df_from_poly(T, Lx, mono));
        /* Subtract (mono' * S + mono * S' / 2) from P */
        DPoly contrib = dp_add(T, dp_mul(T, dp_deriv_t(T, mono), S),
                                  dp_scale(T, dp_mul(T, mono, dS), df_from_q(T, 0, bq_from_frac(T->ar, 1, 2))));
        P = dp_sub(T, P, contrib);
    }
    if (T->ar->aborted) return 0;

    /* Independent algebraic verification:
       D(alg_acc * sqrt(S)) + (P + A/B) / sqrt(S) == R1 * sqrt(S)
       <=> (alg_acc' * S + alg_acc * S' / 2) + P + A/B == R1 * S! */
    DFElem S_el = df_from_poly(T, Lx, S);
    DFElem dS_el = df_from_poly(T, Lx, dS);
    DFElem half = df_from_q(T, Lx, bq_from_frac(T->ar, 1, 2));
    DFElem check_lhs = df_add(T, df_add(T, df_mul(T, df_deriv(T, alg_acc), S_el),
                                           df_mul(T, half, df_mul(T, alg_acc, dS_el))),
                                 df_add(T, df_from_poly(T, Lx, P), df_from_frac(T, Lx, A, B)));
    if (!df_eq(T, check_lhs, F)) return 0;

    if (log && !df_is_zero(alg_acc)) {
        char as[1024];
        if (df_fmt(T, alg_acc, as, sizeof as))
            step(log, "  代数 Hermite 降阶与无穷远约化提取代数部分：(%s)*sqrt(S)。\n", as);
    }
    *alg_rat_out = alg_acc;
    *P_out = P;
    *A_out = A;
    *B_out = B;
    return 1;
}

/* ==================== Good-Reduction Torsion Test & Exact Pell Solver (Abel-Chebyshev-Trager) ==================== */
/* Polynomial continued fraction of sqrt(S(x)) in F_p((x^-1)) for even-degree monic-lc S(x).
   Returns exact torsion order m_p of (inf^+) - (inf^-) in Jac(y^2=S)(F_p), or 0 if bad prime / limit hit. */
typedef struct { int deg; uint32_t *c; } FP;

static uint32_t fp_inv_u(uint32_t a, uint32_t p) {
    uint64_t r = 1, b = a % p;
    for (uint32_t e = p - 2; e; e >>= 1) { if (e & 1) r = (r * b) % p; b = (b * b) % p; }
    return (uint32_t)r;
}
static uint32_t fp_sqrt_u(uint32_t a, uint32_t p) {
    a %= p;
    if (a == 0) return 0;
    for (uint32_t x = 1; x < p; x++) if (((uint64_t)x * x) % p == a) return x;
    return 0; /* non-residue */
}
static FP fp_trim_h(FP a) { while (a.deg >= 0 && a.c[a.deg] == 0) a.deg--; if (a.deg < 0) a.c = NULL; return a; }
static FP fp_add_h(RischArena *ar, FP a, FP b, uint32_t p) {
    int d = a.deg > b.deg ? a.deg : b.deg;
    if (d < 0) { FP z = {-1, NULL}; return z; }
    FP r = {d, ra_alloc(ar, (size_t)(d + 1) * sizeof(uint32_t))};
    if (!r.c) { r.deg = -1; return r; }
    for (int i = 0; i <= d; i++) r.c[i] = ((i <= a.deg ? a.c[i] : 0) + (i <= b.deg ? b.c[i] : 0)) % p;
    return fp_trim_h(r);
}
static FP fp_sub_h(RischArena *ar, FP a, FP b, uint32_t p) {
    int d = a.deg > b.deg ? a.deg : b.deg;
    if (d < 0) { FP z = {-1, NULL}; return z; }
    FP r = {d, ra_alloc(ar, (size_t)(d + 1) * sizeof(uint32_t))};
    if (!r.c) { r.deg = -1; return r; }
    for (int i = 0; i <= d; i++) r.c[i] = ((i <= a.deg ? a.c[i] : 0) + p - (i <= b.deg ? b.c[i] : 0)) % p;
    return fp_trim_h(r);
}
static FP fp_mul_h(RischArena *ar, FP a, FP b, uint32_t p) {
    if (a.deg < 0 || b.deg < 0) { FP z = {-1, NULL}; return z; }
    int d = a.deg + b.deg;
    FP r = {d, ra_calloc(ar, (size_t)(d + 1), sizeof(uint32_t))};
    if (!r.c) { r.deg = -1; return r; }
    for (int i = 0; i <= a.deg; i++) if (a.c[i])
        for (int j = 0; j <= b.deg; j++) if (b.c[j])
            r.c[i + j] = (uint32_t)(((uint64_t)r.c[i + j] + (uint64_t)a.c[i] * b.c[j]) % p);
    return fp_trim_h(r);
}
static void fp_divrem_h(RischArena *ar, FP a, FP b, uint32_t p, FP *qo, FP *ro) {
    a = fp_trim_h(a); b = fp_trim_h(b);
    if (a.deg < b.deg) { if (qo) { qo->deg = -1; qo->c = NULL; } if (ro) *ro = a; return; }
    int qd = a.deg - b.deg;
    uint32_t *rc = ra_alloc(ar, (size_t)(a.deg + 1) * sizeof(uint32_t));
    uint32_t *qc = ra_alloc(ar, (size_t)(qd + 1) * sizeof(uint32_t));
    if (!rc || !qc) return;
    memcpy(rc, a.c, (size_t)(a.deg + 1) * sizeof(uint32_t));
    uint32_t inv = fp_inv_u(b.c[b.deg], p);
    for (int i = qd; i >= 0; i--) {
        uint32_t c = (uint32_t)(((uint64_t)rc[i + b.deg] * inv) % p);
        qc[i] = c;
        if (c) {
            rc[i + b.deg] = 0;
            for (int j = 0; j < b.deg; j++)
                rc[i + j] = (uint32_t)((rc[i + j] + p - ((uint64_t)c * b.c[j]) % p) % p);
        }
    }
    FP q = {qd, qc}, r = {b.deg - 1, rc};
    if (qo) *qo = fp_trim_h(q);
    if (ro) *ro = fp_trim_h(r);
}
static FP fp_gcd_h(RischArena *ar, FP a, FP b, uint32_t p) {
    a = fp_trim_h(a); b = fp_trim_h(b);
    while (b.deg >= 0) { FP r; fp_divrem_h(ar, a, b, p, NULL, &r); a = b; b = r; }
    return a;
}

/* Compute exact polynomial square-root floor Y = floor(sqrt(S)) in F_p[x] (deg S = 2*m, lc(S) = s0^2) */
static FP fp_poly_sqrt_floor(RischArena *ar, FP S, uint32_t s0, uint32_t p) {
    int m = S.deg / 2;
    FP Y = {m, ra_calloc(ar, (size_t)(m + 1), sizeof(uint32_t))};
    if (!Y.c) { Y.deg = -1; return Y; }
    Y.c[m] = s0;
    uint32_t inv_2s0 = fp_inv_u((2u * s0) % p, p);
    for (int k = m - 1; k >= 0; k--) {
        /* Coefficient of x^(m + k) in Y^2 is 2*s0*Y[k] + sum_{i+j=m+k, i,j>k} Y[i]*Y[j] */
        uint64_t sum = 0;
        for (int i = k + 1; i < m; i++) {
            int j = m + k - i;
            if (j > k && j < m) sum = (sum + (uint64_t)Y.c[i] * Y.c[j]) % p;
        }
        uint32_t target = S.c[m + k];
        uint32_t diff = (uint32_t)((target + p - (uint32_t)sum) % p);
        Y.c[k] = (uint32_t)(((uint64_t)diff * inv_2s0) % p);
    }
    return fp_trim_h(Y);
}

/* Continued fraction of sqrt(S(x)) in F_p((x^-1)):
   Returns the exact degree of the minimal Pell solution U (which equals the torsion order of D_inf!),
   or -1 if bad prime (disc == 0 mod p or lc non-square), or 0 if limit exceeded. */
static int fp_inf_torsion_order(RischArena *ar, DPoly S, uint32_t p) {
    int d = S.deg;
    /* Reduce S mod p (clearing denominators of rational coeffs) */
    BigInt lcm_d = bi_one();
    for (int i = 0; i <= d; i++) if (!df_is_zero(S.c[i])) lcm_d = bi_lcm(ar, lcm_d, S.c[i].q.den);
    if (bi_mod_u32(lcm_d, p) == 0) return -1;
    FP Sp = {d, ra_alloc(ar, (size_t)(d + 1) * sizeof(uint32_t))};
    if (!Sp.c) return -1;
    for (int i = 0; i <= d; i++) {
        if (df_is_zero(S.c[i])) Sp.c[i] = 0;
        else {
            BigInt num = bi_mul(ar, S.c[i].q.num, bi_div(ar, lcm_d, S.c[i].q.den));
            Sp.c[i] = bi_mod_u32(num, p);
        }
    }
    /* Multiply by square so Sp is valid; wait: lcm_d itself might not be a square! Use lcm_d^2! */
    uint32_t ld_mod = bi_mod_u32(lcm_d, p);
    for (int i = 0; i <= d; i++) Sp.c[i] = (uint32_t)(((uint64_t)Sp.c[i] * ld_mod) % p);
    Sp = fp_trim_h(Sp);
    if (Sp.deg != d) return -1;

    /* Check square-free mod p (good reduction!) */
    FP dSp = {d - 1, ra_alloc(ar, (size_t)d * sizeof(uint32_t))};
    if (!dSp.c) return -1;
    for (int i = 1; i <= d; i++) dSp.c[i - 1] = (uint32_t)(((uint64_t)Sp.c[i] * (uint32_t)i) % p);
    dSp = fp_trim_h(dSp);
    if (fp_gcd_h(ar, Sp, dSp, p).deg != 0) return -1;

    /* Leading coeff must be a quadratic residue mod p */
    uint32_t s0 = fp_sqrt_u(Sp.c[d], p);
    if (s0 == 0) return -1;

    FP Y = fp_poly_sqrt_floor(ar, Sp, s0, p);
    /* Continued fraction iteration:
       P_0 = 0, Q_0 = 1, a_0 = Y.
       At step k >= 1:
         P_k = a_{k-1} * Q_{k-1} - P_{k-1}
         Q_k = (S - P_k^2) / Q_{k-1}   (exact!)
         if deg(Q_k) == 0 -> PERIOD FOUND! Minimal U has degree = deg(U_{k-1})!
         a_k = quo(Y + P_k, Q_k). */
    FP P = {-1, NULL};
    FP Q = {0, ra_alloc(ar, sizeof(uint32_t))};
    if (!Q.c) return -1;
    Q.c[0] = 1;
    FP a = Y;
    int deg_U_prev = 0, deg_U_cur = Y.deg;

    int max_steps = 400;
    for (int step_k = 1; step_k <= max_steps && !ar->aborted; step_k++) {
        FP P_next = fp_sub_h(ar, fp_mul_h(ar, a, Q, p), P, p);
        FP diff = fp_sub_h(ar, Sp, fp_mul_h(ar, P_next, P_next, p), p);
        FP Q_next, rem;
        fp_divrem_h(ar, diff, Q, p, &Q_next, &rem);
        if (rem.deg >= 0) return -1;
        if (Q_next.deg == 0) {
            /* Exact Pell solution found: U_{k-1}^2 - S * V_{k-1}^2 = (-1)^k * Q_next!
               deg(U_{k-1}) is the exact order of D_inf in Jac(X)(F_p)! */
            return deg_U_cur;
        }
        FP a_next;
        fp_divrem_h(ar, fp_add_h(ar, Y, P_next, p), Q_next, p, &a_next, NULL);
        int deg_U_next = a_next.deg + deg_U_cur;
        deg_U_prev = deg_U_cur;
        deg_U_cur = deg_U_next;
        (void)deg_U_prev;
        P = P_next;
        Q = Q_next;
        a = a_next;
    }
    return 0; /* limit hit */
}

/* Exact polynomial continued fraction of sqrt(S(x)) over Q[x] up to target_deg (when lc(S) is a rational square).
   Returns +1 and sets U_out, V_out (with U^2 - S*V^2 = c in Q*) if found within target_deg,
           -1 if proved no Pell solution exists with deg(U) <= target_deg,
            0 if aborted. */
static int exact_pell_solver(const DFTower *T, int Lx, DPoly S, int target_deg,
                             DPoly *U_out, DPoly *V_out) {
    int d = S.deg;
    int m = d / 2;
    BigQ lc = S.c[d].q;
    BigInt rn, rd;
    if (lc.num.sign <= 0 || !bi_is_perfect_square(T->ar, lc.num, &rn) ||
        !bi_is_perfect_square(T->ar, lc.den, &rd)) return -1;
    BigQ s0 = bq_make(T->ar, rn, rd);

    /* Compute Y = floor(sqrt(S)) in Q[x] */
    DPoly Y = {Lx, m, ra_alloc(T->ar, (size_t)(m + 1) * sizeof(DFElem))};
    if (!Y.c) return 0;
    for (int i = 0; i <= m; i++) Y.c[i] = df_zero(T, 0);
    Y.c[m] = df_from_q(T, 0, s0);
    BigQ two_s0 = bq_mul(T->ar, bq_from_i64(2), s0);
    for (int k = m - 1; k >= 0 && !T->ar->aborted; k--) {
        BigQ sum = bq_zero();
        for (int i = k + 1; i < m; i++) {
            int j = m + k - i;
            if (j > k && j < m) sum = bq_add(T->ar, sum, bq_mul(T->ar, Y.c[i].q, Y.c[j].q));
        }
        BigQ target = S.c[m + k].q;
        Y.c[k] = df_from_q(T, 0, bq_div(T->ar, bq_sub(T->ar, target, sum), two_s0));
    }
    Y = dp_trim(Y);

    DPoly P = dp_zero(Lx), Q = dp_one(T, Lx), a = Y;
    DPoly U_prev = dp_one(T, Lx), U_cur = Y;
    DPoly V_prev = dp_zero(Lx),   V_cur = dp_one(T, Lx);

    while (U_cur.deg <= target_deg && !T->ar->aborted) {
        DPoly P_next = dp_sub(T, dp_mul(T, a, Q), P);
        DPoly diff = dp_sub(T, S, dp_mul(T, P_next, P_next));
        DPoly Q_next;
        if (!dp_divides(T, Q, diff, &Q_next)) return 0;
        if (Q_next.deg == 0) {
            /* Verify U_cur^2 - S * V_cur^2 == constant != 0! */
            DPoly chk = dp_sub(T, dp_mul(T, U_cur, U_cur), dp_mul(T, S, dp_mul(T, V_cur, V_cur)));
            if (chk.deg != 0 || dp_is_zero(chk)) return 0;
            *U_out = U_cur;
            *V_out = V_cur;
            return 1;
        }
        DPoly a_next = dp_quo(T, dp_add(T, Y, P_next), Q_next);
        DPoly U_next = dp_add(T, dp_mul(T, a_next, U_cur), U_prev);
        DPoly V_next = dp_add(T, dp_mul(T, a_next, V_cur), V_prev);
        P = P_next; Q = Q_next; a = a_next;
        U_prev = U_cur; U_cur = U_next;
        V_prev = V_cur; V_cur = V_next;
    }
    return T->ar->aborted ? 0 : -1;
}

/* ==================== Cantor's Algorithm in Mumford Representation over F_p ==================== */
/* For hyperelliptic curve y^2 = S(x) of odd degree 2g+1 (or genus g),
   a reduced divisor is (a(x), b(x)) with a monic, deg(a) <= g, deg(b) < deg(a), a | (b^2 - S). */
typedef struct { FP a, b; } MumfordFP;

static FP fp_monic_h(RischArena *ar, FP a, uint32_t p) {
    a = fp_trim_h(a);
    if (a.deg < 0 || a.c[a.deg] == 1) return a;
    uint32_t inv = fp_inv_u(a.c[a.deg], p);
    FP r = {a.deg, ra_alloc(ar, (size_t)(a.deg + 1) * sizeof(uint32_t))};
    if (!r.c) { r.deg = -1; return r; }
    for (int i = 0; i <= a.deg; i++) r.c[i] = (uint32_t)(((uint64_t)a.c[i] * inv) % p);
    return fp_trim_h(r);
}

static FP fp_xgcd_h(RischArena *ar, FP a, FP b, uint32_t p, FP *uo, FP *vo) {
    FP r0 = fp_trim_h(a), r1 = fp_trim_h(b);
    FP u0 = {0, ra_alloc(ar, sizeof(uint32_t))}, u1 = {-1, NULL};
    FP v0 = {-1, NULL}, v1 = {0, ra_alloc(ar, sizeof(uint32_t))};
    if (!u0.c || !v1.c) return u1;
    u0.c[0] = 1; v1.c[0] = 1;
    while (r1.deg >= 0) {
        FP q, r2; fp_divrem_h(ar, r0, r1, p, &q, &r2);
        FP u2 = fp_sub_h(ar, u0, fp_mul_h(ar, q, u1, p), p);
        FP v2 = fp_sub_h(ar, v0, fp_mul_h(ar, q, v1, p), p);
        r0 = r1; r1 = r2; u0 = u1; u1 = u2; v0 = v1; v1 = v2;
    }
    if (r0.deg >= 0 && r0.c[r0.deg] != 1) {
        uint32_t inv = fp_inv_u(r0.c[r0.deg], p);
        FP sc = {0, ra_alloc(ar, sizeof(uint32_t))};
        if (sc.c) {
            sc.c[0] = inv;
            r0 = fp_mul_h(ar, r0, sc, p);
            u0 = fp_mul_h(ar, u0, sc, p);
            v0 = fp_mul_h(ar, v0, sc, p);
        }
    }
    if (uo) *uo = u0;
    if (vo) *vo = v0;
    return r0;
}

static MumfordFP cantor_add_fp(RischArena *ar, MumfordFP D1, MumfordFP D2, FP S, int g, uint32_t p) {
    /* Cantor composition */
    FP e1, e2;
    FP d1 = fp_xgcd_h(ar, D1.a, D2.a, p, &e1, &e2);
    FP c1, c2;
    FP d = fp_xgcd_h(ar, d1, fp_add_h(ar, D1.b, D2.b, p), p, &c1, &c2);
    FP s1 = fp_mul_h(ar, c1, e1, p);
    FP s2 = fp_mul_h(ar, c1, e2, p);
    FP s3 = c2;

    FP a1_d, a2_d;
    fp_divrem_h(ar, D1.a, d, p, &a1_d, NULL);
    fp_divrem_h(ar, D2.a, d, p, &a2_d, NULL);
    FP a = fp_mul_h(ar, a1_d, a2_d, p);

    FP num = fp_add_h(ar, fp_add_h(ar, fp_mul_h(ar, fp_mul_h(ar, s1, D1.a, p), D2.b, p),
                                       fp_mul_h(ar, fp_mul_h(ar, s2, D2.a, p), D1.b, p), p),
                          fp_mul_h(ar, s3, fp_add_h(ar, fp_mul_h(ar, D1.b, D2.b, p), S, p), p), p);
    FP b_q, b;
    fp_divrem_h(ar, num, d, p, &b_q, NULL);
    fp_divrem_h(ar, b_q, a, p, NULL, &b);

    /* Cantor reduction while deg(a) > g */
    while (a.deg > g && !ar->aborted) {
        FP diff = fp_sub_h(ar, S, fp_mul_h(ar, b, b, p), p);
        FP a_new;
        fp_divrem_h(ar, diff, a, p, &a_new, NULL);
        a_new = fp_monic_h(ar, a_new, p);
        FP neg_b = fp_sub_h(ar, (FP){-1, NULL}, b, p);
        FP b_new;
        fp_divrem_h(ar, neg_b, a_new, p, NULL, &b_new);
        a = a_new; b = b_new;
    }
    MumfordFP res = { fp_monic_h(ar, a, p), b };
    return res;
}

/* Order of rational point P = (r, s) with s^2 = S(r) in Jac(y^2 = S(x))(F_p) (odd degree 2g+1). */
static int fp_point_torsion_order(RischArena *ar, DPoly S, BigQ r_q, uint32_t p) {
    int d = S.deg, g = (d - 1) / 2;
    BigInt lcm_d = bi_one();
    for (int i = 0; i <= d; i++) if (!df_is_zero(S.c[i])) lcm_d = bi_lcm(ar, lcm_d, S.c[i].q.den);
    lcm_d = bi_lcm(ar, lcm_d, r_q.den);
    if (bi_mod_u32(lcm_d, p) == 0) return -1;
    uint32_t ld_mod = bi_mod_u32(lcm_d, p);
    FP Sp = {d, ra_alloc(ar, (size_t)(d + 1) * sizeof(uint32_t))};
    if (!Sp.c) return -1;
    for (int i = 0; i <= d; i++) {
        if (df_is_zero(S.c[i])) Sp.c[i] = 0;
        else {
            BigInt num = bi_mul(ar, S.c[i].q.num, bi_div(ar, lcm_d, S.c[i].q.den));
            Sp.c[i] = (uint32_t)(((uint64_t)bi_mod_u32(num, p) * ld_mod) % p);
        }
    }
    Sp = fp_trim_h(Sp);
    if (Sp.deg != d) return -1;
    /* Check square-free */
    FP dSp = {d - 1, ra_alloc(ar, (size_t)d * sizeof(uint32_t))};
    if (!dSp.c) return -1;
    for (int i = 1; i <= d; i++) dSp.c[i - 1] = (uint32_t)(((uint64_t)Sp.c[i] * (uint32_t)i) % p);
    if (fp_gcd_h(ar, Sp, fp_trim_h(dSp), p).deg != 0) return -1;

    uint32_t rx = (uint32_t)(((uint64_t)bi_mod_u32(r_q.num, p) * fp_inv_u(bi_mod_u32(r_q.den, p), p)) % p);
    uint64_t sr = 0;
    for (int i = d; i >= 0; i--) sr = (sr * rx + Sp.c[i]) % p;
    uint32_t sy = fp_sqrt_u((uint32_t)sr, p);
    if (sy == 0) return -1;

    /* Divisor D = (x - rx, sy) */
    MumfordFP D;
    D.a.deg = 1; D.a.c = ra_alloc(ar, 2 * sizeof(uint32_t));
    D.b.deg = 0; D.b.c = ra_alloc(ar, sizeof(uint32_t));
    if (!D.a.c || !D.b.c) return -1;
    D.a.c[0] = (p - rx) % p; D.a.c[1] = 1;
    D.b.c[0] = sy;

    MumfordFP cur = D;
    for (int ord = 1; ord <= 300 && !ar->aborted; ord++) {
        if (cur.a.deg == 0) return ord;
        cur = cantor_add_fp(ar, cur, D, Sp, g, p);
    }
    return 0;
}

/* Complete Quadratic (Genus 0) & Hyperelliptic (Genus >= 1) Integration for R(x, sqrt(S(x))) */
static int hyperelliptic_integrate(const Expr *e, int var, char *out, size_t cap, StepLog *log) {
    if (e->nodes[e->root].mask != (1 << var)) return 0;
    RischArena ar;
    ra_init(&ar, 48u * 1024u * 1024u, 25000000LL);
    DFTower T;
    df_tower_init(&T, &ar);
    char xname[2] = {(char)('x' + var), 0};
    int Lx = df_add_var(&T, xname);

    RadMark *marks = ra_calloc(&ar, (size_t)(e->root + 1), sizeof(RadMark));
    if (!marks) { ra_destroy(&ar); return 0; }
    for (int i = 0; i <= e->root; i++) marks[i].scale = bq_zero();

    DPoly S, W;
    if (!find_single_sqrt_radicand(&T, Lx, e, var, marks, &S, &W)) {
        ra_destroy(&ar);
        return 0;
    }

    DFElem S_el = df_from_poly(&T, Lx, S);
    DFElem W_el = df_from_poly(&T, Lx, W);
    QuadEl qf;
    if (!eval_quad_field(&T, Lx, e, var, marks, S_el, W_el, &qf) || ar.aborted) {
        ra_destroy(&ar);
        return 0;
    }

    char s_str[512];
    if (!df_fmt(&T, S_el, s_str, sizeof s_str)) { ra_destroy(&ar); return 0; }
    int degS = S.deg;
    int genus = (degS - 1) / 2;

    step(log, "代数函数域积分：K = Q(%s, √(%s))，根式多项式次数 %d，亏格 g = %d。\n",
         xname, s_str, degS, genus);

    /* Integrate rational part R0(x) = qf.a */
    char rat_out[RESLEN] = "";
    int rat_st = 1;
    if (!df_is_zero(qf.a)) {
        RTBuild rb;
        memset(&rb, 0, sizeof rb);
        rb.T = T; rb.integrand = qf.a; rb.ok = 1;
        rat_st = risch_trans_integrate_build(&rb, rat_out, sizeof rat_out, log);
        if (rat_st <= 0) { ra_destroy(&ar); return 0; }
    }

    /* If algebraic part R1 = qf.b == 0, we're done! */
    if (df_is_zero(qf.b)) {
        snprintf(out, cap, "%s", rat_out[0] ? rat_out : "0");
        ra_destroy(&ar);
        return rat_st;
    }

    /* Run Algebraic Hermite Reduction + Reduction at Infinity on R1(x) * sqrt(S(x)) */
    DFElem alg_rat;
    DPoly P, A, B;
    if (!hyperelliptic_hermite(&T, Lx, qf.b, S, &alg_rat, &P, &A, &B, log)) {
        ra_destroy(&ar);
        return 0;
    }

    /* Case 1: Both P == 0 and A == 0 -> purely algebraic antiderivative! */
    if (dp_is_zero(P) && dp_is_zero(A)) {
        char alg_str[4096];
        if (!df_fmt(&T, alg_rat, alg_str, sizeof alg_str)) { ra_destroy(&ar); return 0; }
        StepLog sl = {out, 0, cap, 0};
        out[0] = 0;
        if (rat_out[0] && strcmp(rat_out, "0") != 0) step(&sl, "%s+", rat_out);
        step(&sl, "(%s)*sqrt(%s)", alg_str, s_str);
        ra_destroy(&ar);
        return sl.full ? 0 : rat_st;
    }

    /* Case 2: Genus 0 (deg(S) == 1 or deg(S) == 2)! ALWAYS ELEMENTARY! */
    if (degS == 1) {
        /* S = b*x + c: substitute t = sqrt(b*x + c), x = (t^2 - c)/b, dx = (2*t/b) dt */
        BigQ bq_b = S.c[1].q, bq_c = dp_coeff(&T, S, 0).q;
        DFTower Tt; df_tower_init(&Tt, &ar);
        int Lt = df_add_var(&Tt, "t");
        DFElem t = df_gen(&Tt, Lt);
        DFElem x_of_t = df_div(&Tt, df_sub(&Tt, df_mul(&Tt, t, t), df_from_q(&Tt, Lt, bq_c)), df_from_q(&Tt, Lt, bq_b));
        DFElem dx_dt = df_div(&Tt, df_mul(&Tt, df_from_i64(&Tt, Lt, 2), t), df_from_q(&Tt, Lt, bq_b));
        /* Evaluate (P(x(t)) + A(x(t))/B(x(t))) / t * dx_dt */
        DFElem p_val = df_zero(&Tt, Lt);
        for (int i = P.deg; i >= 0; i--) p_val = df_add(&Tt, df_mul(&Tt, p_val, x_of_t), df_from_q(&Tt, Lt, P.c[i].q));
        DFElem a_val = df_zero(&Tt, Lt), b_val = df_zero(&Tt, Lt);
        for (int i = A.deg; i >= 0; i--) a_val = df_add(&Tt, df_mul(&Tt, a_val, x_of_t), df_from_q(&Tt, Lt, A.c[i].q));
        for (int i = B.deg; i >= 0; i--) b_val = df_add(&Tt, df_mul(&Tt, b_val, x_of_t), df_from_q(&Tt, Lt, B.c[i].q));
        DFElem rem_t = df_mul(&Tt, df_div(&Tt, df_add(&Tt, p_val, df_div(&Tt, a_val, b_val)), t), dx_dt);

        RTBuild rb; memset(&rb, 0, sizeof rb);
        rb.T = Tt; rb.integrand = rem_t; rb.ok = 1;
        char rem_t_str[RESLEN] = "", rem_x_str[RESLEN] = "", sub_str[600];
        int st = risch_trans_integrate_build(&rb, rem_t_str, sizeof rem_t_str, log);
        if (st <= 0) { ra_destroy(&ar); return 0; }
        snprintf(sub_str, sizeof sub_str, "sqrt(%s)", s_str);
        if (!replace_var_token(rem_t_str, 't', sub_str, rem_x_str, sizeof rem_x_str)) { ra_destroy(&ar); return 0; }
        StepLog sl = {out, 0, cap, 0}; out[0] = 0;
        if (rat_out[0] && strcmp(rat_out, "0") != 0) step(&sl, "%s+", rat_out);
        if (!df_is_zero(alg_rat)) {
            char alg_s[4096];
            if (!df_fmt(&T, alg_rat, alg_s, sizeof alg_s)) { ra_destroy(&ar); return 0; }
            step(&sl, "(%s)*sqrt(%s)+", alg_s, s_str);
        }
        step(&sl, "%s", rem_x_str);
        ra_destroy(&ar);
        return sl.full ? 0 : (rat_st == 2 || st == 2 ? 2 : 1);
    }

    if (degS == 2) {
        /* S = a*x^2 + b*x + c (a != 0, delta = b^2 - 4ac != 0).
           Note P is a constant p0 (since deg(P) <= deg(S) - 2 = 0)! */
        BigQ qa = S.c[2].q, qb = dp_coeff(&T, S, 1).q, qc = dp_coeff(&T, S, 0).q;
        BigQ delta = bq_sub(&ar, bq_mul(&ar, qb, qb), bq_mul(&ar, bq_from_i64(4), bq_mul(&ar, qa, qc)));
        if (bq_is_zero(delta)) { ra_destroy(&ar); return 0; }

        char p0_part[2048] = "";
        if (!dp_is_zero(P)) {
            /* Direct closed form for p0 / sqrt(a*x^2 + b*x + c)! */
            BigQ p0 = P.c[0].q;
            char p0s[128], as[128], bs[128], ds[128], two_a_x_b[512];
            DPoly derivS = dp_deriv_t(&T, S); /* 2*a*x + b */
            df_fmt(&T, df_from_poly(&T, Lx, derivS), two_a_x_b, sizeof two_a_x_b);
            bq_fmt(&ar, p0, p0s, sizeof p0s);
            if (qa.num.sign > 0) {
                /* p0 / sqrt(a) * ln(abs(2*sqrt(a)*sqrt(S) + 2*a*x + b)) */
                BigInt rn, rd;
                if (bi_is_perfect_square(&ar, qa.num, &rn) && bi_is_perfect_square(&ar, qa.den, &rd)) {
                    BigQ sa = bq_make(&ar, rn, rd);
                    BigQ c_out = bq_div(&ar, p0, sa);
                    BigQ two_sa = bq_mul(&ar, bq_from_i64(2), sa);
                    char cs[128], tss[128];
                    bq_fmt(&ar, c_out, cs, sizeof cs); bq_fmt(&ar, two_sa, tss, sizeof tss);
                    snprintf(p0_part, sizeof p0_part, "(%s)*ln(abs((%s)*sqrt(%s)+%s))", cs, tss, s_str, two_a_x_b);
                } else {
                    bq_fmt(&ar, qa, as, sizeof as);
                    snprintf(p0_part, sizeof p0_part, "((%s)/sqrt(%s))*ln(abs(2*sqrt(%s)*sqrt(%s)+%s))",
                             p0s, as, as, s_str, two_a_x_b);
                }
            } else if (delta.num.sign > 0) {
                /* a < 0 and delta > 0: p0 / sqrt(-a) * asin((-2*a*x - b) / sqrt(delta)) */
                BigQ na = bq_neg(qa);
                DPoly neg_dS = dp_neg(&T, derivS);
                df_fmt(&T, df_from_poly(&T, Lx, neg_dS), two_a_x_b, sizeof two_a_x_b);
                bq_fmt(&ar, na, as, sizeof as);
                bq_fmt(&ar, delta, ds, sizeof ds);
                bq_fmt(&ar, qb, bs, sizeof bs);
                snprintf(p0_part, sizeof p0_part, "((%s)/sqrt(%s))*asin((%s)/sqrt(%s))",
                         p0s, as, two_a_x_b, ds);
            } else {
                ra_destroy(&ar);
                return 0; /* negative definite sqrt(negative) on R */
            }
            step(log, "  二次根式常数余项直接积分：%s。\n", p0_part);
        }

        /* Remaining simple-pole algebraic fraction A(x) / (B(x) * sqrt(S(x))) */
        char ab_part[RESLEN] = "";
        int ab_st = 1;
        if (!dp_is_zero(A)) {
            /* General Euler parameterization over C = Q(sqrt(a)) (if a > 0) or C = Q(sqrt(delta)) (if a < 0, delta > 0)! */
            DFTower Tt; df_tower_init(&Tt, &ar);
            int Lc = 0;
            DFElem sc = df_zero(&Tt, 0);
            char sc_str[192] = "";
            int mode = 0; /* 1: Euler-1 with s=sqrt(a), 3: Euler-3 with r=(sqrt(delta)-b)/(2a) */

            if (qa.num.sign > 0) {
                mode = 1;
                BigInt rn, rd;
                if (bi_is_perfect_square(&ar, qa.num, &rn) && bi_is_perfect_square(&ar, qa.den, &rd)) {
                    BigQ sq = bq_make(&ar, rn, rd);
                    sc = df_from_q(&Tt, 0, sq);
                    bq_fmt(&ar, sq, sc_str, sizeof sc_str);
                } else {
                    char as[128]; bq_fmt(&ar, qa, as, sizeof as);
                    snprintf(sc_str, sizeof sc_str, "sqrt(%s)", as);
                    DPoly mp = {1, 2, ra_alloc(&ar, 3 * sizeof(DFElem))};
                    if (!mp.c) { ra_destroy(&ar); return 0; }
                    mp.c[0] = df_from_q(&Tt, 0, bq_neg(qa));
                    mp.c[1] = df_zero(&Tt, 0);
                    mp.c[2] = df_one(&Tt, 0);
                    Lc = df_add_const_alg(&Tt, "s", sc_str, mp);
                    sc = df_gen(&Tt, Lc);
                }
            } else if (delta.num.sign > 0) {
                mode = 3;
                BigInt rn, rd;
                if (bi_is_perfect_square(&ar, delta.num, &rn) && bi_is_perfect_square(&ar, delta.den, &rd)) {
                    BigQ sq = bq_make(&ar, rn, rd);
                    sc = df_from_q(&Tt, 0, sq);
                    bq_fmt(&ar, sq, sc_str, sizeof sc_str);
                } else {
                    char ds[128]; bq_fmt(&ar, delta, ds, sizeof ds);
                    snprintf(sc_str, sizeof sc_str, "sqrt(%s)", ds);
                    DPoly mp = {1, 2, ra_alloc(&ar, 3 * sizeof(DFElem))};
                    if (!mp.c) { ra_destroy(&ar); return 0; }
                    mp.c[0] = df_from_q(&Tt, 0, bq_neg(delta));
                    mp.c[1] = df_zero(&Tt, 0);
                    mp.c[2] = df_one(&Tt, 0);
                    Lc = df_add_const_alg(&Tt, "s", sc_str, mp);
                    sc = df_gen(&Tt, Lc);
                }
            } else {
                ra_destroy(&ar);
                return 0;
            }

            int Lt = df_add_var(&Tt, "t");
            DFElem t = df_gen(&Tt, Lt);
            DFElem sl = df_lift(&Tt, sc, Lt);
            DFElem x_t, y_t, dx_t;
            char t_inv[1024];
            if (mode == 1) {
                /* t = y + s*x => x = (t^2 - c)/(2*s*t + b), y = t - s*x */
                DFElem den_x = df_add(&Tt, df_mul(&Tt, df_from_i64(&Tt, Lt, 2), df_mul(&Tt, sl, t)), df_from_q(&Tt, Lt, qb));
                x_t = df_div(&Tt, df_sub(&Tt, df_mul(&Tt, t, t), df_from_q(&Tt, Lt, qc)), den_x);
                y_t = df_sub(&Tt, t, df_mul(&Tt, sl, x_t));
                dx_t = df_deriv(&Tt, x_t);
                snprintf(t_inv, sizeof t_inv, "sqrt(%s)+(%s)*%s", s_str, sc_str, xname);
                step(log, "  在常数扩张 Q(%s) 上作广义欧拉代换 t = %s。\n", sc_str, t_inv);
            } else {
                /* r = (s - b)/(2*a), t = y / (x - r) => x = (r*t^2 + a*r + b)/(t^2 - a) */
                DFElem root = df_div(&Tt, df_sub(&Tt, sl, df_from_q(&Tt, Lt, qb)),
                                          df_from_q(&Tt, Lt, bq_mul(&ar, bq_from_i64(2), qa)));
                DFElem off = df_add(&Tt, df_mul(&Tt, df_from_q(&Tt, Lt, qa), root), df_from_q(&Tt, Lt, qb));
                DFElem t2 = df_mul(&Tt, t, t);
                x_t = df_div(&Tt, df_add(&Tt, df_mul(&Tt, root, t2), off), df_sub(&Tt, t2, df_from_q(&Tt, Lt, qa)));
                y_t = df_mul(&Tt, t, df_sub(&Tt, x_t, root));
                dx_t = df_deriv(&Tt, x_t);
                char r_str[256];
                rt_format_elem(&Tt, root, 0, r_str, sizeof r_str);
                snprintf(t_inv, sizeof t_inv, "sqrt(%s)/(%s-(%s))", s_str, xname, r_str);
                step(log, "  在常数扩张 Q(%s) 上作广义欧拉第三代换 t = %s。\n", sc_str, t_inv);
            }
            /* Evaluate A(x_t) / (B(x_t) * y_t) * dx_t */
            DFElem a_val = df_zero(&Tt, Lt), b_val = df_zero(&Tt, Lt);
            for (int i = A.deg; i >= 0; i--) a_val = df_add(&Tt, df_mul(&Tt, a_val, x_t), df_from_q(&Tt, Lt, A.c[i].q));
            for (int i = B.deg; i >= 0; i--) b_val = df_add(&Tt, df_mul(&Tt, b_val, x_t), df_from_q(&Tt, Lt, B.c[i].q));
            DFElem int_t = df_mul(&Tt, df_div(&Tt, a_val, df_mul(&Tt, b_val, y_t)), dx_t);

            RTBuild rb; memset(&rb, 0, sizeof rb);
            rb.T = Tt; rb.integrand = int_t; rb.ok = 1;
            char ab_t[RESLEN] = "";
            ab_st = risch_trans_integrate_build(&rb, ab_t, sizeof ab_t, log);
            if (ab_st <= 0) { ra_destroy(&ar); return 0; }
            if (!replace_var_token(ab_t, 't', t_inv, ab_part, sizeof ab_part)) { ra_destroy(&ar); return 0; }
        }

        StepLog sl = {out, 0, cap, 0}; out[0] = 0;
        if (rat_out[0] && strcmp(rat_out, "0") != 0) step(&sl, "%s", rat_out);
        if (!df_is_zero(alg_rat)) {
            char alg_s[4096];
            if (!df_fmt(&T, alg_rat, alg_s, sizeof alg_s)) { ra_destroy(&ar); return 0; }
            step(&sl, "%s(%s)*sqrt(%s)", sl.len ? "+" : "", alg_s, s_str);
        }
        if (p0_part[0]) step(&sl, "%s%s", sl.len ? "+" : "", p0_part);
        if (ab_part[0] && strcmp(ab_part, "0") != 0) step(&sl, "%s%s", sl.len ? "+" : "", ab_part);
        if (!sl.len) step(&sl, "0");
        ra_destroy(&ar);
        return sl.full ? 0 : (rat_st == 2 || ab_st == 2 ? 2 : 1);
    }

    /* Case 3: Hyperelliptic / Elliptic Curve (deg(S) >= 3, genus g >= 1) — Trager's Algorithm! */
    if (dp_is_zero(A)) {
        /* Purely P(x) / sqrt(S(x)) dx with deg(P) <= deg(S) - 2 and P != 0! */
        if (degS & 1) {
            /* Odd degree 2g + 1: ONE ramified point at infinity, ZERO residues everywhere! */
            step(log, "  约化余项 P(%s)/√S 非零（deg P = %d ≤ %d），且无有限极点。\n"
                      "  由于 deg S = %d 为奇数，曲线在无穷远处仅有一个分歧点，此微分在全曲线上无一阶极点"
                      "（属于第一类或第二类超椭圆微分），在 de Rham 上同调群中非零。\n"
                      "  由 Trager-Liouville 定理，原积分不存在初等原函数。\n",
                 xname, P.deg, degS - 2, degS);
            ra_destroy(&ar);
            return -1;
        }
        /* Even degree 2g + 2 >= 4: TWO points inf+, inf- at infinity! */
        if (P.deg != genus) {
            step(log, "  约化余项 P(%s)/√S 的次数 deg P = %d ≠ 亏格 g = %d。\n"
                      "  %s由 Trager-Liouville 定理，原积分不存在初等原函数。\n",
                 xname, P.deg, genus,
                 P.deg < genus ? "此微分为非零全纯（第一类）微分，全曲线无极点。"
                               : "此微分在无穷远处具有二阶以上极点（第二类微分），不可能由对数导数抵消。");
            ra_destroy(&ar);
            return -1;
        }
        /* deg(P) == g! Test whether D_inf = (inf+) - (inf-) is torsion in Jac(y^2 = S(x))! */
        step(log, "  deg S = %d（偶数），deg P = g = %d，在无穷远两点 ∞± 处有相反的一阶留数。\n"
                  "  启动 Abel-Chebyshev-Trager 挠点判定：检查除子 (∞+) − (∞−) 在 Jacobian 中是否为有限阶挠点。\n",
             degS, genus);

        /* Good-reduction torsion test mod two primes p1, p2 >= 5 */
        static const uint32_t gprimes[] = {
            5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
            101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199
        };
        int orders[3] = {0, 0, 0};
        uint32_t used_p[3] = {0, 0, 0};
        int np_ok = 0;
        for (size_t pi = 0; pi < sizeof(gprimes) / sizeof(gprimes[0]) && np_ok < 2; pi++) {
            int ord = fp_inf_torsion_order(&ar, S, gprimes[pi]);
            if (ord > 0) {
                used_p[np_ok] = gprimes[pi];
                orders[np_ok] = ord;
                np_ok++;
            }
        }
        if (np_ok == 2) {
            step(log, "  好约化素数模连分数检算：mod %u 阶数 = %d，mod %u 阶数 = %d。\n",
                 used_p[0], orders[0], used_p[1], orders[1]);
            if (orders[0] != orders[1]) {
                step(log, "  对奇素数 p ≥ 5 的好约化，Jacobian 挠子群到 F_p 的约化映射为单射，"
                          "故有限阶挠点的阶数在各好素数下必须完全相等。\n"
                          "  两素数给出不同阶数，证明 (∞+) − (∞−) 为无穷阶非挠除子，Pell 方程 U² − S·V² = c 无解，"
                          "因此原积分不存在初等原函数。\n");
                ra_destroy(&ar);
                return -1;
            }
            /* Matching torsion order N = orders[0]! Run exact Pell solver over Q[x] up to degree N! */
            int N = orders[0];
            if (S.c[degS].q.num.sign > 0) {
                BigQ lcS = S.c[degS].q;
                BigInt rn, rd;
                int lc_is_sq = bi_is_perfect_square(&ar, lcS.num, &rn) &&
                               bi_is_perfect_square(&ar, lcS.den, &rd);
                DPoly S_pell = lc_is_sq ? S : dp_monic(&T, S);
                DPoly U_pell, V_pell;
                int pr = exact_pell_solver(&T, Lx, S_pell, N, &U_pell, &V_pell);
                if (pr < 0) {
                    step(log, "  在 Q[%s] 上精确展开 √S 的多项式连分数至次数 %d 未出现常数余式，"
                              "证明 (∞+) − (∞−) 并非 %d 阶挠点，因此原积分不存在初等原函数。\n", xname, N, N);
                    ra_destroy(&ar);
                    return -1;
                }
                if (pr == 1) {
                    /* Found exact Pell solution U^2 - S_pell*V^2 = c! Compute W = U'/V (degree g) */
                    DPoly dU = dp_deriv_t(&T, U_pell);
                    DPoly W_pell;
                    if (dp_divides(&T, V_pell, dU, &W_pell) && W_pell.deg == genus) {
                        /* Check if P == lambda * W_pell for a rational constant lambda */
                        BigQ lam = bq_div(&ar, P.c[genus].q, W_pell.c[genus].q);
                        if (dp_eq(&T, P, dp_scale(&T, W_pell, df_from_q(&T, 0, lam)))) {
                            char us[2048], vs[2048], ls[128], lcs[128];
                            if (df_fmt(&T, df_from_poly(&T, Lx, U_pell), us, sizeof us) &&
                                df_fmt(&T, df_from_poly(&T, Lx, V_pell), vs, sizeof vs) &&
                                bq_fmt(&ar, lam, ls, sizeof ls) &&
                                bq_fmt(&ar, lcS, lcs, sizeof lcs)) {
                                step(log, "  精确求得多项式 Pell 解 U = %s，V = %s（满足 U² − S_m·V² = 常数），\n"
                                          "  验证 P = (%s)·(U′/V)，提取伪椭圆对数原函数！\n",
                                     us, vs, ls);
                                StepLog sl = {out, 0, cap, 0}; out[0] = 0;
                                if (rat_out[0] && strcmp(rat_out, "0") != 0) step(&sl, "%s+", rat_out);
                                if (!df_is_zero(alg_rat)) {
                                    char alg_s[4096];
                                    if (!df_fmt(&T, alg_rat, alg_s, sizeof alg_s)) { ra_destroy(&ar); return 0; }
                                    step(&sl, "(%s)*sqrt(%s)+", alg_s, s_str);
                                }
                                if (lc_is_sq) {
                                    if (bq_is_one(lam)) step(&sl, "ln(abs((%s)+(%s)*sqrt(%s)))", us, vs, s_str);
                                    else if (bq_is_neg_one(lam)) step(&sl, "-ln(abs((%s)+(%s)*sqrt(%s)))", us, vs, s_str);
                                    else step(&sl, "(%s)*ln(abs((%s)+(%s)*sqrt(%s)))", ls, us, vs, s_str);
                                } else {
                                    step(&sl, "((%s)/sqrt(%s))*ln(abs((%s)+((%s)/sqrt(%s))*sqrt(%s)))",
                                         ls, lcs, us, vs, lcs, s_str);
                                }
                                ra_destroy(&ar);
                                return sl.full ? 0 : rat_st;
                            }
                        } else {
                            step(log, "  虽存在 Pell 解 U² − S_m·V² = c，但 P − λ·(U′/V) 为非零全纯（第一类）微分。\n"
                                      "  由 Trager-Liouville 定理，原积分不存在初等原函数。\n");
                            ra_destroy(&ar);
                            return -1;
                        }
                    }
                }
            }
        }
        ra_destroy(&ar);
        return 0;
    }

    /* Case 3b: Finite simple pole at a single rational root B(x) = x - r on odd-degree curve y^2 = S(x)
       with S(r) = s^2 (elliptic/hyperelliptic integral of the 3rd kind!): use Cantor's Algorithm mod p1, p2! */
    if ((degS & 1) && B.deg == 1 && !dp_is_zero(A)) {
        BigQ r_q = bq_neg(dp_coeff(&T, B, 0).q);
        /* Check if S(r) is a positive rational square -> rational points (r, +-s) on X(Q) */
        BigQ sr = bq_zero();
        for (int i = S.deg; i >= 0; i--) sr = bq_add(&ar, bq_mul(&ar, sr, r_q), S.c[i].q);
        BigInt sn, sd;
        if (sr.num.sign > 0 && bi_is_perfect_square(&ar, sr.num, &sn) && bi_is_perfect_square(&ar, sr.den, &sd)) {
            static const uint32_t gprimes[] = {
                5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97
            };
            int ord[2] = {0, 0};
            uint32_t up[2] = {0, 0};
            int got = 0;
            for (size_t pi = 0; pi < sizeof(gprimes) / sizeof(gprimes[0]) && got < 2; pi++) {
                int o = fp_point_torsion_order(&ar, S, r_q, gprimes[pi]);
                if (o > 0) { up[got] = gprimes[pi]; ord[got] = o; got++; }
            }
            if (got == 2 && ord[0] != ord[1]) {
                step(log, "  第三类超椭圆微分在有理点处的留数除子用 Cantor 算法作好约化检算：\n"
                          "  mod %u 阶数 = %d，mod %u 阶数 = %d。两阶数不等，证明该除子为无穷阶非挠除子。\n"
                          "  由 Trager 定理，原积分不存在初等原函数。\n", up[0], ord[0], up[1], ord[1]);
                ra_destroy(&ar);
                return -1;
            }
        }
    }

    ra_destroy(&ar);
    return 0;
}

/* ==================== 4a. Radical-over-Transcendental RDE Engine ==================== */
/* Handles f = f0 + f1 * R^(p/q) where f0, f1, R lie in a transcendental tower K = C(x)(t_1,...,t_n).
   For example: ((2*x+1)*exp(x)+1)/(2*sqrt(x+exp(-x))) -> f0=0, R=x+exp(-x), p/q=1/2,
   solves D(g) + (1/2)*(DR/R)*g = f1 in K => g = exp(x), antiderivative = exp(x)*sqrt(x+exp(-x))! */
static int radical_over_trans_rde(const Expr *e, int var, char *out, size_t cap, StepLog *log) {
    const Node *n = e->nodes;
    int root = e->root;
    int vbit = 1 << var;

    /* Find the unique non-constant radical node (SQRT, CBRT, or POWER with rational p/q) */
    int rad_id = 0;
    RischArena ar;
    ra_init(&ar, 48u * 1024u * 1024u, 25000000LL);

    for (int i = 1; i <= root; i++) {
        if (!(n[i].mask & vbit)) continue;
        if (n[i].op == SQRT || n[i].op == CBRT || n[i].op == POWER) {
            BigQ ex;
            if (n[i].op == SQRT) ex = bq_from_frac(&ar, 1, 2);
            else if (n[i].op == CBRT) ex = bq_from_frac(&ar, 1, 3);
            else if (!ast_const_bq(&ar, n, n[i].b, &ex) || bq_is_int(ex)) continue;
            if (!rad_id) {
                rad_id = i;
            } else if (!ast_equal(n, n[i].a, n[rad_id].a)) {
                ra_destroy(&ar);
                return 0; /* Multiple distinct radicands */
            }
        }
    }
    if (!rad_id) { ra_destroy(&ar); return 0; }

    /* Must have numerator/denominator structure yielding f1 * R^(p/q) (check if radical is purely multiplicative
       in the integrand, i.e., replacing rad_node by 1 gives f_base and total exponent on R is p/q!).
       Even simpler: evaluate the AST as A * R^k where k in Q (handling MUL/DIV/NEG/POWER)! */
    int arg_id = n[rad_id].a;
    char R_str[1024];
    if (!expr_text(e, arg_id, R_str, sizeof R_str)) { ra_destroy(&ar); return 0; }

    /* Extract multiplicative decomposition f = f_trans * (R)^total_exp */
    /* Build modified AST where every occurrence of rad_id (or same radicand with rational exp) is replaced by 1,
       accumulating total_exp! */
    int *use_rad = ra_calloc(&ar, (size_t)(root + 1), sizeof(int));
    if (!use_rad) { ra_destroy(&ar); return 0; }
    BigQ total_exp = bq_zero();
    /* Walk multiplicative spine from root */
    int stack_id[128];
    BigQ stack_sign[128];
    int sp = 0;
    stack_id[sp] = root; stack_sign[sp] = bq_one(); sp++;
    char f1_buf[4096];
    StepLog f1_sl = {f1_buf, 0, sizeof f1_buf, 0};
    step(&f1_sl, "1");
    int valid = 1;

    while (sp > 0 && valid && !ar.aborted) {
        int cur = stack_id[--sp];
        BigQ sgn = stack_sign[sp];
        const Node *nd = n + cur;
        if (nd->op == MUL || nd->op == DIV) {
            if (sp + 2 > 128) { valid = 0; break; }
            stack_id[sp] = nd->a; stack_sign[sp] = sgn; sp++;
            stack_id[sp] = nd->b; stack_sign[sp] = (nd->op == DIV) ? bq_neg(sgn) : sgn; sp++;
            continue;
        }
        if (nd->op == NEG) {
            int64_t iv = 0;
            if (!bq_to_i64(sgn, &iv)) { valid = 0; break; }
            if (iv & 1) step(&f1_sl, "*(-1)");
            stack_id[sp] = nd->a; stack_sign[sp] = sgn; sp++;
            continue;
        }
        if ((nd->op == SQRT || nd->op == CBRT || nd->op == POWER) && ast_equal(n, nd->a, arg_id)) {
            BigQ ex;
            if (nd->op == SQRT) ex = bq_from_frac(&ar, 1, 2);
            else if (nd->op == CBRT) ex = bq_from_frac(&ar, 1, 3);
            else if (!ast_const_bq(&ar, n, nd->b, &ex)) { valid = 0; break; }
            total_exp = bq_add(&ar, total_exp, bq_mul(&ar, sgn, ex));
            continue;
        }
        if (nd->op == POWER) {
            BigQ ex;
            if (ast_const_bq(&ar, n, nd->b, &ex) && bq_is_int(ex)) {
                /* Check if inner is a radical of arg_id */
                const Node *in = n + nd->a;
                if ((in->op == SQRT || in->op == CBRT) && ast_equal(n, in->a, arg_id)) {
                    BigQ rex = (in->op == SQRT) ? bq_from_frac(&ar, 1, 2) : bq_from_frac(&ar, 1, 3);
                    total_exp = bq_add(&ar, total_exp, bq_mul(&ar, sgn, bq_mul(&ar, ex, rex)));
                    continue;
                }
            }
        }
        /* Non-radical factor: must NOT contain any radical! */
        char part[1024];
        int64_t iv = 0;
        if (!bq_to_i64(sgn, &iv) || !expr_text(e, cur, part, sizeof part)) { valid = 0; break; }
        if (iv == 1) step(&f1_sl, "*(%s)", part);
        else if (iv == -1) step(&f1_sl, "/(%s)", part);
        else step(&f1_sl, "*(%s)^(%lld)", part, (long long)iv);
    }

    if (!valid || f1_sl.full || bq_is_int(total_exp) || ar.aborted) {
        ra_destroy(&ar);
        return 0;
    }

    /* Notice if total_exp = -1/2 (like 1/sqrt(R)), rewrite f = (f_base / R) * R^(+1/2) so exponent is p/q in (0, 1)!
       Actually for ANY total_exp = k + r/q (0 < r/q < 1), let target_exp = r/q, and multiply f_base by R^k!
       Wait: solving D(g) + (target_exp * DR/R) * g = f_base * R^k handles BOTH positive & negative exponents! */
    int64_t qden = 0;
    if (!bi_fits_i64(total_exp.den, &qden) || qden < 2 || qden > 6) { ra_destroy(&ar); return 0; }
    /* Choose target_exp = +1/qden (e.g. +1/2 for sqrt), shift = total_exp - target_exp (integer!) */
    BigInt q_div, r_mod;
    bi_divmod(&ar, total_exp.num, total_exp.den, &q_div, &r_mod);
    if (r_mod.sign < 0) { r_mod = bi_add(&ar, r_mod, total_exp.den); q_div = bi_sub(&ar, q_div, bi_one()); }
    int64_t shift_int = 0;
    if (!bi_fits_i64(q_div, &shift_int) || shift_int < -16 || shift_int > 16) { ra_destroy(&ar); return 0; }
    BigQ frac_exp = bq_make(&ar, r_mod, total_exp.den);

    /* Compile R and f1 into a single shared transcendental tower via rt_build_pair */
    char comb_src[8192], err[ERRLEN] = {0};
    snprintf(comb_src, sizeof comb_src, "(%s)*((%s)^(%lld))", f1_buf, R_str, (long long)shift_int);
    Expr *eR = expr_symbolic(R_str, err);
    Expr *ef1 = expr_symbolic(comb_src, err);
    if (!eR || !ef1) { expr_free(eR); expr_free(ef1); ra_destroy(&ar); return 0; }

    RTBuild B;
    DFElem R_el, f1_el;
    int ok = rt_build_pair(&ar, eR, ef1, var, &B, &R_el, &f1_el);
    expr_free(eR); expr_free(ef1);
    if (!ok || !B.ok || df_is_zero(R_el) || ar.aborted) { ra_destroy(&ar); return 0; }

    int top = B.T.nlevels - 1;
    DFElem coeff_rde = df_mul(&B.T, df_from_q(&B.T, top, frac_exp),
                                    df_div(&B.T, df_deriv(&B.T, R_el), R_el));
    char fes[64]; bq_fmt(&ar, frac_exp, fes, sizeof fes);
    step(log, "混合代数-超越 Risch 微分方程：将根式写为 R^(%s)，R = %s。\n"
              "  令原函数为 g·R^(%s)，则 D(g) + (%s)·(DR/R)·g = f1。\n"
              "  在 %d 层超越微分域塔上递归求解此 RDE。\n",
         fes, R_str, fes, fes, top - B.T.var_level);

    DFElem g_sol;
    int st = risch_rde_solve(&B.T, top, coeff_rde, f1_el, &g_sol, log);
    if (st != 1) { ra_destroy(&ar); return 0; } /* Note: cannot conclude -1 without also ruling out log terms */

    char g_str[4096], rad_str[1200];
    if (!rt_format_elem(&B.T, g_sol, !B.input_has_imag && B.T.imag_level > 0, g_str, sizeof g_str)) {
        ra_destroy(&ar);
        return 0;
    }
    if (bq_eq(frac_exp, bq_from_frac(&ar, 1, 2))) snprintf(rad_str, sizeof rad_str, "sqrt(%s)", R_str);
    else if (bq_eq(frac_exp, bq_from_frac(&ar, 1, 3))) snprintf(rad_str, sizeof rad_str, "cbrt(%s)", R_str);
    else snprintf(rad_str, sizeof rad_str, "(%s)^(%s)", R_str, fes);

    int nw;
    if (strcmp(g_str, "1") == 0) nw = snprintf(out, cap, "%s", rad_str);
    else if (strcmp(g_str, "-1") == 0) nw = snprintf(out, cap, "-%s", rad_str);
    else nw = snprintf(out, cap, "(%s)*%s", g_str, rad_str);
    ra_destroy(&ar);
    if (nw <= 0 || (size_t)nw >= cap) return 0;
    step(log, "  求得混合原函数 (%s)*%s。\n", g_str, rad_str);
    return 1;
}

/* ==================== 4b. Bijective Radical Pullback u = (a*x + b)^(1/n) ==================== */
/* Handles e.g. exp(sqrt(x)), exp(sqrt(x))/x, sin(sqrt(x)), ln(x)/sqrt(x), exp(cbrt(x+1))!
   Since x = (u^n - b)/a is a birational bijection, BOTH +1 and -1 proofs transfer rigorously! */
static int bijective_radical_pullback(const Expr *e, int var, char *out, size_t cap, StepLog *log) {
    const Node *n = e->nodes;
    int root = e->root, vbit = 1 << var;
    if (n[root].mask != vbit) return 0;

    RischArena ar;
    ra_init(&ar, 32u * 1024u * 1024u, 15000000LL);
    DFTower T; df_tower_init(&T, &ar);
    int Lx = df_add_var(&T, "x");

    /* Find a single linear-fractional (Mobius) radical u = ((a*x + b)/(c*x + d))^(1/k) (k in 2..6) */
    int rad_arg = 0, rad_k = 0;
    BigQ qa = bq_zero(), qb = bq_zero(), qc = bq_zero(), qd = bq_one();
    for (int i = 1; i <= root; i++) {
        if (!(n[i].mask & vbit)) continue;
        int k = 0;
        if (n[i].op == SQRT) k = 2;
        else if (n[i].op == CBRT) k = 3;
        else if (n[i].op == POWER) {
            BigQ ex; int64_t kd = 0;
            if (ast_const_bq(&ar, n, n[i].b, &ex) && !bq_is_int(ex) &&
                bi_fits_i64(ex.den, &kd) && kd >= 2 && kd <= 6) k = (int)kd;
        }
        if (!k) continue;
        DFElem inner;
        if (!ast_parse_qx(&T, Lx, n, n[i].a, var, &inner) ||
            inner.num.deg > 1 || inner.den.deg > 1 ||
            (inner.num.deg < 1 && inner.den.deg < 1)) {
            ra_destroy(&ar);
            return 0;
        }
        BigQ a0 = dp_coeff(&T, inner.num, 1).q, b0 = dp_coeff(&T, inner.num, 0).q;
        BigQ c0 = dp_coeff(&T, inner.den, 1).q, d0 = dp_coeff(&T, inner.den, 0).q;
        BigQ det = bq_sub(&ar, bq_mul(&ar, a0, d0), bq_mul(&ar, b0, c0));
        if (bq_is_zero(det)) { ra_destroy(&ar); return 0; }
        if (!rad_arg) {
            rad_arg = n[i].a;
            rad_k = k;
            qa = a0; qb = b0; qc = c0; qd = d0;
        } else {
            if (!ast_equal(n, n[i].a, rad_arg)) { ra_destroy(&ar); return 0; }
            /* Common root LCM */
            int g = rad_k, b = k; while (b) { int t = g % b; g = b; b = t; }
            rad_k = (rad_k / g) * k;
            if (rad_k > 6) { ra_destroy(&ar); return 0; }
        }
    }
    if (!rad_arg || rad_k < 2) { ra_destroy(&ar); return 0; }

    /* Rewrite expression substituting x = (d*u^k - b)/(a - c*u^k), dx = k*(a*d-b*c)*u^(k-1)/(a - c*u^k)^2 du!
       Build text recursively on AST (using the same variable name 'x'+var to represent u!). */
    char xch = (char)('x' + var);
    char x_sub[512], jac_str[512], inv_sub[512], as[64], bs[64], cs[64], ds[64], arg_txt[256];
    bq_fmt(&ar, qa, as, sizeof as); bq_fmt(&ar, qb, bs, sizeof bs);
    bq_fmt(&ar, qc, cs, sizeof cs); bq_fmt(&ar, qd, ds, sizeof ds);
    if (!expr_text(e, rad_arg, arg_txt, sizeof arg_txt)) { ra_destroy(&ar); return 0; }
    if (bq_is_zero(qc)) {
        BigQ qa_d = bq_div(&ar, qa, qd), qb_d = bq_div(&ar, qb, qd);
        char ads[64], bds[64], js[64];
        bq_fmt(&ar, qa_d, ads, sizeof ads); bq_fmt(&ar, qb_d, bds, sizeof bds);
        bq_fmt(&ar, bq_div(&ar, bq_from_i64(rad_k), qa_d), js, sizeof js);
        snprintf(x_sub, sizeof x_sub, "((%c^%d-(%s))/(%s))", xch, rad_k, bds, ads);
        snprintf(jac_str, sizeof jac_str, "(%s)*%c^%d", js, xch, rad_k - 1);
    } else {
        BigQ det = bq_sub(&ar, bq_mul(&ar, qa, qd), bq_mul(&ar, qb, qc));
        BigQ kdet = bq_mul(&ar, bq_from_i64(rad_k), det);
        char kds[64]; bq_fmt(&ar, kdet, kds, sizeof kds);
        snprintf(x_sub, sizeof x_sub, "(((%s)*%c^%d-(%s))/((%s)-(%s)*%c^%d))", ds, xch, rad_k, bs, as, cs, xch, rad_k);
        snprintf(jac_str, sizeof jac_str, "((%s)*%c^%d/(((%s)-(%s)*%c^%d)^2))", kds, xch, rad_k - 1, as, cs, xch, rad_k);
    }
    if (rad_k == 2) snprintf(inv_sub, sizeof inv_sub, "sqrt(%s)", arg_txt);
    else if (rad_k == 3) snprintf(inv_sub, sizeof inv_sub, "cbrt(%s)", arg_txt);
    else snprintf(inv_sub, sizeof inv_sub, "(%s)^(1/%d)", arg_txt, rad_k);

    /* Recursive AST printer replacing rad_arg^(1/m) with x^(k/m) and bare var with x_sub */
    char *sub_src = ra_alloc(&ar, 8192);
    if (!sub_src) { ra_destroy(&ar); return 0; }
    /* Emit nodes bottom-up into strings */
    char **strs = ra_calloc(&ar, (size_t)(root + 1), sizeof(char *));
    if (!strs) { ra_destroy(&ar); return 0; }
    for (int i = 1; i <= root && !ar.aborted; i++) {
        const Node *nd = n + i;
        char buf[2048];
        if (!(nd->mask & vbit)) {
            if (!expr_text(e, i, buf, sizeof buf)) { ra_destroy(&ar); return 0; }
        } else if (nd->op == X + var) {
            snprintf(buf, sizeof buf, "%s", x_sub);
        } else if (nd->op == SQRT && ast_equal(n, nd->a, rad_arg)) {
            snprintf(buf, sizeof buf, "(%c^%d)", xch, rad_k / 2);
        } else if (nd->op == CBRT && ast_equal(n, nd->a, rad_arg)) {
            snprintf(buf, sizeof buf, "(%c^%d)", xch, rad_k / 3);
        } else if (nd->op == POWER && ast_equal(n, nd->a, rad_arg)) {
            BigQ ex;
            if (ast_const_bq(&ar, n, nd->b, &ex)) {
                BigQ p_u = bq_mul(&ar, ex, bq_from_i64(rad_k));
                int64_t iv = 0;
                if (bq_to_i64(p_u, &iv)) snprintf(buf, sizeof buf, "(%c^(%lld))", xch, (long long)iv);
                else { ra_destroy(&ar); return 0; }
            } else {
                snprintf(buf, sizeof buf, "((%s)^(%s))", strs[nd->a], strs[nd->b]);
            }
        } else if (nd->op == NEG) {
            snprintf(buf, sizeof buf, "(-(%s))", strs[nd->a]);
        } else if (nd->op >= ADD && nd->op <= POWER) {
            char opch = "+-*/%^"[nd->op - ADD];
            snprintf(buf, sizeof buf, "((%s)%c(%s))", strs[nd->a], opch, strs[nd->b]);
        } else {
            /* Unary function: sin, cos, exp, ln, etc. */
            const char *fn = NULL;
            switch (nd->op) {
            case SIN: fn="sin"; break; case COS: fn="cos"; break; case TAN: fn="tan"; break;
            case COT: fn="cot"; break; case SINH: fn="sinh"; break; case COSH: fn="cosh"; break;
            case TANH: fn="tanh"; break; case EXP: fn="exp"; break; case LN: fn="ln"; break;
            case ATAN: fn="atan"; break; case ABS: fn="abs"; break;
            default: ra_destroy(&ar); return 0;
            }
            snprintf(buf, sizeof buf, "%s(%s)", fn, strs[nd->a]);
        }
        size_t len = strlen(buf) + 1;
        strs[i] = ra_alloc(&ar, len);
        if (!strs[i]) { ra_destroy(&ar); return 0; }
        memcpy(strs[i], buf, len);
    }
    int nw = snprintf(sub_src, 8192, "(%s)*(%s)", strs[root], jac_str);
    if (nw <= 0 || nw >= 8192) { ra_destroy(&ar); return 0; }

    char err[ERRLEN] = {0};
    Expr *sub_e = expr_symbolic(sub_src, err);
    if (!sub_e) { ra_destroy(&ar); return 0; }

    step(log, "双射根式换元：令 u = %s，反解 %c = %s，d%c = %s du。\n"
              "  双射代数变换保持初等可积性，转入完整超越 Risch 算法求解。\n",
         inv_sub, xch, x_sub, xch, jac_str);

    char sub_out[RESLEN] = {0};
    int st = risch_trans_integrate(sub_e, var, sub_out, sizeof sub_out, log);
    expr_free(sub_e);
    ra_destroy(&ar);

    if (st < 0) {
        step(log, "  换元后的超越积分已证明无初等原函数。因双射根式代换有初等逆变换，"
                  "故原积分也不存在初等原函数。\n");
        return -1;
    }
    if (st > 0) {
        if (!replace_var_token(sub_out, xch, inv_sub, out, cap)) return 0;
        return st;
    }
    return 0;
}

/* ==================== 4c. Bijective Exp/Log Pullback into Algebraic Risch ==================== */
/* Handles e.g. sqrt(1 + exp(x)), 1/sqrt(1 + exp(3*x)), sqrt(ln(x)), 1/sqrt(1 + ln(x)^3)! */
static int bijective_trans_to_alg_pullback(const Expr *e, int var, char *out, size_t cap, StepLog *log) {
    const Node *n = e->nodes;
    int root = e->root, vbit = 1 << var;
    if (n[root].mask != vbit) return 0;

    RischArena ar;
    ra_init(&ar, 16u * 1024u * 1024u, 5000000LL);
    DFTower T; df_tower_init(&T, &ar);
    int Lx = df_add_var(&T, "x");

    /* Find the exp(a*x+b) node with minimal |a| so exp(3*x) + exp(x) always picks exp(x) regardless of AST order */
    int target_id = 0, is_exp = 0;
    BigQ qa = bq_zero(), qb = bq_zero();
    for (int i = 1; i < root; i++) {
        if (n[i].op == EXP && (n[i].mask & vbit)) {
            DFElem arg;
            if (ast_parse_qx(&T, Lx, n, n[i].a, var, &arg) && df_is_poly(&T, arg) && arg.num.deg == 1) {
                BigQ a_cand = arg.num.c[1].q, b_cand = dp_coeff(&T, arg.num, 0).q;
                if (!target_id || bq_cmp(&ar, bq_abs(a_cand), bq_abs(qa)) < 0) {
                    target_id = i;
                    is_exp = 1;
                    qa = a_cand;
                    qb = b_cand;
                }
            }
        }
    }
    if (!target_id) { ra_destroy(&ar); return 0; }

    /* Verify that every path to x goes through target_id (or exp(k*(a*x+b)) if is_exp!) */
    int *outside = ra_calloc(&ar, (size_t)(root + 1), sizeof(int));
    if (!outside) { ra_destroy(&ar); return 0; }
    for (int j = 1; j <= root; j++) {
        if (ast_equal(n, j, target_id)) { outside[j] = 0; continue; }
        if (is_exp && n[j].op == EXP && (n[j].mask & vbit)) {
            DFElem arg;
            if (ast_parse_qx(&T, Lx, n, n[j].a, var, &arg) && df_is_poly(&T, arg) && arg.num.deg == 1) {
                BigQ r = bq_div(&ar, arg.num.c[1].q, qa);
                int64_t k = 0;
                if (bq_to_i64(r, &k) && k != 0 && k >= -12 && k <= 12 &&
                    bq_eq(bq_mul(&ar, r, qb), dp_coeff(&T, arg.num, 0).q)) {
                    outside[j] = 0;
                    continue;
                }
            }
        }
        outside[j] = (n[j].op == X + var) || outside[n[j].a] || outside[n[j].b] || outside[n[j].c];
    }
    if (outside[root]) { ra_destroy(&ar); return 0; }

    /* Substitute u = target_id (written with variable xch), dx = du / (a*u) for exp */
    if (!is_exp) { ra_destroy(&ar); return 0; } /* For ln(ax+b), dx = exp(u)/a du adds exp back; keep exp pullback */

    char xch = (char)('x' + var);
    char inv_sub[256];
    if (!expr_text(e, target_id, inv_sub, sizeof inv_sub)) { ra_destroy(&ar); return 0; }

    char **strs = ra_calloc(&ar, (size_t)(root + 1), sizeof(char *));
    if (!strs) { ra_destroy(&ar); return 0; }
    for (int j = 1; j <= root && !ar.aborted; j++) {
        if (outside[j]) continue;
        const Node *nd = n + j;
        char buf[2048];
        if (!(nd->mask & vbit)) {
            if (!expr_text(e, j, buf, sizeof buf)) { ra_destroy(&ar); return 0; }
        } else if (ast_equal(n, j, target_id)) {
            snprintf(buf, sizeof buf, "%c", xch);
        } else if (nd->op == EXP) {
            DFElem arg;
            ast_parse_qx(&T, Lx, n, nd->a, var, &arg);
            int64_t k = 0; bq_to_i64(bq_div(&ar, arg.num.c[1].q, qa), &k);
            snprintf(buf, sizeof buf, "(%c^(%lld))", xch, (long long)k);
        } else if (nd->op == NEG) {
            snprintf(buf, sizeof buf, "(-(%s))", strs[nd->a]);
        } else if (nd->op >= ADD && nd->op <= POWER) {
            char opch = "+-*/%^"[nd->op - ADD];
            snprintf(buf, sizeof buf, "((%s)%c(%s))", strs[nd->a], opch, strs[nd->b]);
        } else if (nd->op == SQRT) {
            snprintf(buf, sizeof buf, "sqrt(%s)", strs[nd->a]);
        } else if (nd->op == CBRT) {
            snprintf(buf, sizeof buf, "cbrt(%s)", strs[nd->a]);
        } else {
            ra_destroy(&ar);
            return 0;
        }
        size_t len = strlen(buf) + 1;
        strs[j] = ra_alloc(&ar, len);
        if (!strs[j]) { ra_destroy(&ar); return 0; }
        memcpy(strs[j], buf, len);
    }
    BigQ inv_a = bq_inv(&ar, qa);
    char ias[64]; bq_fmt(&ar, inv_a, ias, sizeof ias);
    char sub_src[8192], err[ERRLEN] = {0};
    int nw = snprintf(sub_src, sizeof sub_src, "(%s)*(%s)/(%c)", strs[root], ias, xch);
    ra_destroy(&ar);
    if (nw <= 0 || nw >= (int)sizeof sub_src) return 0;

    Expr *sub_e = expr_symbolic(sub_src, err);
    if (!sub_e) return 0;

    step(log, "可逆指数代换转代数域：令 u = %s，d%c = (%s)/u du，化为纯代数积分。\n", inv_sub, xch, ias);
    char sub_out[RESLEN] = {0};
    int st = chebyshev_integrate(sub_e, var, sub_out, sizeof sub_out, log);
    if (!st) st = hyperelliptic_integrate(sub_e, var, sub_out, sizeof sub_out, log);
    expr_free(sub_e);

    if (st < 0) {
        step(log, "  代数域积分已证明无初等原函数，由可逆初等代换推得原积分亦无初等原函数。\n");
        return -1;
    }
    if (st > 0) {
        if (!replace_var_token(sub_out, xch, inv_sub, out, cap)) return 0;
        return st;
    }
    return 0;
}

/* ==================== 4d. Exact Inverse Trig (asin/acos) Reduction ==================== */
/* Handles P(x) * asin(u) or P(x) * acos(u) via exact IBP into our algebraic Risch engine! */
static int inv_trig_alg_integrate(const Expr *e, int var, char *out, size_t cap, StepLog *log) {
    const Node *n = e->nodes;
    int root = e->root, vbit = 1 << var;
    if (n[root].mask != vbit) return 0;
    int id = root, other = 0;
    if (n[root].op == MUL) {
        if (n[n[root].a].op == ASIN || n[n[root].a].op == ACOS) { id = n[root].a; other = n[root].b; }
        else if (n[n[root].b].op == ASIN || n[n[root].b].op == ACOS) { id = n[root].b; other = n[root].a; }
    }
    if (n[id].op != ASIN && n[id].op != ACOS) return 0;

    RischArena ar;
    ra_init(&ar, 16u * 1024u * 1024u, 5000000LL);
    DFTower T; df_tower_init(&T, &ar);
    char xname[2] = {(char)('x' + var), 0};
    int Lx = df_add_var(&T, xname);

    DPoly P = dp_one(&T, Lx);
    if (other) {
        DFElem p_el;
        if (!ast_parse_qx(&T, Lx, n, other, var, &p_el) || !df_is_poly(&T, p_el)) {
            ra_destroy(&ar); return 0;
        }
        P = p_el.num;
    }
    DFElem u_el;
    if (!ast_parse_qx(&T, Lx, n, n[id].a, var, &u_el)) { ra_destroy(&ar); return 0; }
    DFElem du_el = df_deriv(&T, u_el);

    /* Integrate polynomial P -> V */
    DPoly V = {Lx, P.deg + 1, ra_alloc(&ar, (size_t)(P.deg + 2) * sizeof(DFElem))};
    if (!V.c) { ra_destroy(&ar); return 0; }
    V.c[0] = df_zero(&T, 0);
    for (int i = 0; i <= P.deg; i++) V.c[i + 1] = df_div(&T, P.c[i], df_from_i64(&T, 0, i + 1));
    V = dp_trim(V);

    /* Remaining algebraic integrand h = V * (du / sqrt(1 - u^2)) (negated for acos) */
    DFElem one_m_u2 = df_sub(&T, df_one(&T, Lx), df_mul(&T, u_el, u_el));
    DFElem coeff = df_mul(&T, df_from_poly(&T, Lx, V), du_el);
    if (n[id].op == ACOS) coeff = df_neg(&T, coeff);

    char vs[1024], cs[1024], rs[1024], ustr[512], h_src[4096], err[ERRLEN] = {0};
    if (!df_fmt(&T, df_from_poly(&T, Lx, V), vs, sizeof vs) ||
        !df_fmt(&T, coeff, cs, sizeof cs) ||
        !df_fmt(&T, one_m_u2, rs, sizeof rs) ||
        !expr_text(e, id, ustr, sizeof ustr)) {
        ra_destroy(&ar); return 0;
    }
    ra_destroy(&ar);
    snprintf(h_src, sizeof h_src, "(%s)/sqrt(%s)", cs, rs);
    Expr *eh = expr_symbolic(h_src, err);
    if (!eh) return 0;

    step(log, "反三角分部降阶：取 V = %s，u = %s，剩余代数积分 ∫(%s) d%s。\n", vs, ustr, h_src, xname);
    char h_out[RESLEN] = {0};
    int st = hyperelliptic_integrate(eh, var, h_out, sizeof h_out, log);
    if (!st) st = chebyshev_integrate(eh, var, h_out, sizeof h_out, log);
    expr_free(eh);

    if (st < 0) {
        step(log, "  剩余代数积分已证明无初等原函数，故原反三角积分亦无初等原函数。\n");
        return -1;
    }
    if (st > 0) {
        int nw = snprintf(out, cap, "(%s)*(%s)-(%s)", vs, ustr, h_out);
        if (nw <= 0 || (size_t)nw >= cap) return 0;
        return st;
    }
    return 0;
}

/* ==================== Public Entry Points ==================== */

int risch_alg_integrate(const Expr *e, int var, char *out, size_t cap, StepLog *log) {
    if (!e || !out || cap < 2 || var < 0 || var > 2) return 0;
    out[0] = 0;
    StepLog saved = log ? *log : (StepLog){0};
    int st = 0;

    /* 1. Complete Genus-0 quadratic & Trager Hyperelliptic R(x, sqrt(S(x))) first
       (yields globally valid antiderivatives without artificial x=0 branch splits) */
    st = hyperelliptic_integrate(e, var, out, cap, log);
    if (st != 0) return st;

    /* 2. Chebyshev binomial differentials x^m * (a + b*x^n)^p */
    st = chebyshev_integrate(e, var, out, cap, log);
    if (st != 0) return st;

    /* 3. Exact asin/acos reduction into Algebraic Risch */
    st = inv_trig_alg_integrate(e, var, out, cap, log);
    if (st != 0) return st;

    /* 4. Bijective radical pullback u = (a*x+b)^(1/n) -> Transcendental Risch */
    st = bijective_radical_pullback(e, var, out, cap, log);
    if (st != 0) return st;

    /* 5. Bijective exp pullback into Algebraic Risch */
    st = bijective_trans_to_alg_pullback(e, var, out, cap, log);
    if (st != 0) return st;

    /* 6. Radical-over-Transcendental RDE f1 * R^(p/q) over K = C(x)(t_1,...,t_n) */
    st = radical_over_trans_rde(e, var, out, cap, log);
    if (st != 0) return st;

    if (log) {
        *log = saved;
        if (log->buf && log->len < log->cap) log->buf[log->len] = 0;
    }
    return 0;
}

int risch_full_integrate(const Expr *e, int var, char *out, size_t cap, StepLog *log) {
    if (!e || !out || cap < 2 || var < 0 || var > 2) return 0;
    out[0] = 0;
    /* Try complete Transcendental Risch first (handles arbitrary-height mixed exp/log/trig/atan/params) */
    int st = risch_trans_integrate(e, var, out, cap, log);
    if (st != 0) return st;
    /* Otherwise try complete Algebraic & Mixed Risch */
    return risch_alg_integrate(e, var, out, cap, log);
}
