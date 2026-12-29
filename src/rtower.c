/* Elementary AST -> Independent Differential Tower Compiler,
   Risch Structure Theorem (Risch 1979 / Bronstein Theorem 9.3.1),
   Generator Base-Rooting Refinement, and Symbolic Complex-to-Real Realifier. */
#include "rtower.h"
#include "risch.h"
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_CONSTS 24
#define MAX_SCALES 24

typedef struct {
    char key[256];       /* canonical identifier/expression */
    char expr_str[256];
    int is_alg;
    BigQ alg_radicand;   /* for sqrt(q) algebraic constants: s^2 - q = 0 */
    int is_complex_exp;  /* 1 iff DF_CONST_TRANS representing exp(re_arg + i*im_arg) */
    char re_arg[192];
    char im_arg[192];
    int level;           /* assigned tower level */
} ConstSpec;

typedef struct {
    char key[256];       /* generator tag */
    int denom;           /* base-rooting divisor d >= 1 */
} ScaleSpec;

typedef struct {
    RischArena *ar;
    const Expr *e;
    int var;
    int var_bit;
    int input_has_imag;
    int need_imag;
    int has_algebraic;
    int has_unsupported;
    int need_rebuild;

    ConstSpec consts[MAX_CONSTS];
    int nconsts;

    ScaleSpec scales[MAX_SCALES];
    int nscales;

    DFTower *T;
    StepLog *log;
} Builder;

/* Helper: append/lookup a constant spec (triggers rebuild if tower already passed var_level) */
static int find_const_idx(const Builder *B, const char *key) {
    for (int i = 0; i < B->nconsts; i++) {
        if (strcmp(B->consts[i].key, key) == 0) return i;
    }
    return -1;
}

static int ensure_const_trans(Builder *B, const char *key, const char *expr_str) {
    int idx = find_const_idx(B, key);
    if (idx >= 0) return idx;
    if (B->nconsts >= MAX_CONSTS) { B->ar->aborted = 1; return -1; }
    idx = B->nconsts++;
    memset(&B->consts[idx], 0, sizeof(ConstSpec));
    snprintf(B->consts[idx].key, sizeof B->consts[idx].key, "%s", key);
    snprintf(B->consts[idx].expr_str, sizeof B->consts[idx].expr_str, "%s", expr_str);
    B->consts[idx].level = -1;
    if (B->T && B->T->var_level > 0) B->need_rebuild = 1;
    return idx;
}

static int ensure_const_sqrt(Builder *B, BigQ rad) {
    char k[256], es[256], qs[128];
    if (!bq_fmt(B->ar, rad, qs, sizeof qs)) return -1;
    snprintf(k, sizeof k, "sqrt(%s)", qs);
    snprintf(es, sizeof es, "sqrt(%s)", qs);
    int idx = find_const_idx(B, k);
    if (idx >= 0) return idx;
    if (B->nconsts >= MAX_CONSTS) { B->ar->aborted = 1; return -1; }
    idx = B->nconsts++;
    memset(&B->consts[idx], 0, sizeof(ConstSpec));
    snprintf(B->consts[idx].key, sizeof B->consts[idx].key, "%s", k);
    snprintf(B->consts[idx].expr_str, sizeof B->consts[idx].expr_str, "%s", es);
    B->consts[idx].is_alg = 1;
    B->consts[idx].alg_radicand = rad;
    B->consts[idx].level = -1;
    if (B->T && B->T->var_level > 0) B->need_rebuild = 1;
    return idx;
}

static void ensure_imag(Builder *B) {
    if (!B->need_imag) {
        B->need_imag = 1;
        if (B->T && B->T->var_level > 0 && B->T->imag_level == 0) B->need_rebuild = 1;
    }
}

static int get_scale_denom(const Builder *B, const char *key) {
    for (int i = 0; i < B->nscales; i++) {
        if (strcmp(B->scales[i].key, key) == 0) return B->scales[i].denom;
    }
    return 1;
}

static void record_scale_denom(Builder *B, const char *key, int d) {
    if (d <= 1) return;
    for (int i = 0; i < B->nscales; i++) {
        if (strcmp(B->scales[i].key, key) == 0) {
            int g = B->scales[i].denom, b = d;
            while (b) { int t = g % b; g = b; b = t; }
            int lcm = (B->scales[i].denom / g) * d;
            if (lcm > 32) { B->ar->aborted = 1; return; }
            if (lcm != B->scales[i].denom) {
                B->scales[i].denom = lcm;
                B->need_rebuild = 1;
            }
            return;
        }
    }
    if (B->nscales >= MAX_SCALES) { B->ar->aborted = 1; return; }
    snprintf(B->scales[B->nscales].key, sizeof B->scales[B->nscales].key, "%s", key);
    B->scales[B->nscales].denom = d;
    B->nscales++;
    B->need_rebuild = 1;
}

/* Pre-scan AST for constants, unsupported ops, and whether 'i' is needed */
static void prescan_ast(Builder *B) {
    const Node *n = B->e->nodes;
    int root = B->e->root;
    int vbit = B->var_bit;
    for (int j = 1; j <= root; j++) {
        int op = n[j].op;
        if (op == ICON) { B->input_has_imag = 1; B->need_imag = 1; }
        else if (op == PICON || op == TAU) ensure_const_trans(B, "pi", "pi");
        else if (op == X || op == Y || op == Z) {
            int v = op - X;
            if (v != B->var) {
                char nm[2] = {(char)('x' + v), 0};
                ensure_const_trans(B, nm, nm);
            }
        } else if (op == SIN || op == COS || op == TAN || op == COT || op == ATAN) {
            if (n[j].mask & vbit) B->need_imag = 1;
        } else if (op == ASIN || op == ACOS) {
            if (n[j].mask & vbit) B->has_algebraic = 1;
        } else if (op == LOG2) {
            ensure_const_trans(B, "ln(2)", "ln(2)");
        } else if (op == LOG10) {
            ensure_const_trans(B, "ln(10)", "ln(10)");
        } else if (op == SQRT || op == CBRT) {
            if (n[j].mask & vbit) B->has_algebraic = 1;
        } else if (op == MOD || op == SIGN || op == FLOOR || op == CEIL || op == ROUND ||
                   op == MINIMUM || op == MAXIMUM || op == ATAN2 || op == HYPOT ||
                   op == PROB_OP || (op >= ERF && op <= CLAUSEN)) {
            B->has_unsupported = 1;
        } else if (op == ABS) {
            /* ABS is allowed only directly inside LN(ABS(...)) or on a constant */
            if (n[j].mask & vbit) {
                int used_outside_ln = 0;
                for (int k = j + 1; k <= root; k++) {
                    if (n[k].a == j || n[k].b == j || n[k].c == j) {
                        if (n[k].op != LN) used_outside_ln = 1;
                    }
                }
                if (j == root) used_outside_ln = 1;
                if (used_outside_ln) B->has_unsupported = 1;
            }
        }
    }
}

/* Helper: try to evaluate a constant AST node as an exact BigQ */
static int eval_const_q(RischArena *ar, const Node *t, int idx, int var_bit, BigQ *out) {
    if (idx <= 0) return 0;
    const Node *n = t + idx;
    if (n->mask & var_bit) return 0;
    if (n->op == NUM) {
        int ok = 0;
        BigQ q = bq_from_literal(ar, n->name, &ok);
        if (!ok) return 0;
        *out = q;
        return 1;
    }
    if (n->op == NEG) {
        BigQ a;
        if (!eval_const_q(ar, t, n->a, var_bit, &a)) return 0;
        *out = bq_neg(a);
        return 1;
    }
    if (n->op == FACT) {
        BigQ a; int64_t k = 0;
        if (!eval_const_q(ar, t, n->a, var_bit, &a) || !bq_to_i64(a, &k) || k < 0 || k > 50) return 0;
        BigInt f = bi_one();
        for (int64_t i = 2; i <= k; i++) f = bi_mul(ar, f, bi_from_i64(i));
        *out = bq_make(ar, f, bi_one());
        return !ar->aborted;
    }
    if (n->op == ADD || n->op == SUB || n->op == MUL || n->op == DIV || n->op == POWER) {
        BigQ a, b;
        if (!eval_const_q(ar, t, n->a, var_bit, &a) || !eval_const_q(ar, t, n->b, var_bit, &b)) return 0;
        if (n->op == ADD) { *out = bq_add(ar, a, b); return !ar->aborted; }
        if (n->op == SUB) { *out = bq_sub(ar, a, b); return !ar->aborted; }
        if (n->op == MUL) { *out = bq_mul(ar, a, b); return !ar->aborted; }
        if (n->op == DIV) { if (bq_is_zero(b)) return 0; *out = bq_div(ar, a, b); return !ar->aborted; }
        int64_t e = 0;
        if (!bq_to_i64(b, &e) || e < -1000 || e > 1000) return 0;
        if (e <= 0 && bq_is_zero(a)) return 0;
        *out = bq_pow(ar, a, (int)e);
        return !ar->aborted;
    }
    if (n->op == SQRT) {
        BigQ a;
        if (!eval_const_q(ar, t, n->a, var_bit, &a) || a.num.sign < 0) return 0;
        BigInt rn, rd;
        if (bi_is_perfect_square(ar, a.num, &rn) && bi_is_perfect_square(ar, a.den, &rd)) {
            *out = bq_make(ar, rn, rd);
            return !ar->aborted;
        }
        return 0;
    }
    return 0;
}

/* Risch Structure Theorem helper:
   Collect basis = { Da_j/a_j : j in L } U { Db_k : k in E } at current top level L_top.
   Returns count of transcendental generators above var_level, storing their tower levels in gen_levels[]
   and their derivative basis elements in basis[]. */
static int collect_structure_basis(const DFTower *T, int L_top, int *gen_levels, DFElem *basis) {
    int m = 0;
    for (int k = T->var_level + 1; k <= L_top; k++) {
        if (T->gen[k].kind == DF_LOG || T->gen[k].kind == DF_EXP) {
            gen_levels[m] = k;
            basis[m] = df_lift(T, T->gen[k].dt, L_top);
            m++;
        }
    }
    return m;
}

/* Forward declaration */
static DFElem compile_log_elem(Builder *B, DFElem u, int abslog, int is_atan_log, const char *atan_arg_str);
static DFElem compile_exp_elem(Builder *B, DFElem v, int is_imag_exp, const char *imag_phase_str);

/* Compile a constant log(c) where c in C* */
static DFElem compile_const_log(Builder *B, DFElem c, int abslog) {
    DFTower *T = B->T;
    int top = T->nlevels - 1;
    BigQ q;
    if (df_to_q(T, c, &q)) {
        if (bq_is_one(q)) return df_zero(T, top);
        if (bq_is_neg_one(q)) {
            if (abslog) return df_zero(T, top);
            ensure_imag(B);
            int p_idx = ensure_const_trans(B, "pi", "pi");
            if (B->need_rebuild || p_idx < 0 || T->imag_level <= 0) return df_zero(T, top);
            return df_mul(T, df_lift(T, df_gen(T, T->imag_level), top),
                             df_lift(T, df_gen(T, B->consts[p_idx].level), top));
        }
        if (abslog && q.num.sign < 0) q = bq_neg(q);
        if (q.num.sign > 0) {
            char qs[128], key[256];
            if (bq_fmt(B->ar, q, qs, sizeof qs)) {
                snprintf(key, sizeof key, "ln(%s)", qs);
                int idx = ensure_const_trans(B, key, key);
                if (B->need_rebuild || idx < 0 || B->consts[idx].level < 0) return df_zero(T, top);
                return df_lift(T, df_gen(T, B->consts[idx].level), top);
            }
        }
    }
    /* Check if c == e (constant trans "e") */
    int e_idx = find_const_idx(B, "e");
    if (e_idx >= 0 && B->consts[e_idx].level > 0) {
        if (df_eq(T, c, df_lift(T, df_gen(T, B->consts[e_idx].level), c.level)))
            return df_one(T, top);
    }
    char cs[200], key[256];
    if (!rt_format_elem(T, c, 0, cs, sizeof cs)) { B->ar->aborted = 1; return df_zero(T, top); }
    snprintf(key, sizeof key, abslog ? "ln(abs(%s))" : "ln(%s)", cs);
    int idx = ensure_const_trans(B, key, key);
    if (B->need_rebuild || idx < 0 || B->consts[idx].level < 0) return df_zero(T, top);
    return df_lift(T, df_gen(T, B->consts[idx].level), top);
}

/* Compile a constant exp(c) where c in C */
static DFElem compile_const_exp(Builder *B, DFElem c) {
    DFTower *T = B->T;
    int top = T->nlevels - 1;
    if (df_is_zero(c)) return df_one(T, top);
    BigQ q;
    if (df_to_q(T, c, &q) && bq_is_one(q)) {
        int idx = ensure_const_trans(B, "e", "e");
        if (B->need_rebuild || idx < 0 || B->consts[idx].level < 0) return df_one(T, top);
        return df_lift(T, df_gen(T, B->consts[idx].level), top);
    }
    /* Check if c == k * ln(a) for an existing constant ln(a) or i*pi */
    int p_idx = find_const_idx(B, "pi");
    if (p_idx >= 0 && B->consts[p_idx].level > 0 && T->imag_level > 0) {
        DFElem ipi = df_mul(T, df_lift(T, df_gen(T, T->imag_level), top),
                               df_lift(T, df_gen(T, B->consts[p_idx].level), top));
        DFElem ratio = df_div(T, df_lift(T, c, top), ipi);
        BigQ rk;
        if (df_to_q(T, ratio, &rk)) {
            int64_t iv = 0;
            if (bq_to_i64(rk, &iv)) return (iv & 1) ? df_from_i64(T, top, -1) : df_one(T, top);
            BigQ half = bq_from_frac(B->ar, 1, 2), nhalf = bq_from_frac(B->ar, -1, 2);
            if (bq_eq(rk, half)) return df_lift(T, df_gen(T, T->imag_level), top);
            if (bq_eq(rk, nhalf)) return df_neg(T, df_lift(T, df_gen(T, T->imag_level), top));
        }
    }
    char cs[200], key[256];
    if (!rt_format_elem(T, c, 0, cs, sizeof cs)) { B->ar->aborted = 1; return df_one(T, top); }
    snprintf(key, sizeof key, "exp(%s)", cs);
    int idx = ensure_const_trans(B, key, key);
    if (idx >= 0 && T->imag_level > 0 && !B->input_has_imag && !B->consts[idx].is_complex_exp) {
        char cre[192] = {0}, cim[192] = {0};
        int rz = 1, iz = 1;
        if (rt_split_real_imag(T, c, cre, sizeof cre, cim, sizeof cim, &rz, &iz) && !iz) {
            B->consts[idx].is_complex_exp = 1;
            snprintf(B->consts[idx].re_arg, sizeof B->consts[idx].re_arg, "%s", rz ? "" : cre);
            snprintf(B->consts[idx].im_arg, sizeof B->consts[idx].im_arg, "%s", cim);
        }
    }
    if (B->need_rebuild || idx < 0 || B->consts[idx].level < 0) return df_one(T, top);
    return df_lift(T, df_gen(T, B->consts[idx].level), top);
}

/* Core single-atom log adjunction with Risch Structure Theorem */
static DFElem compile_log_single(Builder *B, DFElem u, int abslog, int is_atan_log, const char *atan_arg_str) {
    DFTower *T = B->T;
    int top = T->nlevels - 1;
    u = df_lift(T, u, top);
    if (df_is_zero(u)) { B->ar->aborted = 1; return df_zero(T, top); }
    DFElem du = df_deriv(T, u);
    if (df_is_zero(du)) return compile_const_log(B, u, abslog);
    DFElem logd = df_div(T, du, u);

    /* Risch Structure Theorem: solve logd = sum_{j in L} q_j*(Da_j/a_j) + sum_{k in E} q_k*Db_k over Q */
    int gen_levels[DF_MAX_LEVELS];
    DFElem basis[DF_MAX_LEVELS];
    int m = collect_structure_basis(T, top, gen_levels, basis);
    BigQ coeffs[DF_MAX_LEVELS];
    int dep = (m > 0) ? df_solve_q_linear(T, top, logd, basis, m, coeffs) : 0;
    if (dep < 0) { B->ar->aborted = 1; return df_zero(T, top); }
    if (dep == 1) {
        /* Dependent! ln(u) = sum_{j in L} q_j * t_j + sum_{k in E} q_k * b_k + c_0 */
        DFElem w = df_zero(T, top);
        BigInt lcm_r = bi_one();
        for (int i = 0; i < m; i++) {
            if (bq_is_zero(coeffs[i])) continue;
            lcm_r = bi_lcm(B->ar, lcm_r, coeffs[i].den);
            int k = gen_levels[i];
            DFElem term = (T->gen[k].kind == DF_LOG) ? df_lift(T, df_gen(T, k), top)
                                                     : df_lift(T, T->gen[k].arg, top);
            w = df_add(T, w, df_mul(T, df_from_q(T, top, coeffs[i]), term));
        }
        /* Compute constant ratio R = u^r * prod a_j^(-r*q_j) * prod t_k^(-r*q_k) */
        int64_t rv = 1;
        DFElem c0 = df_zero(T, top);
        if (bi_fits_i64(lcm_r, &rv) && rv >= 1 && rv <= 24) {
            DFElem R = df_pow(T, u, (int)rv);
            for (int i = 0; i < m && !B->ar->aborted; i++) {
                if (bq_is_zero(coeffs[i])) continue;
                BigQ rq = bq_mul(B->ar, coeffs[i], bq_from_i64(rv));
                int64_t iv = 0;
                if (!bq_to_i64(rq, &iv) || iv < -64 || iv > 64) { rv = 0; break; }
                int k = gen_levels[i];
                DFElem base = (T->gen[k].kind == DF_LOG) ? df_lift(T, T->gen[k].arg, top)
                                                         : df_lift(T, df_gen(T, k), top);
                R = df_mul(T, R, df_pow(T, base, -(int)iv));
            }
            if (rv >= 1 && !B->ar->aborted && df_is_zero(df_deriv(T, R))) {
                c0 = df_mul(T, df_from_q(T, top, bq_from_frac(B->ar, 1, rv)),
                               compile_const_log(B, R, abslog));
            }
        }
        return df_add(T, w, c0);
    }

    /* Independent transcendental log! Adjoin at minimal possible level */
    int minL = top;
    while (minL > T->var_level && df_can_lower(T, u) && df_can_lower(T, logd)) {
        u = df_lower(T, u);
        logd = df_lower(T, logd);
        minL--;
    }
    char u_str[440], expr_str[512], name[32];
    if (is_atan_log && atan_arg_str && atan_arg_str[0]) {
        /* Format as (2*i)*atan(arg) so when divided by (2*i) or realified it's exact */
        snprintf(expr_str, sizeof expr_str, "ln((1+i*(%s))/(1-i*(%s)))", atan_arg_str, atan_arg_str);
    } else {
        if (!rt_format_elem(T, u, 0, u_str, sizeof u_str)) { B->ar->aborted = 1; return df_zero(T, top); }
        snprintf(expr_str, sizeof expr_str, abslog ? "ln(abs(%s))" : "ln(%s)", u_str);
    }
    snprintf(name, sizeof name, "t%d", T->nlevels - T->var_level);
    int newL = df_add_log(T, name, expr_str, u, logd, abslog);
    if (newL < 0) return df_zero(T, top);
    T->gen[newL].is_atan_log = is_atan_log;
    if (is_atan_log && atan_arg_str && atan_arg_str[0]) {
        /* Keep atan argument handy in expr_str when realifying */
        snprintf(T->gen[newL].expr_str, sizeof T->gen[newL].expr_str, "%s", expr_str);
    }
    return df_gen(T, newL);
}

/* Split rational Q(x) log arguments into irreducible factors over Q[x] before adjoining */
static DFElem compile_log_elem(Builder *B, DFElem u, int abslog, int is_atan_log, const char *atan_arg_str) {
    DFTower *T = B->T;
    int top = T->nlevels - 1;
    u = df_lift(T, u, top);
    if (df_is_zero(u)) { B->ar->aborted = 1; return df_zero(T, top); }
    if (df_is_zero(df_deriv(T, u))) return compile_const_log(B, u, abslog);

    /* If u lies in Q(x) and is not a special atan log, factor numerator & denominator over Q[x] */
    DFElem ux;
    if (!is_atan_log && df_project(T, u, T->var_level, &ux)) {
        /* Check if all coefficients of ux.num and ux.den lie in Q */
        int all_q = 1;
        BQPoly np = {ux.num.deg, ra_alloc(B->ar, (size_t)(ux.num.deg + 1) * sizeof(BigQ))};
        BQPoly dp = {ux.den.deg, ra_alloc(B->ar, (size_t)(ux.den.deg + 1) * sizeof(BigQ))};
        if (np.c && dp.c) {
            for (int i = 0; i <= ux.num.deg && all_q; i++)
                if (!df_to_q(T, ux.num.c[i], &np.c[i])) all_q = 0;
            for (int i = 0; i <= ux.den.deg && all_q; i++)
                if (!df_to_q(T, ux.den.c[i], &dp.c[i])) all_q = 0;
        } else all_q = 0;

        if (all_q && (np.deg > 1 || dp.deg > 0 || (np.deg == 1 && !bq_is_one(np.c[1])))) {
            BigQ scale_c = bq_div(B->ar, np.c[np.deg], dp.c[dp.deg]);
            BQPoly *nfacs = NULL, *dfacs = NULL;
            int *nmults = NULL, *dmults = NULL;
            int nnf = np.deg > 0 ? bqp_factor_q(B->ar, np, &nfacs, &nmults) : 0;
            int ndf = dp.deg > 0 ? bqp_factor_q(B->ar, dp, &dfacs, &dmults) : 0;
            if (nnf >= 0 && ndf >= 0 && !B->ar->aborted) {
                /* Keep real sign positive if possible by negating one odd-multiplicity factor */
                int flip_n = -1, flip_d = -1;
                if (scale_c.num.sign < 0 && !abslog && !B->input_has_imag) {
                    for (int i = 0; i < nnf; i++) if (nmults[i] & 1) { flip_n = i; break; }
                    if (flip_n < 0) for (int i = 0; i < ndf; i++) if (dmults[i] & 1) { flip_d = i; break; }
                    if (flip_n >= 0 || flip_d >= 0) scale_c = bq_neg(scale_c);
                }
                /* If we only have one factor with mult 1 and scale_c == 1, no split happened */
                int total_parts = nnf + ndf;
                int trivial = (total_parts == 1 && nnf == 1 && nmults[0] == 1 && bq_is_one(scale_c));
                if (!trivial && (scale_c.num.sign > 0 || abslog || B->input_has_imag)) {
                    DFElem sum = compile_const_log(B, df_from_q(T, T->nlevels - 1, scale_c), abslog);
                    for (int i = 0; i < nnf && !B->ar->aborted && !B->need_rebuild; i++) {
                        DPoly p = dp_zero(T->var_level);
                        p.deg = nfacs[i].deg;
                        p.c = ra_alloc(B->ar, (size_t)(p.deg + 1) * sizeof(DFElem));
                        if (!p.c) return df_zero(T, T->nlevels - 1);
                        for (int j = 0; j <= p.deg; j++) {
                            BigQ cj = (i == flip_n) ? bq_neg(nfacs[i].c[j]) : nfacs[i].c[j];
                            p.c[j] = df_from_q(T, T->var_level - 1, cj);
                        }
                        DFElem lg = compile_log_single(B, df_from_poly(T, T->var_level, p), abslog, 0, NULL);
                        int cur_top = T->nlevels - 1;
                        sum = df_add(T, df_lift(T, sum, cur_top),
                                        df_mul(T, df_from_i64(T, cur_top, nmults[i]), df_lift(T, lg, cur_top)));
                    }
                    for (int i = 0; i < ndf && !B->ar->aborted && !B->need_rebuild; i++) {
                        DPoly p = dp_zero(T->var_level);
                        p.deg = dfacs[i].deg;
                        p.c = ra_alloc(B->ar, (size_t)(p.deg + 1) * sizeof(DFElem));
                        if (!p.c) return df_zero(T, T->nlevels - 1);
                        for (int j = 0; j <= p.deg; j++) {
                            BigQ cj = (i == flip_d) ? bq_neg(dfacs[i].c[j]) : dfacs[i].c[j];
                            p.c[j] = df_from_q(T, T->var_level - 1, cj);
                        }
                        DFElem lg = compile_log_single(B, df_from_poly(T, T->var_level, p), abslog, 0, NULL);
                        int cur_top = T->nlevels - 1;
                        sum = df_sub(T, df_lift(T, sum, cur_top),
                                        df_mul(T, df_from_i64(T, cur_top, dmults[i]), df_lift(T, lg, cur_top)));
                    }
                    return sum;
                }
            }
        }
    }

    return compile_log_single(B, u, abslog, is_atan_log, atan_arg_str);
}

/* Core exp adjunction with Risch Structure Theorem + Base-Rooting Refinement */
static DFElem compile_exp_elem(Builder *B, DFElem v, int is_imag_exp, const char *imag_phase_str) {
    DFTower *T = B->T;
    int top = T->nlevels - 1;
    v = df_lift(T, v, top);
    DFElem dv = df_deriv(T, v);
    if (df_is_zero(dv)) return compile_const_exp(B, v);

    /* Risch Structure Theorem: solve dv = sum_{j in L} q_j*(Da_j/a_j) + sum_{k in E} q_k*Db_k over Q */
    int gen_levels[DF_MAX_LEVELS];
    DFElem basis[DF_MAX_LEVELS];
    int m = collect_structure_basis(T, top, gen_levels, basis);
    BigQ coeffs[DF_MAX_LEVELS];
    int dep = (m > 0) ? df_solve_q_linear(T, top, dv, basis, m, coeffs) : 0;
    if (dep < 0) { B->ar->aborted = 1; return df_one(T, top); }
    if (dep == 1) {
        /* Check if any log generator has a non-integer rational coefficient -> algebraic radical! */
        int need_refine = 0;
        for (int i = 0; i < m; i++) {
            if (bq_is_zero(coeffs[i])) continue;
            int k = gen_levels[i];
            if (!bq_is_int(coeffs[i])) {
                if (T->gen[k].kind == DF_LOG) {
                    /* e.g. exp(1/2 * ln(x)) = sqrt(x) -> algebraic! */
                    B->has_algebraic = 1;
                    return df_one(T, top);
                } else {
                    /* Rational multiple of an EXP generator! Trigger base-rooting refinement! */
                    int64_t dv_den = 1;
                    if (!bi_fits_i64(coeffs[i].den, &dv_den) || dv_den > 32) {
                        B->ar->aborted = 1; return df_one(T, top);
                    }
                    record_scale_denom(B, T->gen[k].name, (int)dv_den);
                    need_refine = 1;
                }
            }
        }
        if (need_refine) return df_one(T, top);

        /* All q_i are integers! exp(v) = exp(c) * prod a_j^q_j * prod t_k^q_k */
        DFElem linear_part = df_zero(T, top);
        DFElem prod = df_one(T, top);
        for (int i = 0; i < m; i++) {
            if (bq_is_zero(coeffs[i])) continue;
            int64_t iv = 0;
            if (!bq_to_i64(coeffs[i], &iv) || iv < -64 || iv > 64) {
                B->ar->aborted = 1; return df_one(T, top);
            }
            int k = gen_levels[i];
            if (T->gen[k].kind == DF_LOG) {
                linear_part = df_add(T, linear_part,
                    df_mul(T, df_from_i64(T, top, iv), df_lift(T, df_gen(T, k), top)));
                prod = df_mul(T, prod, df_pow(T, df_lift(T, T->gen[k].arg, top), (int)iv));
            } else {
                linear_part = df_add(T, linear_part,
                    df_mul(T, df_from_i64(T, top, iv), df_lift(T, T->gen[k].arg, top)));
                prod = df_mul(T, prod, df_pow(T, df_lift(T, df_gen(T, k), top), (int)iv));
            }
        }
        DFElem c = df_sub(T, v, linear_part);
        DFElem ec = compile_const_exp(B, c);
        int cur_top = T->nlevels - 1;
        return df_mul(T, df_lift(T, ec, cur_top), df_lift(T, prod, cur_top));
    }

    /* Strip any real additive constant c from v = v0 + c so exp(x+1) = e * exp(x);
       keep imaginary phase shifts intact inside exp(i*(y*x + z))! */
    DFElem c_shift = df_zero(T, top);
    if (!is_imag_exp && v.level == T->var_level && v.den.deg == 0 && v.num.deg >= 1) {
        DFElem c0 = v.num.c[0];
        if (!df_is_zero(c0)) {
            c_shift = df_lift(T, c0, top);
            v = df_sub(T, v, c_shift);
        }
    }

    /* Independent transcendental exp! Check if this generator slot has a base-rooting scale denom */
    char name[32];
    snprintf(name, sizeof name, "t%d", T->nlevels - T->var_level);
    int scale_d = get_scale_denom(B, name);
    DFElem base_v = v, base_dv = dv;
    if (scale_d > 1) {
        DFElem inv_d = df_from_q(T, top, bq_from_frac(B->ar, 1, scale_d));
        base_v = df_mul(T, v, inv_d);
        base_dv = df_mul(T, dv, inv_d);
    }

    char v_str[440], expr_str[512];
    if (!rt_format_elem(T, base_v, 0, v_str, sizeof v_str)) { B->ar->aborted = 1; return df_one(T, top); }
    snprintf(expr_str, sizeof expr_str, "exp(%s)", v_str);
    int newL = df_add_exp(T, name, expr_str, base_v, base_dv);
    if (newL < 0) return df_one(T, top);
    T->gen[newL].is_imag_exp = is_imag_exp;
    (void)imag_phase_str;

    DFElem gen_val = df_pow(T, df_gen(T, newL), scale_d);
    if (!df_is_zero(c_shift)) {
        DFElem ec = compile_const_exp(B, c_shift);
        int cur_top = T->nlevels - 1;
        gen_val = df_mul(T, df_lift(T, ec, cur_top), df_lift(T, gen_val, cur_top));
    }
    return gen_val;
}

/* Recursively compile an AST node into the differential tower */
static DFElem compile_node(Builder *B, int idx) {
    DFTower *T = B->T;
    int top = T->nlevels - 1;
    if (B->ar->aborted || B->need_rebuild || B->has_algebraic || B->has_unsupported)
        return df_zero(T, top);
    const Node *n = B->e->nodes + idx;
    int op = n->op;

    /* Constant rational shortcut */
    if (!(n->mask & B->var_bit) && op != ICON && op != PICON && op != TAU && op != ECON &&
        op != X && op != Y && op != Z) {
        BigQ cq;
        if (eval_const_q(B->ar, B->e->nodes, idx, B->var_bit, &cq)) {
            return df_from_q(T, T->nlevels - 1, cq);
        }
    }

    switch (op) {
    case NUM: {
        int ok = 0;
        BigQ q = bq_from_literal(B->ar, n->name, &ok);
        if (!ok) { B->ar->aborted = 1; return df_zero(T, top); }
        return df_from_q(T, top, q);
    }
    case X: case Y: case Z: {
        int v = op - X;
        if (v == B->var) return df_lift(T, df_gen(T, T->var_level), top);
        char nm[2] = {(char)('x' + v), 0};
        int ci = ensure_const_trans(B, nm, nm);
        if (B->need_rebuild || ci < 0 || B->consts[ci].level < 0) return df_zero(T, top);
        return df_lift(T, df_gen(T, B->consts[ci].level), top);
    }
    case ICON:
        ensure_imag(B);
        if (B->need_rebuild || T->imag_level <= 0) return df_zero(T, top);
        return df_lift(T, df_gen(T, T->imag_level), top);
    case PICON: {
        int ci = ensure_const_trans(B, "pi", "pi");
        if (B->need_rebuild || ci < 0 || B->consts[ci].level < 0) return df_zero(T, top);
        return df_lift(T, df_gen(T, B->consts[ci].level), top);
    }
    case TAU: {
        int ci = ensure_const_trans(B, "pi", "pi");
        if (B->need_rebuild || ci < 0 || B->consts[ci].level < 0) return df_zero(T, top);
        return df_mul(T, df_from_i64(T, top, 2), df_lift(T, df_gen(T, B->consts[ci].level), top));
    }
    case ECON: {
        int ci = ensure_const_trans(B, "e", "e");
        if (B->need_rebuild || ci < 0 || B->consts[ci].level < 0) return df_zero(T, top);
        return df_lift(T, df_gen(T, B->consts[ci].level), top);
    }
    case NEG:
        return df_neg(T, compile_node(B, n->a));
    case ADD: case SUB: case MUL: case DIV: {
        DFElem a = compile_node(B, n->a);
        DFElem b = compile_node(B, n->b);
        if (B->ar->aborted || B->need_rebuild || B->has_algebraic || B->has_unsupported)
            return df_zero(T, T->nlevels - 1);
        int cur = T->nlevels - 1;
        a = df_lift(T, a, cur);
        b = df_lift(T, b, cur);
        if (op == ADD) return df_add(T, a, b);
        if (op == SUB) return df_sub(T, a, b);
        if (op == MUL) return df_mul(T, a, b);
        if (df_is_zero(b)) { B->ar->aborted = 1; return df_zero(T, cur); }
        return df_div(T, a, b);
    }
    case POWER: {
        /* e^b -> exp(b) */
        if (B->e->nodes[n->a].op == ECON) {
            DFElem b = compile_node(B, n->b);
            if (B->ar->aborted || B->need_rebuild || B->has_algebraic || B->has_unsupported)
                return df_zero(T, T->nlevels - 1);
            return compile_exp_elem(B, b, 0, NULL);
        }
        /* Integer constant exponent? */
        BigQ bq;
        if (eval_const_q(B->ar, B->e->nodes, n->b, B->var_bit, &bq)) {
            int64_t iv = 0;
            if (bq_to_i64(bq, &iv) && iv >= -256 && iv <= 256) {
                DFElem a = compile_node(B, n->a);
                if (B->ar->aborted || B->need_rebuild || B->has_algebraic || B->has_unsupported)
                    return df_zero(T, T->nlevels - 1);
                if (iv <= 0 && df_is_zero(a)) { B->ar->aborted = 1; return df_zero(T, T->nlevels - 1); }
                return df_pow(T, a, (int)iv);
            }
            /* Non-integer rational exponent on variable expression -> check if base is exp(u) */
            if (n->mask & B->var_bit) {
                if (B->e->nodes[n->a].op == EXP) {
                    DFElem u = compile_node(B, B->e->nodes[n->a].a);
                    if (B->ar->aborted || B->need_rebuild) return df_zero(T, T->nlevels - 1);
                    int cur = T->nlevels - 1;
                    return compile_exp_elem(B, df_mul(T, df_from_q(T, cur, bq), df_lift(T, u, cur)), 0, NULL);
                }
                B->has_algebraic = 1;
                return df_zero(T, T->nlevels - 1);
            }
        }
        /* General a^b = exp(b * ln(a)) */
        DFElem a = compile_node(B, n->a);
        DFElem b = compile_node(B, n->b);
        if (B->ar->aborted || B->need_rebuild || B->has_algebraic || B->has_unsupported)
            return df_zero(T, T->nlevels - 1);
        DFElem la = compile_log_elem(B, a, 0, 0, NULL);
        if (B->ar->aborted || B->need_rebuild || B->has_algebraic || B->has_unsupported)
            return df_zero(T, T->nlevels - 1);
        int cur = T->nlevels - 1;
        return compile_exp_elem(B, df_mul(T, df_lift(T, b, cur), df_lift(T, la, cur)), 0, NULL);
    }
    case EXP: {
        DFElem v = compile_node(B, n->a);
        if (B->ar->aborted || B->need_rebuild || B->has_algebraic || B->has_unsupported)
            return df_zero(T, T->nlevels - 1);
        return compile_exp_elem(B, v, 0, NULL);
    }
    case LN: case LOG2: case LOG10: {
        int arg_idx = n->a;
        int abslog = 0;
        if (op == LN && B->e->nodes[arg_idx].op == ABS) {
            abslog = 1;
            arg_idx = B->e->nodes[arg_idx].a;
        }
        DFElem u = compile_node(B, arg_idx);
        if (B->ar->aborted || B->need_rebuild || B->has_algebraic || B->has_unsupported)
            return df_zero(T, T->nlevels - 1);
        DFElem lg = compile_log_elem(B, u, abslog, 0, NULL);
        if (op == LN || B->need_rebuild || B->ar->aborted) return lg;
        const char *bk = (op == LOG2) ? "ln(2)" : "ln(10)";
        int ci = ensure_const_trans(B, bk, bk);
        if (B->need_rebuild || ci < 0 || B->consts[ci].level < 0) return df_zero(T, T->nlevels - 1);
        int cur = T->nlevels - 1;
        return df_div(T, df_lift(T, lg, cur), df_lift(T, df_gen(T, B->consts[ci].level), cur));
    }
    case SINH: case COSH: case TANH: {
        DFElem u = compile_node(B, n->a);
        if (B->ar->aborted || B->need_rebuild || B->has_algebraic || B->has_unsupported)
            return df_zero(T, T->nlevels - 1);
        DFElem E = compile_exp_elem(B, u, 0, NULL);
        if (B->ar->aborted || B->need_rebuild || B->has_algebraic || B->has_unsupported)
            return df_zero(T, T->nlevels - 1);
        int cur = T->nlevels - 1;
        E = df_lift(T, E, cur);
        DFElem invE = df_inv(T, E);
        DFElem two = df_from_i64(T, cur, 2);
        if (op == SINH) return df_div(T, df_sub(T, E, invE), two);
        if (op == COSH) return df_div(T, df_add(T, E, invE), two);
        DFElem E2 = df_mul(T, E, E);
        DFElem one = df_one(T, cur);
        return df_div(T, df_sub(T, E2, one), df_add(T, E2, one));
    }
    case SIN: case COS: case TAN: case COT: {
        if (!(n->mask & B->var_bit)) {
            char txt[256];
            if (!expr_text(B->e, idx, txt, sizeof txt)) { B->has_unsupported = 1; return df_zero(T, top); }
            int ci = ensure_const_trans(B, txt, txt);
            if (B->need_rebuild || ci < 0 || B->consts[ci].level < 0) return df_zero(T, top);
            return df_lift(T, df_gen(T, B->consts[ci].level), top);
        }
        ensure_imag(B);
        if (B->need_rebuild || T->imag_level <= 0) return df_zero(T, top);
        DFElem u = compile_node(B, n->a);
        if (B->ar->aborted || B->need_rebuild || B->has_algebraic || B->has_unsupported)
            return df_zero(T, T->nlevels - 1);
        int cur = T->nlevels - 1;
        DFElem imag = df_lift(T, df_gen(T, T->imag_level), cur);
        DFElem iu = df_mul(T, imag, df_lift(T, u, cur));
        char u_txt[256] = {0};
        expr_text(B->e, n->a, u_txt, sizeof u_txt);
        DFElem E = compile_exp_elem(B, iu, !B->input_has_imag, u_txt);
        if (B->ar->aborted || B->need_rebuild || B->has_algebraic || B->has_unsupported)
            return df_zero(T, T->nlevels - 1);
        cur = T->nlevels - 1;
        E = df_lift(T, E, cur);
        imag = df_lift(T, df_gen(T, T->imag_level), cur);
        DFElem invE = df_inv(T, E);
        DFElem two = df_from_i64(T, cur, 2);
        if (op == SIN) return df_div(T, df_sub(T, E, invE), df_mul(T, two, imag));
        if (op == COS) return df_div(T, df_add(T, E, invE), two);
        DFElem E2 = df_mul(T, E, E);
        DFElem one = df_one(T, cur);
        if (op == TAN) return df_div(T, df_sub(T, E2, one), df_mul(T, imag, df_add(T, E2, one)));
        return df_div(T, df_mul(T, imag, df_add(T, E2, one)), df_sub(T, E2, one));
    }
    case ATAN: {
        if (!(n->mask & B->var_bit)) {
            char txt[256];
            if (!expr_text(B->e, idx, txt, sizeof txt)) { B->has_unsupported = 1; return df_zero(T, top); }
            int ci = ensure_const_trans(B, txt, txt);
            if (B->need_rebuild || ci < 0 || B->consts[ci].level < 0) return df_zero(T, top);
            return df_lift(T, df_gen(T, B->consts[ci].level), top);
        }
        ensure_imag(B);
        if (B->need_rebuild || T->imag_level <= 0) return df_zero(T, top);
        DFElem u = compile_node(B, n->a);
        if (B->ar->aborted || B->need_rebuild || B->has_algebraic || B->has_unsupported)
            return df_zero(T, T->nlevels - 1);
        int cur = T->nlevels - 1;
        DFElem imag = df_lift(T, df_gen(T, T->imag_level), cur);
        DFElem one = df_one(T, cur);
        DFElem iu = df_mul(T, imag, df_lift(T, u, cur));
        DFElem ratio = df_div(T, df_add(T, one, iu), df_sub(T, one, iu));
        char u_txt[256] = {0};
        expr_text(B->e, n->a, u_txt, sizeof u_txt);
        DFElem lg = compile_log_elem(B, ratio, 0, 1, u_txt);
        if (B->ar->aborted || B->need_rebuild || B->has_algebraic || B->has_unsupported)
            return df_zero(T, T->nlevels - 1);
        cur = T->nlevels - 1;
        imag = df_lift(T, df_gen(T, T->imag_level), cur);
        return df_div(T, df_lift(T, lg, cur), df_mul(T, df_from_i64(T, cur, 2), imag));
    }
    case SQRT: {
        if (n->mask & B->var_bit) { B->has_algebraic = 1; return df_zero(T, top); }
        BigQ q;
        if (eval_const_q(B->ar, B->e->nodes, n->a, B->var_bit, &q) && q.num.sign > 0) {
            int ci = ensure_const_sqrt(B, q);
            if (B->need_rebuild || ci < 0 || B->consts[ci].level < 0) return df_zero(T, top);
            return df_lift(T, df_gen(T, B->consts[ci].level), top);
        }
        if (eval_const_q(B->ar, B->e->nodes, n->a, B->var_bit, &q) && q.num.sign < 0) {
            ensure_imag(B);
            BigQ pq = bq_neg(q);
            BigInt rn, rd;
            if (bi_is_perfect_square(B->ar, pq.num, &rn) && bi_is_perfect_square(B->ar, pq.den, &rd)) {
                if (B->need_rebuild || T->imag_level <= 0) return df_zero(T, top);
                return df_mul(T, df_from_q(T, top, bq_make(B->ar, rn, rd)),
                                 df_lift(T, df_gen(T, T->imag_level), top));
            }
            int ci = ensure_const_sqrt(B, pq);
            if (B->need_rebuild || ci < 0 || B->consts[ci].level < 0 || T->imag_level <= 0)
                return df_zero(T, top);
            return df_mul(T, df_lift(T, df_gen(T, B->consts[ci].level), top),
                             df_lift(T, df_gen(T, T->imag_level), top));
        }
        char txt[256];
        if (!expr_text(B->e, idx, txt, sizeof txt)) { B->has_unsupported = 1; return df_zero(T, top); }
        int ci = ensure_const_trans(B, txt, txt);
        if (B->need_rebuild || ci < 0 || B->consts[ci].level < 0) return df_zero(T, top);
        return df_lift(T, df_gen(T, B->consts[ci].level), top);
    }
    case RAD: {
        int ci = ensure_const_trans(B, "pi", "pi");
        if (B->need_rebuild || ci < 0 || B->consts[ci].level < 0) return df_zero(T, top);
        DFElem a = compile_node(B, n->a);
        int cur = T->nlevels - 1;
        return df_mul(T, df_lift(T, a, cur),
                         df_mul(T, df_lift(T, df_gen(T, B->consts[ci].level), cur),
                                   df_from_q(T, cur, bq_from_frac(B->ar, 1, 180))));
    }
    case DEG: {
        int ci = ensure_const_trans(B, "pi", "pi");
        if (B->need_rebuild || ci < 0 || B->consts[ci].level < 0) return df_zero(T, top);
        DFElem a = compile_node(B, n->a);
        int cur = T->nlevels - 1;
        return df_div(T, df_mul(T, df_lift(T, a, cur), df_from_i64(T, cur, 180)),
                         df_lift(T, df_gen(T, B->consts[ci].level), cur));
    }
    default:
        if (op == CBRT || op == ASIN || op == ACOS) B->has_algebraic = 1;
        else B->has_unsupported = 1;
        return df_zero(T, top);
    }
}

int rt_build_transcendental(RischArena *ar, const Expr *e, int var, RTBuild *out, StepLog *log) {
    memset(out, 0, sizeof *out);
    out->var = var;
    if (!e || !e->nodes || e->root <= 0 || var < 0 || var > 2) return 0;

    Builder B;
    memset(&B, 0, sizeof B);
    B.ar = ar;
    B.e = e;
    B.var = var;
    B.var_bit = 1 << var;
    B.log = log;

    prescan_ast(&B);
    out->input_has_imag = B.input_has_imag;
    out->has_algebraic = B.has_algebraic;
    out->has_unsupported = B.has_unsupported;
    if (B.has_algebraic || B.has_unsupported || ar->aborted) return 0;

    char vname[2] = {(char)('x' + var), 0};

    for (int pass = 0; pass < 8; pass++) {
        B.need_rebuild = 0;
        df_tower_init(&out->T, ar);
        B.T = &out->T;

        /* 1. Adjoin algebraic constant i first if needed */
        if (B.need_imag) {
            if (df_add_imag(&out->T) < 0) return 0;
        }
        /* 2. Adjoin all registered constants below var_level */
        for (int i = 0; i < B.nconsts; i++) {
            if (B.consts[i].is_alg) {
                int L = out->T.nlevels;
                DPoly mp = dp_zero(L);
                mp.deg = 2;
                mp.c = ra_alloc(ar, 3 * sizeof(DFElem));
                if (!mp.c) return 0;
                mp.c[0] = df_from_q(&out->T, L - 1, bq_neg(B.consts[i].alg_radicand));
                mp.c[1] = df_zero(&out->T, L - 1);
                mp.c[2] = df_one(&out->T, L - 1);
                char nm[32];
                snprintf(nm, sizeof nm, "s%d", i + 1);
                B.consts[i].level = df_add_const_alg(&out->T, nm, B.consts[i].expr_str, mp);
            } else {
                int cL = df_add_const_trans(&out->T, B.consts[i].expr_str, B.consts[i].expr_str);
                B.consts[i].level = cL;
                if (cL > 0 && B.consts[i].is_complex_exp) {
                    out->T.gen[cL].is_complex_exp = 1;
                    snprintf(out->T.gen[cL].re_arg, sizeof out->T.gen[cL].re_arg, "%s", B.consts[i].re_arg);
                    snprintf(out->T.gen[cL].im_arg, sizeof out->T.gen[cL].im_arg, "%s", B.consts[i].im_arg);
                }
            }
            if (B.consts[i].level < 0) return 0;
        }
        /* 3. Adjoin base integration variable x */
        if (df_add_var(&out->T, vname) < 0) return 0;

        /* 4. Compile AST root */
        DFElem val = compile_node(&B, e->root);
        out->has_algebraic = B.has_algebraic;
        out->has_unsupported = B.has_unsupported;
        if (B.has_algebraic || B.has_unsupported || ar->aborted) return 0;
        if (!B.need_rebuild) {
            out->integrand = df_lift(&out->T, val, out->T.nlevels - 1);
            out->ok = 1;
            return 1;
        }
    }
    return 0;
}

int rt_build_pair(RischArena *ar, const Expr *e1, const Expr *e2, int var,
                  RTBuild *out, DFElem *v1, DFElem *v2) {
    memset(out, 0, sizeof *out);
    out->var = var;
    if (!e1 || !e2 || var < 0 || var > 2) return 0;

    Builder B;
    memset(&B, 0, sizeof B);
    B.ar = ar; B.var = var; B.var_bit = 1 << var;

    B.e = e1; prescan_ast(&B);
    B.e = e2; prescan_ast(&B);
    out->input_has_imag = B.input_has_imag;
    out->has_algebraic = B.has_algebraic;
    out->has_unsupported = B.has_unsupported;
    if (B.has_algebraic || B.has_unsupported || ar->aborted) return 0;

    char vname[2] = {(char)('x' + var), 0};
    for (int pass = 0; pass < 8; pass++) {
        B.need_rebuild = 0;
        df_tower_init(&out->T, ar);
        B.T = &out->T;
        if (B.need_imag && df_add_imag(&out->T) < 0) return 0;
        for (int i = 0; i < B.nconsts; i++) {
            if (B.consts[i].is_alg) {
                int L = out->T.nlevels;
                DPoly mp = {L, 2, ra_alloc(ar, 3 * sizeof(DFElem))};
                if (!mp.c) return 0;
                mp.c[0] = df_from_q(&out->T, L - 1, bq_neg(B.consts[i].alg_radicand));
                mp.c[1] = df_zero(&out->T, L - 1);
                mp.c[2] = df_one(&out->T, L - 1);
                char nm[32]; snprintf(nm, sizeof nm, "s%d", i + 1);
                B.consts[i].level = df_add_const_alg(&out->T, nm, B.consts[i].expr_str, mp);
            } else {
                int cL = df_add_const_trans(&out->T, B.consts[i].expr_str, B.consts[i].expr_str);
                B.consts[i].level = cL;
                if (cL > 0 && B.consts[i].is_complex_exp) {
                    out->T.gen[cL].is_complex_exp = 1;
                    snprintf(out->T.gen[cL].re_arg, sizeof out->T.gen[cL].re_arg, "%s", B.consts[i].re_arg);
                    snprintf(out->T.gen[cL].im_arg, sizeof out->T.gen[cL].im_arg, "%s", B.consts[i].im_arg);
                }
            }
            if (B.consts[i].level < 0) return 0;
        }
        if (df_add_var(&out->T, vname) < 0) return 0;

        B.e = e1;
        DFElem a1 = compile_node(&B, e1->root);
        B.e = e2;
        DFElem a2 = compile_node(&B, e2->root);
        out->has_algebraic = B.has_algebraic;
        out->has_unsupported = B.has_unsupported;
        if (B.has_algebraic || B.has_unsupported || ar->aborted) return 0;
        if (!B.need_rebuild) {
            int top = out->T.nlevels - 1;
            *v1 = df_lift(&out->T, a1, top);
            *v2 = df_lift(&out->T, a2, top);
            out->ok = 1;
            return 1;
        }
    }
    return 0;
}

/* ==================== Formatting & Symbolic Complex-to-Real Realification ==================== */

/* Format a DFElem using exact expr_strs of all generators (no realification) */
static int fmt_raw_poly(const DFTower *T, DPoly p, char *buf, size_t cap);

static int fmt_raw_elem(const DFTower *T, DFElem a, char *buf, size_t cap) {
    if (!buf || cap < 2) return 0;
    if (a.level == 0) return bq_fmt(T->ar, a.q, buf, cap);
    if (df_is_zero(a)) { strcpy(buf, "0"); return 1; }
    if (df_is_alg_level(T, a.level) || a.den.deg == 0) {
        return fmt_raw_poly(T, a.num, buf, cap);
    }
    char *ns = ra_alloc(T->ar, 4096);
    char *ds = ra_alloc(T->ar, 4096);
    if (!ns || !ds) return 0;
    if (!fmt_raw_poly(T, a.num, ns, 4096) || !fmt_raw_poly(T, a.den, ds, 4096)) return 0;
    int np = (strchr(ns + (ns[0] == '-' ? 1 : 0), '+') != NULL ||
              strchr(ns + (ns[0] == '-' ? 1 : 0), '-') != NULL ||
              strchr(ns, '/') != NULL);
    int dp = (strchr(ds + (ds[0] == '-' ? 1 : 0), '+') != NULL ||
              strchr(ds + (ds[0] == '-' ? 1 : 0), '-') != NULL ||
              strchr(ds, '*') != NULL || strchr(ds, '/') != NULL);
    int n = snprintf(buf, cap, "%s%s%s/%s%s%s",
                     np ? "(" : "", ns, np ? ")" : "",
                     dp ? "(" : "", ds, dp ? ")" : "");
    return n > 0 && (size_t)n < cap;
}

static int fmt_raw_poly(const DFTower *T, DPoly p, char *buf, size_t cap) {
    if (!buf || cap < 2) return 0;
    p = dp_trim(p);
    if (p.deg < 0) { strcpy(buf, "0"); return 1; }
    const char *gstr = T->gen[p.level].expr_str;
    int g_need_paren = (strchr(gstr, '+') != NULL || strchr(gstr, '-') != NULL ||
                        strchr(gstr, '*') != NULL || strchr(gstr, '/') != NULL) &&
                       strncmp(gstr, "exp(", 4) != 0 && strncmp(gstr, "ln(", 3) != 0 &&
                       strncmp(gstr, "sqrt(", 5) != 0;
    size_t pos = 0;
    buf[0] = 0;
    char *cs = ra_alloc(T->ar, 4096);
    if (!cs) return 0;
    for (int i = p.deg; i >= 0; i--) {
        if (df_is_zero(p.c[i])) continue;
        if (!fmt_raw_elem(T, p.c[i], cs, 4096)) return 0;
        int is_one = (strcmp(cs, "1") == 0);
        int is_neg1 = (strcmp(cs, "-1") == 0);
        int need_paren = (strchr(cs + (cs[0] == '-' ? 1 : 0), '+') != NULL ||
                          strchr(cs + (cs[0] == '-' ? 1 : 0), '-') != NULL ||
                          strchr(cs, '/') != NULL);
        int n = 0;
        if (pos > 0) {
            if (cs[0] == '-' && !need_paren) {
                n = snprintf(buf + pos, cap - pos, "-");
                if (n < 0 || (size_t)n >= cap - pos) return 0;
                pos += (size_t)n;
                memmove(cs, cs + 1, strlen(cs));
                is_one = (strcmp(cs, "1") == 0);
                is_neg1 = 0;
            } else {
                n = snprintf(buf + pos, cap - pos, "+");
                if (n < 0 || (size_t)n >= cap - pos) return 0;
                pos += (size_t)n;
            }
        }
        if (i == 0) {
            n = snprintf(buf + pos, cap - pos, "%s", cs);
        } else {
            char atom[600];
            if (g_need_paren) snprintf(atom, sizeof atom, "(%s)", gstr);
            else snprintf(atom, sizeof atom, "%s", gstr);
            if (is_one) n = snprintf(buf + pos, cap - pos, "%s", atom);
            else if (is_neg1) n = snprintf(buf + pos, cap - pos, "-%s", atom);
            else if (need_paren) n = snprintf(buf + pos, cap - pos, "(%s)*%s", cs, atom);
            else n = snprintf(buf + pos, cap - pos, "%s*%s", cs, atom);
            if (n < 0 || (size_t)n >= cap - pos) return 0;
            pos += (size_t)n;
            n = (i > 1) ? snprintf(buf + pos, cap - pos, "^%d", i) : 0;
        }
        if (n < 0 || (size_t)n >= cap - pos) return 0;
        pos += (size_t)n;
    }
    return 1;
}

/* ==================== Symbolic Real/Imaginary Splitting for Realification ==================== */

/* Evaluate a DFElem as (re, im) strings free of 'i', expanding:
   - i -> (0, 1)
   - exp(a + i*b) -> (exp(a)*cos(b), exp(a)*sin(b))
   - ln((1+i*u)/(1-i*u)) (atan log) -> (0, 2*atan(u))
   - ln(u + i*v) -> (1/2*ln(u^2+v^2), atan(v/u))
*/
typedef struct {
    char *re;
    char *im;
    int rz, iz; /* 1 iff identically zero */
} CStr;

static CStr cstr_make(RischArena *ar, const char *re, const char *im) {
    CStr s;
    s.rz = (!re || !*re || strcmp(re, "0") == 0);
    s.iz = (!im || !*im || strcmp(im, "0") == 0);
    if (s.rz) s.re = "0";
    else { size_t n = strlen(re) + 1; s.re = ra_alloc(ar, n); if (s.re) memcpy(s.re, re, n); }
    if (s.iz) s.im = "0";
    else { size_t n = strlen(im) + 1; s.im = ra_alloc(ar, n); if (s.im) memcpy(s.im, im, n); }
    return s;
}

static int needs_p_add(const char *s) {
    if (!s || !*s) return 0;
    int depth = 0;
    for (int i = (s[0] == '-' ? 1 : 0); s[i]; i++) {
        if (s[i] == '(') depth++;
        else if (s[i] == ')') depth--;
        else if (depth == 0 && (s[i] == '+' || s[i] == '-')) return 1;
    }
    return 0;
}

static char *r_neg(RischArena *ar, const char *a, int az) {
    if (az) return "0";
    if (a[0] == '-' && !needs_p_add(a)) {
        size_t n = strlen(a);
        char *r = ra_alloc(ar, n);
        if (r) memcpy(r, a + 1, n);
        return r;
    }
    int p = needs_p_add(a);
    size_t n = strlen(a) + 4;
    char *r = ra_alloc(ar, n);
    if (r) snprintf(r, n, p ? "-(%s)" : "-%s", a);
    return r;
}

static char *r_add(RischArena *ar, const char *a, int az, const char *b, int bz) {
    if (az) return (char *)(bz ? "0" : b);
    if (bz) return (char *)a;
    size_t n = strlen(a) + strlen(b) + 4;
    char *r = ra_alloc(ar, n);
    if (!r) return "0";
    if (b[0] == '-' && !needs_p_add(b)) snprintf(r, n, "%s%s", a, b);
    else snprintf(r, n, "%s+%s", a, b);
    return r;
}

static char *r_sub(RischArena *ar, const char *a, int az, const char *b, int bz) {
    if (bz) return (char *)(az ? "0" : a);
    if (az) return r_neg(ar, b, bz);
    int p = needs_p_add(b);
    size_t n = strlen(a) + strlen(b) + 6;
    char *r = ra_alloc(ar, n);
    if (!r) return "0";
    if (!p && b[0] == '-') snprintf(r, n, "%s+%s", a, b + 1);
    else snprintf(r, n, p ? "%s-(%s)" : "%s-%s", a, b);
    return r;
}

static char *r_mul(RischArena *ar, const char *a, int az, const char *b, int bz) {
    if (az || bz) return "0";
    if (strcmp(a, "1") == 0) return (char *)b;
    if (strcmp(b, "1") == 0) return (char *)a;
    if (strcmp(a, "-1") == 0) return r_neg(ar, b, 0);
    if (strcmp(b, "-1") == 0) return r_neg(ar, a, 0);
    int pa = needs_p_add(a) || strchr(a, '/') != NULL;
    int pb = needs_p_add(b) || strchr(b, '/') != NULL || b[0] == '-';
    size_t n = strlen(a) + strlen(b) + 8;
    char *r = ra_alloc(ar, n);
    if (r) snprintf(r, n, "%s%s%s*%s%s%s", pa ? "(" : "", a, pa ? ")" : "", pb ? "(" : "", b, pb ? ")" : "");
    return r ? r : "0";
}

static char *r_div(RischArena *ar, const char *a, int az, const char *b) {
    if (az) return "0";
    if (strcmp(b, "1") == 0) return (char *)a;
    if (strcmp(b, "-1") == 0) return r_neg(ar, a, 0);
    int pa = needs_p_add(a) || strchr(a, '/') != NULL;
    int pb = needs_p_add(b) || strchr(b, '*') != NULL || strchr(b, '/') != NULL || b[0] == '-';
    size_t n = strlen(a) + strlen(b) + 8;
    char *r = ra_alloc(ar, n);
    if (r) snprintf(r, n, "%s%s%s/%s%s%s", pa ? "(" : "", a, pa ? ")" : "", pb ? "(" : "", b, pb ? ")" : "");
    return r ? r : "0";
}

static CStr cstr_add(RischArena *ar, CStr a, CStr b) {
    return cstr_make(ar, r_add(ar, a.re, a.rz, b.re, b.rz), r_add(ar, a.im, a.iz, b.im, b.iz));
}

static CStr cstr_mul(RischArena *ar, CStr a, CStr b) {
    if ((a.rz && a.iz) || (b.rz && b.iz)) return cstr_make(ar, "0", "0");
    char *ar_br = r_mul(ar, a.re, a.rz, b.re, b.rz);
    char *ai_bi = r_mul(ar, a.im, a.iz, b.im, b.iz);
    char *ar_bi = r_mul(ar, a.re, a.rz, b.im, b.iz);
    char *ai_br = r_mul(ar, a.im, a.iz, b.re, b.rz);
    char *re = r_sub(ar, ar_br, a.rz || b.rz, ai_bi, a.iz || b.iz);
    char *im = r_add(ar, ar_bi, a.rz || b.iz, ai_br, a.iz || b.rz);
    return cstr_make(ar, re, im);
}

static CStr cstr_div(RischArena *ar, CStr a, CStr b) {
    if (a.rz && a.iz) return cstr_make(ar, "0", "0");
    if (b.iz) {
        return cstr_make(ar, r_div(ar, a.re, a.rz, b.re), r_div(ar, a.im, a.iz, b.re));
    }
    if (b.rz) {
        /* (a_r + i a_i) / (i b_i) = a_i/b_i - i a_r/b_i */
        return cstr_make(ar, r_div(ar, a.im, a.iz, b.im), r_neg(ar, r_div(ar, a.re, a.rz, b.im), a.rz));
    }
    char *b2 = r_add(ar, r_mul(ar, b.re, 0, b.re, 0), 0, r_mul(ar, b.im, 0, b.im, 0), 0);
    char *nr = r_add(ar, r_mul(ar, a.re, a.rz, b.re, 0), a.rz, r_mul(ar, a.im, a.iz, b.im, 0), a.iz);
    char *ni = r_sub(ar, r_mul(ar, a.im, a.iz, b.re, 0), a.iz, r_mul(ar, a.re, a.rz, b.im, 0), a.rz);
    return cstr_make(ar, r_div(ar, nr, strcmp(nr, "0") == 0, b2),
                         r_div(ar, ni, strcmp(ni, "0") == 0, b2));
}

static CStr eval_cstr_elem(const DFTower *T, DFElem a);

static CStr eval_cstr_gen_pow(const DFTower *T, int L, int k) {
    RischArena *ar = T->ar;
    if (k == 0) return cstr_make(ar, "1", "0");
    const DFGen *g = &T->gen[L];
    if (L == T->imag_level) {
        int m = ((k % 4) + 4) % 4;
        if (m == 0) return cstr_make(ar, "1", "0");
        if (m == 1) return cstr_make(ar, "0", "1");
        if (m == 2) return cstr_make(ar, "-1", "0");
        return cstr_make(ar, "0", "-1");
    }
    if (g->kind == DF_EXP) {
        /* Compute k * arg as (re, im) -> exp(re)*(cos(im) + i*sin(im)) */
        DFElem kv = df_mul(T, df_from_i64(T, L - 1, k), g->arg);
        CStr v = eval_cstr_elem(T, kv);
        char ex[512] = "1";
        if (!v.rz) snprintf(ex, sizeof ex, "exp(%s)", v.re);
        if (v.iz) return cstr_make(ar, ex, "0");
        char co[512], si[512];
        snprintf(co, sizeof co, "cos(%s)", v.im);
        snprintf(si, sizeof si, "sin(%s)", v.im);
        return cstr_make(ar, r_mul(ar, ex, 0, co, 0), r_mul(ar, ex, 0, si, 0));
    }
    if (g->kind == DF_LOG) {
        /* For atan_log: arg = (1+iu)/(1-iu) -> ln(arg) = 2*i*atan(u) */
        CStr base;
        if (g->is_atan_log) {
            /* Extract u from arg = (1+iu)/(1-iu): (arg-1)/(i*(arg+1)) = u */
            int subL = L - 1;
            DFElem imag = df_lift(T, df_gen(T, T->imag_level), subL);
            DFElem one = df_one(T, subL);
            DFElem u = df_div(T, df_sub(T, g->arg, one), df_mul(T, imag, df_add(T, g->arg, one)));
            CStr us = eval_cstr_elem(T, u);
            char ims[512];
            snprintf(ims, sizeof ims, "2*atan(%s)", us.re);
            base = cstr_make(ar, "0", ims);
        } else {
            CStr u = eval_cstr_elem(T, g->arg);
            if (u.iz) {
                char re[512];
                snprintf(re, sizeof re, g->abslog ? "ln(abs(%s))" : "ln(abs(%s))", u.re);
                base = cstr_make(ar, re, "0");
            } else if (u.rz) {
                char re[512];
                snprintf(re, sizeof re, "ln(abs(%s))", u.im);
                base = cstr_make(ar, re, "pi/2");
            } else {
                char re[768], im[768];
                char *u2 = r_add(ar, r_mul(ar, u.re, 0, u.re, 0), 0, r_mul(ar, u.im, 0, u.im, 0), 0);
                snprintf(re, sizeof re, "1/2*ln(%s)", u2);
                snprintf(im, sizeof im, "atan((%s)/(%s))", u.im, u.re);
                base = cstr_make(ar, re, im);
            }
        }
        CStr acc = cstr_make(ar, "1", "0");
        for (int i = 0; i < k; i++) acc = cstr_mul(ar, acc, base);
        return acc;
    }
    if (g->kind == DF_CONST_TRANS && g->is_complex_exp) {
        char ex[256] = "1", co[256], si[256];
        if (g->re_arg[0]) {
            if (k == 1) snprintf(ex, sizeof ex, "exp(%s)", g->re_arg);
            else snprintf(ex, sizeof ex, "exp((%d)*(%s))", k, g->re_arg);
        }
        if (k == 1) {
            snprintf(co, sizeof co, "cos(%s)", g->im_arg);
            snprintf(si, sizeof si, "sin(%s)", g->im_arg);
        } else {
            snprintf(co, sizeof co, "cos((%d)*(%s))", k, g->im_arg);
            snprintf(si, sizeof si, "sin((%d)*(%s))", k, g->im_arg);
        }
        return cstr_make(ar, r_mul(ar, ex, 0, co, 0), r_mul(ar, ex, 0, si, 0));
    }
    /* Real generator: var, const_trans, const_alg */
    char buf[600];
    if (k == 1) snprintf(buf, sizeof buf, "%s", g->expr_str);
    else snprintf(buf, sizeof buf, "(%s)^%d", g->expr_str, k);
    return cstr_make(ar, buf, "0");
}

/* Evaluate polynomial in t_L as CStr.
   Special Laurent pairing for exp(i*theta): if caller passes negative shift s,
   evaluates sum c[j] * t^(j - s) so conjugate pairs cancel cleanly! */
static CStr eval_cstr_poly_shifted(const DFTower *T, DPoly p, int shift) {
    RischArena *ar = T->ar;
    p = dp_trim(p);
    if (p.deg < 0) return cstr_make(ar, "0", "0");
    int L = p.level;

    /* Special clean pairing when L is an imaginary exponential E = exp(i*theta):
       pair terms at exponent +k and -k so (a+bi)E^k + (a-bi)E^-k -> 2a cos(k*theta) - 2b sin(k*theta) */
    if (T->gen[L].kind == DF_EXP && T->gen[L].is_imag_exp && T->imag_level > 0) {
        /* Check if any paired terms have exact algebraic conjugate coeffs before stringifying! */
        CStr acc = cstr_make(ar, "0", "0");
        int used[256] = {0};
        for (int i = 0; i <= p.deg; i++) {
            if (i < 256 && used[i]) continue;
            if (df_is_zero(p.c[i])) continue;
            int e1 = i - shift;
            /* Look for matching partner at e2 = -e1, i.e., j = shift - e1 */
            int j = shift - e1;
            if (e1 != 0 && j >= 0 && j <= p.deg && j != i && !df_is_zero(p.c[j])) {
                int subL = L - 1;
                DFElem imag = df_lift(T, df_gen(T, T->imag_level), subL);
                /* c_pos * E^k + c_neg * E^-k = (c_pos + c_neg)*cos(k*th) + i*(c_pos - c_neg)*sin(k*th) */
                DFElem c_pos = (e1 > 0) ? p.c[i] : p.c[j];
                DFElem c_neg = (e1 > 0) ? p.c[j] : p.c[i];
                int k = e1 > 0 ? e1 : -e1;
                DFElem cos_c = df_add(T, c_pos, c_neg);
                DFElem sin_c = df_mul(T, imag, df_sub(T, c_pos, c_neg));
                DFElem karg = df_mul(T, df_from_i64(T, subL, k), T->gen[L].arg);
                /* T->gen[L].arg = i * theta, so theta = karg / i */
                DFElem th = df_div(T, karg, imag);
                CStr ths = eval_cstr_elem(T, th);
                char co[512], si[512];
                snprintf(co, sizeof co, "cos(%s)", ths.re);
                snprintf(si, sizeof si, "sin(%s)", ths.re);
                if (!df_is_zero(cos_c)) {
                    CStr cc = eval_cstr_elem(T, cos_c);
                    acc = cstr_add(ar, acc, cstr_mul(ar, cc, cstr_make(ar, co, "0")));
                }
                if (!df_is_zero(sin_c)) {
                    CStr sc = eval_cstr_elem(T, sin_c);
                    acc = cstr_add(ar, acc, cstr_mul(ar, sc, cstr_make(ar, si, "0")));
                }
                if (i < 256) used[i] = 1;
                if (j < 256) used[j] = 1;
                continue;
            }
            CStr ci = eval_cstr_elem(T, p.c[i]);
            CStr tk = eval_cstr_gen_pow(T, L, e1);
            acc = cstr_add(ar, acc, cstr_mul(ar, ci, tk));
        }
        return acc;
    }

    CStr acc = cstr_make(ar, "0", "0");
    for (int i = p.deg; i >= 0; i--) {
        if (df_is_zero(p.c[i])) continue;
        CStr ci = eval_cstr_elem(T, p.c[i]);
        CStr tk = eval_cstr_gen_pow(T, L, i - shift);
        acc = cstr_add(ar, acc, cstr_mul(ar, ci, tk));
    }
    return acc;
}

static CStr eval_cstr_elem(const DFTower *T, DFElem a) {
    RischArena *ar = T->ar;
    if (a.level == 0) {
        char buf[256];
        bq_fmt(ar, a.q, buf, sizeof buf);
        return cstr_make(ar, buf, "0");
    }
    if (df_is_zero(a)) return cstr_make(ar, "0", "0");
    int L = a.level;
    if (df_is_alg_level(T, L)) {
        return eval_cstr_poly_shifted(T, a.num, 0);
    }
    /* If den is a pure monomial t_L^s (e.g. Laurent polynomial in exp(i*theta)!), shift! */
    if (T->gen[L].kind == DF_EXP && T->gen[L].is_imag_exp) {
        int s = 0;
        while (s < a.den.deg && df_is_zero(a.den.c[s])) s++;
        if (s == a.den.deg && df_is_one(a.den.c[s])) {
            return eval_cstr_poly_shifted(T, a.num, s);
        }
        /* Center symmetric denominator too! Multiply num & den by E^(-deg(den)/2) */
        int half = a.den.deg / 2;
        if (half > 0) {
            CStr num = eval_cstr_poly_shifted(T, a.num, half);
            CStr den = eval_cstr_poly_shifted(T, a.den, half);
            return cstr_div(ar, num, den);
        }
    }
    if (a.den.deg == 0) return eval_cstr_poly_shifted(T, a.num, 0);
    CStr num = eval_cstr_poly_shifted(T, a.num, 0);
    CStr den = eval_cstr_poly_shifted(T, a.den, 0);
    return cstr_div(ar, num, den);
}

int rt_split_real_imag(const DFTower *T, DFElem a, char *re_buf, size_t re_cap,
                       char *im_buf, size_t im_cap, int *re_zero, int *im_zero) {
    CStr s = eval_cstr_elem(T, a);
    if (T->ar->aborted) return 0;
    if (re_zero) *re_zero = s.rz;
    if (im_zero) *im_zero = s.iz;
    if (re_buf && re_cap) {
        int n = snprintf(re_buf, re_cap, "%s", s.re);
        if (n < 0 || (size_t)n >= re_cap) return 0;
    }
    if (im_buf && im_cap) {
        int n = snprintf(im_buf, im_cap, "%s", s.im);
        if (n < 0 || (size_t)n >= im_cap) return 0;
    }
    return 1;
}

int rt_format_elem(const DFTower *T, DFElem a, int realify, char *buf, size_t cap) {
    if (!buf || cap < 2) return 0;
    if (!realify || T->imag_level <= 0) {
        return fmt_raw_elem(T, a, buf, cap);
    }
    int rz = 0, iz = 0;
    return rt_split_real_imag(T, a, buf, cap, NULL, 0, &rz, &iz);
}

int rt_format_log_term(const DFTower *T, DFElem coeff, DFElem arg, int abslog,
                       int realify, char *buf, size_t cap) {
    if (!buf || cap < 2) return 0;
    if (df_is_zero(coeff)) { strcpy(buf, "0"); return 1; }
    if (!realify || T->imag_level <= 0) {
        char cs[1024], as[2048];
        if (!fmt_raw_elem(T, coeff, cs, sizeof cs) || !fmt_raw_elem(T, arg, as, sizeof as)) return 0;
        const char *lfmt = abslog ? "ln(abs(%s))" : "ln(%s)";
        char lg[2100];
        snprintf(lg, sizeof lg, lfmt, as);
        int n;
        if (strcmp(cs, "1") == 0) n = snprintf(buf, cap, "%s", lg);
        else if (strcmp(cs, "-1") == 0) n = snprintf(buf, cap, "-%s", lg);
        else n = snprintf(buf, cap, "(%s)*%s", cs, lg);
        return n > 0 && (size_t)n < cap;
    }
    /* Realified form: Re((a + b*i) * ln(U + i*V)) = (a/2)*ln(U^2+V^2) - b*atan(V/U) */
    CStr c = eval_cstr_elem(T, coeff);
    CStr u = eval_cstr_elem(T, arg);
    if (T->ar->aborted) return 0;
    char part1[2048] = "", part2[2048] = "";
    if (!c.rz) {
        if (u.iz) {
            snprintf(part1, sizeof part1, "(%s)*ln(abs(%s))", c.re, u.re);
        } else if (u.rz) {
            snprintf(part1, sizeof part1, "(%s)*ln(abs(%s))", c.re, u.im);
        } else {
            char *u2 = r_add(T->ar, r_mul(T->ar, u.re, 0, u.re, 0), 0,
                                    r_mul(T->ar, u.im, 0, u.im, 0), 0);
            snprintf(part1, sizeof part1, "(%s)/2*ln(%s)", c.re, u2);
        }
    }
    if (!c.iz && !u.rz && !u.iz) {
        char *nb = r_neg(T->ar, c.im, 0);
        char *ratio = r_div(T->ar, u.im, 0, u.re);
        if (strcmp(nb, "1") == 0) snprintf(part2, sizeof part2, "atan(%s)", ratio);
        else if (strcmp(nb, "-1") == 0) snprintf(part2, sizeof part2, "-atan(%s)", ratio);
        else snprintf(part2, sizeof part2, "(%s)*atan(%s)", nb, ratio);
    }
    int n;
    if (part1[0] && part2[0]) n = snprintf(buf, cap, "%s+(%s)", part1, part2);
    else if (part1[0]) n = snprintf(buf, cap, "%s", part1);
    else if (part2[0]) n = snprintf(buf, cap, "%s", part2);
    else n = snprintf(buf, cap, "0");
    return n > 0 && (size_t)n < cap;
}
