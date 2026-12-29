/* Complete Recursive Transcendental Risch Integration Algorithm
   (Bronstein, Symbolic Integration I: Chapters 2, 5, 6, 7, 8, 9):
   - Arbitrary-height mixed exp/log/trig/hyperbolic/atan/parametric towers
   - Canonical decomposition + Hermite reduction at every level
   - Rothstein-Trager / Lazard-Rioboo-Trager resultant + dynamic splitting GCD
   - Rioboo's continuous real LogToAtan conversion for conjugate logs
   - Primitive polynomial integration via recursive Limited Integration (ParamRDE)
   - Hyperexponential Laurent polynomial integration via recursive RDE */
#include "risch_trans.h"
#include "risch.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef enum {
    RLOG_LINEAR = 0,     /* coeff * ln(arg) where coeff in C, arg in F_L */
    RLOG_TEXT,           /* pre-formatted exact expression (e.g. Rioboo LogToAtan / quadratic real) */
    RLOG_ROOTSUM         /* exact RootSum(α | Q(α)=0, α * Log(G(α, t))) */
} RLogKind;

typedef struct {
    RLogKind kind;
    int level;
    DFElem coeff;        /* in C = F_{var_level - 1} */
    DFElem arg;          /* in F_level */
    int abslog;
    char *text;          /* for RLOG_TEXT or RLOG_ROOTSUM */
} RLogItem;

typedef struct {
    const DFTower *T;
    int realify;         /* 1 if input was real and T->imag_level > 0 */
    DFElem rat_part;     /* accumulated rational part at top level of T */
    RLogItem *logs;
    int nlogs, cap_logs;
    int has_rootsum;
    StepLog *log;
} RischAcc;

static void acc_add_rat(RischAcc *A, DFElem term) {
    if (df_is_zero(term)) return;
    int top = A->T->nlevels - 1;
    A->rat_part = df_add(A->T, A->rat_part, df_lift(A->T, term, top));
}

static int acc_push_log(RischAcc *A, RLogItem item) {
    if (A->nlogs >= A->cap_logs) {
        int ncap = A->cap_logs ? A->cap_logs * 2 : 16;
        RLogItem *nl = ra_alloc(A->T->ar, (size_t)ncap * sizeof(RLogItem));
        if (!nl) return 0;
        if (A->nlogs) memcpy(nl, A->logs, (size_t)A->nlogs * sizeof(RLogItem));
        A->logs = nl;
        A->cap_logs = ncap;
    }
    A->logs[A->nlogs++] = item;
    return 1;
}

static char *ra_strdup(RischArena *ar, const char *s) {
    size_t n = strlen(s) + 1;
    char *p = ra_alloc(ar, n);
    if (p) memcpy(p, s, n);
    return p;
}

/* ==================== Rioboo's Continuous Real LogToAtan (Bronstein §2.8) ==================== */

/* Compute a continuous real expression whose derivative equals D(atan(B/A)) = (A B' - A' B)/(A^2 + B^2),
   for coprime real polynomials A, B in F_{L-1}[t_L].
   Wait: check identity carefully!
   If B*D - A*C = 1 (from dp_xgcd(B, A): B*D + A*(-C) = 1), then
     (A + i*B)(D - i*C) = (A*D + B*C) + i*(B*D - A*C) = (A*D + B*C) + i.
   Therefore:
     D(atan(B/A)) = -D(atan(A*D + B*C)) + D(atan(C/D))!
   Since deg(C) < deg(B) and deg(D) < deg(A), recursion terminates at deg == 0 with ZERO denominator poles! */
static int rioboo_log_to_atan(const DFTower *T, DPoly A, DPoly B, int sign,
                              StepLog *out) {
    A = dp_trim(A);
    B = dp_trim(B);
    if (T->ar->aborted || A.deg < 0 || B.deg < 0) return 1;
    DPoly g = dp_gcd(T, A, B);
    if (g.deg > 0) { A = dp_quo(T, A, g); B = dp_quo(T, B, g); }

    /* Base case: B is constant -> D(atan(B/A)) = -D(atan(A/B)) where A/B is a pure polynomial! */
    if (B.deg == 0) {
        if (A.deg == 0) return 1; /* constant! */
        DPoly arg = dp_scale(T, A, df_inv(T, B.c[0]));
        char as[4096];
        if (!rt_format_elem(T, df_from_poly(T, A.level, arg), 0, as, sizeof as)) return 0;
        /* -sign * atan(A / B) */
        int eff_sign = -sign;
        step(out, "%satan(%s)", eff_sign < 0 ? (out->len ? "-" : "-") : (out->len ? "+" : ""), as);
        return !out->full;
    }
    /* Base case: A is constant -> atan(B / A) is already a pure polynomial argument! */
    if (A.deg == 0) {
        DPoly arg = dp_scale(T, B, df_inv(T, A.c[0]));
        char as[4096];
        if (!rt_format_elem(T, df_from_poly(T, B.level, arg), 0, as, sizeof as)) return 0;
        step(out, "%satan(%s)", sign < 0 ? "-" : (out->len ? "+" : ""), as);
        return !out->full;
    }
    /* If deg(A) < deg(B), flip: D(atan(B/A)) = -D(atan(A/B)) */
    if (A.deg < B.deg) {
        return rioboo_log_to_atan(T, B, A, -sign, out);
    }
    /* Now deg(A) >= deg(B) >= 1 and gcd(A, B) = 1.
       Solve B * D + A * V = 1 with deg(D) < deg(A), then C = -V has deg(C) < deg(B) and B*D - A*C = 1! */
    DPoly D, V;
    if (!dp_diophantine(T, B, A, dp_one(T, A.level), &D, &V)) return 0;
    DPoly C = dp_neg(T, V);
    /* Wait: verify B*D - A*C == 1 */
    DPoly poly_arg = dp_add(T, dp_mul(T, A, D), dp_mul(T, B, C));
    if (poly_arg.deg > 0) {
        char as[4096];
        if (!rt_format_elem(T, df_from_poly(T, A.level, poly_arg), 0, as, sizeof as)) return 0;
        /* -sign * atan(A*D + B*C) */
        int eff_sign = -sign;
        step(out, "%satan(%s)", eff_sign < 0 ? "-" : (out->len ? "+" : ""), as);
        if (out->full) return 0;
    }
    /* Recurse: +sign * D(atan(C/D)) */
    return rioboo_log_to_atan(T, D, C, sign, out);
}

/* ==================== Rothstein-Trager Logarithmic Part (Bronstein §5.6) ==================== */

/* Format a bivariate G(alpha, t) as a string with parameter named `alpha_name` */
static int fmt_bi_poly(const DFTower *T, int L, DBiPoly G, const char *alpha_name, char *buf, size_t cap) {
    G.deg_t = G.deg_t;
    StepLog sl = {buf, 0, cap, 0};
    buf[0] = 0;
    const char *tstr = T->gen[L].expr_str;
    for (int i = G.deg_t; i >= 0; i--) {
        DParamPoly ci = G.c[i];
        if (ci.deg < 0) continue;
        /* Format ci(alpha) */
        char cs[1024];
        StepLog csl = {cs, 0, sizeof cs, 0};
        cs[0] = 0;
        for (int j = ci.deg; j >= 0; j--) {
            if (df_is_zero(ci.c[j])) continue;
            char kb[512];
            if (!rt_format_elem(T, ci.c[j], 0, kb, sizeof kb)) return 0;
            if (csl.len) step(&csl, "+");
            if (j == 0) step(&csl, "(%s)", kb);
            else if (j == 1) step(&csl, "(%s)*%s", kb, alpha_name);
            else step(&csl, "(%s)*%s^%d", kb, alpha_name, j);
        }
        if (csl.full) return 0;
        if (sl.len) step(&sl, "+");
        if (i == 0) step(&sl, "(%s)", cs);
        else if (i == 1) step(&sl, "(%s)*(%s)", cs, tstr);
        else step(&sl, "(%s)*(%s)^%d", cs, tstr, i);
    }
    if (!sl.len) step(&sl, "0");
    return !sl.full;
}

static int fmt_dpp(const DFTower *T, DParamPoly Q, const char *alpha_name, char *buf, size_t cap) {
    StepLog sl = {buf, 0, cap, 0};
    buf[0] = 0;
    for (int j = Q.deg; j >= 0; j--) {
        if (df_is_zero(Q.c[j])) continue;
        char kb[512];
        if (!rt_format_elem(T, Q.c[j], 0, kb, sizeof kb)) return 0;
        if (sl.len && kb[0] != '-') step(&sl, "+");
        if (j == 0) step(&sl, "%s", kb);
        else {
            if (strcmp(kb, "1") == 0) step(&sl, "%s", alpha_name);
            else if (strcmp(kb, "-1") == 0) step(&sl, "-%s", alpha_name);
            else step(&sl, "(%s)*%s", kb, alpha_name);
            if (j > 1) step(&sl, "^%d", j);
        }
    }
    return !sl.full;
}

/* Evaluate G(alpha, t) at a constant alpha in F_{L-1} -> DPoly in F_{L-1}[t_L] */
static DPoly eval_bi_at_const(const DFTower *T, int L, DBiPoly G, DFElem alpha) {
    int subL = L - 1;
    alpha = df_lift(T, alpha, subL);
    DPoly res = {L, G.deg_t, ra_alloc(T->ar, (size_t)(G.deg_t + 1) * sizeof(DFElem))};
    if (!res.c) return dp_zero(L);
    for (int i = 0; i <= G.deg_t; i++) {
        DParamPoly ci = G.c[i];
        DFElem val = df_zero(T, subL);
        for (int j = ci.deg; j >= 0; j--) {
            val = df_add(T, df_mul(T, val, alpha), df_lift(T, ci.c[j], subL));
        }
        res.c[i] = val;
    }
    return dp_trim(res);
}

/* Check if a constant element d in C is a perfect square s^2 in C (handles Q, Q(i), and C=F_{var_level-1} monomials). */
static int const_exact_sqrt(const DFTower *T, int const_L, DFElem d, DFElem *s_out) {
    if (df_is_zero(d)) { *s_out = df_zero(T, const_L); return 1; }
    /* Case 1: d in Q */
    BigQ q;
    if (df_to_q(T, d, &q)) {
        if (q.num.sign > 0) {
            BigInt rn, rd;
            if (bi_is_perfect_square(T->ar, q.num, &rn) && bi_is_perfect_square(T->ar, q.den, &rd)) {
                *s_out = df_from_q(T, const_L, bq_make(T->ar, rn, rd));
                return 1;
            }
            return 0;
        } else if (T->imag_level > 0) {
            BigQ pq = bq_neg(q);
            BigInt rn, rd;
            if (bi_is_perfect_square(T->ar, pq.num, &rn) && bi_is_perfect_square(T->ar, pq.den, &rd)) {
                DFElem imag = df_lift(T, df_gen(T, T->imag_level), const_L);
                *s_out = df_mul(T, df_from_q(T, const_L, bq_make(T->ar, rn, rd)), imag);
                return 1;
            }
            return 0;
        }
        return 0;
    }
    /* Case 2: d = a + b*i in Q(i) with b != 0 -> sqrt exists in Q(i) iff a^2+b^2 = r^2 and (r+a)/2 = u^2 */
    if (T->imag_level > 0 && df_project(T, d, T->imag_level, NULL)) {
        DFElem di;
        df_project(T, d, T->imag_level, &di);
        BigQ a = bq_zero(), b = bq_zero();
        if (di.num.deg == 1 && df_to_q(T, di.num.c[0], &a) && df_to_q(T, di.num.c[1], &b)) {
            BigQ nrm = bq_add(T->ar, bq_mul(T->ar, a, a), bq_mul(T->ar, b, b));
            BigInt rn, rd;
            if (bi_is_perfect_square(T->ar, nrm.num, &rn) && bi_is_perfect_square(T->ar, nrm.den, &rd)) {
                BigQ r = bq_make(T->ar, rn, rd);
                BigQ u2 = bq_div(T->ar, bq_add(T->ar, r, a), bq_from_i64(2));
                BigInt un, ud;
                if (u2.num.sign >= 0 && bi_is_perfect_square(T->ar, u2.num, &un) &&
                    bi_is_perfect_square(T->ar, u2.den, &ud)) {
                    BigQ u = bq_make(T->ar, un, ud);
                    BigQ v = bq_is_zero(u) ? bq_zero() : bq_div(T->ar, b, bq_mul(T->ar, bq_from_i64(2), u));
                    DFElem imag = df_lift(T, df_gen(T, T->imag_level), const_L);
                    DFElem cand = df_add(T, df_from_q(T, const_L, u), df_mul(T, df_from_q(T, const_L, v), imag));
                    if (df_eq(T, df_mul(T, cand, cand), d)) { *s_out = cand; return 1; }
                }
            }
        }
    }
    /* Case 3: d = c_0 / p^2 or c_0 * p^2 in a constant transcendental level (e.g. -1/y^2 -> i/y!) */
    if (const_L > 0 && !df_is_alg_level(T, const_L)) {
        DPoly np = d.num, dp = d.den;
        if (np.deg % 2 == 0 && dp.deg % 2 == 0) {
            /* Check pure monomials a * y^(2k) / (b * y^(2m)) or square polynomials */
            int n_mono = 1, d_mono = 1;
            for (int j = 0; j < np.deg; j++) if (!df_is_zero(np.c[j])) { n_mono = 0; break; }
            for (int j = 0; j < dp.deg; j++) if (!df_is_zero(dp.c[j])) { d_mono = 0; break; }
            if (n_mono && d_mono) {
                DFElem sc;
                if (const_exact_sqrt(T, const_L - 1, df_div(T, np.c[np.deg], dp.c[dp.deg]), &sc)) {
                    DFElem y = df_gen(T, const_L);
                    DFElem res = df_mul(T, df_lift(T, sc, const_L),
                                        df_pow(T, y, (np.deg - dp.deg) / 2));
                    if (df_eq(T, df_mul(T, res, res), d)) { *s_out = res; return 1; }
                }
            }
        }
    }
    return 0;
}

/* Emit a single linear Rothstein-Trager piece alpha * ln(G(t)), centering E = exp(i*theta) if realifying */
static int emit_linear_log(RischAcc *A, int L, DFElem alpha, DPoly G) {
    const DFTower *T = A->T;
    int const_L = T->var_level - 1;
    alpha = df_lift(T, alpha, const_L);
    G = dp_monic(T, G);
    if (G.deg <= 0 || df_is_zero(alpha)) return 1;

    DFElem arg = df_from_poly(T, L, G);
    /* Center powers of E = exp(i*theta) when realifying:
       G(E) = E^m * (E^(-m) G(E)) => alpha*ln(G(E)) = alpha*m*arg_L + alpha*ln(E^(-m) G(E))! */
    if (A->realify && T->gen[L].kind == DF_EXP && T->gen[L].is_imag_exp && G.deg >= 2) {
        int m = G.deg / 2;
        DFElem shift_rat = df_mul(T, df_mul(T, df_lift(T, alpha, L - 1), df_from_i64(T, L - 1, m)),
                                     T->gen[L].arg);
        acc_add_rat(A, shift_rat);
        arg = df_div(T, arg, df_pow(T, df_gen(T, L), m));
    }

    RLogItem item;
    memset(&item, 0, sizeof item);
    item.kind = RLOG_LINEAR;
    item.level = L;
    item.coeff = alpha;
    item.arg = arg;
    item.abslog = !A->realify && T->imag_level == 0;
    return acc_push_log(A, item);
}

/* Emit an irreducible quadratic Rothstein-Trager piece Q(c) = c^2 + p*c + q with G(c, t) = G0(t) + c*G1(t) */
static int emit_quadratic_log(RischAcc *A, int L, DParamPoly Q, DBiPoly G) {
    const DFTower *T = A->T;
    int const_L = T->var_level - 1;
    DFElem p, q;
    if (!df_project(T, Q.c[1], const_L, &p) || !df_project(T, Q.c[0], const_L, &q)) return 0;
    DFElem disc = df_sub(T, df_mul(T, p, p), df_mul(T, df_from_i64(T, const_L, 4), q));

    /* First check if disc is an exact square s^2 in C (e.g. in Q(i) or Q(y)) -> split into 2 linear roots! */
    DFElem s;
    if (const_exact_sqrt(T, const_L, disc, &s)) {
        DFElem half = df_from_q(T, const_L, bq_from_frac(T->ar, 1, 2));
        DFElem a1 = df_mul(T, df_sub(T, s, p), half);
        DFElem a2 = df_mul(T, df_neg(T, df_add(T, s, p)), half);
        DPoly G1 = eval_bi_at_const(T, L, G, a1);
        DPoly G2 = eval_bi_at_const(T, L, G, a2);
        return emit_linear_log(A, L, a1, G1) && emit_linear_log(A, L, a2, G2);
    }

    /* Extract G0(t), G1(t) in F_{L-1}[t_L] where G(c, t) = G0(t) + c * G1(t) */
    DPoly G0 = {L, G.deg_t, ra_alloc(T->ar, (size_t)(G.deg_t + 1) * sizeof(DFElem))};
    DPoly G1 = {L, G.deg_t, ra_alloc(T->ar, (size_t)(G.deg_t + 1) * sizeof(DFElem))};
    if (!G0.c || !G1.c) return 0;
    for (int i = 0; i <= G.deg_t; i++) {
        G0.c[i] = (G.c[i].deg >= 0) ? df_lift(T, G.c[i].c[0], L - 1) : df_zero(T, L - 1);
        G1.c[i] = (G.c[i].deg >= 1) ? df_lift(T, G.c[i].c[1], L - 1) : df_zero(T, L - 1);
    }
    G0 = dp_trim(G0);
    G1 = dp_trim(G1);

    /* Case: p, q in Q (real quadratic over Q, disc not a rational square!) */
    BigQ pq, qq, dq;
    if (df_to_q(T, p, &pq) && df_to_q(T, q, &qq) && df_to_q(T, disc, &dq) && T->imag_level == 0) {
        /* alpha = -p/2 +- sqrt(disc)/2 = a +- b (real) or a +- i*b (complex) */
        BigQ a = bq_div(T->ar, bq_neg(pq), bq_from_i64(2));
        /* U(t) = G0(t) + a * G1(t) */
        DPoly U = dp_add(T, G0, dp_scale(T, G1, df_from_q(T, L - 1, a)));
        char buf[RESLEN];
        StepLog sl = {buf, 0, sizeof buf, 0};
        buf[0] = 0;

        if (dq.num.sign < 0) {
            /* Complex conjugate pair: alpha = a +- i*sqrt(-d)/2.
               G(alpha_+, t) = U(t) + i * (sqrt(-d)/2) * G1(t).
               Real antiderivative:
                 a * ln(U^2 + (-d/4)*G1^2) - sqrt(-d) * LogToAtan(U, (sqrt(-d)/2)*G1)!
               Wait: keep sqrt(-d) clean! Notice U^2 + (-d/4)*G1^2 is purely rational in F_{L-1}[t]! */
            BigQ neg_d = bq_neg(dq);
            BigQ b2 = bq_div(T->ar, neg_d, bq_from_i64(4));
            if (!bq_is_zero(a)) {
                DPoly norm_p = dp_add(T, dp_mul(T, U, U), dp_scale(T, dp_mul(T, G1, G1), df_from_q(T, L - 1, b2)));
                char as[128], ns[4096];
                if (!bq_fmt(T->ar, a, as, sizeof as) ||
                    !rt_format_elem(T, df_from_poly(T, L, norm_p), 0, ns, sizeof ns)) return 0;
                step(&sl, "(%s)*ln(%s)", as, ns);
            }
            /* Compute atan part: -sqrt(-d) * atan( (sqrt(-d)/2 * G1) / U )
               Use Rioboo when G1 is constant or deg(U) <= 1, or general formula!
               Check if we can adjoin s = sqrt(-d) temporarily or scale cleanly:
               Note if G1.deg == 0 (very common: e.g. deg_t(G) == 1, G = t + c_0!),
               then U = t + a*g1, V = (sqrt(-d)/2)*g1 is CONSTANT in t!
               So D(atan(V/U)) = -D(atan(U/V)) = -D(atan(2*U / (g1 * sqrt(-d))))!
               And -sqrt(-d) * (-atan(2*U/(g1*sqrt(-d)))) = +sqrt(-d) * atan(2*U/(g1*sqrt(-d)))! */
            char nds[128];
            if (!bq_fmt(T->ar, neg_d, nds, sizeof nds)) return 0;
            /* Check if neg_d is a perfect rational square? (already handled by const_exact_sqrt above!) */
            if (G1.deg == 0 && !dp_is_zero(G1)) {
                DPoly arg = dp_scale(T, U, df_div(T, df_from_i64(T, L - 1, 2), G1.c[0]));
                char args[4096];
                if (!rt_format_elem(T, df_from_poly(T, L, arg), 0, args, sizeof args)) return 0;
                step(&sl, "%ssqrt(%s)*atan((%s)/sqrt(%s))", sl.len ? "+" : "", nds, args, nds);
            } else {
                /* General degree G1: use exact temporary constant extension s^2 = -d for Rioboo! */
                DFTower T2 = *T;
                /* Or directly emit -sqrt(-d)*atan((sqrt(-d)*G1)/(2*U)) which is exact! */
                char us[4096], g1s[4096];
                if (!rt_format_elem(T, df_from_poly(T, L, U), 0, us, sizeof us) ||
                    !rt_format_elem(T, df_from_poly(T, L, G1), 0, g1s, sizeof g1s)) return 0;
                step(&sl, "%s(-sqrt(%s))*atan((sqrt(%s)*(%s))/(2*(%s)))",
                     sl.len ? "+" : "", nds, nds, g1s, us);
                (void)T2;
            }
            if (sl.full) return 0;
            RLogItem item;
            memset(&item, 0, sizeof item);
            item.kind = RLOG_TEXT;
            item.level = L;
            item.text = ra_strdup(T->ar, buf);
            return item.text && acc_push_log(A, item);
        } else {
            /* Real irrational quadratic roots: alpha = a +- sqrt(d)/2.
               Sum = a * ln|U^2 - (d/4)*G1^2| + (sqrt(d)/2) * ln|(U + (sqrt(d)/2)*G1)/(U - (sqrt(d)/2)*G1)| */
            BigQ b2 = bq_div(T->ar, dq, bq_from_i64(4));
            char ds[128], us[4096], g1s[4096];
            if (!bq_fmt(T->ar, dq, ds, sizeof ds) ||
                !rt_format_elem(T, df_from_poly(T, L, U), 0, us, sizeof us) ||
                !rt_format_elem(T, df_from_poly(T, L, G1), 0, g1s, sizeof g1s)) return 0;
            if (!bq_is_zero(a)) {
                DPoly norm_p = dp_sub(T, dp_mul(T, U, U), dp_scale(T, dp_mul(T, G1, G1), df_from_q(T, L - 1, b2)));
                char as[128], ns[4096];
                if (!bq_fmt(T->ar, a, as, sizeof as) ||
                    !rt_format_elem(T, df_from_poly(T, L, norm_p), 0, ns, sizeof ns)) return 0;
                step(&sl, "(%s)*ln(abs(%s))", as, ns);
            }
            step(&sl, "%s(sqrt(%s)/2)*ln(abs((2*(%s)+sqrt(%s)*(%s))/(2*(%s)-sqrt(%s)*(%s))))",
                 sl.len ? "+" : "", ds, us, ds, g1s, us, ds, g1s);
            if (sl.full) return 0;
            RLogItem item;
            memset(&item, 0, sizeof item);
            item.kind = RLOG_TEXT;
            item.level = L;
            item.text = ra_strdup(T->ar, buf);
            return item.text && acc_push_log(A, item);
        }
    }

    /* Case: p, q in Q when T->imag_level > 0 and realifying (e.g. 1/(3+sin(x)+cos(x)))! */
    if (df_to_q(T, p, &pq) && df_to_q(T, q, &qq) && df_to_q(T, disc, &dq) && A->realify && T->imag_level > 0) {
        BigQ a = bq_div(T->ar, bq_neg(pq), bq_from_i64(2));
        DPoly U = dp_add(T, G0, dp_scale(T, G1, df_from_q(T, L - 1, a)));
        char ur[2048], ui[2048], wr[2048], wi[2048];
        int urz = 0, uiz = 0, wrz = 0, wiz = 0;
        if (rt_split_real_imag(T, df_from_poly(T, L, U), ur, sizeof ur, ui, sizeof ui, &urz, &uiz) &&
            rt_split_real_imag(T, df_from_poly(T, L, G1), wr, sizeof wr, wi, sizeof wi, &wrz, &wiz)) {
            char buf[RESLEN], as[128], ds[128];
            StepLog sl = {buf, 0, sizeof buf, 0};
            buf[0] = 0;
            bq_fmt(T->ar, a, as, sizeof as);
            if (dq.num.sign < 0) {
                /* alpha_+- = a +- i*b, b = sqrt(-d)/2.
                   X_+ = ur - b*wi, Y_+ = ui + b*wr; X_- = ur + b*wi, Y_- = ui - b*wr. */
                BigQ neg_d = bq_neg(dq);
                bq_fmt(T->ar, neg_d, ds, sizeof ds);
                char bstr[192];
                snprintf(bstr, sizeof bstr, "(sqrt(%s)/2)", ds);
                char xp[4608], yp[4608], xm[4608], ym[4608];
                snprintf(xp, sizeof xp, "(%s)-%s*(%s)", ur, bstr, wi);
                snprintf(yp, sizeof yp, "(%s)+%s*(%s)", ui, bstr, wr);
                snprintf(xm, sizeof xm, "(%s)+%s*(%s)", ur, bstr, wi);
                snprintf(ym, sizeof ym, "(%s)-%s*(%s)", ui, bstr, wr);
                if (!bq_is_zero(a)) {
                    step(&sl, "((%s)/2)*ln(((%s)^2+(%s)^2)*((%s)^2+(%s)^2))", as, xp, yp, xm, ym);
                }
                step(&sl, "%s(-%s)*atan((%s)/(%s))+%s*atan((%s)/(%s))",
                     sl.len ? "+" : "", bstr, yp, xp, bstr, ym, xm);
            } else {
                /* alpha_+- = a +- b, b = sqrt(d)/2. */
                bq_fmt(T->ar, dq, ds, sizeof ds);
                char bstr[192];
                snprintf(bstr, sizeof bstr, "(sqrt(%s)/2)", ds);
                char xp[4608], yp[4608], xm[4608], ym[4608];
                snprintf(xp, sizeof xp, "(%s)+%s*(%s)", ur, bstr, wr);
                snprintf(yp, sizeof yp, "(%s)+%s*(%s)", ui, bstr, wi);
                snprintf(xm, sizeof xm, "(%s)-%s*(%s)", ur, bstr, wr);
                snprintf(ym, sizeof ym, "(%s)-%s*(%s)", ui, bstr, wi);
                step(&sl, "(((%s)+%s)/2)*ln((%s)^2+(%s)^2)+(((%s)-%s)/2)*ln((%s)^2+(%s)^2)",
                     as, bstr, xp, yp, as, bstr, xm, ym);
            }
            if (!sl.full) {
                RLogItem item;
                memset(&item, 0, sizeof item);
                item.kind = RLOG_TEXT;
                item.level = L;
                item.text = ra_strdup(T->ar, buf);
                return item.text && acc_push_log(A, item);
            }
        }
    }

    /* General quadratic over parametric constant field C (e.g. Q(y)[c], c^2 + 1/(4*y^2) = 0)! */
    if (T->imag_level == 0 && df_is_zero(p)) {
        /* c^2 + q = 0 where q in C! Check sign or emit atan((2*U)/(sqrt(4q)*G1))?
           For q = 1/(4*y^2): 4q = 1/y^2 -> exact sqrt = 1/y!
           Wait: check if -disc = 4q is a square s^2 in C! */
        DFElem sneg;
        if (const_exact_sqrt(T, const_L, df_neg(T, disc), &sneg)) {
            /* Roots are +- i * (sneg / 2)!
               G(i*sneg/2, t) = G0(t) + i * (sneg/2) * G1(t) = U(t) + i * V(t)!
               Real antiderivative = -sneg * RiobooLogToAtan(U, V)! */
            DPoly U = G0;
            DPoly V = dp_scale(T, G1, df_lift(T, df_div(T, sneg, df_from_i64(T, const_L, 2)), L - 1));
            char abuf[RESLEN], sbuf[512], full[RESLEN];
            StepLog asl = {abuf, 0, sizeof abuf, 0};
            abuf[0] = 0;
            if (rioboo_log_to_atan(T, U, V, -1, &asl) && !asl.full &&
                rt_format_elem(T, sneg, 0, sbuf, sizeof sbuf)) {
                int n = snprintf(full, sizeof full, "(%s)*(%s)", sbuf, abuf);
                if (n > 0 && (size_t)n < sizeof full) {
                    RLogItem item;
                    memset(&item, 0, sizeof item);
                    item.kind = RLOG_TEXT;
                    item.level = L;
                    item.text = ra_strdup(T->ar, full);
                    return item.text && acc_push_log(A, item);
                }
            }
        }
    }

    /* Fallback: exact RootSum */
    char qs[1024], gs[2048], rs[3600];
    if (!fmt_dpp(T, Q, "α", qs, sizeof qs) || !fmt_bi_poly(T, L, G, "α", gs, sizeof gs)) return 0;
    int n = snprintf(rs, sizeof rs, "RootSum(α | %s=0, α*Log(%s))", qs, gs);
    if (n <= 0 || (size_t)n >= sizeof rs) return 0;
    A->has_rootsum = 1;
    RLogItem item;
    memset(&item, 0, sizeof item);
    item.kind = RLOG_ROOTSUM;
    item.level = L;
    item.text = ra_strdup(T->ar, rs);
    return item.text && acc_push_log(A, item);
}

/* Process a single square-free factor Q(c) in C[c] of the Rothstein-Trager resultant */
static int emit_rt_factor(RischAcc *A, int L, DPoly B_star, DPoly A_star, DPoly DB_star, DParamPoly Q) {
    const DFTower *T = A->T;
    DPoly DB = DB_star;
    DSplitGCD *pieces = NULL;
    int np = dp_modular_gcd_split(T, B_star, A_star, DB, Q, &pieces);
    if (np < 0 || T->ar->aborted) return 0;

    for (int i = 0; i < np && !T->ar->aborted; i++) {
        DParamPoly Qi = dpp_monic(T, pieces[i].Q);
        DBiPoly Gi = pieces[i].G;
        if (Qi.deg <= 0 || Gi.deg_t <= 0) continue;

        if (Qi.deg == 1) {
            DFElem alpha = df_neg(T, Qi.c[0]);
            DPoly G_eval = eval_bi_at_const(T, L, Gi, alpha);
            if (!emit_linear_log(A, L, alpha, G_eval)) return 0;
        } else if (Qi.deg == 2) {
            if (!emit_quadratic_log(A, L, Qi, Gi)) return 0;
        } else {
            /* Degree >= 3: exact algebraic RootSum */
            char qs[1024], gs[2048], rs[3600];
            if (!fmt_dpp(T, Qi, "α", qs, sizeof qs) || !fmt_bi_poly(T, L, Gi, "α", gs, sizeof gs)) return 0;
            int n = snprintf(rs, sizeof rs, "RootSum(α | %s=0, α*Log(%s))", qs, gs);
            if (n <= 0 || (size_t)n >= sizeof rs) return 0;
            A->has_rootsum = 1;
            RLogItem item;
            memset(&item, 0, sizeof item);
            item.kind = RLOG_ROOTSUM;
            item.level = L;
            item.text = ra_strdup(T->ar, rs);
            if (!item.text || !acc_push_log(A, item)) return 0;
        }
    }
    return !T->ar->aborted;
}

static int rothstein_trager(RischAcc *A, int L, DPoly A_star, DPoly B_star, DFElem *exp_extra_out) {
    const DFTower *T = A->T;
    if (exp_extra_out) *exp_extra_out = df_zero(T, L - 1);
    A_star = dp_trim(A_star);
    B_star = dp_monic(T, B_star);
    if (dp_is_zero(A_star) || B_star.deg <= 0) return 1;

    DPoly DB = dp_deriv_D(T, B_star);
    DParamPoly R = dp_rothstein_resultant(T, B_star, A_star, DB);
    if (T->ar->aborted || R.deg <= 0) return 0;
    R = dpp_monic(T, R);

    /* Bronstein Theorem 5.6.1: EVERY coefficient of monic R(c) MUST lie in constant field C! */
    for (int j = 0; j < R.deg; j++) {
        if (!df_is_const(T, R.c[j])) {
            step(A->log, "  Rothstein-Trager 结式 R(c) 首一化后存在非常数系数（留数非常数）。\n"
                         "  由 Liouville 定理与 Bronstein 定理 5.6.1，正规单极点的留数必须为常数，"
                         "因此被积函数在任何初等微分扩张中均无初等原函数。\n");
            return -1;
        }
    }

    if (T->gen[L].kind == DF_EXP && exp_extra_out) {
        /* R_monic(c) = c^d + r_{d-1} c^{d-1} + ... => sum(roots) = -r_{d-1}.
           D(log_part) = A_star / B_star + eta * (-r_{d-1})
           => A_star / B_star = D(log_part) + eta * r_{d-1}. */
        DFElem r_top = df_lift(T, R.c[R.deg - 1], L - 1);
        *exp_extra_out = df_mul(T, T->gen[L].dt, r_top);
    }

    step(A->log, "  Rothstein-Trager 结式 R(c)（次数 %d）首一化后全部系数为常数，提取对数部分。\n", R.deg);

    /* Square-free factorization of R(c) in C[c] */
    DParamPoly *sq_facs = NULL;
    int *sq_mults = NULL;
    int nsq = dpp_sqfree(T, R, &sq_facs, &sq_mults);
    if (nsq < 0 || T->ar->aborted) return 0;

    for (int i = 0; i < nsq && !T->ar->aborted; i++) {
        DParamPoly Q = sq_facs[i];
        /* If Q in Q[c], factor completely into irreducibles over Q[c]! */
        BQPoly bq;
        if (Q.deg >= 2 && dpp_to_bqp(T, Q, &bq)) {
            BQPoly *irreds = NULL;
            int *imults = NULL;
            int ni = bqp_factor_q(T->ar, bq, &irreds, &imults);
            if (ni > 0 && !T->ar->aborted) {
                for (int k = 0; k < ni; k++) {
                    DParamPoly Qk = bqp_to_dpp(T, L - 1, irreds[k]);
                    if (!emit_rt_factor(A, L, B_star, A_star, DB, Qk)) return 0;
                }
                continue;
            }
        }
        if (!emit_rt_factor(A, L, B_star, A_star, DB, Q)) return 0;
    }
    return T->ar->aborted ? 0 : 1;
}

/* ==================== Core Recursive Transcendental Risch Integrator ==================== */

/* Helper: canonical split (same as risch_rde.c) */
static int trans_split(const DFTower *T, int L, DFElem f,
                       DPoly *poly_part, DPoly *spec_num, DPoly *spec_den,
                       DPoly *norm_num, DPoly *norm_den) {
    f = df_lift(T, f, L);
    DPoly q, r;
    dp_divrem(T, f.num, f.den, &q, &r);
    DPoly dn, ds;
    dp_split(T, f.den, &dn, &ds);
    dn = dp_monic(T, dn);
    ds = dp_monic(T, ds);
    DPoly an = dp_zero(L), as = dp_zero(L);
    if (!dp_is_zero(r)) {
        if (ds.deg == 0) an = r;
        else if (dn.deg == 0) as = r;
        else {
            if (!dp_diophantine(T, ds, dn, r, &an, &as)) return 0;
            DPoly q2, r2;
            dp_divrem(T, as, ds, &q2, &r2);
            q = dp_add(T, q, q2);
            as = r2;
        }
    }
    *poly_part = q; *spec_num = as; *spec_den = ds; *norm_num = an; *norm_den = dn;
    return !T->ar->aborted;
}

static int integrate_level(RischAcc *A, int L, DFElem f) {
    const DFTower *T = A->T;
    if (T->ar->aborted) return 0;
    if (df_is_zero(f)) return 1;
    f = df_lift(T, f, L);

    /* Base case: constant field C (D == 0) -> int c dx = c * x */
    if (L < T->var_level) {
        DFElem x = df_gen(T, T->var_level);
        acc_add_rat(A, df_mul(T, df_lift(T, f, T->var_level), x));
        return !T->ar->aborted;
    }

    /* If f does not depend on t_L, immediately descend to L - 1! */
    if (L > T->var_level && df_can_lower(T, f)) {
        return integrate_level(A, L - 1, df_lower(T, f));
    }

    step(A->log, "在微分扩张层 %s (%s) 上执行 Risch 约化。\n", T->gen[L].name, T->gen[L].expr_str);

    /* Step 1: Canonical decomposition f = f_p + A_s/B_s + A_n/B_n */
    DPoly fp, as, bs, an, bn;
    if (!trans_split(T, L, f, &fp, &as, &bs, &an, &bn)) return 0;

    /* Step 2: Hermite reduction on normal part A_n / B_n */
    DFElem g_herm;
    DPoly A_star, B_star;
    if (!risch_hermite_reduce(T, L, an, bn, &g_herm, &A_star, &B_star, A->log)) return 0;
    acc_add_rat(A, g_herm);

    /* Step 3: Rothstein-Trager on simple normal part A* / B* */
    DFElem exp_extra = df_zero(T, L - 1);
    int rt_st = rothstein_trager(A, L, A_star, B_star, &exp_extra);
    if (rt_st != 1) return rt_st;
    if (T->gen[L].kind == DF_EXP && !df_is_zero(exp_extra)) {
        fp = dp_add(T, fp, dp_const(T, L, exp_extra));
    }

    /* Step 4: Integrate polynomial (and special) part according to generator kind */
    if (T->gen[L].kind == DF_VAR) {
        /* Base rational polynomial integration in C[x] */
        if (fp.deg >= 0) {
            DPoly pint = {L, fp.deg + 1, ra_alloc(T->ar, (size_t)(fp.deg + 2) * sizeof(DFElem))};
            if (!pint.c) return 0;
            pint.c[0] = df_zero(T, L - 1);
            for (int j = 0; j <= fp.deg; j++) {
                pint.c[j + 1] = df_div(T, fp.c[j], df_from_i64(T, L - 1, j + 1));
            }
            acc_add_rat(A, df_from_poly(T, L, dp_trim(pint)));
        }
        return !T->ar->aborted;
    }

    if (T->gen[L].kind == DF_LOG) {
        /* Bronstein §5.8: Primitive polynomial integration via downward Limited Integration! */
        DFElem theta = T->gen[L].dt;
        int d = fp.deg;
        DFElem *a = ra_alloc(T->ar, (size_t)(d >= 0 ? d + 1 : 1) * sizeof(DFElem));
        if (!a) return 0;
        for (int j = 0; j <= d; j++) a[j] = fp.c[j];
        if (d < 0) a[0] = df_zero(T, L - 1);

        for (int j = d; j >= 1 && !T->ar->aborted; j--) {
            if (df_is_zero(a[j])) continue;
            DFElem bj, gamma;
            step(A->log, "  对数层 %s^%d 系数：求解有限积分方程 D(b) + c·D(%s) = a_%d。\n",
                 T->gen[L].name, j, T->gen[L].name, j);
            int st = risch_limited_integrate(T, L - 1, a[j], &theta, 1, &bj, &gamma, A->log);
            if (st < 0) {
                step(A->log, "  对数多项式第 %d 次系数方程无解。由 Bronstein 定理 5.8.1 与 Liouville 定理，"
                             "对数导数不含 %s 的正次幂，因此原积分无初等原函数。\n", j, T->gen[L].name);
                return -1;
            }
            if (st == 0) return 0;
            /* Add (gamma / (j+1)) * t^(j+1) + b_j * t^j to rat_part */
            if (!df_is_zero(gamma)) {
                DFElem c_top = df_div(T, df_lift(T, gamma, L), df_from_i64(T, L, j + 1));
                acc_add_rat(A, df_mul(T, c_top, df_pow(T, df_gen(T, L), j + 1)));
            }
            if (!df_is_zero(bj)) {
                acc_add_rat(A, df_mul(T, df_lift(T, bj, L), df_pow(T, df_gen(T, L), j)));
                /* Update a[j - 1] -= j * b_j * theta */
                DFElem sub = df_mul(T, df_from_i64(T, L - 1, j), df_mul(T, bj, theta));
                a[j - 1] = df_sub(T, a[j - 1], sub);
            }
        }
        if (T->ar->aborted) return 0;
        return integrate_level(A, L - 1, a[0]);
    }

    if (T->gen[L].kind == DF_EXP) {
        /* Bronstein §5.9: Hyperexponential Laurent polynomial integration via recursive RDE! */
        DFElem eta = T->gen[L].dt;
        /* Positive powers j = 1..fp.deg */
        for (int j = 1; j <= fp.deg && !T->ar->aborted; j++) {
            if (df_is_zero(fp.c[j])) continue;
            DFElem j_eta = df_mul(T, df_from_i64(T, L - 1, j), eta);
            DFElem yj;
            step(A->log, "  指数层 %s^%d 系数：求解递归 Risch 微分方程 D(y) + (%d·η)·y = a_%d。\n",
                 T->gen[L].name, j, j, j);
            int st = risch_rde_solve(T, L - 1, j_eta, fp.c[j], &yj, A->log);
            if (st < 0) {
                step(A->log, "  指数层 %s^%d 对应的 Risch 微分方程在下层微分域无解。"
                             "由 Liouville 定理与 Bronstein 定理 5.9.1，原积分不存在初等原函数。\n",
                     T->gen[L].name, j);
                return -1;
            }
            if (st == 0) return 0;
            acc_add_rat(A, df_mul(T, df_lift(T, yj, L), df_pow(T, df_gen(T, L), j)));
        }
        /* Negative powers from special part as / bs (where bs = t^m) */
        if (!dp_is_zero(as) && bs.deg > 0) {
            int m = bs.deg;
            for (int i = 0; i <= as.deg && !T->ar->aborted; i++) {
                if (df_is_zero(as.c[i])) continue;
                int k = i - m; /* negative power k < 0 */
                DFElem k_eta = df_mul(T, df_from_i64(T, L - 1, k), eta);
                DFElem yk;
                step(A->log, "  指数层 %s^(%d) 系数：求解递归 Risch 微分方程 D(y) + (%d·η)·y = a_(%d)。\n",
                     T->gen[L].name, k, k, k);
                int st = risch_rde_solve(T, L - 1, k_eta, as.c[i], &yk, A->log);
                if (st < 0) {
                    step(A->log, "  指数层 %s^(%d) 对应的 Risch 微分方程在下层微分域无解。"
                                 "由 Liouville 定理，原积分不存在初等原函数。\n", T->gen[L].name, k);
                    return -1;
                }
                if (st == 0) return 0;
                acc_add_rat(A, df_mul(T, df_lift(T, yk, L), df_pow(T, df_gen(T, L), k)));
            }
        }
        if (T->ar->aborted) return 0;
        /* Degree-0 term a_0 in F_{L-1} */
        DFElem a0 = dp_coeff(T, fp, 0);
        return integrate_level(A, L - 1, a0);
    }

    return 0;
}

/* ==================== Assembly & Public Entry Points ==================== */

static int assemble_output(const RischAcc *A, char *out, size_t cap) {
    StepLog sl = {out, 0, cap, 0};
    out[0] = 0;
    if (!df_is_zero(A->rat_part)) {
        char *rb = ra_alloc(A->T->ar, RESLEN);
        if (!rb || !rt_format_elem(A->T, A->rat_part, A->realify, rb, RESLEN)) return 0;
        if (strcmp(rb, "0") != 0) step(&sl, "%s", rb);
    }
    for (int i = 0; i < A->nlogs && !sl.full; i++) {
        const RLogItem *it = &A->logs[i];
        char *lb = ra_alloc(A->T->ar, RESLEN);
        if (!lb) return 0;
        if (it->kind == RLOG_LINEAR) {
            if (!rt_format_log_term(A->T, it->coeff, it->arg, it->abslog, A->realify, lb, RESLEN))
                return 0;
        } else {
            snprintf(lb, RESLEN, "%s", it->text);
        }
        if (strcmp(lb, "0") == 0) continue;
        if (sl.len) {
            if (lb[0] == '-') step(&sl, "%s", lb);
            else step(&sl, "+%s", lb);
        } else {
            step(&sl, "%s", lb);
        }
    }
    if (!sl.len) step(&sl, "0");
    return !sl.full;
}

int risch_trans_integrate_build(const RTBuild *B, char *out, size_t cap, StepLog *log) {
    if (!B || !B->ok || !out || cap < 2) return 0;
    out[0] = 0;
    const DFTower *T = &B->T;
    int top = T->nlevels - 1;

    step(log, "完整 Risch 超越积分算法：构造 %d 层代数独立微分扩张塔。\n", top - T->var_level);
    for (int k = T->var_level + 1; k <= top; k++) {
        step(log, "  %s = %s (%s)\n", T->gen[k].name, T->gen[k].expr_str,
             T->gen[k].kind == DF_EXP ? "指数扩张" : "对数扩张");
    }

    RischAcc acc;
    memset(&acc, 0, sizeof acc);
    acc.T = T;
    acc.realify = (!B->input_has_imag && T->imag_level > 0);
    acc.rat_part = df_zero(T, top);
    acc.log = log;

    int st = integrate_level(&acc, top, B->integrand);
    if (st < 0) return -1;
    if (st == 0 || T->ar->aborted) return 0;

    if (!assemble_output(&acc, out, cap)) return 0;
    return acc.has_rootsum ? 2 : 1;
}

int risch_trans_integrate(const Expr *e, int var, char *out, size_t cap, StepLog *log) {
    if (!e || !out || cap < 2 || var < 0 || var > 2) return 0;
    out[0] = 0;
    StepLog saved = log ? *log : (StepLog){0};

    RischArena ar;
    ra_init(&ar, 64u * 1024u * 1024u, 30000000LL);
    RTBuild B;
    int ok = rt_build_transcendental(&ar, e, var, &B, log);
    int st = 0;
    if (ok && !ar.aborted) {
        st = risch_trans_integrate_build(&B, out, cap, log);
    }
    ra_destroy(&ar);
    if (st <= 0) out[0] = 0;
    if (st == 0 && log) {
        *log = saved;
        if (log->buf && log->len < log->cap) log->buf[log->len] = 0;
    }
    return st;
}
