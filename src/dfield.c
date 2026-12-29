/* Recursive differential field tower F_0 = Q < F_1 < ... < F_N,
   univariate & bivariate polynomial rings, Subresultant PRS, dynamic GCD,
   exact Q/C linear algebra, and Cantor-Zassenhaus + Hensel Q[x] factorization. */
#include "dfield.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ==================== Tower Setup ==================== */

void df_tower_init(DFTower *T, RischArena *ar) {
    memset(T, 0, sizeof *T);
    T->ar = ar;
    T->nlevels = 1;
    T->gen[0].kind = DF_Q;
    strcpy(T->gen[0].name, "Q");
}

int df_is_alg_level(const DFTower *T, int L) {
    if (L <= 0 || L >= T->nlevels) return 0;
    return T->gen[L].kind == DF_CONST_ALG || T->gen[L].kind == DF_ALG;
}

int df_is_const_level(const DFTower *T, int L) {
    if (L == 0) return 1;
    if (L < 0 || L >= T->nlevels) return 0;
    return T->gen[L].kind == DF_CONST_TRANS || T->gen[L].kind == DF_CONST_ALG;
}

static int add_level_slot(DFTower *T, DFKind kind, const char *name, const char *expr_str) {
    if (T->nlevels >= DF_MAX_LEVELS) {
        T->ar->aborted = 1;
        return -1;
    }
    int L = T->nlevels++;
    memset(&T->gen[L], 0, sizeof(DFGen));
    T->gen[L].kind = kind;
    snprintf(T->gen[L].name, sizeof T->gen[L].name, "%s", name ? name : "t");
    snprintf(T->gen[L].expr_str, sizeof T->gen[L].expr_str, "%s", expr_str ? expr_str : name);
    return L;
}

int df_add_const_trans(DFTower *T, const char *name, const char *expr_str) {
    return add_level_slot(T, DF_CONST_TRANS, name, expr_str);
}

int df_add_const_alg(DFTower *T, const char *name, const char *expr_str, DPoly minpoly) {
    int L = add_level_slot(T, DF_CONST_ALG, name, expr_str);
    if (L < 0) return -1;
    minpoly.level = L;
    T->gen[L].minpoly = dp_monic(T, minpoly);
    T->gen[L].dt = df_zero(T, L);
    return L;
}

int df_add_imag(DFTower *T) {
    if (T->imag_level > 0) return T->imag_level;
    int L = T->nlevels;
    DPoly m = dp_zero(L);
    m.deg = 2;
    m.c = ra_alloc(T->ar, 3 * sizeof(DFElem));
    if (!m.c) return -1;
    m.c[0] = df_one(T, L - 1);
    m.c[1] = df_zero(T, L - 1);
    m.c[2] = df_one(T, L - 1);
    int res = df_add_const_alg(T, "i", "i", m);
    if (res > 0) T->imag_level = res;
    return res;
}

int df_add_var(DFTower *T, const char *name) {
    int L = add_level_slot(T, DF_VAR, name, name);
    if (L < 0) return -1;
    T->var_level = L;
    T->gen[L].dt = df_one(T, L - 1);
    return L;
}

int df_add_log(DFTower *T, const char *name, const char *expr_str, DFElem u, DFElem dt, int abslog) {
    int L = add_level_slot(T, DF_LOG, name, expr_str);
    if (L < 0) return -1;
    T->gen[L].arg = df_lift(T, u, L - 1);
    T->gen[L].dt = df_lift(T, dt, L - 1);
    T->gen[L].abslog = abslog;
    return L;
}

int df_add_exp(DFTower *T, const char *name, const char *expr_str, DFElem v, DFElem eta) {
    int L = add_level_slot(T, DF_EXP, name, expr_str);
    if (L < 0) return -1;
    T->gen[L].arg = df_lift(T, v, L - 1);
    T->gen[L].dt = df_lift(T, eta, L - 1);
    return L;
}

int df_add_alg(DFTower *T, const char *name, const char *expr_str, DPoly minpoly) {
    int L = add_level_slot(T, DF_ALG, name, expr_str);
    if (L < 0) return -1;
    minpoly.level = L;
    T->gen[L].minpoly = dp_monic(T, minpoly);
    /* Dt = -M^D(t) / M'(t) mod M(t) */
    DPoly md = dp_deriv_coeff(T, T->gen[L].minpoly);
    DPoly mt = dp_deriv_t(T, T->gen[L].minpoly);
    DFElem num = df_from_poly(T, L, dp_neg(T, md));
    DFElem den = df_from_poly(T, L, mt);
    T->gen[L].dt = df_div(T, num, den);
    return L;
}

/* ==================== Field Constructors & Predicates ==================== */

DPoly dp_zero(int L) {
    DPoly p = {L, -1, NULL};
    return p;
}

DPoly dp_trim(DPoly p) {
    while (p.deg >= 0 && df_is_zero(p.c[p.deg])) p.deg--;
    if (p.deg < 0) p.c = NULL;
    return p;
}

int dp_is_zero(DPoly p) { return p.deg < 0; }
int dp_is_one(DPoly p) { return p.deg == 0 && df_is_one(p.c[0]); }

DFElem df_zero(const DFTower *T, int L) {
    DFElem e;
    memset(&e, 0, sizeof e);
    e.level = L;
    if (L == 0) {
        e.q = bq_zero();
    } else {
        e.num = dp_zero(L);
        e.den = df_is_alg_level(T, L) ? dp_zero(L) : dp_one(T, L);
    }
    return e;
}

DFElem df_one(const DFTower *T, int L) {
    DFElem e;
    memset(&e, 0, sizeof e);
    e.level = L;
    if (L == 0) {
        e.q = bq_one();
    } else {
        e.num = dp_one(T, L);
        e.den = df_is_alg_level(T, L) ? dp_zero(L) : e.num;
    }
    return e;
}

DPoly dp_const(const DFTower *T, int L, DFElem c) {
    if (df_is_zero(c)) return dp_zero(L);
    DPoly p;
    p.level = L;
    p.deg = 0;
    p.c = ra_alloc(T->ar, sizeof(DFElem));
    if (!p.c) return dp_zero(L);
    p.c[0] = df_lift(T, c, L - 1);
    return p;
}

DPoly dp_one(const DFTower *T, int L) {
    return dp_const(T, L, df_one(T, L - 1));
}

DPoly dp_var(const DFTower *T, int L) {
    DPoly p;
    p.level = L;
    p.deg = 1;
    p.c = ra_alloc(T->ar, 2 * sizeof(DFElem));
    if (!p.c) return dp_zero(L);
    p.c[0] = df_zero(T, L - 1);
    p.c[1] = df_one(T, L - 1);
    return p;
}

DFElem df_from_q(const DFTower *T, int L, BigQ q) {
    DFElem e;
    memset(&e, 0, sizeof e);
    e.level = 0;
    e.q = q;
    return df_lift(T, e, L);
}

DFElem df_from_i64(const DFTower *T, int L, int64_t v) {
    return df_from_q(T, L, bq_from_i64(v));
}

DFElem df_gen(const DFTower *T, int L) {
    if (L <= 0) return df_one(T, 0);
    return df_from_poly(T, L, dp_var(T, L));
}

DFElem df_from_poly(const DFTower *T, int L, DPoly p) {
    p = dp_trim(p);
    if (dp_is_zero(p)) return df_zero(T, L);
    DFElem e;
    memset(&e, 0, sizeof e);
    e.level = L;
    if (df_is_alg_level(T, L)) {
        if (p.deg >= T->gen[L].minpoly.deg)
            p = dp_rem(T, p, T->gen[L].minpoly);
        e.num = p;
        e.den = dp_zero(L);
    } else {
        e.num = p;
        e.den = dp_one(T, L);
    }
    return e;
}

DFElem df_from_frac(const DFTower *T, int L, DPoly num, DPoly den) {
    num = dp_trim(num);
    den = dp_trim(den);
    if (dp_is_zero(den)) {
        T->ar->aborted = 1;
        return df_zero(T, L);
    }
    if (dp_is_zero(num)) return df_zero(T, L);
    if (df_is_alg_level(T, L)) {
        return df_div(T, df_from_poly(T, L, num), df_from_poly(T, L, den));
    }
    if (num.deg > 0 && den.deg > 0) {
        DPoly g = dp_gcd(T, num, den);
        if (T->ar->aborted) return df_zero(T, L);
        if (g.deg > 0) {
            num = dp_quo(T, num, g);
            den = dp_quo(T, den, g);
        }
    }
    DFElem lc = dp_lc(T, den);
    if (!df_is_one(lc)) {
        DFElem inv = df_inv(T, lc);
        num = dp_scale(T, num, inv);
        den = dp_scale(T, den, inv);
    }
    DFElem e;
    memset(&e, 0, sizeof e);
    e.level = L;
    e.num = num;
    e.den = den;
    return e;
}

int df_is_zero(DFElem a) {
    if (a.level == 0) return bq_is_zero(a.q);
    return a.num.deg < 0;
}

int df_is_one(DFElem a) {
    if (a.level == 0) return bq_is_one(a.q);
    if (a.num.deg != 0 || !a.num.c || !df_is_one(a.num.c[0])) return 0;
    if (a.den.deg >= 0) return a.den.deg == 0 && a.den.c && df_is_one(a.den.c[0]);
    return 1;
}

int df_is_poly(const DFTower *T, DFElem a) {
    if (a.level == 0 || df_is_alg_level(T, a.level)) return 1;
    return a.den.deg == 0;
}

int dp_eq(const DFTower *T, DPoly a, DPoly b) {
    if (a.deg != b.deg) return 0;
    for (int i = 0; i <= a.deg; i++) {
        if (!df_eq(T, a.c[i], b.c[i])) return 0;
    }
    return 1;
}

int df_eq(const DFTower *T, DFElem a, DFElem b) {
    if (a.level != b.level) {
        int L = a.level > b.level ? a.level : b.level;
        a = df_lift(T, a, L);
        b = df_lift(T, b, L);
    }
    if (a.level == 0) return bq_eq(a.q, b.q);
    if (!dp_eq(T, a.num, b.num)) return 0;
    if (!df_is_alg_level(T, a.level)) return dp_eq(T, a.den, b.den);
    return 1;
}

DFElem df_lift(const DFTower *T, DFElem a, int target_level) {
    while (a.level < target_level) {
        int next = a.level + 1;
        if (df_is_zero(a)) {
            a = df_zero(T, next);
        } else {
            DFElem e;
            memset(&e, 0, sizeof e);
            e.level = next;
            e.num = dp_const(T, next, a);
            e.den = df_is_alg_level(T, next) ? dp_zero(next) : dp_one(T, next);
            a = e;
        }
    }
    return a;
}

int df_can_lower(const DFTower *T, DFElem a) {
    if (a.level <= 0) return 0;
    if (df_is_zero(a)) return 1;
    if (a.num.deg > 0) return 0;
    if (!df_is_alg_level(T, a.level) && a.den.deg > 0) return 0;
    return 1;
}

DFElem df_lower(const DFTower *T, DFElem a) {
    if (a.level <= 0) return a;
    if (df_is_zero(a)) return df_zero(T, a.level - 1);
    return a.num.c[0];
}

int df_project(const DFTower *T, DFElem a, int target_level, DFElem *out) {
    if (a.level < target_level) {
        if (out) *out = df_lift(T, a, target_level);
        return 1;
    }
    while (a.level > target_level) {
        if (!df_can_lower(T, a)) return 0;
        a = df_lower(T, a);
    }
    if (out) *out = a;
    return 1;
}

int df_is_const(const DFTower *T, DFElem a) {
    if (T->var_level <= 0) return 1;
    return df_project(T, a, T->var_level - 1, NULL);
}

int df_to_q(const DFTower *T, DFElem a, BigQ *out) {
    DFElem r;
    if (!df_project(T, a, 0, &r)) return 0;
    if (out) *out = r.q;
    return 1;
}

/* ==================== Polynomial Operations ==================== */

DFElem dp_lc(const DFTower *T, DPoly p) {
    if (p.deg < 0) return df_zero(T, p.level - 1);
    return p.c[p.deg];
}

DFElem dp_coeff(const DFTower *T, DPoly p, int i) {
    if (i < 0 || i > p.deg) return df_zero(T, p.level - 1);
    return p.c[i];
}

DPoly dp_neg(const DFTower *T, DPoly a) {
    if (a.deg < 0) return a;
    DPoly r = {a.level, a.deg, ra_alloc(T->ar, (size_t)(a.deg + 1) * sizeof(DFElem))};
    if (!r.c) return dp_zero(a.level);
    for (int i = 0; i <= a.deg; i++) r.c[i] = df_neg(T, a.c[i]);
    return r;
}

DPoly dp_scale(const DFTower *T, DPoly a, DFElem s) {
    if (a.deg < 0 || df_is_zero(s)) return dp_zero(a.level);
    if (df_is_one(s)) return a;
    DPoly r = {a.level, a.deg, ra_alloc(T->ar, (size_t)(a.deg + 1) * sizeof(DFElem))};
    if (!r.c) return dp_zero(a.level);
    for (int i = 0; i <= a.deg; i++) r.c[i] = df_mul(T, a.c[i], s);
    return dp_trim(r);
}

DPoly dp_monic(const DFTower *T, DPoly a) {
    a = dp_trim(a);
    if (a.deg < 0) return a;
    DFElem lc = a.c[a.deg];
    if (df_is_one(lc)) return a;
    return dp_scale(T, a, df_inv(T, lc));
}

DPoly dp_add(const DFTower *T, DPoly a, DPoly b) {
    if (a.deg < 0) return b;
    if (b.deg < 0) return a;
    int deg = a.deg > b.deg ? a.deg : b.deg;
    DPoly r = {a.level, deg, ra_alloc(T->ar, (size_t)(deg + 1) * sizeof(DFElem))};
    if (!r.c) return dp_zero(a.level);
    for (int i = 0; i <= deg; i++) {
        if (i <= a.deg && i <= b.deg) r.c[i] = df_add(T, a.c[i], b.c[i]);
        else if (i <= a.deg) r.c[i] = a.c[i];
        else r.c[i] = b.c[i];
    }
    return dp_trim(r);
}

DPoly dp_sub(const DFTower *T, DPoly a, DPoly b) {
    if (b.deg < 0) return a;
    if (a.deg < 0) return dp_neg(T, b);
    int deg = a.deg > b.deg ? a.deg : b.deg;
    DPoly r = {a.level, deg, ra_alloc(T->ar, (size_t)(deg + 1) * sizeof(DFElem))};
    if (!r.c) return dp_zero(a.level);
    for (int i = 0; i <= deg; i++) {
        if (i <= a.deg && i <= b.deg) r.c[i] = df_sub(T, a.c[i], b.c[i]);
        else if (i <= a.deg) r.c[i] = a.c[i];
        else r.c[i] = df_neg(T, b.c[i]);
    }
    return dp_trim(r);
}

DPoly dp_mul(const DFTower *T, DPoly a, DPoly b) {
    if (a.deg < 0 || b.deg < 0) return dp_zero(a.level);
    if (a.deg == 0) return dp_scale(T, b, a.c[0]);
    if (b.deg == 0) return dp_scale(T, a, b.c[0]);
    int deg = a.deg + b.deg;
    if (deg > 512 || !ra_tick(T->ar, (int64_t)(a.deg + 1) * (b.deg + 1))) {
        T->ar->aborted = 1;
        return dp_zero(a.level);
    }
    DPoly r = {a.level, deg, ra_alloc(T->ar, (size_t)(deg + 1) * sizeof(DFElem))};
    if (!r.c) return dp_zero(a.level);
    int subL = a.level - 1;
    for (int i = 0; i <= deg; i++) r.c[i] = df_zero(T, subL);
    for (int i = 0; i <= a.deg && !T->ar->aborted; i++) {
        if (df_is_zero(a.c[i])) continue;
        for (int j = 0; j <= b.deg && !T->ar->aborted; j++) {
            if (df_is_zero(b.c[j])) continue;
            r.c[i + j] = df_add(T, r.c[i + j], df_mul(T, a.c[i], b.c[j]));
        }
    }
    return dp_trim(r);
}

DPoly dp_pow(const DFTower *T, DPoly a, int exp) {
    if (exp < 0) { T->ar->aborted = 1; return dp_zero(a.level); }
    DPoly r = dp_one(T, a.level);
    while (exp > 0 && !T->ar->aborted) {
        if (exp & 1) r = dp_mul(T, r, a);
        exp >>= 1;
        if (exp) a = dp_mul(T, a, a);
    }
    return r;
}

void dp_divrem(const DFTower *T, DPoly a, DPoly b, DPoly *q_out, DPoly *r_out) {
    a = dp_trim(a);
    b = dp_trim(b);
    if (b.deg < 0) {
        T->ar->aborted = 1;
        if (q_out) *q_out = dp_zero(a.level);
        if (r_out) *r_out = dp_zero(a.level);
        return;
    }
    if (a.deg < b.deg) {
        if (q_out) *q_out = dp_zero(a.level);
        if (r_out) *r_out = a;
        return;
    }
    int qdeg = a.deg - b.deg;
    DFElem *rc = ra_alloc(T->ar, (size_t)(a.deg + 1) * sizeof(DFElem));
    DFElem *qc = ra_alloc(T->ar, (size_t)(qdeg + 1) * sizeof(DFElem));
    if (!rc || !qc) {
        if (q_out) *q_out = dp_zero(a.level);
        if (r_out) *r_out = dp_zero(a.level);
        return;
    }
    memcpy(rc, a.c, (size_t)(a.deg + 1) * sizeof(DFElem));
    DFElem inv_lc = df_inv(T, b.c[b.deg]);
    for (int i = qdeg; i >= 0 && !T->ar->aborted; i--) {
        DFElem c = df_mul(T, rc[i + b.deg], inv_lc);
        qc[i] = c;
        if (!df_is_zero(c)) {
            rc[i + b.deg] = df_zero(T, a.level - 1);
            for (int j = 0; j < b.deg; j++) {
                if (!df_is_zero(b.c[j]))
                    rc[i + j] = df_sub(T, rc[i + j], df_mul(T, c, b.c[j]));
            }
        }
    }
    DPoly q = {a.level, qdeg, qc};
    DPoly r = {a.level, b.deg - 1, rc};
    if (q_out) *q_out = dp_trim(q);
    if (r_out) *r_out = dp_trim(r);
}

DPoly dp_quo(const DFTower *T, DPoly a, DPoly b) {
    DPoly q;
    dp_divrem(T, a, b, &q, NULL);
    return q;
}

DPoly dp_rem(const DFTower *T, DPoly a, DPoly b) {
    DPoly r;
    dp_divrem(T, a, b, NULL, &r);
    return r;
}

int dp_divides(const DFTower *T, DPoly a, DPoly b, DPoly *q_out) {
    if (a.deg < 0) return 0;
    DPoly q, r;
    dp_divrem(T, b, a, &q, &r);
    if (T->ar->aborted || !dp_is_zero(r)) return 0;
    if (q_out) *q_out = q;
    return 1;
}

DPoly dp_gcd(const DFTower *T, DPoly a, DPoly b) {
    a = dp_trim(a);
    b = dp_trim(b);
    if (a.deg < 0) return dp_monic(T, b);
    if (b.deg < 0) return dp_monic(T, a);
    while (b.deg >= 0 && !T->ar->aborted) {
        DPoly r = dp_rem(T, a, b);
        if (r.deg >= 0) r = dp_monic(T, r);
        a = b;
        b = r;
    }
    return dp_monic(T, a);
}

DPoly dp_lcm(const DFTower *T, DPoly a, DPoly b) {
    if (a.deg < 0 || b.deg < 0) return dp_zero(a.level);
    DPoly g = dp_gcd(T, a, b);
    return dp_monic(T, dp_mul(T, dp_quo(T, a, g), b));
}

DPoly dp_xgcd(const DFTower *T, DPoly a, DPoly b, DPoly *u_out, DPoly *v_out) {
    int L = a.level;
    DPoly r0 = dp_trim(a), r1 = dp_trim(b);
    DPoly u0 = dp_one(T, L), u1 = dp_zero(L);
    DPoly v0 = dp_zero(L), v1 = dp_one(T, L);
    while (r1.deg >= 0 && !T->ar->aborted) {
        DPoly q, r2;
        dp_divrem(T, r0, r1, &q, &r2);
        DPoly u2 = dp_sub(T, u0, dp_mul(T, q, u1));
        DPoly v2 = dp_sub(T, v0, dp_mul(T, q, v1));
        r0 = r1; r1 = r2;
        u0 = u1; u1 = u2;
        v0 = v1; v1 = v2;
    }
    if (r0.deg >= 0) {
        DFElem inv = df_inv(T, r0.c[r0.deg]);
        r0 = dp_scale(T, r0, inv);
        u0 = dp_scale(T, u0, inv);
        v0 = dp_scale(T, v0, inv);
    }
    if (u_out) *u_out = u0;
    if (v_out) *v_out = v0;
    return r0;
}

int dp_diophantine(const DFTower *T, DPoly a, DPoly b, DPoly c, DPoly *u_out, DPoly *v_out) {
    DPoly u0, v0;
    DPoly g = dp_xgcd(T, a, b, &u0, &v0);
    if (T->ar->aborted || g.deg < 0) return 0;
    DPoly q;
    if (!dp_divides(T, g, c, &q)) return 0;
    DPoly u = dp_mul(T, u0, q);
    DPoly v = dp_mul(T, v0, q);
    if (b.deg > 0) {
        DPoly bg = dp_quo(T, b, g);
        DPoly ag = dp_quo(T, a, g);
        DPoly k, ur;
        dp_divrem(T, u, bg, &k, &ur);
        u = ur;
        v = dp_add(T, v, dp_mul(T, k, ag));
    }
    if (u_out) *u_out = u;
    if (v_out) *v_out = v;
    return !T->ar->aborted;
}

/* ==================== Field Arithmetic & Derivation ==================== */

DFElem df_neg(const DFTower *T, DFElem a) {
    if (a.level == 0) { a.q = bq_neg(a.q); return a; }
    a.num = dp_neg(T, a.num);
    return a;
}

DFElem df_add(const DFTower *T, DFElem a, DFElem b) {
    if (a.level != b.level) {
        int L = a.level > b.level ? a.level : b.level;
        a = df_lift(T, a, L);
        b = df_lift(T, b, L);
    }
    if (a.level == 0) { a.q = bq_add(T->ar, a.q, b.q); return a; }
    if (df_is_zero(a)) return b;
    if (df_is_zero(b)) return a;
    if (df_is_alg_level(T, a.level)) {
        return df_from_poly(T, a.level, dp_add(T, a.num, b.num));
    }
    if (dp_eq(T, a.den, b.den)) {
        return df_from_frac(T, a.level, dp_add(T, a.num, b.num), a.den);
    }
    DPoly g = dp_gcd(T, a.den, b.den);
    DPoly ad = g.deg > 0 ? dp_quo(T, a.den, g) : a.den;
    DPoly bd = g.deg > 0 ? dp_quo(T, b.den, g) : b.den;
    DPoly num = dp_add(T, dp_mul(T, a.num, bd), dp_mul(T, b.num, ad));
    DPoly den = dp_mul(T, a.den, bd);
    return df_from_frac(T, a.level, num, den);
}

DFElem df_sub(const DFTower *T, DFElem a, DFElem b) {
    return df_add(T, a, df_neg(T, b));
}

DFElem df_mul(const DFTower *T, DFElem a, DFElem b) {
    if (a.level != b.level) {
        int L = a.level > b.level ? a.level : b.level;
        a = df_lift(T, a, L);
        b = df_lift(T, b, L);
    }
    if (a.level == 0) { a.q = bq_mul(T->ar, a.q, b.q); return a; }
    if (df_is_zero(a) || df_is_zero(b)) return df_zero(T, a.level);
    if (df_is_alg_level(T, a.level)) {
        DPoly p = dp_mul(T, a.num, b.num);
        return df_from_poly(T, a.level, dp_rem(T, p, T->gen[a.level].minpoly));
    }
    /* Cross-cancel before multiplying */
    DPoly an = a.num, ad = a.den, bn = b.num, bd = b.den;
    if (an.deg > 0 && bd.deg > 0) {
        DPoly g = dp_gcd(T, an, bd);
        if (g.deg > 0) { an = dp_quo(T, an, g); bd = dp_quo(T, bd, g); }
    }
    if (bn.deg > 0 && ad.deg > 0) {
        DPoly g = dp_gcd(T, bn, ad);
        if (g.deg > 0) { bn = dp_quo(T, bn, g); ad = dp_quo(T, ad, g); }
    }
    return df_from_frac(T, a.level, dp_mul(T, an, bn), dp_mul(T, ad, bd));
}

DFElem df_inv(const DFTower *T, DFElem a) {
    if (df_is_zero(a)) { T->ar->aborted = 1; return a; }
    if (a.level == 0) { a.q = bq_inv(T->ar, a.q); return a; }
    if (df_is_alg_level(T, a.level)) {
        DPoly u, v;
        DPoly g = dp_xgcd(T, a.num, T->gen[a.level].minpoly, &u, &v);
        if (g.deg != 0) { T->ar->aborted = 1; return df_zero(T, a.level); }
        return df_from_poly(T, a.level, u);
    }
    return df_from_frac(T, a.level, a.den, a.num);
}

DFElem df_div(const DFTower *T, DFElem a, DFElem b) {
    if (a.level != b.level) {
        int L = a.level > b.level ? a.level : b.level;
        a = df_lift(T, a, L);
        b = df_lift(T, b, L);
    }
    if (df_is_zero(b)) { T->ar->aborted = 1; return df_zero(T, a.level); }
    if (df_is_zero(a)) return a;
    if (a.level == 0) { a.q = bq_div(T->ar, a.q, b.q); return a; }
    return df_mul(T, a, df_inv(T, b));
}

DFElem df_pow(const DFTower *T, DFElem a, int exp) {
    if (exp == 0) return df_one(T, a.level);
    if (exp < 0) { a = df_inv(T, a); exp = -exp; }
    DFElem r = df_one(T, a.level);
    while (exp > 0 && !T->ar->aborted) {
        if (exp & 1) r = df_mul(T, r, a);
        exp >>= 1;
        if (exp) a = df_mul(T, a, a);
    }
    return r;
}

/* ==================== Polynomial & Field Derivations ==================== */

DPoly dp_deriv_t(const DFTower *T, DPoly p) {
    if (p.deg <= 0) return dp_zero(p.level);
    DPoly r = {p.level, p.deg - 1, ra_alloc(T->ar, (size_t)p.deg * sizeof(DFElem))};
    if (!r.c) return dp_zero(p.level);
    int subL = p.level - 1;
    for (int i = 1; i <= p.deg; i++) {
        r.c[i - 1] = df_mul(T, p.c[i], df_from_i64(T, subL, i));
    }
    return dp_trim(r);
}

DPoly dp_deriv_coeff(const DFTower *T, DPoly p) {
    if (p.deg < 0) return p;
    DPoly r = {p.level, p.deg, ra_alloc(T->ar, (size_t)(p.deg + 1) * sizeof(DFElem))};
    if (!r.c) return dp_zero(p.level);
    for (int i = 0; i <= p.deg; i++) {
        r.c[i] = df_deriv(T, p.c[i]);
    }
    return dp_trim(r);
}

DPoly dp_deriv_D(const DFTower *T, DPoly p) {
    if (p.deg < 0) return p;
    int L = p.level;
    const DFGen *g = &T->gen[L];
    DPoly cd = dp_deriv_coeff(T, p);
    if (g->kind == DF_CONST_TRANS || g->kind == DF_CONST_ALG) return cd;
    if (p.deg == 0) return cd;
    DPoly dt_part = dp_deriv_t(T, p);
    if (g->kind == DF_VAR) {
        return dp_add(T, cd, dt_part);
    } else if (g->kind == DF_LOG) {
        return dp_add(T, cd, dp_scale(T, dt_part, g->dt));
    } else if (g->kind == DF_EXP) {
        /* D(c_i t^i) = (Dc_i + i * eta * c_i) t^i */
        DPoly r = {L, p.deg, ra_alloc(T->ar, (size_t)(p.deg + 1) * sizeof(DFElem))};
        if (!r.c) return dp_zero(L);
        int subL = L - 1;
        for (int i = 0; i <= p.deg; i++) {
            DFElem term = df_deriv(T, p.c[i]);
            if (i > 0 && !df_is_zero(p.c[i])) {
                DFElem shift = df_mul(T, df_from_i64(T, subL, i), df_mul(T, g->dt, p.c[i]));
                term = df_add(T, term, shift);
            }
            r.c[i] = term;
        }
        return dp_trim(r);
    } else {
        /* DF_ALG: caller should use df_deriv on DFElem */
        return cd;
    }
}

DFElem df_deriv(const DFTower *T, DFElem a) {
    if (a.level == 0 || df_is_zero(a)) return df_zero(T, a.level);
    int L = a.level;
    const DFGen *g = &T->gen[L];
    if (g->kind == DF_CONST_TRANS || g->kind == DF_CONST_ALG) {
        return df_zero(T, L);
    }
    if (g->kind == DF_ALG) {
        DFElem p_coeff = df_from_poly(T, L, dp_deriv_coeff(T, a.num));
        DFElem p_t = df_from_poly(T, L, dp_deriv_t(T, a.num));
        return df_add(T, p_coeff, df_mul(T, p_t, g->dt));
    }
    if (a.den.deg == 0) {
        return df_from_poly(T, L, dp_deriv_D(T, a.num));
    }
    DPoly dn = dp_deriv_D(T, a.num);
    DPoly dd = dp_deriv_D(T, a.den);
    DPoly num = dp_sub(T, dp_mul(T, dn, a.den), dp_mul(T, a.num, dd));
    DPoly den = dp_mul(T, a.den, a.den);
    return df_from_frac(T, L, num, den);
}

/* ==================== Square-Free & Normal/Special Split ==================== */

int dp_sqfree(const DFTower *T, DPoly p, DFSqFreeItem **out) {
    p = dp_monic(T, p);
    if (p.deg <= 0) { *out = NULL; return 0; }
    DPoly dp = dp_deriv_t(T, p);
    DPoly c = dp_gcd(T, p, dp);
    DPoly w = dp_quo(T, p, c);
    DFSqFreeItem *items = ra_alloc(T->ar, (size_t)(p.deg + 2) * sizeof(DFSqFreeItem));
    if (!items) { *out = NULL; return -1; }
    int count = 0;
    for (int i = 1; w.deg > 0 && !T->ar->aborted; i++) {
        DPoly y = dp_gcd(T, w, c);
        DPoly z = dp_quo(T, w, y);
        if (z.deg > 0) {
            items[count].poly = dp_monic(T, z);
            items[count].mult = i;
            count++;
        }
        w = y;
        c = dp_quo(T, c, y);
    }
    *out = items;
    return T->ar->aborted ? -1 : count;
}

void dp_split(const DFTower *T, DPoly p, DPoly *normal_out, DPoly *special_out) {
    p = dp_trim(p);
    int L = p.level;
    if (p.deg <= 0) {
        if (normal_out) *normal_out = p;
        if (special_out) *special_out = dp_one(T, L);
        return;
    }
    if (T->gen[L].kind == DF_EXP) {
        /* For hyperexponential t, the ONLY special irreducible polynomial is t itself. */
        int m = 0;
        while (m <= p.deg && df_is_zero(p.c[m])) m++;
        if (m == 0) {
            if (normal_out) *normal_out = p;
            if (special_out) *special_out = dp_one(T, L);
            return;
        }
        DPoly norm = {L, p.deg - m, ra_alloc(T->ar, (size_t)(p.deg - m + 1) * sizeof(DFElem))};
        if (norm.c) {
            for (int i = 0; i <= norm.deg; i++) norm.c[i] = p.c[i + m];
        }
        DPoly spec = {L, m, ra_alloc(T->ar, (size_t)(m + 1) * sizeof(DFElem))};
        if (spec.c) {
            for (int i = 0; i < m; i++) spec.c[i] = df_zero(T, L - 1);
            spec.c[m] = df_one(T, L - 1);
        }
        if (normal_out) *normal_out = dp_trim(norm);
        if (special_out) *special_out = spec;
        return;
    }
    /* For DF_VAR and DF_LOG, there are no non-constant special polynomials. */
    if (normal_out) *normal_out = p;
    if (special_out) *special_out = dp_one(T, L);
}

/* ==================== K[c] Parameter Polynomials ==================== */

DParamPoly dpp_zero(int base_level) {
    DParamPoly p = {base_level, -1, NULL};
    return p;
}

DParamPoly dpp_trim(DParamPoly p) {
    while (p.deg >= 0 && df_is_zero(p.c[p.deg])) p.deg--;
    if (p.deg < 0) p.c = NULL;
    return p;
}

DParamPoly dpp_const(const DFTower *T, int base_level, DFElem a) {
    if (df_is_zero(a)) return dpp_zero(base_level);
    DParamPoly p = {base_level, 0, ra_alloc(T->ar, sizeof(DFElem))};
    if (!p.c) return dpp_zero(base_level);
    p.c[0] = df_lift(T, a, base_level);
    return p;
}

DParamPoly dpp_var(const DFTower *T, int base_level) {
    DParamPoly p = {base_level, 1, ra_alloc(T->ar, 2 * sizeof(DFElem))};
    if (!p.c) return dpp_zero(base_level);
    p.c[0] = df_zero(T, base_level);
    p.c[1] = df_one(T, base_level);
    return p;
}

DParamPoly dpp_neg(const DFTower *T, DParamPoly a) {
    if (a.deg < 0) return a;
    DParamPoly r = {a.base_level, a.deg, ra_alloc(T->ar, (size_t)(a.deg + 1) * sizeof(DFElem))};
    if (!r.c) return dpp_zero(a.base_level);
    for (int i = 0; i <= a.deg; i++) r.c[i] = df_neg(T, a.c[i]);
    return r;
}

DParamPoly dpp_add(const DFTower *T, DParamPoly a, DParamPoly b) {
    if (a.deg < 0) return b;
    if (b.deg < 0) return a;
    int deg = a.deg > b.deg ? a.deg : b.deg;
    DParamPoly r = {a.base_level, deg, ra_alloc(T->ar, (size_t)(deg + 1) * sizeof(DFElem))};
    if (!r.c) return dpp_zero(a.base_level);
    for (int i = 0; i <= deg; i++) {
        if (i <= a.deg && i <= b.deg) r.c[i] = df_add(T, a.c[i], b.c[i]);
        else if (i <= a.deg) r.c[i] = a.c[i];
        else r.c[i] = b.c[i];
    }
    return dpp_trim(r);
}

DParamPoly dpp_sub(const DFTower *T, DParamPoly a, DParamPoly b) {
    if (b.deg < 0) return a;
    if (a.deg < 0) return dpp_neg(T, b);
    int deg = a.deg > b.deg ? a.deg : b.deg;
    DParamPoly r = {a.base_level, deg, ra_alloc(T->ar, (size_t)(deg + 1) * sizeof(DFElem))};
    if (!r.c) return dpp_zero(a.base_level);
    for (int i = 0; i <= deg; i++) {
        if (i <= a.deg && i <= b.deg) r.c[i] = df_sub(T, a.c[i], b.c[i]);
        else if (i <= a.deg) r.c[i] = a.c[i];
        else r.c[i] = df_neg(T, b.c[i]);
    }
    return dpp_trim(r);
}

DParamPoly dpp_mul(const DFTower *T, DParamPoly a, DParamPoly b) {
    if (a.deg < 0 || b.deg < 0) return dpp_zero(a.base_level);
    int deg = a.deg + b.deg;
    if (deg > 256 || !ra_tick(T->ar, (int64_t)(a.deg + 1) * (b.deg + 1))) {
        T->ar->aborted = 1;
        return dpp_zero(a.base_level);
    }
    DParamPoly r = {a.base_level, deg, ra_alloc(T->ar, (size_t)(deg + 1) * sizeof(DFElem))};
    if (!r.c) return dpp_zero(a.base_level);
    for (int i = 0; i <= deg; i++) r.c[i] = df_zero(T, a.base_level);
    for (int i = 0; i <= a.deg && !T->ar->aborted; i++) {
        if (df_is_zero(a.c[i])) continue;
        for (int j = 0; j <= b.deg && !T->ar->aborted; j++) {
            if (df_is_zero(b.c[j])) continue;
            r.c[i + j] = df_add(T, r.c[i + j], df_mul(T, a.c[i], b.c[j]));
        }
    }
    return dpp_trim(r);
}

static DParamPoly dpp_pow(const DFTower *T, DParamPoly a, int exp) {
    DParamPoly r = dpp_const(T, a.base_level, df_one(T, a.base_level));
    while (exp > 0 && !T->ar->aborted) {
        if (exp & 1) r = dpp_mul(T, r, a);
        exp >>= 1;
        if (exp) a = dpp_mul(T, a, a);
    }
    return r;
}

void dpp_divrem(const DFTower *T, DParamPoly a, DParamPoly b, DParamPoly *q_out, DParamPoly *r_out) {
    a = dpp_trim(a);
    b = dpp_trim(b);
    if (b.deg < 0) {
        T->ar->aborted = 1;
        if (q_out) *q_out = dpp_zero(a.base_level);
        if (r_out) *r_out = dpp_zero(a.base_level);
        return;
    }
    if (a.deg < b.deg) {
        if (q_out) *q_out = dpp_zero(a.base_level);
        if (r_out) *r_out = a;
        return;
    }
    int qdeg = a.deg - b.deg;
    DFElem *rc = ra_alloc(T->ar, (size_t)(a.deg + 1) * sizeof(DFElem));
    DFElem *qc = ra_alloc(T->ar, (size_t)(qdeg + 1) * sizeof(DFElem));
    if (!rc || !qc) {
        if (q_out) *q_out = dpp_zero(a.base_level);
        if (r_out) *r_out = dpp_zero(a.base_level);
        return;
    }
    memcpy(rc, a.c, (size_t)(a.deg + 1) * sizeof(DFElem));
    DFElem inv_lc = df_inv(T, b.c[b.deg]);
    for (int i = qdeg; i >= 0 && !T->ar->aborted; i--) {
        DFElem c = df_mul(T, rc[i + b.deg], inv_lc);
        qc[i] = c;
        if (!df_is_zero(c)) {
            rc[i + b.deg] = df_zero(T, a.base_level);
            for (int j = 0; j < b.deg; j++) {
                if (!df_is_zero(b.c[j]))
                    rc[i + j] = df_sub(T, rc[i + j], df_mul(T, c, b.c[j]));
            }
        }
    }
    DParamPoly q = {a.base_level, qdeg, qc};
    DParamPoly r = {a.base_level, b.deg - 1, rc};
    if (q_out) *q_out = dpp_trim(q);
    if (r_out) *r_out = dpp_trim(r);
}

static DParamPoly dpp_quo(const DFTower *T, DParamPoly a, DParamPoly b) {
    DParamPoly q; dpp_divrem(T, a, b, &q, NULL); return q;
}
static DParamPoly dpp_rem(const DFTower *T, DParamPoly a, DParamPoly b) {
    DParamPoly r; dpp_divrem(T, a, b, NULL, &r); return r;
}

DParamPoly dpp_monic(const DFTower *T, DParamPoly a) {
    a = dpp_trim(a);
    if (a.deg < 0) return a;
    if (df_is_one(a.c[a.deg])) return a;
    DFElem inv = df_inv(T, a.c[a.deg]);
    DParamPoly r = {a.base_level, a.deg, ra_alloc(T->ar, (size_t)(a.deg + 1) * sizeof(DFElem))};
    if (!r.c) return dpp_zero(a.base_level);
    for (int i = 0; i <= a.deg; i++) r.c[i] = df_mul(T, a.c[i], inv);
    return dpp_trim(r);
}

DParamPoly dpp_gcd(const DFTower *T, DParamPoly a, DParamPoly b) {
    a = dpp_trim(a);
    b = dpp_trim(b);
    if (a.deg < 0) return dpp_monic(T, b);
    if (b.deg < 0) return dpp_monic(T, a);
    while (b.deg >= 0 && !T->ar->aborted) {
        DParamPoly r = dpp_rem(T, a, b);
        if (r.deg >= 0) r = dpp_monic(T, r);
        a = b; b = r;
    }
    return dpp_monic(T, a);
}

static DParamPoly dpp_xgcd(const DFTower *T, DParamPoly a, DParamPoly b, DParamPoly *u_out, DParamPoly *v_out) {
    int bL = a.base_level;
    DParamPoly r0 = dpp_trim(a), r1 = dpp_trim(b);
    DParamPoly u0 = dpp_const(T, bL, df_one(T, bL)), u1 = dpp_zero(bL);
    DParamPoly v0 = dpp_zero(bL), v1 = dpp_const(T, bL, df_one(T, bL));
    while (r1.deg >= 0 && !T->ar->aborted) {
        DParamPoly q, r2;
        dpp_divrem(T, r0, r1, &q, &r2);
        DParamPoly u2 = dpp_sub(T, u0, dpp_mul(T, q, u1));
        DParamPoly v2 = dpp_sub(T, v0, dpp_mul(T, q, v1));
        r0 = r1; r1 = r2;
        u0 = u1; u1 = u2;
        v0 = v1; v1 = v2;
    }
    if (r0.deg >= 0) {
        DFElem inv = df_inv(T, r0.c[r0.deg]);
        DParamPoly sc = dpp_const(T, bL, inv);
        r0 = dpp_mul(T, r0, sc);
        u0 = dpp_mul(T, u0, sc);
        v0 = dpp_mul(T, v0, sc);
    }
    if (u_out) *u_out = u0;
    if (v_out) *v_out = v0;
    return r0;
}

DParamPoly dpp_deriv(const DFTower *T, DParamPoly a) {
    if (a.deg <= 0) return dpp_zero(a.base_level);
    DParamPoly r = {a.base_level, a.deg - 1, ra_alloc(T->ar, (size_t)a.deg * sizeof(DFElem))};
    if (!r.c) return dpp_zero(a.base_level);
    for (int i = 1; i <= a.deg; i++)
        r.c[i - 1] = df_mul(T, a.c[i], df_from_i64(T, a.base_level, i));
    return dpp_trim(r);
}

int dpp_sqfree(const DFTower *T, DParamPoly p, DParamPoly **factors_out, int **mults_out) {
    p = dpp_monic(T, p);
    if (p.deg <= 0) { *factors_out = NULL; *mults_out = NULL; return 0; }
    DParamPoly dp = dpp_deriv(T, p);
    DParamPoly c = dpp_gcd(T, p, dp);
    DParamPoly w = dpp_quo(T, p, c);
    DParamPoly *facs = ra_alloc(T->ar, (size_t)(p.deg + 2) * sizeof(DParamPoly));
    int *mults = ra_alloc(T->ar, (size_t)(p.deg + 2) * sizeof(int));
    if (!facs || !mults) { *factors_out = NULL; *mults_out = NULL; return -1; }
    int count = 0;
    for (int i = 1; w.deg > 0 && !T->ar->aborted; i++) {
        DParamPoly y = dpp_gcd(T, w, c);
        DParamPoly z = dpp_quo(T, w, y);
        if (z.deg > 0) {
            facs[count] = dpp_monic(T, z);
            mults[count] = i;
            count++;
        }
        w = y;
        c = dpp_quo(T, c, y);
    }
    *factors_out = facs;
    *mults_out = mults;
    return T->ar->aborted ? -1 : count;
}

/* ==================== Subresultant PRS in K[c][t] (Cohen 3.3.7) ==================== */

static DBiPoly dbi_trim(DBiPoly p) {
    while (p.deg_t >= 0 && p.c[p.deg_t].deg < 0) p.deg_t--;
    if (p.deg_t < 0) p.c = NULL;
    return p;
}

static DBiPoly dbi_prem(const DFTower *T, DBiPoly u, DBiPoly v) {
    int bL = u.base_level;
    int m = u.deg_t, n = v.deg_t;
    DParamPoly *rc = ra_alloc(T->ar, (size_t)(m + 1) * sizeof(DParamPoly));
    if (!rc) { DBiPoly z = {bL, -1, NULL}; return z; }
    for (int i = 0; i <= m; i++) rc[i] = u.c[i];
    DParamPoly lv = v.c[n];
    for (int k = m - n; k >= 0 && !T->ar->aborted; k--) {
        DParamPoly lead = rc[k + n];
        for (int j = 0; j < k + n; j++) {
            rc[j] = dpp_mul(T, rc[j], lv);
        }
        if (lead.deg >= 0) {
            for (int j = 0; j < n; j++) {
                if (v.c[j].deg >= 0)
                    rc[k + j] = dpp_sub(T, rc[k + j], dpp_mul(T, lead, v.c[j]));
            }
        }
        rc[k + n] = dpp_zero(bL);
    }
    DBiPoly r = {bL, n - 1, rc};
    return dbi_trim(r);
}

static DBiPoly dbi_div_scalar(const DFTower *T, DBiPoly u, DParamPoly s) {
    if (u.deg_t < 0) return u;
    DBiPoly r = {u.base_level, u.deg_t, ra_alloc(T->ar, (size_t)(u.deg_t + 1) * sizeof(DParamPoly))};
    if (!r.c) { r.deg_t = -1; return r; }
    for (int i = 0; i <= u.deg_t; i++) {
        r.c[i] = u.c[i].deg >= 0 ? dpp_quo(T, u.c[i], s) : dpp_zero(u.base_level);
    }
    return dbi_trim(r);
}

DParamPoly dbi_resultant(const DFTower *T, DBiPoly P, DBiPoly Q) {
    int bL = P.base_level;
    P = dbi_trim(P);
    Q = dbi_trim(Q);
    if (P.deg_t < 0 || Q.deg_t < 0) return dpp_zero(bL);
    if (P.deg_t == 0 && Q.deg_t == 0) return dpp_const(T, bL, df_one(T, bL));
    if (P.deg_t == 0) return dpp_pow(T, P.c[0], Q.deg_t);
    if (Q.deg_t == 0) return dpp_pow(T, Q.c[0], P.deg_t);

    int sign = 1;
    if (P.deg_t < Q.deg_t) {
        if ((P.deg_t & 1) && (Q.deg_t & 1)) sign = -sign;
        DBiPoly tmp = P; P = Q; Q = tmp;
    }

    DParamPoly g = dpp_const(T, bL, df_one(T, bL));
    DParamPoly h = g;
    DBiPoly u = P, v = Q;

    while (v.deg_t > 0 && !T->ar->aborted) {
        int delta = u.deg_t - v.deg_t;
        if ((u.deg_t & 1) && (v.deg_t & 1)) sign = -sign;
        DBiPoly r = dbi_prem(T, u, v);
        if (r.deg_t < 0) return dpp_zero(bL);
        DParamPoly denom = delta > 0 ? dpp_mul(T, g, dpp_pow(T, h, delta)) : g;
        DParamPoly new_g = v.c[v.deg_t];
        DParamPoly new_h;
        if (delta == 0) new_h = h;
        else if (delta == 1) new_h = new_g;
        else new_h = dpp_quo(T, dpp_pow(T, new_g, delta), dpp_pow(T, h, delta - 1));
        u = v;
        v = dbi_div_scalar(T, r, denom);
        g = new_g;
        h = new_h;
    }
    if (T->ar->aborted || v.deg_t < 0) return dpp_zero(bL);
    DParamPoly res = dpp_pow(T, v.c[0], u.deg_t);
    if (u.deg_t > 1) res = dpp_quo(T, res, dpp_pow(T, h, u.deg_t - 1));
    return sign < 0 ? dpp_neg(T, res) : res;
}

static DBiPoly build_linear_c_poly(const DFTower *T, DPoly A, DPoly C) {
    int bL = A.level - 1;
    int deg = A.deg > C.deg ? A.deg : C.deg;
    DBiPoly Q = {bL, deg, ra_alloc(T->ar, (size_t)(deg + 1) * sizeof(DParamPoly))};
    if (!Q.c) { Q.deg_t = -1; return Q; }
    for (int i = 0; i <= deg; i++) {
        DFElem ai = dp_coeff(T, A, i);
        DFElem ci = dp_coeff(T, C, i);
        if (df_is_zero(ai) && df_is_zero(ci)) {
            Q.c[i] = dpp_zero(bL);
        } else if (df_is_zero(ci)) {
            Q.c[i] = dpp_const(T, bL, ai);
        } else {
            DParamPoly p = {bL, 1, ra_alloc(T->ar, 2 * sizeof(DFElem))};
            if (!p.c) { Q.deg_t = -1; return Q; }
            p.c[0] = ai;
            p.c[1] = df_neg(T, ci);
            Q.c[i] = dpp_trim(p);
        }
    }
    return dbi_trim(Q);
}

static DBiPoly lift_dpoly_to_bi(const DFTower *T, DPoly B) {
    int bL = B.level - 1;
    if (B.deg < 0) { DBiPoly z = {bL, -1, NULL}; return z; }
    DBiPoly P = {bL, B.deg, ra_alloc(T->ar, (size_t)(B.deg + 1) * sizeof(DParamPoly))};
    if (!P.c) { P.deg_t = -1; return P; }
    for (int i = 0; i <= B.deg; i++) P.c[i] = dpp_const(T, bL, B.c[i]);
    return dbi_trim(P);
}

DParamPoly dp_rothstein_resultant(const DFTower *T, DPoly B, DPoly A, DPoly C) {
    DBiPoly P = lift_dpoly_to_bi(T, B);
    DBiPoly Q = build_linear_c_poly(T, A, C);
    return dbi_resultant(T, P, Q);
}

/* ==================== Dynamic-Splitting GCD in (K[c]/(Q(c)))[t] ==================== */

static DBiPoly dbi_mod_Q(const DFTower *T, DBiPoly P, DParamPoly Q) {
    if (P.deg_t < 0) return P;
    DBiPoly r = {P.base_level, P.deg_t, ra_alloc(T->ar, (size_t)(P.deg_t + 1) * sizeof(DParamPoly))};
    if (!r.c) { r.deg_t = -1; return r; }
    for (int i = 0; i <= P.deg_t; i++) {
        r.c[i] = P.c[i].deg >= 0 ? dpp_rem(T, P.c[i], Q) : dpp_zero(P.base_level);
    }
    return dbi_trim(r);
}

static DBiPoly dbi_scale_mod(const DFTower *T, DBiPoly P, DParamPoly s, DParamPoly Q) {
    if (P.deg_t < 0 || s.deg < 0) { DBiPoly z = {P.base_level, -1, NULL}; return z; }
    DBiPoly r = {P.base_level, P.deg_t, ra_alloc(T->ar, (size_t)(P.deg_t + 1) * sizeof(DParamPoly))};
    if (!r.c) { r.deg_t = -1; return r; }
    for (int i = 0; i <= P.deg_t; i++) {
        r.c[i] = P.c[i].deg >= 0 ? dpp_rem(T, dpp_mul(T, P.c[i], s), Q) : dpp_zero(P.base_level);
    }
    return dbi_trim(r);
}

static void split_gcd_rec(const DFTower *T, DBiPoly U, DBiPoly V, DParamPoly Q,
                          DSplitGCD **arr, int *count, int *cap) {
    if (T->ar->aborted || Q.deg <= 0) return;
    U = dbi_mod_Q(T, U, Q);
    V = dbi_mod_Q(T, V, Q);

    while (V.deg_t >= 0 && !T->ar->aborted) {
        DParamPoly lv = V.c[V.deg_t];
        DParamPoly inv_lv, dummy;
        DParamPoly g = dpp_xgcd(T, lv, Q, &inv_lv, &dummy);
        if (g.deg > 0 && g.deg < Q.deg) {
            /* Split Q = g * (Q/g) and recurse on both branches! */
            DParamPoly Q2 = dpp_quo(T, Q, g);
            split_gcd_rec(T, U, V, g, arr, count, cap);
            split_gcd_rec(T, U, V, Q2, arr, count, cap);
            return;
        }
        /* Now lv is invertible mod Q; normalize V to monic in t */
        V = dbi_scale_mod(T, V, inv_lv, Q);
        /* Compute U mod V in (K[c]/(Q))[t] */
        if (U.deg_t >= V.deg_t) {
            int m = U.deg_t, n = V.deg_t;
            DParamPoly *rc = ra_alloc(T->ar, (size_t)(m + 1) * sizeof(DParamPoly));
            if (!rc) return;
            for (int i = 0; i <= m; i++) rc[i] = U.c[i];
            for (int k = m - n; k >= 0 && !T->ar->aborted; k--) {
                DParamPoly c = rc[k + n];
                if (c.deg >= 0) {
                    rc[k + n] = dpp_zero(U.base_level);
                    for (int j = 0; j < n; j++) {
                        if (V.c[j].deg >= 0) {
                            DParamPoly prod = dpp_rem(T, dpp_mul(T, c, V.c[j]), Q);
                            rc[k + j] = dpp_rem(T, dpp_sub(T, rc[k + j], prod), Q);
                        }
                    }
                }
            }
            DBiPoly R = {U.base_level, n - 1, rc};
            U = V;
            V = dbi_trim(R);
        } else {
            DBiPoly tmp = U; U = V; V = tmp;
        }
    }
    if (T->ar->aborted || U.deg_t < 0) return;
    /* Make U monic in t (splitting if lc(U) shares a factor with Q) */
    DParamPoly lu = U.c[U.deg_t];
    DParamPoly inv_lu, dummy;
    DParamPoly g = dpp_xgcd(T, lu, Q, &inv_lu, &dummy);
    if (g.deg > 0 && g.deg < Q.deg) {
        DParamPoly Q2 = dpp_quo(T, Q, g);
        split_gcd_rec(T, U, V, g, arr, count, cap);
        split_gcd_rec(T, U, V, Q2, arr, count, cap);
        return;
    }
    U = dbi_scale_mod(T, U, inv_lu, Q);
    if (*count >= *cap) {
        int ncap = (*cap) ? (*cap) * 2 : 8;
        DSplitGCD *na = ra_alloc(T->ar, (size_t)ncap * sizeof(DSplitGCD));
        if (!na) return;
        if (*count) memcpy(na, *arr, (size_t)(*count) * sizeof(DSplitGCD));
        *arr = na;
        *cap = ncap;
    }
    (*arr)[*count].Q = dpp_monic(T, Q);
    (*arr)[*count].G = U;
    (*count)++;
}

int dp_modular_gcd_split(const DFTower *T, DPoly B, DPoly A, DPoly C, DParamPoly Q, DSplitGCD **out) {
    DBiPoly U = lift_dpoly_to_bi(T, B);
    DBiPoly V = build_linear_c_poly(T, A, C);
    DSplitGCD *arr = NULL;
    int count = 0, cap = 0;
    split_gcd_rec(T, U, V, dpp_monic(T, Q), &arr, &count, &cap);
    *out = arr;
    return T->ar->aborted ? -1 : count;
}

/* ==================== Exact Linear Algebra over Q and C ==================== */

/* Flatten a collection of DFElems at level L down to level target_L (either 0 for Q,
   or var_level-1 for C) by recursively clearing denominators and collecting monomial vectors. */

typedef struct {
    int exp[DF_MAX_LEVELS];
} MonoKey;

typedef struct {
    MonoKey key;
    DFElem *vals; /* length nvecs, living in target_L */
} FlatRow;

typedef struct {
    const DFTower *T;
    int target_L;
    int nvecs;
    FlatRow *rows;
    int nrows, cap;
} FlatTable;

static int monokey_cmp(const MonoKey *a, const MonoKey *b, int maxL) {
    for (int i = maxL; i >= 0; i--) {
        if (a->exp[i] != b->exp[i]) return a->exp[i] < b->exp[i] ? -1 : 1;
    }
    return 0;
}

static void flat_add_term(FlatTable *ft, int vec_idx, const MonoKey *key, DFElem coeff, int maxL) {
    if (df_is_zero(coeff) || ft->T->ar->aborted) return;
    /* Binary search */
    int lo = 0, hi = ft->nrows;
    while (lo < hi) {
        int mid = (lo + hi) / 2;
        int c = monokey_cmp(&ft->rows[mid].key, key, maxL);
        if (c < 0) lo = mid + 1;
        else if (c > 0) hi = mid;
        else {
            ft->rows[mid].vals[vec_idx] = df_add(ft->T, ft->rows[mid].vals[vec_idx], coeff);
            return;
        }
    }
    if (ft->nrows >= ft->cap) {
        int ncap = ft->cap ? ft->cap * 2 : 32;
        if (ncap > 8192) { ft->T->ar->aborted = 1; return; }
        FlatRow *nr = ra_alloc(ft->T->ar, (size_t)ncap * sizeof(FlatRow));
        if (!nr) return;
        if (ft->nrows) memcpy(nr, ft->rows, (size_t)ft->nrows * sizeof(FlatRow));
        ft->rows = nr;
        ft->cap = ncap;
    }
    if (lo < ft->nrows)
        memmove(ft->rows + lo + 1, ft->rows + lo, (size_t)(ft->nrows - lo) * sizeof(FlatRow));
    ft->rows[lo].key = *key;
    ft->rows[lo].vals = ra_alloc(ft->T->ar, (size_t)ft->nvecs * sizeof(DFElem));
    if (!ft->rows[lo].vals) return;
    for (int i = 0; i < ft->nvecs; i++) ft->rows[lo].vals[i] = df_zero(ft->T, ft->target_L);
    ft->rows[lo].vals[vec_idx] = coeff;
    ft->nrows++;
}

static void flatten_level(FlatTable *ft, int L, DFElem *elems, MonoKey *cur_key, int maxL) {
    const DFTower *T = ft->T;
    if (T->ar->aborted) return;
    if (L == ft->target_L) {
        for (int i = 0; i < ft->nvecs; i++) {
            if (!df_is_zero(elems[i])) flat_add_term(ft, i, cur_key, elems[i], maxL);
        }
        return;
    }
    /* Bring all elems at level L to a common denominator (if transcendental) */
    DPoly *nums = ra_alloc(T->ar, (size_t)ft->nvecs * sizeof(DPoly));
    if (!nums) return;
    int max_deg = -1;
    if (df_is_alg_level(T, L)) {
        for (int i = 0; i < ft->nvecs; i++) {
            nums[i] = elems[i].num;
            if (nums[i].deg > max_deg) max_deg = nums[i].deg;
        }
    } else {
        DPoly common = dp_one(T, L);
        for (int i = 0; i < ft->nvecs && !T->ar->aborted; i++) {
            if (!df_is_zero(elems[i]) && elems[i].den.deg > 0)
                common = dp_lcm(T, common, elems[i].den);
        }
        for (int i = 0; i < ft->nvecs && !T->ar->aborted; i++) {
            if (df_is_zero(elems[i])) {
                nums[i] = dp_zero(L);
            } else if (dp_eq(T, common, elems[i].den)) {
                nums[i] = elems[i].num;
            } else {
                DPoly mult = dp_quo(T, common, elems[i].den);
                nums[i] = dp_mul(T, elems[i].num, mult);
            }
            if (nums[i].deg > max_deg) max_deg = nums[i].deg;
        }
    }
    if (T->ar->aborted || max_deg < 0) return;

    DFElem *sub = ra_alloc(T->ar, (size_t)ft->nvecs * sizeof(DFElem));
    if (!sub) return;
    for (int d = 0; d <= max_deg && !T->ar->aborted; d++) {
        int any = 0;
        for (int i = 0; i < ft->nvecs; i++) {
            sub[i] = dp_coeff(T, nums[i], d);
            if (!df_is_zero(sub[i])) any = 1;
        }
        if (!any) continue;
        cur_key->exp[L] = d;
        flatten_level(ft, L - 1, sub, cur_key, maxL);
    }
    cur_key->exp[L] = 0;
}

int df_solve_q_linear(const DFTower *T, int L, DFElem target, const DFElem *basis, int m, BigQ *coeffs_out) {
    DFElem *all = ra_alloc(T->ar, (size_t)(m + 1) * sizeof(DFElem));
    if (!all) return -1;
    for (int i = 0; i < m; i++) all[i] = df_lift(T, basis[i], L);
    all[m] = df_lift(T, target, L);

    FlatTable ft;
    memset(&ft, 0, sizeof ft);
    ft.T = T;
    ft.target_L = 0;
    ft.nvecs = m + 1;
    MonoKey key;
    memset(&key, 0, sizeof key);
    flatten_level(&ft, L, all, &key, L);
    if (T->ar->aborted) return -1;
    if (ft.nrows == 0) {
        for (int i = 0; i < m; i++) coeffs_out[i] = bq_zero();
        return 1;
    }
    BigQ *A = ra_alloc(T->ar, (size_t)ft.nrows * (size_t)(m ? m : 1) * sizeof(BigQ));
    BigQ *b = ra_alloc(T->ar, (size_t)ft.nrows * sizeof(BigQ));
    if (!A || !b) return -1;
    for (int r = 0; r < ft.nrows; r++) {
        for (int c = 0; c < m; c++) A[r * m + c] = ft.rows[r].vals[c].q;
        b[r] = ft.rows[r].vals[m].q;
    }
    return bq_solve_linear(T->ar, A, b, ft.nrows, m, coeffs_out);
}

int df_c_rref(const DFTower *T, int const_L, DFElem *mat, int rows, int cols, int *piv_col) {
    int rank = 0;
    for (int col = 0; col < cols && rank < rows; col++) {
        if (T->ar->aborted) return -1;
        int piv = -1;
        for (int r = rank; r < rows; r++) {
            if (!df_is_zero(mat[r * cols + col])) { piv = r; break; }
        }
        if (piv < 0) continue;
        if (piv != rank) {
            for (int c = col; c < cols; c++) {
                DFElem tmp = mat[rank * cols + c];
                mat[rank * cols + c] = mat[piv * cols + c];
                mat[piv * cols + c] = tmp;
            }
        }
        DFElem inv = df_inv(T, mat[rank * cols + col]);
        mat[rank * cols + col] = df_one(T, const_L);
        for (int c = col + 1; c < cols; c++) {
            if (!df_is_zero(mat[rank * cols + c]))
                mat[rank * cols + c] = df_mul(T, mat[rank * cols + c], inv);
        }
        for (int r = 0; r < rows; r++) {
            if (r == rank) continue;
            DFElem f = mat[r * cols + col];
            if (df_is_zero(f)) continue;
            mat[r * cols + col] = df_zero(T, const_L);
            for (int c = col + 1; c < cols; c++) {
                DFElem p = mat[rank * cols + c];
                if (!df_is_zero(p))
                    mat[r * cols + c] = df_sub(T, mat[r * cols + c], df_mul(T, f, p));
            }
        }
        if (piv_col) piv_col[rank] = col;
        rank++;
    }
    return T->ar->aborted ? -1 : rank;
}

int df_c_solve_linear(const DFTower *T, int const_L, const DFElem *A, const DFElem *b, int rows, int ncols, DFElem *x) {
    if (ncols == 0) {
        for (int r = 0; r < rows; r++)
            if (!df_is_zero(b[r])) return 0;
        return 1;
    }
    int cols = ncols + 1;
    DFElem *aug = ra_alloc(T->ar, (size_t)rows * (size_t)cols * sizeof(DFElem));
    int *piv = ra_alloc(T->ar, (size_t)(rows + 1) * sizeof(int));
    if (!aug || !piv) return -1;
    for (int r = 0; r < rows; r++) {
        for (int c = 0; c < ncols; c++) aug[r * cols + c] = A[r * ncols + c];
        aug[r * cols + ncols] = b[r];
    }
    int rank = df_c_rref(T, const_L, aug, rows, cols, piv);
    if (rank < 0) return -1;
    for (int i = 0; i < rank; i++) if (piv[i] == ncols) return 0;
    for (int c = 0; c < ncols; c++) x[c] = df_zero(T, const_L);
    for (int i = 0; i < rank; i++) x[piv[i]] = aug[i * cols + ncols];
    return 1;
}

int df_solve_c_linear(const DFTower *T, int L, DFElem target, const DFElem *basis, int m, DFElem *coeffs_out) {
    int const_L = T->var_level > 0 ? T->var_level - 1 : 0;
    if (L < const_L) L = const_L;
    DFElem *all = ra_alloc(T->ar, (size_t)(m + 1) * sizeof(DFElem));
    if (!all) return -1;
    for (int i = 0; i < m; i++) all[i] = df_lift(T, basis[i], L);
    all[m] = df_lift(T, target, L);

    FlatTable ft;
    memset(&ft, 0, sizeof ft);
    ft.T = T;
    ft.target_L = const_L;
    ft.nvecs = m + 1;
    MonoKey key;
    memset(&key, 0, sizeof key);
    flatten_level(&ft, L, all, &key, L);
    if (T->ar->aborted) return -1;
    if (ft.nrows == 0) {
        for (int i = 0; i < m; i++) coeffs_out[i] = df_zero(T, const_L);
        return 1;
    }
    DFElem *A = ra_alloc(T->ar, (size_t)ft.nrows * (size_t)(m ? m : 1) * sizeof(DFElem));
    DFElem *b = ra_alloc(T->ar, (size_t)ft.nrows * sizeof(DFElem));
    if (!A || !b) return -1;
    for (int r = 0; r < ft.nrows; r++) {
        for (int c = 0; c < m; c++) A[r * m + c] = ft.rows[r].vals[c];
        b[r] = ft.rows[r].vals[m];
    }
    return df_c_solve_linear(T, const_L, A, b, ft.nrows, m, coeffs_out);
}

int df_c_nullspace(const DFTower *T, int L, const DFElem *vecs, int m, DFElem **basis_out) {
    int const_L = T->var_level > 0 ? T->var_level - 1 : 0;
    if (L < const_L) L = const_L;
    if (m <= 0) { *basis_out = NULL; return 0; }
    DFElem *all = ra_alloc(T->ar, (size_t)m * sizeof(DFElem));
    if (!all) return -1;
    for (int i = 0; i < m; i++) all[i] = df_lift(T, vecs[i], L);

    FlatTable ft;
    memset(&ft, 0, sizeof ft);
    ft.T = T;
    ft.target_L = const_L;
    ft.nvecs = m;
    MonoKey key;
    memset(&key, 0, sizeof key);
    flatten_level(&ft, L, all, &key, L);
    if (T->ar->aborted) return -1;

    DFElem *basis = ra_alloc(T->ar, (size_t)m * (size_t)m * sizeof(DFElem));
    if (!basis) return -1;
    if (ft.nrows == 0) {
        for (int i = 0; i < m; i++) {
            for (int j = 0; j < m; j++)
                basis[i * m + j] = (i == j) ? df_one(T, const_L) : df_zero(T, const_L);
        }
        *basis_out = basis;
        return m;
    }
    DFElem *mat = ra_alloc(T->ar, (size_t)ft.nrows * (size_t)m * sizeof(DFElem));
    int *piv = ra_alloc(T->ar, (size_t)(ft.nrows + 1) * sizeof(int));
    int *is_piv = ra_calloc(T->ar, (size_t)m, sizeof(int));
    if (!mat || !piv || !is_piv) return -1;
    for (int r = 0; r < ft.nrows; r++)
        for (int c = 0; c < m; c++) mat[r * m + c] = ft.rows[r].vals[c];
    int rank = df_c_rref(T, const_L, mat, ft.nrows, m, piv);
    if (rank < 0) return -1;
    for (int i = 0; i < rank; i++) is_piv[piv[i]] = 1;
    int nullity = 0;
    for (int c = 0; c < m; c++) {
        if (is_piv[c]) continue;
        DFElem *v = basis + (size_t)nullity * (size_t)m;
        for (int j = 0; j < m; j++) v[j] = df_zero(T, const_L);
        v[c] = df_one(T, const_L);
        for (int i = 0; i < rank; i++) v[piv[i]] = df_neg(T, mat[i * m + c]);
        nullity++;
    }
    *basis_out = basis;
    return nullity;
}

/* ==================== Q[x] Polynomials & Exact Factorization ==================== */

BQPoly bqp_zero(void) { BQPoly p = {-1, NULL}; return p; }

BQPoly bqp_trim(BQPoly p) {
    while (p.deg >= 0 && bq_is_zero(p.c[p.deg])) p.deg--;
    if (p.deg < 0) p.c = NULL;
    return p;
}

BQPoly bqp_monic(RischArena *ar, BQPoly a) {
    a = bqp_trim(a);
    if (a.deg < 0 || bq_is_one(a.c[a.deg])) return a;
    BigQ inv = bq_inv(ar, a.c[a.deg]);
    BQPoly r = {a.deg, ra_alloc(ar, (size_t)(a.deg + 1) * sizeof(BigQ))};
    if (!r.c) return bqp_zero();
    for (int i = 0; i <= a.deg; i++) r.c[i] = bq_mul(ar, a.c[i], inv);
    return bqp_trim(r);
}

BQPoly bqp_add(RischArena *ar, BQPoly a, BQPoly b) {
    if (a.deg < 0) return b;
    if (b.deg < 0) return a;
    int deg = a.deg > b.deg ? a.deg : b.deg;
    BQPoly r = {deg, ra_alloc(ar, (size_t)(deg + 1) * sizeof(BigQ))};
    if (!r.c) return bqp_zero();
    for (int i = 0; i <= deg; i++) {
        if (i <= a.deg && i <= b.deg) r.c[i] = bq_add(ar, a.c[i], b.c[i]);
        else if (i <= a.deg) r.c[i] = a.c[i];
        else r.c[i] = b.c[i];
    }
    return bqp_trim(r);
}

BQPoly bqp_sub(RischArena *ar, BQPoly a, BQPoly b) {
    if (b.deg < 0) return a;
    int deg = a.deg > b.deg ? a.deg : b.deg;
    BQPoly r = {deg, ra_alloc(ar, (size_t)(deg + 1) * sizeof(BigQ))};
    if (!r.c) return bqp_zero();
    for (int i = 0; i <= deg; i++) {
        if (i <= a.deg && i <= b.deg) r.c[i] = bq_sub(ar, a.c[i], b.c[i]);
        else if (i <= a.deg) r.c[i] = a.c[i];
        else r.c[i] = bq_neg(b.c[i]);
    }
    return bqp_trim(r);
}

BQPoly bqp_mul(RischArena *ar, BQPoly a, BQPoly b) {
    if (a.deg < 0 || b.deg < 0) return bqp_zero();
    int deg = a.deg + b.deg;
    BQPoly r = {deg, ra_alloc(ar, (size_t)(deg + 1) * sizeof(BigQ))};
    if (!r.c) return bqp_zero();
    for (int i = 0; i <= deg; i++) r.c[i] = bq_zero();
    for (int i = 0; i <= a.deg; i++) if (!bq_is_zero(a.c[i]))
        for (int j = 0; j <= b.deg; j++) if (!bq_is_zero(b.c[j]))
            r.c[i + j] = bq_add(ar, r.c[i + j], bq_mul(ar, a.c[i], b.c[j]));
    return bqp_trim(r);
}

void bqp_divrem(RischArena *ar, BQPoly a, BQPoly b, BQPoly *q_out, BQPoly *r_out) {
    a = bqp_trim(a); b = bqp_trim(b);
    if (b.deg < 0) { ar->aborted = 1; return; }
    if (a.deg < b.deg) {
        if (q_out) *q_out = bqp_zero();
        if (r_out) *r_out = a;
        return;
    }
    int qdeg = a.deg - b.deg;
    BigQ *rc = ra_alloc(ar, (size_t)(a.deg + 1) * sizeof(BigQ));
    BigQ *qc = ra_alloc(ar, (size_t)(qdeg + 1) * sizeof(BigQ));
    if (!rc || !qc) return;
    memcpy(rc, a.c, (size_t)(a.deg + 1) * sizeof(BigQ));
    BigQ inv_lc = bq_inv(ar, b.c[b.deg]);
    for (int i = qdeg; i >= 0 && !ar->aborted; i--) {
        BigQ c = bq_mul(ar, rc[i + b.deg], inv_lc);
        qc[i] = c;
        if (!bq_is_zero(c)) {
            rc[i + b.deg] = bq_zero();
            for (int j = 0; j < b.deg; j++)
                if (!bq_is_zero(b.c[j])) rc[i + j] = bq_sub(ar, rc[i + j], bq_mul(ar, c, b.c[j]));
        }
    }
    BQPoly q = {qdeg, qc}, r = {b.deg - 1, rc};
    if (q_out) *q_out = bqp_trim(q);
    if (r_out) *r_out = bqp_trim(r);
}

BQPoly bqp_gcd(RischArena *ar, BQPoly a, BQPoly b) {
    a = bqp_trim(a); b = bqp_trim(b);
    if (a.deg < 0) return bqp_monic(ar, b);
    if (b.deg < 0) return bqp_monic(ar, a);
    while (b.deg >= 0 && !ar->aborted) {
        BQPoly r;
        bqp_divrem(ar, a, b, NULL, &r);
        if (r.deg >= 0) r = bqp_monic(ar, r);
        a = b; b = r;
    }
    return bqp_monic(ar, a);
}

BQPoly bqp_deriv(RischArena *ar, BQPoly a) {
    if (a.deg <= 0) return bqp_zero();
    BQPoly r = {a.deg - 1, ra_alloc(ar, (size_t)a.deg * sizeof(BigQ))};
    if (!r.c) return bqp_zero();
    for (int i = 1; i <= a.deg; i++) r.c[i - 1] = bq_mul(ar, a.c[i], bq_from_i64(i));
    return bqp_trim(r);
}

/* Primitive integer polynomial Z[x] helpers for factoring */
typedef struct { int deg; BigInt *c; } ZPoly;

static ZPoly bqp_to_primitive_z(RischArena *ar, BQPoly p) {
    p = bqp_trim(p);
    ZPoly z = {p.deg, NULL};
    if (p.deg < 0) return z;
    BigInt lcm = bi_one();
    for (int i = 0; i <= p.deg; i++) {
        if (!bq_is_zero(p.c[i])) lcm = bi_lcm(ar, lcm, p.c[i].den);
    }
    z.c = ra_alloc(ar, (size_t)(p.deg + 1) * sizeof(BigInt));
    if (!z.c) { z.deg = -1; return z; }
    BigInt g = bi_zero();
    for (int i = 0; i <= p.deg; i++) {
        if (bq_is_zero(p.c[i])) z.c[i] = bi_zero();
        else {
            z.c[i] = bi_mul(ar, p.c[i].num, bi_div(ar, lcm, p.c[i].den));
            g = bi_gcd(ar, g, z.c[i]);
        }
    }
    if (z.c[z.deg].sign < 0) g = bi_neg(g);
    if (!bi_is_one(g) && !bi_is_zero(g)) {
        for (int i = 0; i <= z.deg; i++) z.c[i] = bi_div(ar, z.c[i], g);
    }
    return z;
}

static BQPoly zpoly_to_bqp_monic(RischArena *ar, ZPoly z) {
    if (z.deg < 0) return bqp_zero();
    BQPoly p = {z.deg, ra_alloc(ar, (size_t)(z.deg + 1) * sizeof(BigQ))};
    if (!p.c) return bqp_zero();
    for (int i = 0; i <= z.deg; i++) p.c[i] = bq_make(ar, z.c[i], z.c[z.deg]);
    return bqp_trim(p);
}

/* F_p[x] polynomial arithmetic for Cantor-Zassenhaus (p < 2^15) */
typedef struct { int deg; uint32_t *c; } FpPoly;

static uint32_t fp_inv(uint32_t a, uint32_t p) {
    uint64_t r = 1, b = a % p;
    for (uint32_t e = p - 2; e; e >>= 1) {
        if (e & 1) r = (r * b) % p;
        b = (b * b) % p;
    }
    return (uint32_t)r;
}

static FpPoly fp_trim(FpPoly a) {
    while (a.deg >= 0 && a.c[a.deg] == 0) a.deg--;
    if (a.deg < 0) a.c = NULL;
    return a;
}

static FpPoly fp_monic(RischArena *ar, FpPoly a, uint32_t p) {
    a = fp_trim(a);
    if (a.deg < 0 || a.c[a.deg] == 1) return a;
    uint32_t inv = fp_inv(a.c[a.deg], p);
    FpPoly r = {a.deg, ra_alloc(ar, (size_t)(a.deg + 1) * sizeof(uint32_t))};
    if (!r.c) { r.deg = -1; return r; }
    for (int i = 0; i <= a.deg; i++) r.c[i] = (uint32_t)(((uint64_t)a.c[i] * inv) % p);
    return fp_trim(r);
}

static FpPoly fp_mul(RischArena *ar, FpPoly a, FpPoly b, uint32_t p) {
    if (a.deg < 0 || b.deg < 0) { FpPoly z = {-1, NULL}; return z; }
    int deg = a.deg + b.deg;
    FpPoly r = {deg, ra_calloc(ar, (size_t)(deg + 1), sizeof(uint32_t))};
    if (!r.c) { r.deg = -1; return r; }
    for (int i = 0; i <= a.deg; i++) if (a.c[i])
        for (int j = 0; j <= b.deg; j++) if (b.c[j])
            r.c[i + j] = (uint32_t)(((uint64_t)r.c[i + j] + (uint64_t)a.c[i] * b.c[j]) % p);
    return fp_trim(r);
}

static void fp_divrem(RischArena *ar, FpPoly a, FpPoly b, uint32_t p, FpPoly *q_out, FpPoly *r_out) {
    a = fp_trim(a); b = fp_trim(b);
    if (a.deg < b.deg) {
        if (q_out) { q_out->deg = -1; q_out->c = NULL; }
        if (r_out) *r_out = a;
        return;
    }
    int qdeg = a.deg - b.deg;
    uint32_t *rc = ra_alloc(ar, (size_t)(a.deg + 1) * sizeof(uint32_t));
    uint32_t *qc = ra_alloc(ar, (size_t)(qdeg + 1) * sizeof(uint32_t));
    if (!rc || !qc) return;
    memcpy(rc, a.c, (size_t)(a.deg + 1) * sizeof(uint32_t));
    uint32_t inv = fp_inv(b.c[b.deg], p);
    for (int i = qdeg; i >= 0; i--) {
        uint32_t c = (uint32_t)(((uint64_t)rc[i + b.deg] * inv) % p);
        qc[i] = c;
        if (c) {
            rc[i + b.deg] = 0;
            for (int j = 0; j < b.deg; j++) {
                uint64_t sub = ((uint64_t)c * b.c[j]) % p;
                rc[i + j] = (uint32_t)((rc[i + j] + p - sub) % p);
            }
        }
    }
    FpPoly q = {qdeg, qc}, r = {b.deg - 1, rc};
    if (q_out) *q_out = fp_trim(q);
    if (r_out) *r_out = fp_trim(r);
}

static FpPoly fp_rem(RischArena *ar, FpPoly a, FpPoly b, uint32_t p) {
    FpPoly r; fp_divrem(ar, a, b, p, NULL, &r); return r;
}

static FpPoly fp_gcd(RischArena *ar, FpPoly a, FpPoly b, uint32_t p) {
    a = fp_trim(a); b = fp_trim(b);
    while (b.deg >= 0) {
        FpPoly r = fp_rem(ar, a, b, p);
        a = b; b = r;
    }
    return fp_monic(ar, a, p);
}

static FpPoly fp_sub(RischArena *ar, FpPoly a, FpPoly b, uint32_t p) {
    int deg = a.deg > b.deg ? a.deg : b.deg;
    if (deg < 0) { FpPoly z = {-1, NULL}; return z; }
    FpPoly r = {deg, ra_alloc(ar, (size_t)(deg + 1) * sizeof(uint32_t))};
    if (!r.c) { r.deg = -1; return r; }
    for (int i = 0; i <= deg; i++) {
        uint32_t av = i <= a.deg ? a.c[i] : 0;
        uint32_t bv = i <= b.deg ? b.c[i] : 0;
        r.c[i] = (av + p - bv) % p;
    }
    return fp_trim(r);
}

static FpPoly fp_powmod_u64(RischArena *ar, FpPoly base, uint64_t exp, FpPoly mod, uint32_t p) {
    FpPoly res = {0, ra_alloc(ar, sizeof(uint32_t))};
    if (!res.c) { res.deg = -1; return res; }
    res.c[0] = 1;
    base = fp_rem(ar, base, mod, p);
    while (exp > 0) {
        if (exp & 1) res = fp_rem(ar, fp_mul(ar, res, base, p), mod, p);
        exp >>= 1;
        if (exp) base = fp_rem(ar, fp_mul(ar, base, base, p), mod, p);
    }
    return res;
}

static FpPoly fp_powmod_bi(RischArena *ar, FpPoly base, BigInt exp, FpPoly mod, uint32_t p) {
    FpPoly res = {0, ra_alloc(ar, sizeof(uint32_t))};
    if (!res.c) { res.deg = -1; return res; }
    res.c[0] = 1;
    base = fp_rem(ar, base, mod, p);
    int bits = bi_bitlen(exp);
    const uint32_t *el = bi_limbs(&exp);
    for (int b = bits - 1; b >= 0 && !ar->aborted; b--) {
        res = fp_rem(ar, fp_mul(ar, res, res, p), mod, p);
        if ((el[b / 32] >> (b % 32)) & 1u) {
            res = fp_rem(ar, fp_mul(ar, res, base, p), mod, p);
        }
    }
    return res;
}

/* Cantor-Zassenhaus: factor square-free monic f in F_p[x] into irreducible monic factors */
static int fp_factor_sqfree(RischArena *ar, FpPoly f, uint32_t p, FpPoly *out, int max_out) {
    int count = 0;
    FpPoly xpoly = {1, ra_calloc(ar, 2, sizeof(uint32_t))};
    if (!xpoly.c) return -1;
    xpoly.c[1] = 1;
    FpPoly one = {0, ra_alloc(ar, sizeof(uint32_t))};
    if (!one.c) return -1;
    one.c[0] = 1;

    FpPoly h = xpoly;
    FpPoly rem = f;
    uint32_t rng = 0x12345679u;

    for (int d = 1; rem.deg >= 2 * d && !ar->aborted; d++) {
        h = fp_powmod_u64(ar, h, p, rem, p);
        FpPoly g = fp_gcd(ar, fp_sub(ar, h, xpoly, p), rem, p);
        if (g.deg > 0) {
            FpPoly q;
            fp_divrem(ar, rem, g, p, &q, NULL);
            rem = q;
            h = fp_rem(ar, h, rem, p);

            /* EDF on g (product of irreducibles of degree d) */
            FpPoly stack[64];
            int sp = 0;
            stack[sp++] = g;
            BigInt exp_bi = bi_div(ar, bi_sub(ar, bi_pow(ar, bi_from_u64(p), d), bi_one()), bi_from_u64(2));
            while (sp > 0 && !ar->aborted) {
                FpPoly cur = stack[--sp];
                if (cur.deg == d) {
                    if (count < max_out) out[count++] = fp_monic(ar, cur, p);
                    continue;
                }
                int split = 0;
                for (int tries = 0; tries < 64 && !split && !ar->aborted; tries++) {
                    FpPoly a = {cur.deg - 1, ra_alloc(ar, (size_t)cur.deg * sizeof(uint32_t))};
                    if (!a.c) return -1;
                    for (int i = 0; i < cur.deg; i++) {
                        rng = rng * 1664525u + 1013904223u;
                        a.c[i] = (rng >> 8) % p;
                    }
                    a = fp_trim(a);
                    if (a.deg <= 0) continue;
                    FpPoly g1 = fp_gcd(ar, a, cur, p);
                    if (g1.deg > 0 && g1.deg < cur.deg) {
                        FpPoly g2; fp_divrem(ar, cur, g1, p, &g2, NULL);
                        if (sp + 2 <= 64) { stack[sp++] = g1; stack[sp++] = g2; }
                        split = 1;
                        break;
                    }
                    FpPoly pw = fp_powmod_bi(ar, a, exp_bi, cur, p);
                    g1 = fp_gcd(ar, fp_sub(ar, pw, one, p), cur, p);
                    if (g1.deg > 0 && g1.deg < cur.deg) {
                        FpPoly g2; fp_divrem(ar, cur, g1, p, &g2, NULL);
                        if (sp + 2 <= 64) { stack[sp++] = g1; stack[sp++] = g2; }
                        split = 1;
                    }
                }
                if (!split) { ar->aborted = 1; return -1; }
            }
        }
    }
    if (rem.deg > 0 && count < max_out) out[count++] = fp_monic(ar, rem, p);
    return count;
}

/* BigInt-mod-M polynomial arithmetic for quadratic Hensel lifting */
static BigInt bi_mod_pos(RischArena *ar, BigInt x, BigInt M) {
    BigInt r = bi_mod(ar, x, M);
    if (r.sign < 0) r = bi_add(ar, r, M);
    return r;
}

static BigInt bi_mod_sym(RischArena *ar, BigInt x, BigInt M) {
    BigInt r = bi_mod_pos(ar, x, M);
    BigInt doubled = bi_add(ar, r, r);
    if (bi_cmp(doubled, M) > 0) r = bi_sub(ar, r, M);
    return r;
}

static ZPoly zp_trim(ZPoly p) {
    while (p.deg >= 0 && bi_is_zero(p.c[p.deg])) p.deg--;
    if (p.deg < 0) p.c = NULL;
    return p;
}

static ZPoly zp_mod(RischArena *ar, ZPoly a, BigInt M) {
    if (a.deg < 0) return a;
    ZPoly r = {a.deg, ra_alloc(ar, (size_t)(a.deg + 1) * sizeof(BigInt))};
    if (!r.c) { r.deg = -1; return r; }
    for (int i = 0; i <= a.deg; i++) r.c[i] = bi_mod_pos(ar, a.c[i], M);
    return zp_trim(r);
}

static ZPoly zp_add_mod(RischArena *ar, ZPoly a, ZPoly b, BigInt M) {
    int deg = a.deg > b.deg ? a.deg : b.deg;
    if (deg < 0) { ZPoly z = {-1, NULL}; return z; }
    ZPoly r = {deg, ra_alloc(ar, (size_t)(deg + 1) * sizeof(BigInt))};
    if (!r.c) { r.deg = -1; return r; }
    for (int i = 0; i <= deg; i++) {
        BigInt s = bi_add(ar, i <= a.deg ? a.c[i] : bi_zero(), i <= b.deg ? b.c[i] : bi_zero());
        r.c[i] = bi_mod_pos(ar, s, M);
    }
    return zp_trim(r);
}

static ZPoly zp_sub_mod(RischArena *ar, ZPoly a, ZPoly b, BigInt M) {
    int deg = a.deg > b.deg ? a.deg : b.deg;
    if (deg < 0) { ZPoly z = {-1, NULL}; return z; }
    ZPoly r = {deg, ra_alloc(ar, (size_t)(deg + 1) * sizeof(BigInt))};
    if (!r.c) { r.deg = -1; return r; }
    for (int i = 0; i <= deg; i++) {
        BigInt s = bi_sub(ar, i <= a.deg ? a.c[i] : bi_zero(), i <= b.deg ? b.c[i] : bi_zero());
        r.c[i] = bi_mod_pos(ar, s, M);
    }
    return zp_trim(r);
}

static ZPoly zp_mul_mod(RischArena *ar, ZPoly a, ZPoly b, BigInt M) {
    if (a.deg < 0 || b.deg < 0) { ZPoly z = {-1, NULL}; return z; }
    int deg = a.deg + b.deg;
    ZPoly r = {deg, ra_alloc(ar, (size_t)(deg + 1) * sizeof(BigInt))};
    if (!r.c) { r.deg = -1; return r; }
    for (int i = 0; i <= deg; i++) r.c[i] = bi_zero();
    for (int i = 0; i <= a.deg; i++) if (!bi_is_zero(a.c[i]))
        for (int j = 0; j <= b.deg; j++) if (!bi_is_zero(b.c[j]))
            r.c[i + j] = bi_mod_pos(ar, bi_add(ar, r.c[i + j], bi_mul(ar, a.c[i], b.c[j])), M);
    return zp_trim(r);
}

/* Exact division in (Z/M Z)[x] when divisor b is MONIC */
static void zp_divrem_monic_mod(RischArena *ar, ZPoly a, ZPoly b, BigInt M, ZPoly *q_out, ZPoly *r_out) {
    a = zp_mod(ar, a, M);
    if (a.deg < b.deg) {
        if (q_out) { q_out->deg = -1; q_out->c = NULL; }
        if (r_out) *r_out = a;
        return;
    }
    int qdeg = a.deg - b.deg;
    BigInt *rc = ra_alloc(ar, (size_t)(a.deg + 1) * sizeof(BigInt));
    BigInt *qc = ra_alloc(ar, (size_t)(qdeg + 1) * sizeof(BigInt));
    if (!rc || !qc) return;
    memcpy(rc, a.c, (size_t)(a.deg + 1) * sizeof(BigInt));
    for (int i = qdeg; i >= 0; i--) {
        BigInt c = rc[i + b.deg];
        qc[i] = c;
        if (!bi_is_zero(c)) {
            rc[i + b.deg] = bi_zero();
            for (int j = 0; j < b.deg; j++)
                if (!bi_is_zero(b.c[j]))
                    rc[i + j] = bi_mod_pos(ar, bi_sub(ar, rc[i + j], bi_mul(ar, c, b.c[j])), M);
        }
    }
    ZPoly q = {qdeg, qc}, r = {b.deg - 1, rc};
    if (q_out) *q_out = zp_trim(q);
    if (r_out) *r_out = zp_trim(r);
}

static FpPoly fp_xgcd(RischArena *ar, FpPoly a, FpPoly b, uint32_t p, FpPoly *u_out, FpPoly *v_out) {
    FpPoly r0 = fp_trim(a), r1 = fp_trim(b);
    FpPoly u0 = {0, ra_alloc(ar, sizeof(uint32_t))}, u1 = {-1, NULL};
    FpPoly v0 = {-1, NULL}, v1 = {0, ra_alloc(ar, sizeof(uint32_t))};
    if (!u0.c || !v1.c) return u1;
    u0.c[0] = 1; v1.c[0] = 1;
    while (r1.deg >= 0) {
        FpPoly q, r2;
        fp_divrem(ar, r0, r1, p, &q, &r2);
        FpPoly u2 = fp_sub(ar, u0, fp_mul(ar, q, u1, p), p);
        FpPoly v2 = fp_sub(ar, v0, fp_mul(ar, q, v1, p), p);
        r0 = r1; r1 = r2; u0 = u1; u1 = u2; v0 = v1; v1 = v2;
    }
    if (r0.deg >= 0 && r0.c[r0.deg] != 1) {
        uint32_t inv = fp_inv(r0.c[r0.deg], p);
        FpPoly sc = {0, ra_alloc(ar, sizeof(uint32_t))};
        if (sc.c) {
            sc.c[0] = inv;
            r0 = fp_mul(ar, r0, sc, p);
            u0 = fp_mul(ar, u0, sc, p);
            v0 = fp_mul(ar, v0, sc, p);
        }
    }
    if (u_out) *u_out = u0;
    if (v_out) *v_out = v0;
    return r0;
}

static ZPoly fp_to_zp(RischArena *ar, FpPoly a) {
    if (a.deg < 0) { ZPoly z = {-1, NULL}; return z; }
    ZPoly r = {a.deg, ra_alloc(ar, (size_t)(a.deg + 1) * sizeof(BigInt))};
    if (!r.c) { r.deg = -1; return r; }
    for (int i = 0; i <= a.deg; i++) r.c[i] = bi_from_u64(a.c[i]);
    return zp_trim(r);
}

/* Quadratic Hensel lift: given monic f_monic == g*h (mod p), s*g + t*h == 1 (mod p),
   lift g, h (keeping them monic) to mod M = p^(2^k) >= target. */
static void hensel_lift_pair(RischArena *ar, ZPoly f_monic, FpPoly gp, FpPoly hp, uint32_t p,
                             BigInt target, ZPoly *g_out, ZPoly *h_out) {
    FpPoly sp = {-1, NULL}, tp = {-1, NULL};
    fp_xgcd(ar, gp, hp, p, &sp, &tp);
    ZPoly g = fp_to_zp(ar, gp), h = fp_to_zp(ar, hp);
    ZPoly s = fp_to_zp(ar, sp), t = fp_to_zp(ar, tp);
    BigInt M = bi_from_u64(p);
    while (bi_cmp(M, target) < 0 && !ar->aborted) {
        BigInt M2 = bi_mul(ar, M, M);
        /* Step 1: lift g, h: e = f - g*h mod M^2 */
        ZPoly e = zp_sub_mod(ar, zp_mod(ar, f_monic, M2), zp_mul_mod(ar, g, h, M2), M2);
        ZPoly q, r;
        zp_divrem_monic_mod(ar, zp_mul_mod(ar, s, e, M2), h, M2, &q, &r);
        ZPoly dg = zp_add_mod(ar, zp_mul_mod(ar, t, e, M2), zp_mul_mod(ar, q, g, M2), M2);
        g = zp_add_mod(ar, g, dg, M2);
        h = zp_add_mod(ar, h, r, M2);
        /* Step 2: lift Bezout s, t: b = s*g + t*h - 1 mod M^2 */
        ZPoly one = {0, ra_alloc(ar, sizeof(BigInt))};
        if (!one.c) return;
        one.c[0] = bi_one();
        ZPoly b = zp_sub_mod(ar, zp_add_mod(ar, zp_mul_mod(ar, s, g, M2), zp_mul_mod(ar, t, h, M2), M2), one, M2);
        ZPoly q2, r2;
        zp_divrem_monic_mod(ar, zp_mul_mod(ar, s, b, M2), h, M2, &q2, &r2);
        s = zp_sub_mod(ar, s, r2, M2);
        t = zp_sub_mod(ar, t, zp_add_mod(ar, zp_mul_mod(ar, t, b, M2), zp_mul_mod(ar, q2, g, M2), M2), M2);
        M = M2;
    }
    *g_out = g;
    *h_out = h;
}

static BigInt bi_mod_inv(RischArena *ar, BigInt a, BigInt M) {
    /* Extended Euclidean mod M */
    BigInt r0 = M, r1 = bi_mod_pos(ar, a, M);
    BigInt t0 = bi_zero(), t1 = bi_one();
    while (!bi_is_zero(r1) && !ar->aborted) {
        BigInt q, r2;
        bi_divmod(ar, r0, r1, &q, &r2);
        BigInt t2 = bi_sub(ar, t0, bi_mul(ar, q, t1));
        r0 = r1; r1 = r2; t0 = t1; t1 = t2;
    }
    return bi_mod_pos(ar, t0, M);
}

/* Exact divisibility in Z[x]: returns 1 if d | f in Z[x], setting q_out = f/d */
static int zp_divides_exact(RischArena *ar, ZPoly f, ZPoly d, ZPoly *q_out) {
    if (d.deg < 0 || f.deg < d.deg) return 0;
    int qdeg = f.deg - d.deg;
    BigInt *rc = ra_alloc(ar, (size_t)(f.deg + 1) * sizeof(BigInt));
    BigInt *qc = ra_alloc(ar, (size_t)(qdeg + 1) * sizeof(BigInt));
    if (!rc || !qc) return 0;
    memcpy(rc, f.c, (size_t)(f.deg + 1) * sizeof(BigInt));
    BigInt ld = d.c[d.deg];
    for (int i = qdeg; i >= 0; i--) {
        BigInt q, rem;
        bi_divmod(ar, rc[i + d.deg], ld, &q, &rem);
        if (!bi_is_zero(rem)) return 0;
        qc[i] = q;
        if (!bi_is_zero(q)) {
            rc[i + d.deg] = bi_zero();
            for (int j = 0; j < d.deg; j++)
                rc[i + j] = bi_sub(ar, rc[i + j], bi_mul(ar, q, d.c[j]));
        }
    }
    for (int i = 0; i < d.deg; i++) if (!bi_is_zero(rc[i])) return 0;
    if (q_out) { q_out->deg = qdeg; q_out->c = qc; *q_out = zp_trim(*q_out); }
    return 1;
}

/* Factor primitive square-free ZPoly f of deg >= 1 into irreducible monic BQPolys */
static int zpoly_factor_sqfree_irred(RischArena *ar, ZPoly f, BQPoly *out, int max_out) {
    if (f.deg <= 0) return 0;
    if (f.deg == 1) {
        if (max_out > 0) out[0] = zpoly_to_bqp_monic(ar, f);
        return 1;
    }
    /* Factor out x if constant term is 0 */
    int nout = 0;
    if (bi_is_zero(f.c[0])) {
        BQPoly xp = {1, ra_alloc(ar, 2 * sizeof(BigQ))};
        if (!xp.c) return -1;
        xp.c[0] = bq_zero(); xp.c[1] = bq_one();
        if (nout < max_out) out[nout++] = xp;
        ZPoly nf = {f.deg - 1, f.c + 1};
        f = nf;
        if (f.deg == 1) {
            if (nout < max_out) out[nout++] = zpoly_to_bqp_monic(ar, f);
            return nout;
        }
    }

    /* Choose a good odd prime p where p does not divide lc(f) and f mod p is square-free */
    static const uint32_t primes[] = {
        5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
        101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191
    };
    uint32_t chosen_p = 0;
    FpPoly fp_facs[64];
    int nfacs = 0;

    for (size_t pi = 0; pi < sizeof(primes) / sizeof(primes[0]); pi++) {
        uint32_t p = primes[pi];
        if (bi_mod_u32(f.c[f.deg], p) == 0) continue;
        FpPoly fp = {f.deg, ra_alloc(ar, (size_t)(f.deg + 1) * sizeof(uint32_t))};
        if (!fp.c) return -1;
        for (int i = 0; i <= f.deg; i++) fp.c[i] = bi_mod_u32(f.c[i], p);
        fp = fp_monic(ar, fp, p);
        FpPoly dfp = {fp.deg - 1, ra_alloc(ar, (size_t)fp.deg * sizeof(uint32_t))};
        if (!dfp.c) return -1;
        for (int i = 1; i <= fp.deg; i++) dfp.c[i - 1] = (uint32_t)(((uint64_t)fp.c[i] * (uint32_t)i) % p);
        dfp = fp_trim(dfp);
        if (fp_gcd(ar, fp, dfp, p).deg != 0) continue;
        chosen_p = p;
        nfacs = fp_factor_sqfree(ar, fp, p, fp_facs, 64);
        if (nfacs <= 0) return -1;
        break;
    }
    if (!chosen_p) {
        if (nout < max_out) out[nout++] = zpoly_to_bqp_monic(ar, f);
        return nout;
    }
    if (nfacs == 1) {
        /* Certified irreducible over Q! */
        if (nout < max_out) out[nout++] = zpoly_to_bqp_monic(ar, f);
        return nout;
    }

    /* Compute Landau-Mignotte bound: 2 * lc(f) * 2^deg * ||f||_inf * (deg + 1) */
    BigInt maxc = bi_zero();
    for (int i = 0; i <= f.deg; i++) {
        BigInt ac = bi_abs(f.c[i]);
        if (bi_cmp(ac, maxc) > 0) maxc = ac;
    }
    BigInt bound = bi_mul(ar, bi_mul(ar, bi_from_u64(2), bi_abs(f.c[f.deg])),
                          bi_mul(ar, bi_pow(ar, bi_from_u64(2), f.deg),
                                 bi_mul(ar, maxc, bi_from_u64((uint64_t)(f.deg + 1)))));
    BigInt M = bi_from_u64(chosen_p);
    while (bi_cmp(M, bound) <= 0 && !ar->aborted) M = bi_mul(ar, M, M);

    /* Make f monic mod M: f_monic = lc(f)^(-1) * f mod M */
    BigInt inv_lc = bi_mod_inv(ar, f.c[f.deg], M);
    ZPoly f_monic = {f.deg, ra_alloc(ar, (size_t)(f.deg + 1) * sizeof(BigInt))};
    if (!f_monic.c) return -1;
    for (int i = 0; i <= f.deg; i++) f_monic.c[i] = bi_mod_pos(ar, bi_mul(ar, f.c[i], inv_lc), M);
    f_monic = zp_trim(f_monic);

    /* Multi-factor Hensel lift by binary splitting */
    ZPoly lifted[64];
    ZPoly cur_f = f_monic;
    for (int i = 0; i < nfacs - 1 && !ar->aborted; i++) {
        FpPoly rest = {0, ra_alloc(ar, sizeof(uint32_t))};
        if (!rest.c) return -1;
        rest.c[0] = 1;
        for (int j = i + 1; j < nfacs; j++) rest = fp_mul(ar, rest, fp_facs[j], chosen_p);
        ZPoly g = {-1, NULL}, h = {-1, NULL};
        hensel_lift_pair(ar, cur_f, fp_facs[i], rest, chosen_p, bound, &g, &h);
        lifted[i] = g;
        cur_f = h;
    }
    lifted[nfacs - 1] = cur_f;

    /* Zassenhaus recombination over subsets (up to 16 modular factors for exact subset search) */
    int active[64];
    for (int i = 0; i < nfacs; i++) active[i] = 1;
    int rem_facs = nfacs;
    ZPoly f_rem = f;

    if (nfacs <= 18) {
        int s = 1;
        while (2 * s <= rem_facs && !ar->aborted) {
            int idx[64], nact = 0;
            for (int i = 0; i < nfacs; i++) if (active[i]) idx[nact++] = i;
            /* Iterate subsets of size s from idx[0..nact-1] */
            int comb[20];
            for (int i = 0; i < s; i++) comb[i] = i;
            int found_factor = 0;
            while (!ar->aborted) {
                /* Multiply lifted factors in subset mod M */
                ZPoly prod = {0, ra_alloc(ar, sizeof(BigInt))};
                if (!prod.c) return -1;
                prod.c[0] = bi_one();
                for (int i = 0; i < s; i++) prod = zp_mul_mod(ar, prod, lifted[idx[comb[i]]], M);
                /* Multiply by lc(f_rem) and take symmetric residues mod M */
                ZPoly cand = {prod.deg, ra_alloc(ar, (size_t)(prod.deg + 1) * sizeof(BigInt))};
                if (!cand.c) return -1;
                BigInt lc_rem = f_rem.c[f_rem.deg];
                BigInt cg = bi_zero();
                for (int i = 0; i <= prod.deg; i++) {
                    cand.c[i] = bi_mod_sym(ar, bi_mul(ar, prod.c[i], lc_rem), M);
                    cg = bi_gcd(ar, cg, cand.c[i]);
                }
                cand = zp_trim(cand);
                if (cand.deg == prod.deg && !bi_is_zero(cg)) {
                    if (cand.c[cand.deg].sign < 0) cg = bi_neg(cg);
                    for (int i = 0; i <= cand.deg; i++) cand.c[i] = bi_div(ar, cand.c[i], cg);
                    ZPoly quot;
                    if (zp_divides_exact(ar, f_rem, cand, &quot)) {
                        if (nout < max_out) out[nout++] = zpoly_to_bqp_monic(ar, cand);
                        for (int i = 0; i < s; i++) active[idx[comb[i]]] = 0;
                        rem_facs -= s;
                        f_rem = quot;
                        found_factor = 1;
                        break;
                    }
                }
                /* Next combination */
                int pos = s - 1;
                while (pos >= 0 && comb[pos] == nact - s + pos) pos--;
                if (pos < 0) break;
                comb[pos]++;
                for (int j = pos + 1; j < s; j++) comb[j] = comb[j - 1] + 1;
            }
            if (!found_factor) s++;
        }
    }
    if (f_rem.deg > 0 && nout < max_out) {
        out[nout++] = zpoly_to_bqp_monic(ar, f_rem);
    }
    return ar->aborted ? -1 : nout;
}

int bqp_factor_q(RischArena *ar, BQPoly P, BQPoly **factors_out, int **mults_out) {
    P = bqp_monic(ar, P);
    if (P.deg <= 0) { *factors_out = NULL; *mults_out = NULL; return 0; }
    /* Yun's square-free decomposition over Q[x] */
    BQPoly dp = bqp_deriv(ar, P);
    BQPoly c = bqp_gcd(ar, P, dp);
    BQPoly q; bqp_divrem(ar, P, c, &q, NULL);
    BQPoly w = q;

    BQPoly *facs = ra_alloc(ar, (size_t)(P.deg + 2) * sizeof(BQPoly));
    int *mults = ra_alloc(ar, (size_t)(P.deg + 2) * sizeof(int));
    if (!facs || !mults) return -1;
    int count = 0;

    for (int mult = 1; w.deg > 0 && !ar->aborted; mult++) {
        BQPoly y = bqp_gcd(ar, w, c);
        BQPoly z; bqp_divrem(ar, w, y, &z, NULL);
        if (z.deg > 0) {
            ZPoly zp = bqp_to_primitive_z(ar, z);
            BQPoly parts[64];
            int np = zpoly_factor_sqfree_irred(ar, zp, parts, 64);
            if (np < 0) return -1;
            for (int k = 0; k < np; k++) {
                facs[count] = parts[k];
                mults[count] = mult;
                count++;
            }
        }
        w = y;
        bqp_divrem(ar, c, y, &c, NULL);
    }
    *factors_out = facs;
    *mults_out = mults;
    return ar->aborted ? -1 : count;
}

int dpp_to_bqp(const DFTower *T, DParamPoly P, BQPoly *out) {
    P = dpp_trim(P);
    if (P.deg < 0) { *out = bqp_zero(); return 1; }
    BQPoly r = {P.deg, ra_alloc(T->ar, (size_t)(P.deg + 1) * sizeof(BigQ))};
    if (!r.c) return 0;
    for (int i = 0; i <= P.deg; i++) {
        if (!df_to_q(T, P.c[i], &r.c[i])) return 0;
    }
    *out = bqp_trim(r);
    return 1;
}

DParamPoly bqp_to_dpp(const DFTower *T, int base_level, BQPoly P) {
    P = bqp_trim(P);
    if (P.deg < 0) return dpp_zero(base_level);
    DParamPoly r = {base_level, P.deg, ra_alloc(T->ar, (size_t)(P.deg + 1) * sizeof(DFElem))};
    if (!r.c) return dpp_zero(base_level);
    for (int i = 0; i <= P.deg; i++) r.c[i] = df_from_q(T, base_level, P.c[i]);
    return dpp_trim(r);
}

/* ==================== Integer Roots of R(z) in F_L[z] ==================== */

int dpp_integer_roots(const DFTower *T, DParamPoly R, int positive_only, int **roots_out) {
    *roots_out = NULL;
    R = dpp_trim(R);
    if (R.deg <= 0) return 0;
    int L = R.base_level;

    /* Flatten R's coefficients c[0..deg] over Q so each distinct monomial row gives a Q[z] poly */
    FlatTable ft;
    memset(&ft, 0, sizeof ft);
    ft.T = T;
    ft.target_L = 0;
    ft.nvecs = R.deg + 1;
    MonoKey key;
    memset(&key, 0, sizeof key);
    flatten_level(&ft, L, R.c, &key, L);
    if (T->ar->aborted || ft.nrows == 0) return T->ar->aborted ? -1 : 0;

    /* Take GCD in Q[z] across all flattened rows */
    BQPoly g = bqp_zero();
    for (int r = 0; r < ft.nrows && !T->ar->aborted; r++) {
        BQPoly rowp = {R.deg, ra_alloc(T->ar, (size_t)(R.deg + 1) * sizeof(BigQ))};
        if (!rowp.c) return -1;
        for (int j = 0; j <= R.deg; j++) rowp.c[j] = ft.rows[r].vals[j].q;
        rowp = bqp_trim(rowp);
        if (rowp.deg < 0) continue;
        g = g.deg < 0 ? bqp_monic(T->ar, rowp) : bqp_gcd(T->ar, g, rowp);
        if (g.deg == 0) return 0; /* No common rational/integer root */
    }
    if (T->ar->aborted || g.deg <= 0) return T->ar->aborted ? -1 : 0;

    /* Factor g over Q[z] and extract all linear integer factors (z - k) */
    BQPoly *facs = NULL;
    int *mults = NULL;
    int nf = bqp_factor_q(T->ar, g, &facs, &mults);
    if (nf <= 0) return nf;
    int *roots = ra_alloc(T->ar, (size_t)nf * sizeof(int));
    if (!roots) return -1;
    int nr = 0;
    for (int i = 0; i < nf; i++) {
        if (facs[i].deg == 1) {
            /* facs[i] = z + c0 => root = -c0 */
            BigQ rt = bq_neg(facs[i].c[0]);
            int64_t iv = 0;
            if (bq_to_i64(rt, &iv) && iv >= -100000 && iv <= 100000) {
                if (!positive_only || iv > 0) roots[nr++] = (int)iv;
            }
        }
    }
    *roots_out = roots;
    return nr;
}

/* ==================== Formatting Helpers ==================== */

int dp_fmt(const DFTower *T, DPoly p, char *buf, size_t cap) {
    if (!buf || cap < 2) return 0;
    p = dp_trim(p);
    if (p.deg < 0) { strcpy(buf, "0"); return 1; }
    const char *vname = T->gen[p.level].name;
    size_t pos = 0;
    buf[0] = 0;
    for (int i = p.deg; i >= 0; i--) {
        if (df_is_zero(p.c[i])) continue;
        char cs[1024];
        if (!df_fmt(T, p.c[i], cs, sizeof cs)) return 0;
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
            if (is_one) n = snprintf(buf + pos, cap - pos, "%s", vname);
            else if (is_neg1) n = snprintf(buf + pos, cap - pos, "-%s", vname);
            else if (need_paren) n = snprintf(buf + pos, cap - pos, "(%s)*%s", cs, vname);
            else n = snprintf(buf + pos, cap - pos, "%s*%s", cs, vname);
            if (n < 0 || (size_t)n >= cap - pos) return 0;
            pos += (size_t)n;
            n = (i > 1) ? snprintf(buf + pos, cap - pos, "^%d", i) : 0;
        }
        if (n < 0 || (size_t)n >= cap - pos) return 0;
        pos += (size_t)n;
    }
    return 1;
}

int df_fmt(const DFTower *T, DFElem a, char *buf, size_t cap) {
    if (!buf || cap < 2) return 0;
    if (a.level == 0) return bq_fmt(T->ar, a.q, buf, cap);
    if (df_is_zero(a)) { strcpy(buf, "0"); return 1; }
    if (df_is_alg_level(T, a.level) || a.den.deg == 0) {
        return dp_fmt(T, a.num, buf, cap);
    }
    char ns[2048], ds[2048];
    if (!dp_fmt(T, a.num, ns, sizeof ns) || !dp_fmt(T, a.den, ds, sizeof ds)) return 0;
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
