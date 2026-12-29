/* Pure C99 Exact Rational, Quadratic-Surd, Transcendental-Constant & Complex Evaluator.
   Zero external dependencies; overflow-safe 64-bit integer arithmetic (ISO C99, -Wpedantic clean). */
#include "exactval.h"
#include <ctype.h>
#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define EV_PI 3.141592653589793238462643383279502884
#define EV_E  2.718281828459045235360287471352662498

/* ==================== Overflow-Safe 64-bit Integer & Rational Arithmetic ==================== */

static uint64_t uabs64(int64_t x) {
    if (x >= 0) return (uint64_t)x;
    return (uint64_t)(-(x + 1)) + 1ULL;
}

static uint64_t gcd_u64(uint64_t a, uint64_t b) {
    while (b) { uint64_t t = a % b; a = b; b = t; }
    return a ? a : 1ULL;
}

static int safe_add64(int64_t a, int64_t b, int64_t *out) {
    if (b > 0 && a > INT64_MAX - b) return 0;
    if (b < 0 && a < INT64_MIN - b) return 0;
    *out = a + b;
    return 1;
}

static int safe_mul64(int64_t a, int64_t b, int64_t *out) {
    if (a == 0 || b == 0) { *out = 0; return 1; }
    if (a == INT64_MIN || b == INT64_MIN) return 0;
    uint64_t ua = uabs64(a), ub = uabs64(b);
    if (ua > (uint64_t)INT64_MAX / ub) return 0;
    int64_t prod = (int64_t)(ua * ub);
    *out = ((a < 0) ^ (b < 0)) ? -prod : prod;
    return 1;
}

int erat_make(int64_t p, int64_t q, ERat *out) {
    if (q == 0 || p == INT64_MIN || q == INT64_MIN) return 0;
    if (q < 0) { p = -p; q = -q; }
    if (p == 0) { out->p = 0; out->q = 1; return 1; }
    uint64_t g = gcd_u64(uabs64(p), (uint64_t)q);
    out->p = (p < 0) ? -(int64_t)(uabs64(p) / g) : (int64_t)(uabs64(p) / g);
    out->q = (int64_t)((uint64_t)q / g);
    return 1;
}

int erat_add(ERat a, ERat b, ERat *out) {
    uint64_t g = gcd_u64((uint64_t)a.q, (uint64_t)b.q);
    int64_t qa = (int64_t)((uint64_t)a.q / g);
    int64_t qb = (int64_t)((uint64_t)b.q / g);
    int64_t t1, t2, num, den;
    if (!safe_mul64(a.p, qb, &t1) || !safe_mul64(b.p, qa, &t2)) return 0;
    if (!safe_add64(t1, t2, &num) || !safe_mul64(a.q, qb, &den)) return 0;
    return erat_make(num, den, out);
}

int erat_sub(ERat a, ERat b, ERat *out) {
    if (b.p == INT64_MIN) return 0;
    b.p = -b.p;
    return erat_add(a, b, out);
}

int erat_mul(ERat a, ERat b, ERat *out) {
    if (a.p == 0 || b.p == 0) { out->p = 0; out->q = 1; return 1; }
    uint64_t g1 = gcd_u64(uabs64(a.p), (uint64_t)b.q);
    uint64_t g2 = gcd_u64(uabs64(b.p), (uint64_t)a.q);
    int64_t ap = (a.p < 0) ? -(int64_t)(uabs64(a.p) / g1) : (int64_t)(uabs64(a.p) / g1);
    int64_t bq = (int64_t)((uint64_t)b.q / g1);
    int64_t bp = (b.p < 0) ? -(int64_t)(uabs64(b.p) / g2) : (int64_t)(uabs64(b.p) / g2);
    int64_t aq = (int64_t)((uint64_t)a.q / g2);
    int64_t num, den;
    if (!safe_mul64(ap, bp, &num) || !safe_mul64(aq, bq, &den)) return 0;
    return erat_make(num, den, out);
}

int erat_div(ERat a, ERat b, ERat *out) {
    if (b.p == 0 || b.p == INT64_MIN) return 0;
    ERat inv;
    if (!erat_make(b.q, b.p, &inv)) return 0;
    return erat_mul(a, inv, out);
}

int erat_pow(ERat a, int64_t exp, ERat *out) {
    if (exp == 0) {
        if (a.p == 0) return 0; /* 0^0 undefined */
        out->p = 1; out->q = 1; return 1;
    }
    if (exp < 0) {
        if (a.p == 0 || exp < -62) return 0;
        ERat inv;
        if (!erat_make(a.q, a.p, &inv)) return 0;
        a = inv;
        exp = -exp;
    }
    if (exp > 62) {
        if (a.p == 0) { out->p = 0; out->q = 1; return 1; }
        if (a.q == 1 && a.p == 1) { out->p = 1; out->q = 1; return 1; }
        if (a.q == 1 && a.p == -1) { out->p = (exp & 1) ? -1 : 1; out->q = 1; return 1; }
        return 0;
    }
    ERat res = {1, 1}, base = a;
    uint64_t e = (uint64_t)exp;
    while (e) {
        if (e & 1ULL) { if (!erat_mul(res, base, &res)) return 0; }
        e >>= 1;
        if (e && !erat_mul(base, base, &base)) return 0;
    }
    *out = res;
    return 1;
}

static int parse_dec_rat(const char *s, const char **endp, ERat *out) {
    const char *p = s;
    int neg = 0;
    if (*p == '+') p++;
    else if (*p == '-') { neg = 1; p++; }
    if (!isdigit((unsigned char)*p) && *p != '.') return 0;
    int64_t num = 0, den = 1;
    int digits = 0, in_frac = 0;
    while (isdigit((unsigned char)*p) || (*p == '.' && !in_frac)) {
        if (*p == '.') { in_frac = 1; p++; continue; }
        int d = *p - '0';
        if (num > (INT64_MAX - d) / 10) return 0;
        num = num * 10 + d;
        if (in_frac) {
            if (den > INT64_MAX / 10) return 0;
            den *= 10;
        }
        digits++;
        p++;
    }
    if (!digits) return 0;
    if (*p == 'e' || *p == 'E') {
        const char *ep = p + 1;
        int eneg = 0;
        if (*ep == '+') ep++;
        else if (*ep == '-') { eneg = 1; ep++; }
        if (!isdigit((unsigned char)*ep)) return 0;
        int ex = 0;
        while (isdigit((unsigned char)*ep)) {
            if (ex < 100) ex = ex * 10 + (*ep - '0');
            ep++;
        }
        if (ex > 15) return 0;
        for (int i = 0; i < ex; i++) {
            if (eneg) { if (den > INT64_MAX / 10) return 0; den *= 10; }
            else { if (num > INT64_MAX / 10) return 0; num *= 10; }
        }
        p = ep;
    }
    if (neg) num = -num;
    if (endp) *endp = p;
    return erat_make(num, den, out);
}

int erat_parse_literal(const char *s, ERat *out) {
    if (!s) return 0;
    while (isspace((unsigned char)*s)) s++;
    if (!*s) return 0;
    const char *p = s;
    ERat a;
    if (!parse_dec_rat(p, &p, &a)) return 0;
    while (isspace((unsigned char)*p)) p++;
    if (*p == '/') {
        p++;
        while (isspace((unsigned char)*p)) p++;
        ERat b;
        if (!parse_dec_rat(p, &p, &b)) return 0;
        while (isspace((unsigned char)*p)) p++;
        if (*p) return 0;
        return erat_div(a, b, out);
    }
    if (*p) return 0;
    *out = a;
    return 1;
}

void erat_fmt(ERat r, char *buf, size_t cap) {
    if (!buf || cap < 2) return;
    if (r.q == 1 || r.p == 0) snprintf(buf, cap, "%lld", (long long)r.p);
    else snprintf(buf, cap, "%lld/%lld", (long long)r.p, (long long)r.q);
}

double erat_to_double(ERat r) {
    return (double)r.p / (double)r.q;
}

/* Split positive integer n into out_sq^2 * out_free where out_free is square-free.
   For very large n (> 1e12), checks factors up to 100000 cleanly. */
static void split_square(int64_t n, int64_t *out_sq, int64_t *out_free) {
    int64_t sq = 1, rem = n;
    for (int64_t f = 2; f * f <= rem && f <= 100000; f++) {
        while (rem % (f * f) == 0) {
            sq *= f;
            rem /= (f * f);
        }
        if (f > 2) f++; /* skip even factors > 2 */
    }
    if (rem > 100000) {
        int64_t rt = (int64_t)(sqrt((double)rem) + 0.5);
        if (rt > 1 && rt <= 3037000499LL && rt * rt == rem) {
            sq *= rt; rem = 1;
        }
    }
    *out_sq = sq;
    *out_free = rem;
}

/* Simplify sqrt(p/q) -> (a / b) * sqrt(d). Returns 1 on success. */
static int simplify_sqrt_parts(ERat r, ERat *coef, int64_t *rad_d) {
    if (r.p < 0) return 0;
    if (r.p == 0) { coef->p = 0; coef->q = 1; *rad_d = 1; return 1; }
    int64_t sqp, fp, sqq, fq;
    split_square(r.p, &sqp, &fp);
    split_square(r.q, &sqq, &fq);
    /* sqrt(p/q) = (sqp / (sqq * fq)) * sqrt(fp * fq) */
    int64_t den, d;
    if (!safe_mul64(sqq, fq, &den) || !safe_mul64(fp, fq, &d)) return 0;
    /* fp and fq are coprime (since gcd(p,q)=1) and square-free, so d = fp*fq is square-free! */
    if (!erat_make(sqp, den, coef)) return 0;
    *rad_d = d;
    return 1;
}

int exact_simplify_sqrt_rat(ERat r, char *buf, size_t cap, int *is_rat) {
    ERat c; int64_t d = 1;
    if (!simplify_sqrt_parts(r, &c, &d)) return 0;
    if (d == 1 || c.p == 0) {
        if (is_rat) *is_rat = 1;
        erat_fmt(c, buf, cap);
        return 1;
    }
    if (is_rat) *is_rat = 0;
    if (c.p == 1 && c.q == 1) snprintf(buf, cap, "sqrt(%lld)", (long long)d);
    else if (c.p == 1) snprintf(buf, cap, "sqrt(%lld)/%lld", (long long)d, (long long)c.q);
    else if (c.q == 1) snprintf(buf, cap, "%lld*sqrt(%lld)", (long long)c.p, (long long)d);
    else snprintf(buf, cap, "%lld*sqrt(%lld)/%lld", (long long)c.p, (long long)d, (long long)c.q);
    return 1;
}

/* ==================== Exact Algebraic Value (Rationals, Quadratic Surds, pi, e, ln) ==================== */

typedef enum {
    AK_RAT = 0,     /* r0 */
    AK_QUAD,        /* r0 + r1 * sqrt(d), d >= 2 square-free, r1 != 0 */
    AK_PI,          /* r0 + r1 * pi, r1 != 0 */
    AK_E,           /* r0 + r1 * e, r1 != 0 */
    AK_LN           /* r0 + r1 * ln(d), d >= 2, r1 != 0 */
} AKind;

typedef struct {
    AKind kind;
    ERat r0, r1;
    int64_t d;
} AVal;

static AVal av_rat(ERat r) { AVal v = {AK_RAT, r, {0, 1}, 1}; return v; }
static AVal av_int(int64_t n) { ERat r = {n, 1}; return av_rat(r); }

static AVal av_norm(AVal v) {
    if (v.kind == AK_RAT) { v.r1.p = 0; v.r1.q = 1; v.d = 1; return v; }
    if (v.r1.p == 0 || (v.kind == AK_QUAD && v.d == 1)) {
        if (v.kind == AK_QUAD && v.d == 1 && v.r1.p != 0) {
            ERat s;
            if (erat_add(v.r0, v.r1, &s)) return av_rat(s);
        }
        return av_rat(v.r0);
    }
    return v;
}

static double av_to_double(AVal v) {
    double a = erat_to_double(v.r0);
    if (v.kind == AK_RAT) return a;
    double b = erat_to_double(v.r1);
    switch (v.kind) {
    case AK_QUAD: return a + b * sqrt((double)v.d);
    case AK_PI:   return a + b * EV_PI;
    case AK_E:    return a + b * EV_E;
    case AK_LN:   return a + b * log((double)v.d);
    default:      return a;
    }
}

static int av_neg(AVal a, AVal *out) {
    if (a.r0.p == INT64_MIN || a.r1.p == INT64_MIN) return 0;
    a.r0.p = -a.r0.p;
    a.r1.p = -a.r1.p;
    *out = av_norm(a);
    return 1;
}

static int av_add(AVal a, AVal b, AVal *out) {
    ERat s0, s1;
    if (a.kind == AK_RAT && b.kind == AK_RAT) {
        if (!erat_add(a.r0, b.r0, &s0)) return 0;
        *out = av_rat(s0); return 1;
    }
    if (a.kind == AK_RAT) {
        if (!erat_add(a.r0, b.r0, &s0)) return 0;
        b.r0 = s0; *out = av_norm(b); return 1;
    }
    if (b.kind == AK_RAT) {
        if (!erat_add(a.r0, b.r0, &s0)) return 0;
        a.r0 = s0; *out = av_norm(a); return 1;
    }
    if (a.kind == b.kind && a.d == b.d) {
        if (!erat_add(a.r0, b.r0, &s0) || !erat_add(a.r1, b.r1, &s1)) return 0;
        a.r0 = s0; a.r1 = s1; *out = av_norm(a); return 1;
    }
    return 0;
}

static int av_sub(AVal a, AVal b, AVal *out) {
    AVal nb;
    if (!av_neg(b, &nb)) return 0;
    return av_add(a, nb, out);
}

static int av_mul(AVal a, AVal b, AVal *out) {
    if (a.kind == AK_RAT && a.r0.p == 0) { *out = av_int(0); return 1; }
    if (b.kind == AK_RAT && b.r0.p == 0) { *out = av_int(0); return 1; }
    if (a.kind == AK_RAT && b.kind == AK_RAT) {
        ERat p; if (!erat_mul(a.r0, b.r0, &p)) return 0;
        *out = av_rat(p); return 1;
    }
    if (a.kind == AK_RAT) {
        ERat p0, p1;
        if (!erat_mul(a.r0, b.r0, &p0) || !erat_mul(a.r0, b.r1, &p1)) return 0;
        b.r0 = p0; b.r1 = p1; *out = av_norm(b); return 1;
    }
    if (b.kind == AK_RAT) return av_mul(b, a, out);
    if (a.kind == AK_QUAD && b.kind == AK_QUAD) {
        if (a.d == b.d) {
            /* (a0 + a1*sqrt(d)) * (b0 + b1*sqrt(d)) = (a0*b0 + a1*b1*d) + (a0*b1 + a1*b0)*sqrt(d) */
            ERat t1, t2, t3, dr = {a.d, 1}, s0, s1;
            if (!erat_mul(a.r0, b.r0, &t1) || !erat_mul(a.r1, b.r1, &t2) || !erat_mul(t2, dr, &t3) || !erat_add(t1, t3, &s0)) return 0;
            if (!erat_mul(a.r0, b.r1, &t1) || !erat_mul(a.r1, b.r0, &t2) || !erat_add(t1, t2, &s1)) return 0;
            AVal res = {AK_QUAD, s0, s1, a.d};
            *out = av_norm(res); return 1;
        }
        /* Pure radicals: (a1*sqrt(d1)) * (b1*sqrt(d2)) = (a1*b1*sq) * sqrt(free) */
        if (a.r0.p == 0 && b.r0.p == 0) {
            int64_t dd;
            if (!safe_mul64(a.d, b.d, &dd)) return 0;
            int64_t sq, fr;
            split_square(dd, &sq, &fr);
            ERat c, sqr = {sq, 1};
            if (!erat_mul(a.r1, b.r1, &c) || !erat_mul(c, sqr, &c)) return 0;
            if (fr == 1) { *out = av_rat(c); return 1; }
            AVal res = {AK_QUAD, {0, 1}, c, fr};
            *out = av_norm(res); return 1;
        }
    }
    return 0;
}

static int av_div(AVal a, AVal b, AVal *out) {
    if (b.kind == AK_RAT) {
        if (b.r0.p == 0) return 0;
        ERat inv;
        if (!erat_make(b.r0.q, b.r0.p, &inv)) return 0;
        return av_mul(a, av_rat(inv), out);
    }
    /* Rationalize denominator for AK_QUAD: 1 / (b0 + b1*sqrt(d)) = (b0 - b1*sqrt(d)) / (b0^2 - b1^2*d) */
    if (b.kind == AK_QUAD) {
        ERat b0sq, b1sq, dr = {b.d, 1}, b1d, norm;
        if (!erat_mul(b.r0, b.r0, &b0sq) || !erat_mul(b.r1, b.r1, &b1sq) ||
            !erat_mul(b1sq, dr, &b1d) || !erat_sub(b0sq, b1d, &norm) || norm.p == 0) return 0;
        AVal conj = b;
        if (conj.r1.p == INT64_MIN) return 0;
        conj.r1.p = -conj.r1.p;
        AVal num;
        if (!av_mul(a, conj, &num)) return 0;
        return av_div(num, av_rat(norm), out);
    }
    /* Ratio of two pure multiples of pi / e / ln(d) -> exact rational! */
    if (a.kind == b.kind && a.d == b.d && a.r0.p == 0 && b.r0.p == 0 && b.r1.p != 0) {
        ERat q;
        if (!erat_div(a.r1, b.r1, &q)) return 0;
        *out = av_rat(q); return 1;
    }
    return 0;
}

static int av_pow(AVal a, AVal b, AVal *out) {
    /* Rational power a^(1/2) -> sqrt(a), a^(1/3) -> cbrt(a) */
    if (b.kind == AK_RAT && b.r0.q == 2 && (b.r0.p == 1 || b.r0.p == -1)) {
        if (a.kind != AK_RAT || a.r0.p < 0) return 0;
        ERat c; int64_t d;
        if (!simplify_sqrt_parts(a.r0, &c, &d)) return 0;
        AVal s = (d == 1) ? av_rat(c) : (AVal){AK_QUAD, {0, 1}, c, d};
        s = av_norm(s);
        if (b.r0.p == -1) return av_div(av_int(1), s, out);
        *out = s; return 1;
    }
    if (b.kind != AK_RAT || b.r0.q != 1) return 0;
    int64_t e = b.r0.p;
    if (a.kind == AK_RAT) {
        ERat r;
        if (!erat_pow(a.r0, e, &r)) return 0;
        *out = av_rat(r); return 1;
    }
    if (e == 0) { *out = av_int(1); return 1; }
    if (e == 1) { *out = a; return 1; }
    if (e < 0) {
        if (e < -16) return 0;
        AVal pos;
        if (!av_pow(a, av_int(-e), &pos)) return 0;
        return av_div(av_int(1), pos, out);
    }
    if (e > 16) return 0;
    AVal res = av_int(1), base = a;
    int64_t k = e;
    while (k > 0) {
        if (k & 1) { if (!av_mul(res, base, &res)) return 0; }
        k >>= 1;
        if (k > 0 && !av_mul(base, base, &base)) return 0;
    }
    *out = av_norm(res);
    return 1;
}

static void fmt_term_sym(ERat coef, const char *sym, int first, char *buf, size_t cap) {
    char tmp[128] = {0};
    int neg = (coef.p < 0);
    ERat ac = { neg ? -coef.p : coef.p, coef.q };
    if (ac.p == 1 && ac.q == 1) snprintf(tmp, sizeof tmp, "%s", sym);
    else if (ac.p == 1) snprintf(tmp, sizeof tmp, "%s/%lld", sym, (long long)ac.q);
    else if (ac.q == 1) snprintf(tmp, sizeof tmp, "%lld*%s", (long long)ac.p, sym);
    else snprintf(tmp, sizeof tmp, "%lld*%s/%lld", (long long)ac.p, sym, (long long)ac.q);

    size_t u = strlen(buf);
    if (first) snprintf(buf + u, cap - u, "%s%s", neg ? "-" : "", tmp);
    else snprintf(buf + u, cap - u, "%s%s", neg ? " - " : " + ", tmp);
}

static void av_fmt(AVal v, char *buf, size_t cap) {
    v = av_norm(v);
    buf[0] = 0;
    if (v.kind == AK_RAT) { erat_fmt(v.r0, buf, cap); return; }
    char sym[48];
    if (v.kind == AK_QUAD) snprintf(sym, sizeof sym, "sqrt(%lld)", (long long)v.d);
    else if (v.kind == AK_PI) strcpy(sym, "pi");
    else if (v.kind == AK_E) strcpy(sym, "e");
    else snprintf(sym, sizeof sym, "ln(%lld)", (long long)v.d);

    if (v.r0.p == 0) {
        fmt_term_sym(v.r1, sym, 1, buf, cap);
    } else {
        erat_fmt(v.r0, buf, cap);
        fmt_term_sym(v.r1, sym, 0, buf, cap);
    }
}

/* ==================== Exact Special Functions (Trig, Log, Combinatorics, Prob) ==================== */

static int exact_fact(int64_t n, ERat *out) {
    if (n < 0 || n > 20) return 0;
    int64_t r = 1;
    for (int64_t i = 2; i <= n; i++) {
        if (!safe_mul64(r, i, &r)) return 0;
    }
    out->p = r; out->q = 1;
    return 1;
}

static int exact_comb(int64_t n, int64_t k, ERat *out) {
    if (n < 0 || k < 0 || k > n || n > 1000000) return 0;
    if (k > n - k) k = n - k;
    if (k > 62) return 0;
    ERat res = {1, 1};
    for (int64_t i = 1; i <= k; i++) {
        ERat f;
        if (!erat_make(n - i + 1, i, &f) || !erat_mul(res, f, &res)) return 0;
    }
    *out = res;
    return 1;
}

static int exact_perm(int64_t n, int64_t k, ERat *out) {
    if (n < 0 || k < 0 || k > n || k > 20) return 0;
    int64_t r = 1;
    for (int64_t i = 0; i < k; i++) {
        if (!safe_mul64(r, n - i, &r)) return 0;
    }
    out->p = r; out->q = 1;
    return 1;
}

static int exact_binom(int64_t n, int64_t k, ERat p, int is_cdf, ERat *out) {
    if (n < 0 || n > 60 || k < 0 || p.p < 0 || p.p > p.q) return 0;
    if (k > n) { out->p = is_cdf ? 1 : 0; out->q = 1; return 1; }
    ERat q;
    if (!erat_sub((ERat){1, 1}, p, &q)) return 0;
    int64_t lo = is_cdf ? 0 : k, hi = k;
    ERat sum = {0, 1};
    for (int64_t j = lo; j <= hi; j++) {
        ERat c, pj, qnj, term;
        if (!exact_comb(n, j, &c) || !erat_pow(p, j, &pj) || !erat_pow(q, n - j, &qnj)) return 0;
        if (!erat_mul(c, pj, &term) || !erat_mul(term, qnj, &term) || !erat_add(sum, term, &sum)) return 0;
    }
    *out = sum;
    return 1;
}

/* Exact sin/cos/tan/cot at rational multiples of pi with denominator dividing 12 (mod 2pi -> 0..23 of pi/12). */
static int exact_trig_pi(const char *fn, ERat pi_mult, AVal *out) {
    /* Reduce pi_mult modulo 2 to [0, 2) */
    ERat two = {2, 1}, q;
    if (!erat_div(pi_mult, two, &q)) return 0;
    int64_t fl = q.p >= 0 ? (q.p / q.q) : -(((-q.p) + q.q - 1) / q.q);
    ERat rem;
    if (!erat_sub(pi_mult, (ERat){fl * 2, 1}, &rem)) return 0;
    /* Check if rem = m / 12 (denominator divides 12) */
    if (12 % rem.q != 0) return 0;
    int m = (int)(rem.p * (12 / rem.q));
    m = ((m % 24) + 24) % 24;

    /* Compute sin(m*pi/12) and cos(m*pi/12) for standard angles divisible by 2 or 3 (i.e. multiples of pi/6 or pi/4) */
    if (m % 2 != 0 && m % 3 != 0) return 0; /* skip pi/12 nested radicals (sqrt(6)-sqrt(2))/4 */

    /* Map to [0, 6] (0..pi/2) with quadrant signs */
    int qd = m / 6;
    int ref = (qd == 0) ? m : (qd == 1 ? 12 - m : (qd == 2 ? m - 12 : 24 - m));
    int sgn_sin = (qd == 0 || qd == 1) ? 1 : -1;
    int sgn_cos = (qd == 0 || qd == 3) ? 1 : -1;

    AVal sv, cv;
    switch (ref) {
    case 0: sv = av_int(0); cv = av_int(1); break;
    case 2: sv = av_rat((ERat){1, 2}); cv = (AVal){AK_QUAD, {0, 1}, {1, 2}, 3}; break; /* pi/6 */
    case 3: sv = (AVal){AK_QUAD, {0, 1}, {1, 2}, 2}; cv = sv; break;                   /* pi/4 */
    case 4: sv = (AVal){AK_QUAD, {0, 1}, {1, 2}, 3}; cv = av_rat((ERat){1, 2}); break; /* pi/3 */
    case 6: sv = av_int(1); cv = av_int(0); break;                                     /* pi/2 */
    default: return 0;
    }
    if (sgn_sin < 0) av_neg(sv, &sv);
    if (sgn_cos < 0) av_neg(cv, &cv);
    sv = av_norm(sv); cv = av_norm(cv);

    if (!strcmp(fn, "sin")) { *out = sv; return 1; }
    if (!strcmp(fn, "cos")) { *out = cv; return 1; }
    if (!strcmp(fn, "tan")) return av_div(sv, cv, out);
    if (!strcmp(fn, "cot")) return av_div(cv, sv, out);
    return 0;
}

static int exact_inv_trig(const char *fn, AVal a, AVal *out) {
    /* Exact asin/acos/atan on classical algebraic values */
    int neg = 0;
    double dv = av_to_double(a);
    if (dv < 0) { neg = 1; av_neg(a, &a); }
    ERat mult = {0, 1};
    int ok = 0;
    if (!strcmp(fn, "asin") || !strcmp(fn, "acos")) {
        if (a.kind == AK_RAT && a.r0.p == 0) { mult = (ERat){0, 1}; ok = 1; }
        else if (a.kind == AK_RAT && a.r0.p == 1 && a.r0.q == 2) { mult = (ERat){1, 6}; ok = 1; }
        else if (a.kind == AK_QUAD && a.r0.p == 0 && a.d == 2 && a.r1.p == 1 && a.r1.q == 2) { mult = (ERat){1, 4}; ok = 1; }
        else if (a.kind == AK_QUAD && a.r0.p == 0 && a.d == 3 && a.r1.p == 1 && a.r1.q == 2) { mult = (ERat){1, 3}; ok = 1; }
        else if (a.kind == AK_RAT && a.r0.p == 1 && a.r0.q == 1) { mult = (ERat){1, 2}; ok = 1; }
        if (!ok) return 0;
        if (neg) mult.p = -mult.p;
        if (!strcmp(fn, "acos")) {
            if (!erat_sub((ERat){1, 2}, mult, &mult)) return 0;
        }
        *out = mult.p == 0 ? av_int(0) : (AVal){AK_PI, {0, 1}, mult, 1};
        return 1;
    }
    if (!strcmp(fn, "atan")) {
        if (a.kind == AK_RAT && a.r0.p == 0) { mult = (ERat){0, 1}; ok = 1; }
        else if (a.kind == AK_QUAD && a.r0.p == 0 && a.d == 3 && a.r1.p == 1 && a.r1.q == 3) { mult = (ERat){1, 6}; ok = 1; }
        else if (a.kind == AK_RAT && a.r0.p == 1 && a.r0.q == 1) { mult = (ERat){1, 4}; ok = 1; }
        else if (a.kind == AK_QUAD && a.r0.p == 0 && a.d == 3 && a.r1.p == 1 && a.r1.q == 1) { mult = (ERat){1, 3}; ok = 1; }
        if (!ok) return 0;
        if (neg) mult.p = -mult.p;
        *out = mult.p == 0 ? av_int(0) : (AVal){AK_PI, {0, 1}, mult, 1};
        return 1;
    }
    return 0;
}

static int exact_int_log(int64_t base, ERat x, int64_t *k_out) {
    if (x.p <= 0 || base < 2) return 0;
    if (x.p == 1 && x.q == 1) { *k_out = 0; return 1; }
    int sign = 1;
    int64_t v = x.p;
    if (x.p == 1 && x.q > 1) { sign = -1; v = x.q; }
    else if (x.q != 1) return 0;
    int64_t k = 0;
    while (v > 1) {
        if (v % base != 0) return 0;
        v /= base;
        k++;
    }
    *k_out = sign * k;
    return 1;
}

/* ==================== Recursive-Descent Exact Real Expression Evaluator ==================== */

typedef struct {
    const char *s;
    size_t p;
    int has_v[3];
    AVal vars[3];
    int ok;
    int depth;
} EParser;

static void ep_ws(EParser *ep) {
    while (ep->s[ep->p] == ' ' || ep->s[ep->p] == '\t' || ep->s[ep->p] == '\r' || ep->s[ep->p] == '\n') ep->p++;
}

static int ep_peek_minus(const char *s, size_t p, size_t *adv) {
    if (s[p] == '-') { *adv = 1; return 1; }
    if ((unsigned char)s[p] == 0xE2 && (unsigned char)s[p + 1] == 0x88 && (unsigned char)s[p + 2] == 0x92) { *adv = 3; return 1; }
    return 0;
}

static int ep_peek_mul(const char *s, size_t p, size_t *adv) {
    if (s[p] == '*') { *adv = 1; return 1; }
    if ((unsigned char)s[p] == 0xC3 && (unsigned char)s[p + 1] == 0x97) { *adv = 2; return 1; }
    if ((unsigned char)s[p] == 0xC2 && (unsigned char)s[p + 1] == 0xB7) { *adv = 2; return 1; }
    return 0;
}

static int ep_peek_div(const char *s, size_t p, size_t *adv) {
    if (s[p] == '/') { *adv = 1; return 1; }
    if ((unsigned char)s[p] == 0xC3 && (unsigned char)s[p + 1] == 0xB7) { *adv = 2; return 1; }
    return 0;
}

static AVal ep_add(EParser *ep);
static AVal ep_unary(EParser *ep);

static AVal ep_call(EParser *ep, const char *fn, const AVal *args, int nargs) {
    AVal out = av_int(0);
    if (nargs == 1) {
        AVal a = args[0];
        if (!strcmp(fn, "abs")) {
            if (av_to_double(a) < 0) { if (!av_neg(a, &out)) ep->ok = 0; return out; }
            return a;
        }
        if (!strcmp(fn, "sqrt")) return av_pow(a, av_rat((ERat){1, 2}), &out) ? out : (ep->ok = 0, out);
        if (!strcmp(fn, "cbrt")) {
            if (a.kind != AK_RAT) { ep->ok = 0; return out; }
            int neg = a.r0.p < 0;
            uint64_t ap = uabs64(a.r0.p), aq = (uint64_t)a.r0.q;
            int64_t rp = (int64_t)(cbrt((double)ap) + 0.5), rq = (int64_t)(cbrt((double)aq) + 0.5);
            if (rp >= 0 && rq > 0 && (uint64_t)rp * (uint64_t)rp * (uint64_t)rp == ap &&
                (uint64_t)rq * (uint64_t)rq * (uint64_t)rq == aq) {
                ERat r;
                if (erat_make(neg ? -rp : rp, rq, &r)) return av_rat(r);
            }
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "rad")) {
            if (a.kind == AK_RAT) {
                ERat m;
                if (erat_div(a.r0, (ERat){180, 1}, &m))
                    return m.p == 0 ? av_int(0) : (AVal){AK_PI, {0, 1}, m, 1};
            }
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "deg")) {
            if (a.kind == AK_PI && a.r0.p == 0) {
                ERat d;
                if (erat_mul(a.r1, (ERat){180, 1}, &d)) return av_rat(d);
            }
            if (a.kind == AK_RAT && a.r0.p == 0) return av_int(0);
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "sin") || !strcmp(fn, "cos") || !strcmp(fn, "tan") || !strcmp(fn, "cot")) {
            if (a.kind == AK_RAT && a.r0.p == 0) {
                if (exact_trig_pi(fn, (ERat){0, 1}, &out)) return out;
            } else if (a.kind == AK_PI && a.r0.p == 0) {
                if (exact_trig_pi(fn, a.r1, &out)) return out;
            }
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "asin") || !strcmp(fn, "acos") || !strcmp(fn, "atan")) {
            if (exact_inv_trig(fn, a, &out)) return out;
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "exp")) {
            if (a.kind == AK_RAT && a.r0.p == 0) return av_int(1);
            if (a.kind == AK_RAT && a.r0.p == 1 && a.r0.q == 1) return (AVal){AK_E, {0, 1}, {1, 1}, 1};
            if (a.kind == AK_LN && a.r0.p == 0 && a.r1.q == 1) {
                ERat p;
                if (erat_pow((ERat){a.d, 1}, a.r1.p, &p)) return av_rat(p);
            }
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "ln") || !strcmp(fn, "log")) {
            if (a.kind == AK_RAT && a.r0.p == 1 && a.r0.q == 1) return av_int(0);
            if (a.kind == AK_E && a.r0.p == 0 && a.r1.p == 1 && a.r1.q == 1) return av_int(1);
            if (a.kind == AK_RAT && a.r0.p > 0) {
                int64_t k = 0;
                if (exact_int_log(2, a.r0, &k) && k != 0) return (AVal){AK_LN, {0, 1}, {k, 1}, 2};
                if (a.r0.q == 1 && a.r0.p >= 2 && a.r0.p <= 1000) return (AVal){AK_LN, {0, 1}, {1, 1}, a.r0.p};
            }
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "log2") || !strcmp(fn, "log10")) {
            int64_t k = 0;
            if (a.kind == AK_RAT && exact_int_log(!strcmp(fn, "log2") ? 2 : 10, a.r0, &k)) return av_int(k);
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "floor") || !strcmp(fn, "ceil") || !strcmp(fn, "round") || !strcmp(fn, "sign")) {
            if (a.kind == AK_RAT) {
                if (!strcmp(fn, "sign")) return av_int(a.r0.p > 0 ? 1 : (a.r0.p < 0 ? -1 : 0));
                int64_t q = a.r0.p / a.r0.q, r = a.r0.p % a.r0.q;
                if (!strcmp(fn, "floor")) return av_int(r < 0 ? q - 1 : q);
                if (!strcmp(fn, "ceil"))  return av_int(r > 0 ? q + 1 : q);
                return av_int((int64_t)llround(erat_to_double(a.r0)));
            }
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "phi")) {
            if (a.kind == AK_RAT && a.r0.p == 0) return av_rat((ERat){1, 2});
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "invphi")) {
            if (a.kind == AK_RAT && a.r0.p == 1 && a.r0.q == 2) return av_int(0);
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "sinh") || !strcmp(fn, "tanh") || !strcmp(fn, "erf")) {
            if (a.kind == AK_RAT && a.r0.p == 0) return av_int(0);
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "cosh") || !strcmp(fn, "erfc")) {
            if (a.kind == AK_RAT && a.r0.p == 0) return av_int(1);
            ep->ok = 0; return out;
        }
    } else if (nargs == 2) {
        AVal a = args[0], b = args[1];
        if (!strcmp(fn, "pow")) return av_pow(a, b, &out) ? out : (ep->ok = 0, out);
        if (!strcmp(fn, "min")) return av_to_double(a) <= av_to_double(b) ? a : b;
        if (!strcmp(fn, "max")) return av_to_double(a) >= av_to_double(b) ? a : b;
        if (!strcmp(fn, "comb") || !strcmp(fn, "ncr")) {
            ERat r;
            if (a.kind == AK_RAT && b.kind == AK_RAT && a.r0.q == 1 && b.r0.q == 1 && exact_comb(a.r0.p, b.r0.p, &r))
                return av_rat(r);
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "perm") || !strcmp(fn, "npr")) {
            ERat r;
            if (a.kind == AK_RAT && b.kind == AK_RAT && a.r0.q == 1 && b.r0.q == 1 && exact_perm(a.r0.p, b.r0.p, &r))
                return av_rat(r);
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "hypot")) {
            AVal a2, b2, s;
            if (av_mul(a, a, &a2) && av_mul(b, b, &b2) && av_add(a2, b2, &s) && av_pow(s, av_rat((ERat){1, 2}), &out))
                return out;
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "tcdf")) {
            if (a.kind == AK_RAT && a.r0.p == 0 && av_to_double(b) > 0) return av_rat((ERat){1, 2});
            if (b.kind == AK_RAT && b.r0.p == 1 && b.r0.q == 1) {
                /* Cauchy t(df=1): F(x) = 1/2 + atan(x)/pi */
                AVal at;
                if (exact_inv_trig("atan", a, &at) && (at.kind == AK_PI || (at.kind == AK_RAT && at.r0.p == 0))) {
                    ERat half = {1, 2}, res;
                    ERat add = (at.kind == AK_PI) ? at.r1 : (ERat){0, 1};
                    if (erat_add(half, add, &res)) return av_rat(res);
                }
            }
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "chi2cdf") || !strcmp(fn, "expcdf")) {
            if (a.kind == AK_RAT && a.r0.p <= 0 && av_to_double(b) > 0) return av_int(0);
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "poisson") || !strcmp(fn, "poissonpdf")) {
            if (a.kind == AK_RAT && a.r0.p == 0 && b.kind == AK_RAT && b.r0.q == 1 && b.r0.p >= 0)
                return av_int(b.r0.p == 0 ? 1 : 0);
            ep->ok = 0; return out;
        }
    } else if (nargs == 3) {
        AVal a = args[0], b = args[1], c = args[2];
        if (!strcmp(fn, "binom") || !strcmp(fn, "binompdf") || !strcmp(fn, "binomcdf")) {
            ERat r;
            if (a.kind == AK_RAT && b.kind == AK_RAT && c.kind == AK_RAT &&
                a.r0.q == 1 && b.r0.q == 1 &&
                exact_binom(a.r0.p, b.r0.p, c.r0, !strcmp(fn, "binomcdf"), &r))
                return av_rat(r);
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "normcdf")) {
            AVal diff;
            if (av_to_double(c) > 0 && av_sub(a, b, &diff) && diff.kind == AK_RAT && diff.r0.p == 0)
                return av_rat((ERat){1, 2});
            ep->ok = 0; return out;
        }
        if (!strcmp(fn, "norminv")) {
            if (a.kind == AK_RAT && a.r0.p == 1 && a.r0.q == 2 && av_to_double(c) > 0) return b;
            ep->ok = 0; return out;
        }
    }
    ep->ok = 0;
    return out;
}

static AVal ep_atom(EParser *ep) {
    ep_ws(ep);
    const char *s = ep->s;
    size_t p = ep->p;
    AVal zero = av_int(0);
    if (!ep->ok || !s[p] || ++ep->depth > 64) { ep->ok = 0; return zero; }

    if (s[p] == '(') {
        ep->p++;
        AVal v = ep_add(ep);
        ep_ws(ep);
        if (ep->s[ep->p] == ')') ep->p++; else ep->ok = 0;
        ep->depth--;
        return v;
    }
    if ((unsigned char)s[p] == 0xEF && (unsigned char)s[p + 1] == 0xBC && (unsigned char)s[p + 2] == 0x88) {
        ep->p += 3;
        AVal v = ep_add(ep);
        ep_ws(ep);
        if ((unsigned char)ep->s[ep->p] == 0xEF && (unsigned char)ep->s[ep->p + 1] == 0xBC && (unsigned char)ep->s[ep->p + 2] == 0x89) ep->p += 3;
        else ep->ok = 0;
        ep->depth--;
        return v;
    }
    if (s[p] == '|') {
        ep->p++;
        AVal v = ep_add(ep);
        ep_ws(ep);
        if (ep->s[ep->p] == '|') ep->p++; else ep->ok = 0;
        if (ep->ok && av_to_double(v) < 0) { if (!av_neg(v, &v)) ep->ok = 0; }
        ep->depth--;
        return v;
    }
    if (isdigit((unsigned char)s[p]) || (s[p] == '.' && isdigit((unsigned char)s[p + 1]))) {
        const char *end = NULL;
        ERat r;
        if (!parse_dec_rat(s + p, &end, &r)) { ep->ok = 0; ep->depth--; return zero; }
        ep->p = (size_t)(end - s);
        ep->depth--;
        return av_rat(r);
    }
    if ((unsigned char)s[p] == 0xCF && (unsigned char)s[p + 1] == 0x80) {
        ep->p += 2; ep->depth--;
        return (AVal){AK_PI, {0, 1}, {1, 1}, 1};
    }
    if (isalpha((unsigned char)s[p])) {
        size_t st = p;
        while (isalnum((unsigned char)s[p]) || s[p] == '_') p++;
        char id[48];
        size_t len = p - st;
        if (len >= sizeof id) { ep->ok = 0; ep->depth--; return zero; }
        for (size_t i = 0; i < len; i++) id[i] = (char)tolower((unsigned char)s[st + i]);
        id[len] = 0;
        ep->p = p;
        ep_ws(ep);
        if (ep->s[ep->p] == '(') {
            ep->p++;
            AVal args[4]; int nargs = 0;
            ep_ws(ep);
            if (ep->s[ep->p] != ')') {
                while (nargs < 4) {
                    args[nargs++] = ep_add(ep);
                    ep_ws(ep);
                    if (ep->s[ep->p] == ',') { ep->p++; continue; }
                    break;
                }
            }
            if (ep->s[ep->p] == ')') ep->p++; else ep->ok = 0;
            AVal res = ep->ok ? ep_call(ep, id, args, nargs) : zero;
            ep->depth--;
            return res;
        }
        ep->depth--;
        if (!strcmp(id, "pi"))  return (AVal){AK_PI, {0, 1}, {1, 1}, 1};
        if (!strcmp(id, "tau")) return (AVal){AK_PI, {0, 1}, {2, 1}, 1};
        if (!strcmp(id, "e"))   return (AVal){AK_E,  {0, 1}, {1, 1}, 1};
        if (!strcmp(id, "x") && ep->has_v[0]) return ep->vars[0];
        if (!strcmp(id, "y") && ep->has_v[1]) return ep->vars[1];
        if (!strcmp(id, "z") && ep->has_v[2]) return ep->vars[2];
        /* Multi-letter implicit var product like xy */
        if (len > 1 && len <= 4) {
            AVal acc = av_int(1);
            int all_ok = 1;
            for (size_t i = 0; i < len && all_ok; i++) {
                char c = id[i];
                AVal ch = zero;
                if (c == 'x' && ep->has_v[0]) ch = ep->vars[0];
                else if (c == 'y' && ep->has_v[1]) ch = ep->vars[1];
                else if (c == 'z' && ep->has_v[2]) ch = ep->vars[2];
                else if (c == 'e') ch = (AVal){AK_E, {0, 1}, {1, 1}, 1};
                else { all_ok = 0; break; }
                if (!av_mul(acc, ch, &acc)) all_ok = 0;
            }
            if (all_ok) return acc;
        }
        ep->ok = 0;
        return zero;
    }
    ep->ok = 0;
    ep->depth--;
    return zero;
}

static AVal ep_postfix(EParser *ep) {
    AVal v = ep_atom(ep);
    while (ep->ok) {
        ep_ws(ep);
        if (ep->s[ep->p] == '!') {
            ep->p++;
            ERat fr;
            if (v.kind == AK_RAT && v.r0.q == 1 && exact_fact(v.r0.p, &fr)) v = av_rat(fr);
            else ep->ok = 0;
        } else break;
    }
    return v;
}

static AVal ep_pow(EParser *ep) {
    AVal base = ep_postfix(ep);
    if (!ep->ok) return base;
    ep_ws(ep);
    if (ep->s[ep->p] == '^') {
        ep->p++;
        AVal ex = ep_unary(ep);
        if (!ep->ok) return base;
        AVal res;
        if (!av_pow(base, ex, &res)) { ep->ok = 0; return base; }
        return res;
    }
    return base;
}

static AVal ep_unary(EParser *ep) {
    ep_ws(ep);
    size_t adv = 0;
    if (ep_peek_minus(ep->s, ep->p, &adv)) {
        ep->p += adv;
        AVal v = ep_unary(ep);
        if (!ep->ok) return v;
        AVal nv;
        if (!av_neg(v, &nv)) { ep->ok = 0; return v; }
        return nv;
    }
    if (ep->s[ep->p] == '+') { ep->p++; return ep_unary(ep); }
    return ep_pow(ep);
}

static int ep_is_implicit_mul(const char *s, size_t p) {
    unsigned char c = (unsigned char)s[p];
    if (!c) return 0;
    if (c == '(' || isalpha(c)) return 1;
    if (c == 0xCF && (unsigned char)s[p + 1] == 0x80) return 1;
    return 0;
}

static AVal ep_mul(EParser *ep) {
    AVal left = ep_unary(ep);
    while (ep->ok) {
        ep_ws(ep);
        size_t adv = 0;
        if (ep_peek_mul(ep->s, ep->p, &adv)) {
            ep->p += adv;
            AVal right = ep_unary(ep);
            if (!ep->ok || !av_mul(left, right, &left)) { ep->ok = 0; break; }
        } else if (ep_peek_div(ep->s, ep->p, &adv)) {
            ep->p += adv;
            AVal right = ep_unary(ep);
            if (!ep->ok || !av_div(left, right, &left)) { ep->ok = 0; break; }
        } else if (ep_is_implicit_mul(ep->s, ep->p)) {
            AVal right = ep_pow(ep);
            if (!ep->ok || !av_mul(left, right, &left)) { ep->ok = 0; break; }
        } else break;
    }
    return left;
}

static AVal ep_add(EParser *ep) {
    AVal left = ep_mul(ep);
    while (ep->ok) {
        ep_ws(ep);
        size_t adv = 0;
        if (ep->s[ep->p] == '+') {
            ep->p++;
            AVal right = ep_mul(ep);
            if (!ep->ok || !av_add(left, right, &left)) { ep->ok = 0; break; }
        } else if (ep_peek_minus(ep->s, ep->p, &adv)) {
            ep->p += adv;
            AVal right = ep_mul(ep);
            if (!ep->ok || !av_sub(left, right, &left)) { ep->ok = 0; break; }
        } else break;
    }
    return left;
}

static int eval_av_const(const char *s, AVal *out) {
    if (!s || !*s) return 0;
    EParser ep = { s, 0, {0, 0, 0}, { av_int(0), av_int(0), av_int(0) }, 1, 0 };
    AVal v = ep_add(&ep);
    ep_ws(&ep);
    if (!ep.ok || ep.s[ep.p] != 0) return 0;
    *out = av_norm(v);
    return 1;
}

int exact_eval_expr(const char *expr, const char *xs, const char *ys, const char *zs, ExactVal *out) {
    if (!out) return 0;
    memset(out, 0, sizeof *out);
    if (!expr || !*expr) return 0;

    EParser ep = { expr, 0, {0, 0, 0}, { av_int(0), av_int(0), av_int(0) }, 1, 0 };
    if (xs && *xs && eval_av_const(xs, &ep.vars[0])) ep.has_v[0] = 1;
    if (ys && *ys && eval_av_const(ys, &ep.vars[1])) ep.has_v[1] = 1;
    if (zs && *zs && eval_av_const(zs, &ep.vars[2])) ep.has_v[2] = 1;

    AVal v = ep_add(&ep);
    ep_ws(&ep);
    if (!ep.ok || ep.s[ep.p] != 0) return 0;
    v = av_norm(v);

    double dv = av_to_double(v);
    if (!isfinite(dv)) return 0;
    if (fabs(dv) < 1e-15 && v.kind == AK_RAT && v.r0.p == 0) dv = 0.0;

    out->ok = 1;
    out->is_rational = (v.kind == AK_RAT);
    if (out->is_rational) out->rat = v.r0;
    out->val = dv;
    av_fmt(v, out->exact, sizeof out->exact);
    snprintf(out->approx, sizeof out->approx, "%.15g", dv == 0.0 ? 0.0 : dv);
    return 1;
}

/* ==================== Exact Constant Recognition (for verified symbolic results) ==================== */

int exact_recognize_const(double v, char *sym, size_t cap, int *is_rational) {
    if (!isfinite(v) || !sym || cap < 16) return 0;
    if (fabs(v) < 1e-13) { strcpy(sym, "0"); if (is_rational) *is_rational = 1; return 1; }
    double scale = fmax(1.0, fabs(v));

    double ri = round(v);
    if (fabs(ri) <= 1e9 && fabs(v - ri) <= 1e-12 * scale) {
        snprintf(sym, cap, "%.0f", ri == 0.0 ? 0.0 : ri);
        if (is_rational) *is_rational = 1;
        return 1;
    }
    for (int q = 2; q <= 240; q++) {
        double p = round(v * q);
        if (fabs(p) <= 10000.0 && fabs(v - p / q) <= 1e-12 * scale) {
            ERat r;
            if (erat_make((int64_t)p, (int64_t)q, &r)) {
                erat_fmt(r, sym, cap);
                if (is_rational) *is_rational = 1;
                return 1;
            }
        }
    }
    static const struct { double val; const char *name; } known[] = {
        { EV_E,                             "e" },
        { -EV_E,                            "-e" },
        { 1.0 / EV_E,                       "1/e" },
        { EV_E * EV_E,                      "e^2" },
        { EV_E - 1.0,                       "e - 1" },
        { EV_E - 2.0,                       "e - 2" },
        { 1.0 / EV_E - 1.0,                 "1/e - 1" },
        { EV_PI,                            "pi" },
        { -EV_PI,                           "-pi" },
        { EV_PI / 2.0,                      "pi/2" },
        { -EV_PI / 2.0,                     "-pi/2" },
        { EV_PI / 3.0,                      "pi/3" },
        { -EV_PI / 3.0,                     "-pi/3" },
        { EV_PI / 4.0,                      "pi/4" },
        { -EV_PI / 4.0,                     "-pi/4" },
        { EV_PI / 6.0,                      "pi/6" },
        { -EV_PI / 6.0,                     "-pi/6" },
        { 2.0 * EV_PI,                      "2*pi" },
        { EV_PI * EV_PI / 6.0,              "pi^2/6" },
        { -EV_PI * EV_PI / 6.0,             "-pi^2/6" },
        { EV_PI * EV_PI / 12.0,             "pi^2/12" },
        { -EV_PI * EV_PI / 12.0,            "-pi^2/12" },
        { EV_PI * EV_PI / 8.0,              "pi^2/8" },
        { EV_PI * EV_PI * EV_PI * EV_PI / 90.0, "pi^4/90" },
        { 0.69314718055994530942,           "ln(2)" },
        { -0.69314718055994530942,          "-ln(2)" },
        { 1.41421356237309504880,           "sqrt(2)" },
        { -1.41421356237309504880,          "-sqrt(2)" },
        { 0.70710678118654752440,           "sqrt(2)/2" },
        { -0.70710678118654752440,          "-sqrt(2)/2" },
        { 1.73205080756887729353,           "sqrt(3)" },
        { -1.73205080756887729353,          "-sqrt(3)" },
        { 0.86602540378443864676,           "sqrt(3)/2" },
        { -0.86602540378443864676,          "-sqrt(3)/2" },
        { 1.61803398874989484820,           "(1+sqrt(5))/2" },
        { 1.20205690315959428540,           "zeta(3)" }
    };
    for (size_t i = 0; i < sizeof known / sizeof *known; i++) {
        if (fabs(v - known[i].val) <= 1e-11 * fmax(1.0, fabs(known[i].val))) {
            snprintf(sym, cap, "%s", known[i].name);
            if (is_rational) *is_rational = 0;
            return 1;
        }
    }
    return 0;
}

/* ==================== Exact Complex Evaluator (Gaussian Rationals & Exact Special Angles) ==================== */

typedef struct { AVal re, im; } CVal;

static CVal cv_real(AVal r) { CVal c = { r, av_int(0) }; return c; }
static int cv_is_zero(CVal c) { return c.re.kind == AK_RAT && c.re.r0.p == 0 && c.im.kind == AK_RAT && c.im.r0.p == 0; }

static int cv_add(CVal a, CVal b, CVal *out) {
    return av_add(a.re, b.re, &out->re) && av_add(a.im, b.im, &out->im);
}
static int cv_sub(CVal a, CVal b, CVal *out) {
    return av_sub(a.re, b.re, &out->re) && av_sub(a.im, b.im, &out->im);
}
static int cv_mul(CVal a, CVal b, CVal *out) {
    AVal t1, t2, t3, t4;
    if (!av_mul(a.re, b.re, &t1) || !av_mul(a.im, b.im, &t2) || !av_sub(t1, t2, &out->re)) return 0;
    if (!av_mul(a.re, b.im, &t3) || !av_mul(a.im, b.re, &t4) || !av_add(t3, t4, &out->im)) return 0;
    return 1;
}
static int cv_div(CVal a, CVal b, CVal *out) {
    AVal r2, i2, denom, t1, t2, t3, t4, num_r, num_i;
    if (!av_mul(b.re, b.re, &r2) || !av_mul(b.im, b.im, &i2) || !av_add(r2, i2, &denom)) return 0;
    if (denom.kind == AK_RAT && denom.r0.p == 0) return 0;
    if (!av_mul(a.re, b.re, &t1) || !av_mul(a.im, b.im, &t2) || !av_add(t1, t2, &num_r)) return 0;
    if (!av_mul(a.im, b.re, &t3) || !av_mul(a.re, b.im, &t4) || !av_sub(t3, t4, &num_i)) return 0;
    return av_div(num_r, denom, &out->re) && av_div(num_i, denom, &out->im);
}
static int cv_pow_int(CVal a, int64_t e, CVal *out) {
    if (e == 0) { if (cv_is_zero(a)) return 0; *out = cv_real(av_int(1)); return 1; }
    if (e < 0) {
        if (e < -16) return 0;
        CVal pos; if (!cv_pow_int(a, -e, &pos)) return 0;
        return cv_div(cv_real(av_int(1)), pos, out);
    }
    if (e > 16) return 0;
    CVal res = cv_real(av_int(1)), base = a;
    int64_t k = e;
    while (k > 0) {
        if (k & 1) { if (!cv_mul(res, base, &res)) return 0; }
        k >>= 1;
        if (k > 0 && !cv_mul(base, base, &base)) return 0;
    }
    *out = res;
    return 1;
}

typedef struct {
    const char *s;
    size_t p;
    int has_z;
    CVal z;
    int ok;
    int depth;
} CParserEx;

static void cp_ws(CParserEx *cp) {
    while (cp->s[cp->p] == ' ' || cp->s[cp->p] == '\t' || cp->s[cp->p] == '\r' || cp->s[cp->p] == '\n') cp->p++;
}

static CVal cp_add(CParserEx *cp);
static CVal cp_unary(CParserEx *cp);

static CVal cp_call(CParserEx *cp, const char *fn, CVal a, CVal b, int nargs) {
    CVal z0 = cv_real(av_int(0));
    if (nargs == 1) {
        if (!strcmp(fn, "re") || !strcmp(fn, "real")) return cv_real(a.re);
        if (!strcmp(fn, "im") || !strcmp(fn, "imag")) return cv_real(a.im);
        if (!strcmp(fn, "conj")) {
            CVal r = a; if (!av_neg(r.im, &r.im)) cp->ok = 0; return r;
        }
        if (!strcmp(fn, "abs") || !strcmp(fn, "mod")) {
            AVal r2, i2, s, rt;
            if (av_mul(a.re, a.re, &r2) && av_mul(a.im, a.im, &i2) && av_add(r2, i2, &s) &&
                av_pow(s, av_rat((ERat){1, 2}), &rt))
                return cv_real(rt);
            cp->ok = 0; return z0;
        }
        if (!strcmp(fn, "exp")) {
            /* exp(0 + (p/q)*pi*i) = cos(p*pi/q) + i*sin(p*pi/q) */
            if (a.re.kind == AK_RAT && a.re.r0.p == 0 && (a.im.kind == AK_PI || (a.im.kind == AK_RAT && a.im.r0.p == 0))) {
                ERat m = (a.im.kind == AK_PI && a.im.r0.p == 0) ? a.im.r1 : (ERat){0, 1};
                if (a.im.kind == AK_PI && a.im.r0.p != 0) { cp->ok = 0; return z0; }
                AVal cs, sn;
                if (exact_trig_pi("cos", m, &cs) && exact_trig_pi("sin", m, &sn)) return (CVal){ cs, sn };
            }
            if (a.im.kind == AK_RAT && a.im.r0.p == 0) {
                AVal er;
                EParser dummy = { "", 0, {0,0,0}, {av_int(0),av_int(0),av_int(0)}, 1, 0 };
                er = ep_call(&dummy, "exp", &a.re, 1);
                if (dummy.ok) return cv_real(er);
            }
            cp->ok = 0; return z0;
        }
        if (!strcmp(fn, "ln") || !strcmp(fn, "log")) {
            /* ln(-r) = ln(r) + pi*i; ln(r*i) = ln(r) + (pi/2)*i; ln(-r*i) = ln(r) - (pi/2)*i */
            if (a.im.kind == AK_RAT && a.im.r0.p == 0 && a.re.kind == AK_RAT && a.re.r0.p != 0) {
                int neg = a.re.r0.p < 0;
                ERat ar = { neg ? -a.re.r0.p : a.re.r0.p, a.re.r0.q };
                AVal lr = av_int(0);
                EParser dummy = { "", 0, {0,0,0}, {av_int(0),av_int(0),av_int(0)}, 1, 0 };
                AVal arg = av_rat(ar);
                lr = ep_call(&dummy, "ln", &arg, 1);
                if (dummy.ok) {
                    AVal im = neg ? (AVal){AK_PI, {0, 1}, {1, 1}, 1} : av_int(0);
                    return (CVal){ lr, im };
                }
            } else if (a.re.kind == AK_RAT && a.re.r0.p == 0 && a.im.kind == AK_RAT && a.im.r0.p != 0) {
                int neg = a.im.r0.p < 0;
                ERat ai = { neg ? -a.im.r0.p : a.im.r0.p, a.im.r0.q };
                EParser dummy = { "", 0, {0,0,0}, {av_int(0),av_int(0),av_int(0)}, 1, 0 };
                AVal arg = av_rat(ai);
                AVal lr = ep_call(&dummy, "ln", &arg, 1);
                if (dummy.ok) {
                    AVal im = (AVal){AK_PI, {0, 1}, {neg ? -1 : 1, 2}, 1};
                    return (CVal){ lr, im };
                }
            }
            cp->ok = 0; return z0;
        }
        if (!strcmp(fn, "sqrt")) {
            if (a.im.kind == AK_RAT && a.im.r0.p == 0 && a.re.kind == AK_RAT) {
                int neg = a.re.r0.p < 0;
                ERat ar = { neg ? -a.re.r0.p : a.re.r0.p, a.re.r0.q };
                AVal rt;
                if (av_pow(av_rat(ar), av_rat((ERat){1, 2}), &rt))
                    return neg ? (CVal){ av_int(0), rt } : cv_real(rt);
            }
            cp->ok = 0; return z0;
        }
        if (!strcmp(fn, "rad") && a.im.kind == AK_RAT && a.im.r0.p == 0) {
            EParser dummy = { "", 0, {0,0,0}, {av_int(0),av_int(0),av_int(0)}, 1, 0 };
            AVal r = ep_call(&dummy, "rad", &a.re, 1);
            if (dummy.ok) return cv_real(r);
        }
    } else if (nargs == 2) {
        if (!strcmp(fn, "polar") && a.im.kind == AK_RAT && a.im.r0.p == 0 && b.im.kind == AK_RAT && b.im.r0.p == 0) {
            if (b.re.kind == AK_PI && b.re.r0.p == 0) {
                AVal cs, sn, rr, ii;
                if (exact_trig_pi("cos", b.re.r1, &cs) && exact_trig_pi("sin", b.re.r1, &sn) &&
                    av_mul(a.re, cs, &rr) && av_mul(a.re, sn, &ii))
                    return (CVal){ rr, ii };
            }
        }
        if (!strcmp(fn, "pow") && b.im.kind == AK_RAT && b.im.r0.p == 0 && b.re.kind == AK_RAT && b.re.r0.q == 1) {
            CVal res;
            if (cv_pow_int(a, b.re.r0.p, &res)) return res;
        }
    }
    cp->ok = 0;
    return z0;
}

static CVal cp_atom(CParserEx *cp) {
    cp_ws(cp);
    const char *s = cp->s;
    size_t p = cp->p;
    CVal z0 = cv_real(av_int(0));
    if (!cp->ok || !s[p] || ++cp->depth > 64) { cp->ok = 0; return z0; }

    if (s[p] == '(') {
        cp->p++;
        CVal v = cp_add(cp);
        cp_ws(cp);
        if (cp->s[cp->p] == ')') cp->p++; else cp->ok = 0;
        cp->depth--;
        return v;
    }
    if (isdigit((unsigned char)s[p]) || (s[p] == '.' && isdigit((unsigned char)s[p + 1]))) {
        const char *end = NULL;
        ERat r;
        if (!parse_dec_rat(s + p, &end, &r)) { cp->ok = 0; cp->depth--; return z0; }
        cp->p = (size_t)(end - s);
        cp->depth--;
        return cv_real(av_rat(r));
    }
    if ((unsigned char)s[p] == 0xCF && (unsigned char)s[p + 1] == 0x80) {
        cp->p += 2; cp->depth--;
        return cv_real((AVal){AK_PI, {0, 1}, {1, 1}, 1});
    }
    if (isalpha((unsigned char)s[p])) {
        size_t st = p;
        while (isalnum((unsigned char)s[p])) p++;
        char id[32];
        size_t len = p - st;
        if (len >= sizeof id) { cp->ok = 0; cp->depth--; return z0; }
        for (size_t i = 0; i < len; i++) id[i] = (char)tolower((unsigned char)s[st + i]);
        id[len] = 0;
        cp->p = p;
        cp_ws(cp);
        if (cp->s[cp->p] == '(') {
            cp->p++;
            CVal a = cp_add(cp), b = z0; int nargs = 1;
            cp_ws(cp);
            if (cp->s[cp->p] == ',') { cp->p++; b = cp_add(cp); nargs = 2; cp_ws(cp); }
            if (cp->s[cp->p] == ')') cp->p++; else cp->ok = 0;
            CVal res = cp->ok ? cp_call(cp, id, a, b, nargs) : z0;
            cp->depth--;
            return res;
        }
        cp->depth--;
        if (!strcmp(id, "i"))   return (CVal){ av_int(0), av_int(1) };
        if (!strcmp(id, "pi"))  return cv_real((AVal){AK_PI, {0, 1}, {1, 1}, 1});
        if (!strcmp(id, "tau")) return cv_real((AVal){AK_PI, {0, 1}, {2, 1}, 1});
        if (!strcmp(id, "e"))   return cv_real((AVal){AK_E,  {0, 1}, {1, 1}, 1});
        if (!strcmp(id, "z") && cp->has_z) return cp->z;
        cp->ok = 0;
        return z0;
    }
    cp->ok = 0;
    cp->depth--;
    return z0;
}

static CVal cp_pow(CParserEx *cp) {
    CVal base = cp_atom(cp);
    if (!cp->ok) return base;
    cp_ws(cp);
    if (cp->s[cp->p] == '^') {
        cp->p++;
        CVal ex = cp_unary(cp);
        if (!cp->ok) return base;
        if (ex.im.kind == AK_RAT && ex.im.r0.p == 0 && ex.re.kind == AK_RAT && ex.re.r0.q == 1) {
            CVal r;
            if (cv_pow_int(base, ex.re.r0.p, &r)) return r;
        }
        cp->ok = 0;
    }
    return base;
}

static CVal cp_unary(CParserEx *cp) {
    cp_ws(cp);
    size_t adv = 0;
    if (ep_peek_minus(cp->s, cp->p, &adv)) {
        cp->p += adv;
        CVal v = cp_unary(cp);
        if (!cp->ok || !av_neg(v.re, &v.re) || !av_neg(v.im, &v.im)) { cp->ok = 0; return v; }
        return v;
    }
    if (cp->s[cp->p] == '+') { cp->p++; return cp_unary(cp); }
    return cp_pow(cp);
}

static CVal cp_mul(CParserEx *cp) {
    CVal left = cp_unary(cp);
    while (cp->ok) {
        cp_ws(cp);
        size_t adv = 0;
        if (ep_peek_mul(cp->s, cp->p, &adv)) {
            cp->p += adv;
            CVal right = cp_unary(cp);
            if (!cp->ok || !cv_mul(left, right, &left)) { cp->ok = 0; break; }
        } else if (ep_peek_div(cp->s, cp->p, &adv)) {
            cp->p += adv;
            CVal right = cp_unary(cp);
            if (!cp->ok || !cv_div(left, right, &left)) { cp->ok = 0; break; }
        } else if (ep_is_implicit_mul(cp->s, cp->p)) {
            CVal right = cp_pow(cp);
            if (!cp->ok || !cv_mul(left, right, &left)) { cp->ok = 0; break; }
        } else break;
    }
    return left;
}

static CVal cp_add(CParserEx *cp) {
    CVal left = cp_mul(cp);
    while (cp->ok) {
        cp_ws(cp);
        size_t adv = 0;
        if (cp->s[cp->p] == '+') {
            cp->p++;
            CVal right = cp_mul(cp);
            if (!cp->ok || !cv_add(left, right, &left)) { cp->ok = 0; break; }
        } else if (ep_peek_minus(cp->s, cp->p, &adv)) {
            cp->p += adv;
            CVal right = cp_mul(cp);
            if (!cp->ok || !cv_sub(left, right, &left)) { cp->ok = 0; break; }
        } else break;
    }
    return left;
}

static void fmt_complex_av(CVal v, char *buf, size_t cap) {
    v.re = av_norm(v.re);
    v.im = av_norm(v.im);
    int re_zero = (v.re.kind == AK_RAT && v.re.r0.p == 0);
    int im_zero = (v.im.kind == AK_RAT && v.im.r0.p == 0);
    if (im_zero) { av_fmt(v.re, buf, cap); return; }

    char rs[112] = {0}, is[112] = {0};
    if (!re_zero) av_fmt(v.re, rs, sizeof rs);

    double idv = av_to_double(v.im);
    int ineg = (idv < 0);
    AVal aim = v.im;
    if (ineg) av_neg(aim, &aim);
    int is_one = (aim.kind == AK_RAT && aim.r0.p == 1 && aim.r0.q == 1);
    if (!is_one) av_fmt(aim, is, sizeof is);
    int need_paren = (!is_one && (strchr(is, ' ') || strchr(is, '/')));

    if (re_zero) {
        if (is_one) snprintf(buf, cap, "%si", ineg ? "-" : "");
        else if (need_paren) snprintf(buf, cap, "%s(%s)*i", ineg ? "-" : "", is);
        else snprintf(buf, cap, "%s%s*i", ineg ? "-" : "", is);
    } else {
        if (is_one) snprintf(buf, cap, "%s %c i", rs, ineg ? '-' : '+');
        else if (need_paren) snprintf(buf, cap, "%s %c (%s)*i", rs, ineg ? '-' : '+', is);
        else snprintf(buf, cap, "%s %c %s*i", rs, ineg ? '-' : '+', is);
    }
}

int exact_eval_complex(const char *expr, const char *z_s, ExactComplex *out) {
    if (!out) return 0;
    memset(out, 0, sizeof *out);
    if (!expr || !*expr) return 0;

    CParserEx cp = { expr, 0, 0, cv_real(av_int(0)), 1, 0 };
    if (z_s && *z_s) {
        CParserEx zp = { z_s, 0, 0, cv_real(av_int(0)), 1, 0 };
        CVal zv = cp_add(&zp);
        cp_ws(&zp);
        if (zp.ok && zp.s[zp.p] == 0) { cp.has_z = 1; cp.z = zv; }
    }
    CVal v = cp_add(&cp);
    cp_ws(&cp);
    if (!cp.ok || cp.s[cp.p] != 0) return 0;
    v.re = av_norm(v.re);
    v.im = av_norm(v.im);

    out->ok = 1;
    out->is_rational = (v.re.kind == AK_RAT && v.im.kind == AK_RAT);
    out->re = av_to_double(v.re);
    out->im = av_to_double(v.im);
    fmt_complex_av(v, out->exact, sizeof out->exact);

    /* Exact modulus sqrt(re^2 + im^2) when re, im are rational */
    if (out->is_rational) {
        ERat r2, i2, s;
        int is_r = 0;
        if (erat_mul(v.re.r0, v.re.r0, &r2) && erat_mul(v.im.r0, v.im.r0, &i2) && erat_add(r2, i2, &s))
            exact_simplify_sqrt_rat(s, out->mod_exact, sizeof out->mod_exact, &is_r);
    }
    /* Exact argument for special angles */
    if (!(v.re.kind == AK_RAT && v.re.r0.p == 0 && v.im.kind == AK_RAT && v.im.r0.p == 0)) {
        double ang = atan2(out->im, out->re);
        double ratio = ang / EV_PI;
        static const struct { int p, q; const char *lbl; } sp_ang[] = {
            {0, 1, "0"}, {1, 6, "pi/6"}, {-1, 6, "-pi/6"}, {1, 4, "pi/4"}, {-1, 4, "-pi/4"},
            {1, 3, "pi/3"}, {-1, 3, "-pi/3"}, {1, 2, "pi/2"}, {-1, 2, "-pi/2"},
            {2, 3, "2*pi/3"}, {-2, 3, "-2*pi/3"}, {3, 4, "3*pi/4"}, {-3, 4, "-3*pi/4"},
            {5, 6, "5*pi/6"}, {-5, 6, "-5*pi/6"}, {1, 1, "pi"}, {-1, 1, "-pi"}
        };
        for (size_t i = 0; i < sizeof sp_ang / sizeof *sp_ang; i++) {
            if (fabs(ratio - (double)sp_ang[i].p / (double)sp_ang[i].q) < 1e-12) {
                snprintf(out->arg_exact, sizeof out->arg_exact, "%s", sp_ang[i].lbl);
                break;
            }
        }
    }
    return 1;
}
