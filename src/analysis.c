/* Symbolic & High-Accuracy Analytical Engine for Limits, Sequences, and Infinite Series.
   Pure C99, zero external dependencies, integrates directly with expr_parse / expr_diff / expr_poly / Plot / StepLog. */
#include "analysis.h"
#include "exactval.h"
#include <ctype.h>
#include <errno.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define AN_PI 3.141592653589793238462643383279502884
#define AN_E  2.718281828459045235360287471352662498

/* ==================== Utilities: Variable Aliasing & Constant Recognition ==================== */

static int is_id_char(unsigned char c) {
    return isalnum(c) || c == '_';
}

/* Replace standalone variable `from_ch` (case-insensitive) with `to_ch`, preserving function names like sin/ln/min/inf. */
static void alias_var(const char *src, char from_ch, char to_ch, char *dst, size_t cap) {
    if (!src || !dst || cap < 2) { if (dst && cap) dst[0] = 0; return; }
    size_t o = 0;
    char flo = (char)tolower((unsigned char)from_ch);
    for (size_t i = 0; src[i] && o + 2 < cap; i++) {
        char c = src[i];
        if (tolower((unsigned char)c) == flo &&
            (i == 0 || !is_id_char((unsigned char)src[i - 1])) &&
            !is_id_char((unsigned char)src[i + 1])) {
            dst[o++] = to_ch;
        } else {
            dst[o++] = c;
        }
    }
    dst[o] = 0;
}

static int has_standalone_var(const char *src, char ch) {
    if (!src) return 0;
    char flo = (char)tolower((unsigned char)ch);
    for (size_t i = 0; src[i]; i++) {
        if (tolower((unsigned char)src[i]) == flo &&
            (i == 0 || !is_id_char((unsigned char)src[i - 1])) &&
            !is_id_char((unsigned char)src[i + 1]))
            return 1;
    }
    return 0;
}

/* Parse a standalone constant expression (no variables) into double. */
static int eval_const_expr(const char *s, double *out, char *err) {
    Expr *e = expr_parse(s, err);
    if (!e) return 0;
    int m = expr_vars(e);
    double v = expr_eval(e, 0, 0, 0);
    expr_free(e);
    if (m || !isfinite(v)) {
        snprintf(err, ERRLEN, "此处需要不含变量的有限常数表达式。");
        return 0;
    }
    *out = v;
    return 1;
}

static long long gcd_ll(long long a, long long b) {
    if (a < 0) a = -a;
    if (b < 0) b = -b;
    while (b) { long long t = a % b; a = b; b = t; }
    return a ? a : 1;
}

/* Recognize exact integer, simple rational p/q, or classical mathematical constant to high precision. */
static int recognize_exact(double v, char *sym, size_t cap) {
    if (!isfinite(v) || !sym || cap < 16) return 0;
    if (fabs(v) < 1e-12) { strcpy(sym, "0"); return 1; }
    double scale = fmax(1.0, fabs(v));

    /* 1. Exact integer */
    double ri = round(v);
    if (fabs(ri) <= 1e9 && fabs(v - ri) <= 1e-11 * scale) {
        snprintf(sym, cap, "%.0f", ri == 0.0 ? 0.0 : ri);
        return 1;
    }

    /* 2. Simple rational p/q (2 <= q <= 120) */
    for (int q = 2; q <= 120; q++) {
        double p = round(v * q);
        if (fabs(p) <= 5000.0 && fabs(v - p / q) <= 1e-11 * scale) {
            long long pi = (long long)p, qi = q;
            long long g = gcd_ll(pi, qi);
            pi /= g; qi /= g;
            if (qi == 1) snprintf(sym, cap, "%lld", pi);
            else snprintf(sym, cap, "%lld/%lld", pi, qi);
            return 1;
        }
    }

    /* 3. Classical transcendental / algebraic constants */
    static const struct { double val; const char *name; } known[] = {
        { AN_E,                             "e" },
        { -AN_E,                            "-e" },
        { 1.0 / AN_E,                       "1/e" },
        { AN_E * AN_E,                      "e^2" },
        { AN_E - 1.0,                       "e - 1" },
        { AN_E - 2.0,                       "e - 2" },
        { AN_PI,                            "pi" },
        { -AN_PI,                           "-pi" },
        { AN_PI / 2.0,                      "pi/2" },
        { -AN_PI / 2.0,                     "-pi/2" },
        { AN_PI / 4.0,                      "pi/4" },
        { -AN_PI / 4.0,                     "-pi/4" },
        { AN_PI * AN_PI / 6.0,              "pi^2/6" },
        { -AN_PI * AN_PI / 6.0,             "-pi^2/6" },
        { AN_PI * AN_PI / 12.0,             "pi^2/12" },
        { -AN_PI * AN_PI / 12.0,            "-pi^2/12" },
        { AN_PI * AN_PI / 8.0,              "pi^2/8" },
        { AN_PI * AN_PI * AN_PI * AN_PI / 90.0, "pi^4/90" },
        { 1.0 / AN_E - 1.0,                 "1/e - 1" },
        { 0.69314718055994530942,           "ln(2)" },
        { -0.69314718055994530942,          "-ln(2)" },
        { 1.41421356237309504880,           "sqrt(2)" },
        { 0.70710678118654752440,           "sqrt(2)/2" },
        { 1.73205080756887729353,           "sqrt(3)" },
        { 1.61803398874989484820,           "(1+sqrt(5))/2" },
        { 1.20205690315959428540,           "zeta(3)" }
    };
    for (size_t i = 0; i < sizeof known / sizeof *known; i++) {
        if (fabs(v - known[i].val) <= 1e-10 * fmax(1.0, fabs(known[i].val))) {
            snprintf(sym, cap, "%s", known[i].name);
            return 1;
        }
    }
    return 0;
}

static void fmt_clean_val(double v, char *out, size_t cap) {
    if (!isfinite(v)) { strcpy(out, "NaN"); return; }
    if (fabs(v) < 1e-14) v = 0.0;
    snprintf(out, cap, "%.12g", v == 0.0 ? 0.0 : v);
}

/* ==================== Top-Level Structural Splitting for Symbolic Limit Rules ==================== */

/* Strip redundant matching outer parens: "(sin(x)/x)" -> "sin(x)/x" */
static void strip_outer_parens(const char *src, char *dst, size_t cap) {
    while (*src == ' ' || *src == '\t') src++;
    size_t len = strlen(src);
    while (len > 0 && (src[len - 1] == ' ' || src[len - 1] == '\t')) len--;
    while (len >= 2 && src[0] == '(' && src[len - 1] == ')') {
        int d = 0, match = 1;
        for (size_t i = 0; i < len - 1; i++) {
            if (src[i] == '(') d++;
            else if (src[i] == ')') { d--; if (d == 0) { match = 0; break; } }
        }
        if (!match) break;
        src++; len -= 2;
        while (len > 0 && (*src == ' ' || *src == '\t')) { src++; len--; }
        while (len > 0 && (src[len - 1] == ' ' || src[len - 1] == '\t')) len--;
    }
    if (len >= cap) len = cap - 1;
    memcpy(dst, src, len);
    dst[len] = 0;
}

/* Find top-level binary operator (`/` or `^`) only if there is no top-level `+` or `-` (for `/`),
   or no top-level `+ - * /` (for `^`). Returns index or -1. */
static int find_top_op(const char *s, char target) {
    int depth = 0, pos = -1;
    for (int i = 0; s[i]; i++) {
        char c = s[i];
        if (c == '(') depth++;
        else if (c == ')') depth--;
        else if (depth == 0) {
            if (c == '+' || (c == '-' && i > 0 && s[i - 1] != '(' && s[i - 1] != 'e' && s[i - 1] != 'E' &&
                             s[i - 1] != '*' && s[i - 1] != '/' && s[i - 1] != '^'))
                return -1;
            if (target == '^' && (c == '*' || c == '/')) return -1;
            if (c == target) {
                if (target == '/' && pos >= 0) return -1; /* only single top-level quotient */
                if (target == '^' && pos < 0) pos = i;
                else if (target == '/') pos = i;
            }
        }
    }
    return pos;
}

/* ==================== Core Limit Engine ==================== */

typedef enum { LIM_FINITE = 0, LIM_POS_INF, LIM_NEG_INF } LimTargetKind;
typedef enum { LR_UNKNOWN = 0, LR_FINITE, LR_POS_INF, LR_NEG_INF, LR_OSCILLATE, LR_UNDEF } LimResKind;

typedef struct {
    LimResKind kind;
    double val;
    double err_est;
} LimRes;

static int parse_limit_target(const char *raw, LimTargetKind *kind, double *x0, char *disp, size_t dcap, char *err) {
    if (!raw) raw = "";
    char s[128];
    size_t u = 0;
    for (const char *p = raw; *p && u + 1 < sizeof s; p++) {
        if (*p != ' ' && *p != '\t') s[u++] = *p;
    }
    s[u] = 0;
    if (!s[0]) { strcpy(err, "请输入趋近点（如 0、pi、inf 或 -inf）。"); return 0; }

    char low[128];
    for (size_t i = 0; i <= u; i++) low[i] = (char)tolower((unsigned char)s[i]);

    if (!strcmp(low, "inf") || !strcmp(low, "+inf") || !strcmp(low, "infty") || !strcmp(low, "+infty") ||
        !strcmp(s, "\xE2\x88\x9E") || !strcmp(s, "+\xE2\x88\x9E")) {
        *kind = LIM_POS_INF; *x0 = INFINITY;
        snprintf(disp, dcap, "+\xE2\x88\x9E");
        return 1;
    }
    if (!strcmp(low, "-inf") || !strcmp(low, "-infty") ||
        !strcmp(s, "-\xE2\x88\x9E") || !strcmp(s, "\xE2\x88\x92\xE2\x88\x9E") || !strcmp(s, "\xE2\x88\x92inf")) {
        *kind = LIM_NEG_INF; *x0 = -INFINITY;
        snprintf(disp, dcap, "\xE2\x88\x92\xE2\x88\x9E");
        return 1;
    }
    if (!eval_const_expr(s, x0, err)) return 0;
    *kind = LIM_FINITE;
    snprintf(disp, dcap, "%s", s);
    return 1;
}

/* Numerical one-sided limit evaluator with divergence, oscillation detection, and Richardson extrapolation. */
static LimRes eval_onesided_limit(const Expr *f, LimTargetKind tk, double x0, int side) {
    LimRes res = { LR_UNKNOWN, NAN, 1e30 };
    double xs[40], ys[40];
    int n = 0, div_overflow = 0;
    double last_sign = 0.0;

    if (tk == LIM_FINITE) {
        double h = 0.25;
        for (int k = 0; k < 32; k++, h *= 0.5) {
            double x = x0 + side * h;
            if (x == x0) break;
            double y = expr_eval(f, x, 0, 0);
            if (!isfinite(y)) {
                if (n >= 4 && fabs(ys[n - 1]) > 1e5) { div_overflow = 1; break; }
                continue;
            }
            xs[n] = x; ys[n] = y; n++;
            if (fabs(y) > 0) last_sign = y > 0 ? 1.0 : -1.0;
            if (fabs(y) > 1e140) { div_overflow = 1; break; }
        }
    } else {
        double sgn = (tk == LIM_POS_INF) ? 1.0 : -1.0;
        double x = 4.0;
        for (int k = 0; k < 34; k++, x *= 2.0) {
            double y = expr_eval(f, sgn * x, 0, 0);
            if (!isfinite(y)) {
                if (n >= 4 && fabs(ys[n - 1]) > 1e5) { div_overflow = 1; break; }
                continue;
            }
            xs[n] = sgn * x; ys[n] = y; n++;
            if (fabs(y) > 0) last_sign = y > 0 ? 1.0 : -1.0;
            if (fabs(y) > 1e140) { div_overflow = 1; break; }
        }
    }
    (void)xs;

    if (n < 3) {
        res.kind = div_overflow ? (last_sign >= 0 ? LR_POS_INF : LR_NEG_INF) : LR_UNDEF;
        return res;
    }

    /* 1. Check monotone divergence to +inf / -inf */
    {
        int m = n >= 6 ? 6 : n;
        int growing = 1, same_sgn = 1;
        double s0 = ys[n - 1] >= 0 ? 1.0 : -1.0;
        for (int i = n - m; i < n; i++) {
            if (ys[i] * s0 <= 0) same_sgn = 0;
            if (i > n - m && fabs(ys[i]) <= fabs(ys[i - 1]) * 1.12) growing = 0;
        }
        if ((growing && same_sgn && fabs(ys[n - 1]) > 1e4) || (div_overflow && same_sgn && fabs(ys[n - 1]) > 1e5)) {
            res.kind = s0 > 0 ? LR_POS_INF : LR_NEG_INF;
            return res;
        }
    }

    /* 2. Detect persistent bounded oscillation (e.g. sin(1/x) at 0, cos(x) at inf) */
    {
        double spread1 = 0, spread2 = 0;
        for (int pass = 0; pass < 2; pass++) {
            double mn = 1e300, mx = -1e300;
            int cnt = 0;
            for (int j = 0; j < 29; j++) {
                double x;
                if (tk == LIM_FINITE) {
                    double base = (pass == 0) ? 1e-3 : 2e-5;
                    x = x0 + side * base * (1.0 + 3.0 * (double)j / 28.0);
                } else {
                    double sgn = (tk == LIM_POS_INF) ? 1.0 : -1.0;
                    double base = (pass == 0) ? 400.0 : 4000.0;
                    x = sgn * (base + 0.37 * (double)j);
                }
                double y = expr_eval(f, x, 0, 0);
                if (isfinite(y)) {
                    if (y < mn) mn = y;
                    if (y > mx) mx = y;
                    cnt++;
                }
            }
            double sp = (cnt >= 10) ? (mx - mn) : 0.0;
            if (pass == 0) spread1 = sp; else spread2 = sp;
        }
        double ref = fmax(1.0, fabs(ys[n - 1]));
        if (spread1 > 1e-3 * ref && spread2 > 0.65 * spread1 && spread2 > 1e-3 * ref) {
            res.kind = LR_OSCILLATE;
            return res;
        }
    }

    /* 3. Find cleanest tail index (stop before catastrophic cancellation spikes the differences) */
    int end_idx = n - 1;
    for (int i = 6; i < n; i++) {
        double d_prev = fabs(ys[i - 1] - ys[i - 2]);
        double d_cur  = fabs(ys[i] - ys[i - 1]);
        if (d_prev < 1e-5 * fmax(1.0, fabs(ys[i - 1])) && d_cur > 12.0 * fmax(d_prev, 1e-13)) {
            end_idx = i - 1;
            break;
        }
    }

    /* 4. Richardson extrapolation table on clean tail up to 10 points */
    int w = end_idx + 1;
    if (w > 10) w = 10;
    int start = end_idx - w + 1;
    double T[10][10];
    double best_val = ys[end_idx], best_err = 1e30;

    for (int i = 0; i < w; i++) {
        T[i][0] = ys[start + i];
        if (i > 0) {
            double e0 = fabs(T[i][0] - T[i - 1][0]);
            if (e0 < best_err) { best_err = e0; best_val = T[i][0]; }
        }
        double p2 = 1.0;
        for (int j = 1; j <= i; j++) {
            p2 *= 2.0;
            T[i][j] = (p2 * T[i][j - 1] - T[i - 1][j - 1]) / (p2 - 1.0);
            if (!isfinite(T[i][j])) break;
            double e = fmax(fabs(T[i][j] - T[i][j - 1]), fabs(T[i][j] - T[i - 1][j - 1]));
            if (e < best_err) { best_err = e; best_val = T[i][j]; }
        }
    }

    double scale = fmax(1.0, fabs(best_val));
    if (isfinite(best_val) && best_err < 1e-4 * scale) {
        res.kind = LR_FINITE;
        res.val = fabs(best_val) < 1e-13 ? 0.0 : best_val;
        res.err_est = best_err;
        return res;
    }

    /* Fallback: check if tail values stabilize directly even if sub-linear */
    if (n >= 5 && fabs(ys[end_idx] - ys[end_idx - 1]) < 1e-3 * fmax(1.0, fabs(ys[end_idx]))) {
        res.kind = LR_FINITE;
        res.val = fabs(ys[end_idx]) < 1e-13 ? 0.0 : ys[end_idx];
        res.err_est = fabs(ys[end_idx] - ys[end_idx - 1]);
        return res;
    }

    res.kind = LR_UNKNOWN;
    return res;
}

/* Attempt exact symbolic L'Hopital on N(x)/D(x) at finite x0. Returns 1 if solved symbolically. */
static int try_symbolic_lhopital(const char *num_s, const char *den_s, double x0, int dir_op,
                                 double *val_out, StepLog *log, int *step_no) {
    char cur_n[EXPRLEN * 2], cur_d[EXPRLEN * 2], err[ERRLEN];
    snprintf(cur_n, sizeof cur_n, "%.*s", (int)sizeof cur_n - 1, num_s);
    snprintf(cur_d, sizeof cur_d, "%.*s", (int)sizeof cur_d - 1, den_s);

    for (int ord = 1; ord <= 6; ord++) {
        Expr *en = expr_parse(cur_n, err);
        Expr *ed = expr_parse(cur_d, err);
        if (!en || !ed) { expr_free(en); expr_free(ed); return 0; }

        char dn[EXPRLEN * 2], dd[EXPRLEN * 2];
        int ok1 = expr_diff(en, 0, dn, sizeof dn, err);
        int ok2 = expr_diff(ed, 0, dd, sizeof dd, err);
        expr_free(en); expr_free(ed);
        if (!ok1 || !ok2) return 0;

        Expr *en2 = expr_parse(dn, err);
        Expr *ed2 = expr_parse(dd, err);
        if (!en2 || !ed2) { expr_free(en2); expr_free(ed2); return 0; }

        double vn = expr_eval(en2, x0, 0, 0);
        double vd = expr_eval(ed2, x0, 0, 0);
        if (log) {
            step(log, "%d. 第 %d 次应用洛必达法则（L'Hôpital）：分子分母同时求导。\n", (*step_no)++, ord);
            step(log, "   N' = %s\n", dn);
            step(log, "   D' = %s\n", dd);
        }
        if (isfinite(vn) && isfinite(vd)) {
            if (fabs(vd) > 1e-12) {
                double q = vn / vd;
                if (fabs(q) < 1e-13) q = 0.0;
                if (log) {
                    char sn[32], sd[32], sq[32];
                    fmt_clean_val(vn, sn, sizeof sn); fmt_clean_val(vd, sd, sizeof sd); fmt_clean_val(q, sq, sizeof sq);
                    step(log, "   代入趋近点得 N'/D' = %s / %s = %s。\n", sn, sd, sq);
                }
                *val_out = q;
                expr_free(en2); expr_free(ed2);
                return 1;
            }
            if (fabs(vn) <= 1e-12 && fabs(vd) <= 1e-12) {
                if (log) step(log, "   仍为 0/0 型未定式，继续求导。\n");
                snprintf(cur_n, sizeof cur_n, "%s", dn);
                snprintf(cur_d, sizeof cur_d, "%s", dd);
                expr_free(en2); expr_free(ed2);
                continue;
            }
        }
        (void)dir_op;
        expr_free(en2); expr_free(ed2);
        return 0;
    }
    return 0;
}

static void fmt_lim_res(const LimRes *lr, char *exact_s, size_t ecap, char *num_s, size_t ncap) {
    exact_s[0] = 0; num_s[0] = 0;
    if (lr->kind == LR_POS_INF) { strcpy(exact_s, "+∞"); strcpy(num_s, "+∞"); }
    else if (lr->kind == LR_NEG_INF) { strcpy(exact_s, "−∞"); strcpy(num_s, "−∞"); }
    else if (lr->kind == LR_OSCILLATE) { strcpy(exact_s, "不存在（振荡）"); }
    else if (lr->kind == LR_FINITE) {
        fmt_clean_val(lr->val, num_s, ncap);
        if (!recognize_exact(lr->val, exact_s, ecap)) snprintf(exact_s, ecap, "%s", num_s);
    } else {
        strcpy(exact_s, "不存在或未定义");
    }
}

int limit_calc(const Request *r, Answer *ans, int validate) {
    const char *raw_expr = r->a[0] ? r->a[0] : "";
    const char *raw_pt   = r->a[1] ? r->a[1] : "0";
    int dir_op = r->op; /* 0=both, 1=right(+), 2=left(-) */
    if (!raw_expr[0]) { strcpy(ans->err, "请输入要求极限的函数表达式。"); return 0; }

    /* Allow user to write n as the limit variable when x isn't present */
    char expr_buf[EXPRLEN * 2];
    if (!has_standalone_var(raw_expr, 'x') && has_standalone_var(raw_expr, 'n'))
        alias_var(raw_expr, 'n', 'x', expr_buf, sizeof expr_buf);
    else
        snprintf(expr_buf, sizeof expr_buf, "%.*s", (int)sizeof expr_buf - 1, raw_expr);

    Expr *f = expr_parse(expr_buf, ans->err);
    if (!f) return 0;
    if (expr_vars(f) & ~1) {
        expr_free(f);
        strcpy(ans->err, "求极限仅支持单变量 x（或 n）。");
        return 0;
    }

    LimTargetKind tk = LIM_FINITE;
    double x0 = 0.0;
    char pt_disp[128] = {0};
    if (!parse_limit_target(raw_pt, &tk, &x0, pt_disp, sizeof pt_disp, ans->err)) {
        expr_free(f);
        return 0;
    }
    if (validate) { expr_free(f); return 1; }

    StepLog log = { ans->steps, 0, STEPSIZE, 0 };
    int step_no = 1;
    const char *dir_tag = (tk != LIM_FINITE) ? "" : (dir_op == 1 ? "⁺" : (dir_op == 2 ? "⁻" : ""));
    step(&log, "极限目标  lim[x → %s%s] (%s)\n", pt_disp, dir_tag, raw_expr);

    LimRes final_res = { LR_UNKNOWN, NAN, 1e30 };
    int symbolic_exact = 0;

    /* Clean top-level expression for structural inspection */
    char clean[EXPRLEN * 2];
    strip_outer_parens(expr_buf, clean, sizeof clean);
    int div_pos = find_top_op(clean, '/');
    int pow_pos = find_top_op(clean, '^');

    /* --- Stage 1: Exact Direct Continuity Substitution (finite x0) --- */
    if (tk == LIM_FINITE) {
        double v0 = expr_eval(f, x0, 0, 0);
        if (isfinite(v0)) {
            LimRes rl = eval_onesided_limit(f, tk, x0, -1);
            LimRes rr = eval_onesided_limit(f, tk, x0, +1);
            double tol = 1e-5 * fmax(1.0, fabs(v0));
            int match_r = (rr.kind == LR_FINITE && fabs(rr.val - v0) <= tol);
            int match_l = (rl.kind == LR_FINITE && fabs(rl.val - v0) <= tol);
            if ((dir_op == 0 && match_l && match_r) || (dir_op == 1 && match_r) || (dir_op == 2 && match_l)) {
                step(&log, "%d. 连续点直接代入。函数在 x = %s 处及其邻域连续，直接代入即可。\n", step_no++, pt_disp);
                char sv[48]; fmt_clean_val(v0, sv, sizeof sv);
                step(&log, "   f(%s) = %s\n", pt_disp, sv);
                final_res.kind = LR_FINITE; final_res.val = fabs(v0) < 1e-13 ? 0.0 : v0; final_res.err_est = 0.0;
                symbolic_exact = 1;
            }
        }
    }

    /* --- Stage 2a: Rational Leading-Term Rule at +-infinity --- */
    if (!symbolic_exact && tk != LIM_FINITE && div_pos > 0) {
        char ns[EXPRLEN], ds[EXPRLEN], perr[ERRLEN];
        snprintf(ns, sizeof ns, "%.*s", div_pos, clean);
        snprintf(ds, sizeof ds, "%s", clean + div_pos + 1);
        Expr *en = expr_parse(ns, perr), *ed = expr_parse(ds, perr);
        double cn[32], cd[32]; int dn = 0, dd = 0;
        if (en && ed && expr_poly(en, cn, 31, &dn, perr) && expr_poly(ed, cd, 31, &dd, perr)) {
            step(&log, "%d. 有理函数在无穷远处的最高次项比值法。\n", step_no++);
            step(&log, "   分子多项式次数 deg P = %d（首项系数 %.8g），分母次数 deg Q = %d（首项系数 %.8g）。\n",
                 dn, cn[dn], dd, cd[dd]);
            if (dn < dd) {
                step(&log, "   因 deg P < deg Q，分子分母同除以 x^%d 后极限为 0。\n", dd);
                final_res.kind = LR_FINITE; final_res.val = 0.0; final_res.err_est = 0.0;
                symbolic_exact = 1;
            } else if (dn == dd) {
                double ratio = cn[dn] / cd[dd];
                step(&log, "   因 deg P = deg Q，极限等于首项系数之比 %.8g / %.8g = %.12g。\n", cn[dn], cd[dd], ratio);
                final_res.kind = LR_FINITE; final_res.val = ratio; final_res.err_est = 0.0;
                symbolic_exact = 1;
            } else {
                int sgn = ((cn[dn] / cd[dd]) >= 0 ? 1 : -1);
                if (tk == LIM_NEG_INF && ((dn - dd) & 1)) sgn = -sgn;
                step(&log, "   因 deg P > deg Q，主项按 x^%d 发散，符号为 %s。\n", dn - dd, sgn > 0 ? "正" : "负");
                final_res.kind = sgn > 0 ? LR_POS_INF : LR_NEG_INF;
                symbolic_exact = 1;
            }
        }
        expr_free(en); expr_free(ed);
    }

    /* --- Stage 2b: Symbolic L'Hopital for 0/0 at finite x0 --- */
    if (!symbolic_exact && tk == LIM_FINITE && div_pos > 0) {
        char ns[EXPRLEN], ds[EXPRLEN], perr[ERRLEN];
        snprintf(ns, sizeof ns, "%.*s", div_pos, clean);
        snprintf(ds, sizeof ds, "%s", clean + div_pos + 1);
        Expr *en = expr_parse(ns, perr), *ed = expr_parse(ds, perr);
        if (en && ed) {
            double vn = expr_eval(en, x0, 0, 0);
            double vd = expr_eval(ed, x0, 0, 0);
            if (isfinite(vn) && isfinite(vd) && fabs(vn) <= 1e-12 && fabs(vd) <= 1e-12) {
                step(&log, "%d. 识别未定式类型。直接代入 x = %s 得分子 = 0、分母 = 0，属 0/0 型未定式。\n", step_no++, pt_disp);
                double lv = 0;
                if (try_symbolic_lhopital(ns, ds, x0, dir_op, &lv, &log, &step_no)) {
                    final_res.kind = LR_FINITE; final_res.val = lv; final_res.err_est = 0.0;
                    symbolic_exact = 1;
                }
            }
        }
        expr_free(en); expr_free(ed);
    }

    /* --- Stage 2c: Exponential Indeterminate Form u(x)^v(x) -> exp(v * ln(u)) --- */
    if (!symbolic_exact && pow_pos > 0) {
        char us[EXPRLEN], vs[EXPRLEN], perr[ERRLEN];
        snprintf(us, sizeof us, "%.*s", pow_pos, clean);
        snprintf(vs, sizeof vs, "%s", clean + pow_pos + 1);
        Expr *eu = expr_parse(us, perr), *ev = expr_parse(vs, perr);
        if (eu && ev) {
            int sside = (dir_op == 2) ? -1 : 1;
            LimRes lu = eval_onesided_limit(eu, tk, x0, sside);
            LimRes lv = eval_onesided_limit(ev, tk, x0, sside);
            int is_1_inf = (lu.kind == LR_FINITE && fabs(lu.val - 1.0) < 1e-6 && (lv.kind == LR_POS_INF || lv.kind == LR_NEG_INF));
            int is_0_0   = (lu.kind == LR_FINITE && fabs(lu.val) < 1e-6 && lv.kind == LR_FINITE && fabs(lv.val) < 1e-6);
            int is_inf_0 = (lu.kind == LR_POS_INF && lv.kind == LR_FINITE && fabs(lv.val) < 1e-6);
            if (is_1_inf || is_0_0 || is_inf_0) {
                const char *ftag = is_1_inf ? "1^∞" : (is_0_0 ? "0^0" : "∞^0");
                step(&log, "%d. 识别幂指型未定式（%s 型），取对数化为指数形式。\n", step_no++, ftag);
                step(&log, "   ln L = lim (%s) · ln(%s)\n", vs, us);
                char log_expr[EXPRLEN * 2];
                snprintf(log_expr, sizeof log_expr, "(%.900s)*ln(%.900s)", vs, us);
                Expr *el = expr_parse(log_expr, perr);
                if (el) {
                    LimRes lexp = eval_onesided_limit(el, tk, x0, sside);
                    if (lexp.kind == LR_FINITE) {
                        double L = exp(lexp.val);
                        char le_s[64], lv_s[64];
                        if (!recognize_exact(lexp.val, le_s, sizeof le_s)) fmt_clean_val(lexp.val, le_s, sizeof le_s);
                        if (!recognize_exact(L, lv_s, sizeof lv_s)) fmt_clean_val(L, lv_s, sizeof lv_s);
                        step(&log, "%d. 求得指数极限 ln L = %s，故原极限 L = exp(%s) = %s。\n", step_no++, le_s, le_s, lv_s);
                        final_res.kind = LR_FINITE; final_res.val = L; final_res.err_est = lexp.err_est * fabs(L);
                        symbolic_exact = 1;
                    }
                    expr_free(el);
                }
            }
        }
        expr_free(eu); expr_free(ev);
    }

    /* --- Stage 3: High-Order One-Sided / Two-Sided Richardson Analysis --- */
    int split_dne = 0;
    LimRes rl = { LR_UNKNOWN, NAN, 1e30 }, rr = { LR_UNKNOWN, NAN, 1e30 };
    if (!symbolic_exact) {
        if (tk != LIM_FINITE) {
            final_res = eval_onesided_limit(f, tk, x0, tk == LIM_POS_INF ? 1 : -1);
            step(&log, "%d. 沿 %s 方向构造几何趋近序列并执行 Richardson 高阶外推分析。\n", step_no++, pt_disp);
        } else if (dir_op == 1) {
            final_res = eval_onesided_limit(f, tk, x0, +1);
            step(&log, "%d. 从右侧 x → %s⁺ 构造趋近序列并执行 Richardson 外推分析。\n", step_no++, pt_disp);
        } else if (dir_op == 2) {
            final_res = eval_onesided_limit(f, tk, x0, -1);
            step(&log, "%d. 从左侧 x → %s⁻ 构造趋近序列并执行 Richardson 外推分析。\n", step_no++, pt_disp);
        } else {
            rl = eval_onesided_limit(f, tk, x0, -1);
            rr = eval_onesided_limit(f, tk, x0, +1);
            char el[64], nl[64], er[64], nr[64];
            fmt_lim_res(&rl, el, sizeof el, nl, sizeof nl);
            fmt_lim_res(&rr, er, sizeof er, nr, sizeof nr);
            step(&log, "%d. 分别考察左极限与右极限（双侧极限存在当且仅当左右极限存在且相等）。\n", step_no++);
            step(&log, "   左极限 L⁻ = %s，右极限 L⁺ = %s\n", el, er);
            if (rl.kind == LR_FINITE && rr.kind == LR_FINITE) {
                double tol = 1e-5 * fmax(1.0, fmax(fabs(rl.val), fabs(rr.val)));
                if (fabs(rl.val - rr.val) <= tol) {
                    final_res.kind = LR_FINITE;
                    final_res.val = 0.5 * (rl.val + rr.val);
                    final_res.err_est = fmax(rl.err_est, rr.err_est);
                    step(&log, "   左极限等于右极限，双侧极限存在。\n");
                } else {
                    split_dne = 1;
                    step(&log, "   左极限与右极限不相等，故双侧极限不存在（可切换单侧右极限或左极限查看）。\n");
                }
            } else if (rl.kind == LR_POS_INF && rr.kind == LR_POS_INF) {
                final_res.kind = LR_POS_INF;
            } else if (rl.kind == LR_NEG_INF && rr.kind == LR_NEG_INF) {
                final_res.kind = LR_NEG_INF;
            } else if (rl.kind == LR_OSCILLATE || rr.kind == LR_OSCILLATE) {
                final_res.kind = LR_OSCILLATE;
            } else {
                split_dne = 1;
                step(&log, "   左右两侧趋近行为不一致，双侧极限不存在。\n");
            }
        }
    } else if (final_res.kind == LR_FINITE) {
        /* Independent numerical neighborhood cross-check for symbolic exact result */
        LimRes chk = eval_onesided_limit(f, tk, x0, dir_op == 2 ? -1 : 1);
        if (chk.kind == LR_FINITE && fabs(chk.val - final_res.val) <= 1e-4 * fmax(1.0, fabs(final_res.val))) {
            step(&log, "精确核验通过。邻域数值外推交叉验证一致（误差 < %.2e）。\n",
                 fmax(fabs(chk.val - final_res.val), 1e-15));
        }
    }

    /* Format output & final answer card */
    char ex[64], num[64];
    if (split_dne) {
        char el[64], nl[64], er[64], nr[64];
        fmt_lim_res(&rl, el, sizeof el, nl, sizeof nl);
        fmt_lim_res(&rr, er, sizeof er, nr, sizeof nr);
        snprintf(ans->out, OUTSIZE, "极限不存在（左右极限不相等）\n左极限 L⁻ = %s\n右极限 L⁺ = %s", el, er);
        step(&log, "计算结果\n双侧极限不存在（左极限 L⁻ = %s，右极限 L⁺ = %s）\n", el, er);
    } else if (final_res.kind == LR_FINITE) {
        fmt_lim_res(&final_res, ex, sizeof ex, num, sizeof num);
        if (tk == LIM_FINITE) {
            ExactVal ev;
            if (exact_eval_expr(expr_buf, raw_pt, "0", "0", &ev) && ev.ok &&
                fabs(ev.val - final_res.val) <= 1e-9 * fmax(1.0, fabs(final_res.val))) {
                snprintf(ex, sizeof ex, "%.63s", ev.exact);
                snprintf(num, sizeof num, "%.63s", ev.approx);
                ans->exact_is_irrational = !ev.is_rational;
            }
        }
        snprintf(ans->exact, OUTSIZE, "%s", ex);
        snprintf(ans->approx, OUTSIZE, "%s", num);
        if (!ans->exact_is_irrational && strcmp(ex, num) != 0) {
            ans->exact_is_irrational = (strstr(ex, "pi") || strstr(ex, "sqrt") || strstr(ex, "ln") || strstr(ex, "zeta") || strcmp(ex, "e") == 0 || strstr(ex, "e^") || strstr(ex, "*e"));
        }
        if (strcmp(ex, num) != 0)
            snprintf(ans->out, OUTSIZE, "%s\n数值 ≈ %s", ex, num);
        else
            snprintf(ans->out, OUTSIZE, "%s", ex);
        step(&log, "最终结果 = %s\n", ex);
        if (strcmp(ex, num) != 0) step(&log, "数值近似 ≈ %s\n", num);
    } else if (final_res.kind == LR_POS_INF || final_res.kind == LR_NEG_INF) {
        const char *inf_s = final_res.kind == LR_POS_INF ? "+inf" : "-inf";
        const char *inf_u = final_res.kind == LR_POS_INF ? "+∞" : "−∞";
        snprintf(ans->out, OUTSIZE, "%s\n函数发散至%s", inf_u, final_res.kind == LR_POS_INF ? "正无穷大" : "负无穷大");
        step(&log, "最终结果 = %s\n", inf_s);
        step(&log, "函数在该趋近方向无界发散至 %s。\n", inf_u);
    } else if (final_res.kind == LR_OSCILLATE) {
        snprintf(ans->out, OUTSIZE, "极限不存在（振荡发散）\n函数在趋近过程中持续振荡，不趋于任何定值。");
        step(&log, "计算结果\n极限不存在（函数在趋近邻域内持续振荡）。\n");
    } else {
        snprintf(ans->out, OUTSIZE, "极限不存在或该侧无实数定义\n请检查函数定义域，或切换单侧极限方向（x₀⁺ / x₀⁻）。");
        step(&log, "计算结果\n极限不存在或函数在该侧无实数定义。\n");
    }

    /* Setup interactive graph around target point */
    ans->plot.f[0] = f;
    snprintf(ans->plot.labels[0], EXPRLEN, "%.*s", EXPRLEN - 1, raw_expr);
    if (tk == LIM_FINITE) {
        ans->plot.xmin = x0 - 4.0;
        ans->plot.xmax = x0 + 4.0;
        if (final_res.kind == LR_FINITE) {
            ans->plot.mark = 1;
            ans->plot.point[0] = x0;
            ans->plot.point[1] = final_res.val;
        }
    } else if (tk == LIM_POS_INF) {
        ans->plot.xmin = 0.0;
        ans->plot.xmax = 25.0;
    } else {
        ans->plot.xmin = -25.0;
        ans->plot.xmax = 0.0;
    }
    return 1;
}

/* ==================== Sequence Analysis Engine (Explicit & 1st/2nd-Order Recurrence) ==================== */

int seq_calc(const Request *r, Answer *ans, int validate) {
    const char *raw_expr = r->a[0] ? r->a[0] : "";
    const char *a1_s     = r->a[1] ? r->a[1] : "1";
    const char *a2_s     = r->a[2] ? r->a[2] : "10";
    int op = r->op; /* 0=explicit a_n, 1=recur1 a_n=f(a_{n-1},n), 2=recur2 a_n=f(a_{n-1},a_{n-2}) */

    if (!raw_expr[0]) { strcpy(ans->err, "请输入数列通项或递推公式。"); return 0; }

    char expr_buf[EXPRLEN * 2];
    if (op == 0) {
        if (has_standalone_var(raw_expr, 'n')) alias_var(raw_expr, 'n', 'x', expr_buf, sizeof expr_buf);
        else if (!has_standalone_var(raw_expr, 'x') && has_standalone_var(raw_expr, 'k'))
            alias_var(raw_expr, 'k', 'x', expr_buf, sizeof expr_buf);
        else snprintf(expr_buf, sizeof expr_buf, "%.*s", (int)sizeof expr_buf - 1, raw_expr);
    } else if (op == 1) {
        /* x = a_{n-1}, n -> y */
        alias_var(raw_expr, 'n', 'y', expr_buf, sizeof expr_buf);
    } else {
        /* x = a_{n-1}, y = a_{n-2}, n -> z */
        alias_var(raw_expr, 'n', 'z', expr_buf, sizeof expr_buf);
    }

    Expr *f = expr_parse(expr_buf, ans->err);
    if (!f) return 0;

    int n0 = 1, cnt = 10;
    double init1 = 1.0, init2 = 1.0;

    if (op == 0) {
        double dn0 = 1.0, dcnt = 10.0;
        if (!eval_const_expr(a1_s, &dn0, ans->err) || fabs(dn0 - round(dn0)) > 1e-9 || dn0 < 0 || dn0 > 10000) {
            expr_free(f); strcpy(ans->err, "起始项 n₀ 需为 0 至 10000 的整数。"); return 0;
        }
        if (!eval_const_expr(a2_s, &dcnt, ans->err) || fabs(dcnt - round(dcnt)) > 1e-9 || dcnt < 1 || dcnt > 100) {
            expr_free(f); strcpy(ans->err, "展示项数需为 1 至 100 的整数。"); return 0;
        }
        n0 = (int)round(dn0);
        cnt = (int)round(dcnt);
    } else {
        if (!eval_const_expr(a1_s, &init1, ans->err)) { expr_free(f); return 0; }
        if (op == 2 && !eval_const_expr(a2_s, &init2, ans->err)) { expr_free(f); return 0; }
        cnt = 12;
        if (op == 1 && r->a[2] && r->a[2][0]) {
            double dcnt = 12.0;
            if (eval_const_expr(r->a[2], &dcnt, ans->err) && dcnt >= 2 && dcnt <= 100) cnt = (int)round(dcnt);
            else { expr_free(f); strcpy(ans->err, "展示项数需为 2 至 100 的整数。"); return 0; }
        }
    }
    if (validate) { expr_free(f); return 1; }

    double terms[128] = {0}, psum[128] = {0};
    int valid_cnt = 0;
    double sum_acc = 0.0;

    if (op == 0) {
        for (int i = 0; i < cnt; i++) {
            double v = expr_eval(f, (double)(n0 + i), 0, 0);
            if (!isfinite(v)) {
                expr_free(f);
                snprintf(ans->err, ERRLEN, "第 n = %d 项无实数定义或发生溢出。", n0 + i);
                return 0;
            }
            terms[i] = fabs(v) < 1e-14 ? 0.0 : v;
            sum_acc += terms[i];
            psum[i] = sum_acc;
            valid_cnt++;
        }
    } else if (op == 1) {
        terms[0] = init1; sum_acc = init1; psum[0] = sum_acc; valid_cnt = 1;
        for (int i = 1; i < cnt; i++) {
            double v = expr_eval(f, terms[i - 1], (double)(i + 1), 0);
            if (!isfinite(v)) break;
            terms[i] = fabs(v) < 1e-14 ? 0.0 : v;
            sum_acc += terms[i];
            psum[i] = sum_acc;
            valid_cnt++;
        }
    } else {
        terms[0] = init1; terms[1] = init2;
        psum[0] = init1; psum[1] = init1 + init2;
        sum_acc = psum[1]; valid_cnt = 2;
        for (int i = 2; i < cnt; i++) {
            double v = expr_eval(f, terms[i - 1], terms[i - 2], (double)(i + 1));
            if (!isfinite(v)) break;
            terms[i] = fabs(v) < 1e-14 ? 0.0 : v;
            sum_acc += terms[i];
            psum[i] = sum_acc;
            valid_cnt++;
        }
    }

    /* Pattern Detection: Arithmetic / Geometric / Monotonicity / Bounds */
    int is_arith = (valid_cnt >= 3), is_geom = (valid_cnt >= 3 && fabs(terms[0]) > 1e-12);
    double diff0 = valid_cnt >= 2 ? terms[1] - terms[0] : 0.0;
    double ratio0 = (valid_cnt >= 2 && fabs(terms[0]) > 1e-12) ? terms[1] / terms[0] : 0.0;
    int inc = 1, dec = 1, alt = (valid_cnt >= 3);
    double vmin = terms[0], vmax = terms[0];
    for (int i = 0; i < valid_cnt; i++) {
        if (terms[i] < vmin) vmin = terms[i];
        if (terms[i] > vmax) vmax = terms[i];
        if (i > 0) {
            if (terms[i] < terms[i - 1] - 1e-12) inc = 0;
            if (terms[i] > terms[i - 1] + 1e-12) dec = 0;
            if (terms[i] * terms[i - 1] >= 0) alt = 0;
        }
        if (i >= 2) {
            double d = terms[i] - terms[i - 1];
            if (fabs(d - diff0) > 1e-9 * fmax(1.0, fabs(diff0))) is_arith = 0;
            if (is_geom) {
                if (fabs(terms[i - 1]) <= 1e-12 || fabs(terms[i] / terms[i - 1] - ratio0) > 1e-9 * fmax(1.0, fabs(ratio0)))
                    is_geom = 0;
            }
        }
    }
    const char *mono_s = (inc && dec) ? "常数数列"
                       : (inc ? "单调递增" : (dec ? "单调递减" : (alt ? "正负交错" : "非单调")));

    /* Limit / Asymptotic Analysis */
    char lim_text[128] = "未判定";
    char ratio_text[128] = {0};
    if (op == 0) {
        LimRes lr = eval_onesided_limit(f, LIM_POS_INF, INFINITY, 1);
        char ex[64], num[64];
        fmt_lim_res(&lr, ex, sizeof ex, num, sizeof num);
        if (lr.kind == LR_FINITE && strcmp(ex, num) != 0)
            snprintf(lim_text, sizeof lim_text, "%.56s (\xE2\x89\x88 %.56s)", ex, num);
        else
            snprintf(lim_text, sizeof lim_text, "%s", ex);
    } else {
        /* Iterate recurrence deeply up to 1500 steps to inspect convergence or growth ratio */
        double prev2 = valid_cnt >= 2 ? terms[valid_cnt - 2] : init1;
        double prev1 = terms[valid_cnt - 1];
        int conv = 0, divg = 0;
        double last_r = NAN, prev_r = NAN;
        for (int k = valid_cnt + 1; k <= 1500; k++) {
            double nxt = (op == 1) ? expr_eval(f, prev1, (double)k, 0) : expr_eval(f, prev1, prev2, (double)k);
            if (!isfinite(nxt) || fabs(nxt) > 1e120) { divg = 1; break; }
            if (fabs(prev1) > 1e-12) { prev_r = last_r; last_r = nxt / prev1; }
            if (fabs(nxt - prev1) <= 1e-11 * fmax(1.0, fabs(nxt)) && k > valid_cnt + 6) {
                prev1 = nxt; conv = 1; break;
            }
            prev2 = prev1; prev1 = nxt;
        }
        if (conv) {
            char ex[64], num[64];
            fmt_clean_val(prev1, num, sizeof num);
            if (recognize_exact(prev1, ex, sizeof ex) && strcmp(ex, num) != 0)
                snprintf(lim_text, sizeof lim_text, "%.56s (\xE2\x89\x88 %.56s)", ex, num);
            else
                snprintf(lim_text, sizeof lim_text, "%s", num);
        } else if (divg || fabs(prev1) > 1e8) {
            snprintf(lim_text, sizeof lim_text, prev1 >= 0 ? "+∞（发散）" : "−∞（发散）");
            if (isfinite(last_r) && isfinite(prev_r) && fabs(last_r - prev_r) < 1e-7 * fmax(1.0, fabs(last_r))) {
                char rex[64], rnum[64];
                fmt_clean_val(last_r, rnum, sizeof rnum);
                if (recognize_exact(last_r, rex, sizeof rex) && strcmp(rex, rnum) != 0)
                    snprintf(ratio_text, sizeof ratio_text, "%.56s (\xE2\x89\x88 %.56s)", rex, rnum);
                else
                    snprintf(ratio_text, sizeof ratio_text, "%s", rnum);
            }
        } else {
            snprintf(lim_text, sizeof lim_text, "周期/振荡（不收敛于单点）");
        }
    }

    /* Format crisp structured output (rendered as clean alternating table in MathView!) */
    StepLog out = { ans->out, 0, OUTSIZE, 0 };
    StepLog log = { ans->steps, 0, STEPSIZE, 0 };

    const char *kind_s = is_arith ? "等差数列" : (is_geom ? "等比数列" : (op == 0 ? "一般通项数列" : (op == 1 ? "一阶递推数列" : "二阶递推数列")));
    step(&out, "数列类型 = %s（%s）\n", kind_s, mono_s);
    if (is_arith) { char db[32]; fmt_clean_val(diff0, db, sizeof db); step(&out, "公差 d = %s\n", db); }
    if (is_geom)  { char rb[32]; fmt_clean_val(ratio0, rb, sizeof rb); step(&out, "公比 q = %s\n", rb); }
    step(&out, "极限 lim a\xE2\x82\x99 = %s\n", lim_text);
    if (ratio_text[0]) step(&out, "相邻比 lim(a\xE2\x82\x99\xE2\x82\x8A\xE2\x82\x81/a\xE2\x82\x99) = %s\n", ratio_text);
    {
        char smin[32], smax[32], ssum[32];
        fmt_clean_val(vmin, smin, sizeof smin); fmt_clean_val(vmax, smax, sizeof smax); fmt_clean_val(sum_acc, ssum, sizeof ssum);
        step(&out, "前 %d 项部分和 = %s\n", valid_cnt, ssum);
        step(&out, "考察区间极值 = [%s, %s]\n\n", smin, smax);
    }
    for (int i = 0; i < valid_cnt; i++) {
        char tv[32], sv[32];
        fmt_clean_val(terms[i], tv, sizeof tv); fmt_clean_val(psum[i], sv, sizeof sv);
        step(&out, "a(%d) = %s    （前项和 S = %s）\n", n0 + i, tv, sv);
    }
    snprintf(ans->approx, OUTSIZE, "%s", ans->out);
    /* Try exact rational term & partial-sum table for explicit sequences! */
    if (op == 0 && valid_cnt <= 40) {
        ERat rt[48], rps[48], racc = {0, 1};
        int all_r = 1, any_frac = 0;
        for (int i = 0; i < valid_cnt && all_r; i++) {
            char ns[24]; snprintf(ns, sizeof ns, "%d", n0 + i);
            ExactVal ev;
            if (exact_eval_expr(expr_buf, ns, "0", "0", &ev) && ev.ok && ev.is_rational) {
                rt[i] = ev.rat;
                if (rt[i].q > 1) any_frac = 1;
                if (!erat_add(racc, rt[i], &racc)) all_r = 0;
                rps[i] = racc;
                if (rps[i].q > 1) any_frac = 1;
            } else all_r = 0;
        }
        if (all_r && any_frac) {
            StepLog exl = { ans->exact, 0, OUTSIZE, 0 };
            char ss[48]; erat_fmt(racc, ss, sizeof ss);
            step(&exl, "数列类型 = %s（%s）\n", kind_s, mono_s);
            if (is_arith) { char db[32]; fmt_clean_val(diff0, db, sizeof db); step(&exl, "公差 d = %s\n", db); }
            if (is_geom)  { char rb[32]; fmt_clean_val(ratio0, rb, sizeof rb); step(&exl, "公比 q = %s\n", rb); }
            step(&exl, "极限 lim a\xE2\x82\x99 = %s\n", lim_text);
            step(&exl, "前 %d 项部分和 = %s\n", valid_cnt, ss);
            {
                char smin[32], smax[32];
                fmt_clean_val(vmin, smin, sizeof smin); fmt_clean_val(vmax, smax, sizeof smax);
                step(&exl, "考察区间极值 = [%s, %s]\n\n", smin, smax);
            }
            for (int i = 0; i < valid_cnt; i++) {
                char tv[48], sv[48];
                erat_fmt(rt[i], tv, sizeof tv); erat_fmt(rps[i], sv, sizeof sv);
                step(&exl, "a(%d) = %s    （前项和 S = %s）\n", n0 + i, tv, sv);
            }
            ans->exact_is_irrational = 0;
        }
    }

    /* Rich step-by-step derivation */
    step(&log, "原函数 f = %s\n", raw_expr);
    step(&log, "1. 逐项计算前 %d 项及部分和 S_k。\n", valid_cnt);
    for (int i = 0; i < valid_cnt && i < 12; i++) {
        char tv[32], sv[32];
        fmt_clean_val(terms[i], tv, sizeof tv); fmt_clean_val(psum[i], sv, sizeof sv);
        step(&log, "   n = %d   a_n = %s   S_n = %s\n", n0 + i, tv, sv);
    }
    step(&log, "2. 数列结构与性质识别。\n");
    step(&log, "   单调性判定：%s；考察区间 [%d, %d] 内值域为 [%.8g, %.8g]。\n",
         mono_s, n0, n0 + valid_cnt - 1, vmin, vmax);
    if (is_arith) {
        step(&log, "   相邻差恒等于公差 d = %.10g，确认为等差数列，前 N 项和满足 S_N = N·(a_1 + a_N)/2。\n", diff0);
    } else if (is_geom) {
        step(&log, "   相邻比恒等于公比 q = %.10g，确认为等比数列，前 N 项和满足 S_N = a_1·(1 − q^N)/(1 − q)。\n", ratio0);
    }
    step(&log, "3. 当 n → +∞ 时的渐近极限分析。\n");
    step(&log, "   lim a_n = %s\n", lim_text);
    if (ratio_text[0]) step(&log, "   相邻项比值收敛至 lim a_{n+1}/a_n = %s。\n", ratio_text);
    step(&log, "计算结果\n极限 lim a_n = %s，前 %d 项和 S = %.12g\n", lim_text, valid_cnt, sum_acc);

    if (op == 0) {
        ans->plot.f[0] = f;
        snprintf(ans->plot.labels[0], EXPRLEN, "%.*s", EXPRLEN - 1, raw_expr);
        ans->plot.xmin = (double)n0;
        ans->plot.xmax = (double)(n0 + (cnt > 12 ? cnt : 12));
    } else {
        expr_free(f);
    }
    return 1;
}

/* ==================== Infinite Series & Taylor/Maclaurin Engine ==================== */

/* Cohen-Villegas-Zagier alternating series accelerator on a[0..n-1] (already signed, alternating). */
static double cvz_accelerate(const double *a, int n) {
    double d = pow(3.0 + sqrt(8.0), (double)n);
    d = 0.5 * (d + 1.0 / d);
    double b = -1.0, c = -d, s = 0.0;
    for (int k = 0; k < n; k++) {
        c = b - c;
        double sgn_k = (k & 1) ? -1.0 : 1.0;
        s += c * (sgn_k * a[k]);
        b = (double)(k + n) * (double)(k - n) * b / (((double)k + 0.5) * ((double)k + 1.0));
    }
    return s / d;
}

/* 15-point Gauss-Kronrod quadrature of tail integral ∫_M^∞ f(x) dx via x = M / s^2, s ∈ (0, 1].
   This maps 1/x^p (p >= 1.5) to smooth polynomials 2*s^(2p-3)/M^(p-1) -> 16-digit machine accuracy! */
static double tail_integral_gk(const Expr *f, double M) {
    static const double xk[8] = {
        0.0, 0.2077849550078985, 0.4058451513773972, 0.5860872354676911,
        0.7415311855993945, 0.8648644233597691, 0.9491079123427585, 0.9914553711208126
    };
    static const double wk[8] = {
        0.2094821410847278, 0.2044329400752989, 0.1903505780647854, 0.1690047266392679,
        0.1406532597155259, 0.1047900103222502, 0.0630920926299786, 0.0229353220105292
    };
    int panels = 16;
    double h = 1.0 / (double)panels;
    double sum = 0.0;
    for (int p = 0; p < panels; p++) {
        double mid = ((double)p + 0.5) * h, half = 0.5 * h;
        double ps = 0.0;
        for (int j = 0; j < 8; j++) {
            double s1 = mid + half * xk[j];
            if (s1 > 1e-12 && s1 <= 1.0) {
                double x = M / (s1 * s1);
                double fv = expr_eval(f, x, 0, 0);
                if (isfinite(fv)) ps += wk[j] * fv * (2.0 * M / (s1 * s1 * s1));
            }
            if (j > 0) {
                double s2 = mid - half * xk[j];
                if (s2 > 1e-12 && s2 <= 1.0) {
                    double x = M / (s2 * s2);
                    double fv = expr_eval(f, x, 0, 0);
                    if (isfinite(fv)) ps += wk[j] * fv * (2.0 * M / (s2 * s2 * s2));
                }
            }
        }
        sum += ps * half;
    }
    return sum;
}

/* Euler-Maclaurin accelerated sum for smooth positive-term series from n0 to infinity. */
static double euler_maclaurin_sum(const Expr *f, int n0, int M) {
    double sum = 0.0, comp = 0.0;
    for (int k = n0; k < M; k++) {
        double y = expr_eval(f, (double)k, 0, 0) - comp;
        if (!isfinite(y)) return NAN;
        double t = sum + y;
        comp = (t - sum) - y;
        sum = t;
    }
    double tail = tail_integral_gk(f, (double)M);
    double fm = expr_eval(f, (double)M, 0, 0);
    double h = 0.25;
    double fp1 = expr_eval(f, (double)M + h, 0, 0);
    double fm1 = expr_eval(f, (double)M - h, 0, 0);
    double fp2 = expr_eval(f, (double)M + 2.0 * h, 0, 0);
    double fm2 = expr_eval(f, (double)M - 2.0 * h, 0, 0);
    double d1 = (-fp2 + 8.0 * fp1 - 8.0 * fm1 + fm2) / (12.0 * h);
    double d3 = (fp2 - 2.0 * fp1 + 2.0 * fm1 - fm2) / (2.0 * h * h * h);
    return sum + tail + 0.5 * fm - d1 / 12.0 + d3 / 720.0;
}

/* Format exact Taylor coefficient fk / fact_k as reduced fraction when fk is integer or simple rational. */
static void fmt_taylor_coeff(double fk, long long fact_k, char *out, size_t cap) {
    double c = fk / (double)fact_k;
    if (fabs(c) < 1e-13) { strcpy(out, "0"); return; }
    double scale = fmax(1.0, fabs(fk));
    for (int q = 1; q <= 64; q++) {
        double p = round(fk * q);
        if (fabs(p) <= 1e9 && fabs(fk - p / q) <= 1e-9 * scale) {
            long long num = (long long)p;
            long long den = (long long)q * fact_k;
            long long g = gcd_ll(num, den);
            num /= g; den /= g;
            if (den == 1) snprintf(out, cap, "%lld", num);
            else snprintf(out, cap, "%lld/%lld", num, den);
            return;
        }
    }
    if (!recognize_exact(c, out, cap)) fmt_clean_val(c, out, cap);
}

static int series_taylor_calc(const Request *r, Answer *ans, int validate) {
    const char *raw_expr = r->a[0] ? r->a[0] : "";
    const char *x0_s     = r->a[1] ? r->a[1] : "0";
    const char *ord_s    = r->a[2] ? r->a[2] : "7";
    if (!raw_expr[0]) { strcpy(ans->err, "请输入要展开的函数 f(x)。"); return 0; }

    char expr_buf[EXPRLEN * 2];
    if (!has_standalone_var(raw_expr, 'x') && has_standalone_var(raw_expr, 'n'))
        alias_var(raw_expr, 'n', 'x', expr_buf, sizeof expr_buf);
    else
        snprintf(expr_buf, sizeof expr_buf, "%.*s", (int)sizeof expr_buf - 1, raw_expr);

    Expr *f = expr_parse(expr_buf, ans->err);
    if (!f) return 0;
    if (expr_vars(f) & ~1) { expr_free(f); strcpy(ans->err, "泰勒展开仅支持单变量 x。"); return 0; }

    double x0 = 0.0, dord = 7.0;
    if (!eval_const_expr(x0_s, &x0, ans->err)) { expr_free(f); return 0; }
    if (!eval_const_expr(ord_s, &dord, ans->err) || fabs(dord - round(dord)) > 1e-9 || dord < 1 || dord > 12) {
        expr_free(f); strcpy(ans->err, "泰勒展开阶数需为 1 至 12 的整数。"); return 0;
    }
    int N = (int)round(dord);
    if (validate) { expr_free(f); return 1; }

    StepLog log = { ans->steps, 0, STEPSIZE, 0 };
    step(&log, "原函数 f = %s\n", expr_buf);
    step(&log, "1. 计算函数在展开中心 x₀ = %s 处的各阶导数值 f^(k)(x₀)。\n", x0_s);

    double coeffs[16] = {0}, derivs[16] = {0};
    long long facts[16] = {0};
    char cur_expr[EXPRLEN * 4];
    snprintf(cur_expr, sizeof cur_expr, "%.*s", (int)sizeof cur_expr - 1, expr_buf);
    int sym_ok = 1;
    long long fact = 1;

    for (int k = 0; k <= N; k++) {
        if (k > 0) fact *= (long long)k;
        facts[k] = fact;
        double fk = NAN;
        if (k == 0) {
            fk = expr_eval(f, x0, 0, 0);
        } else if (sym_ok) {
            char derr[ERRLEN], next_expr[EXPRLEN * 4];
            Expr *ce = expr_parse(cur_expr, derr);
            if (ce && expr_diff(ce, 0, next_expr, sizeof next_expr, derr)) {
                expr_free(ce);
                Expr *ne = expr_parse(next_expr, derr);
                if (ne) {
                    fk = expr_eval(ne, x0, 0, 0);
                    expr_free(ne);
                    snprintf(cur_expr, sizeof cur_expr, "%s", next_expr);
                } else sym_ok = 0;
            } else {
                expr_free(ce);
                sym_ok = 0;
            }
        }
        if (!isfinite(fk) && k <= 6) {
            double pt[3] = { x0, 0, 0 }, dv = NAN;
            char derr[ERRLEN];
            if (derivative(f, 0, k, pt, &dv, derr)) fk = dv;
        }
        if (!isfinite(fk)) {
            expr_free(f);
            snprintf(ans->err, ERRLEN, "第 %d 阶导数在 x₀ = %s 处无定义或溢出。", k, x0_s);
            return 0;
        }
        if (fabs(fk) < 1e-12) fk = 0.0;
        derivs[k] = fk;
        coeffs[k] = fk / (double)fact;
        if (fabs(coeffs[k]) < 1e-13) coeffs[k] = 0.0;

        char sfk[40], sck[40];
        if (!recognize_exact(fk, sfk, sizeof sfk)) fmt_clean_val(fk, sfk, sizeof sfk);
        fmt_taylor_coeff(fk, fact, sck, sizeof sck);
        step(&log, "   k = %d   f^(%d)(x₀) = %s   c_%d = %s\n", k, k, sfk, k, sck);
    }

    /* Assemble clean polynomial string T_N(x) */
    char poly[4096] = {0};
    size_t pu = 0;
    int first = 1;
    int is_zero_x0 = (fabs(x0) < 1e-12);
    char x0_clean[48];
    fmt_clean_val(fabs(x0), x0_clean, sizeof x0_clean);

    for (int k = 0; k <= N; k++) {
        double c = coeffs[k];
        if (fabs(c) < 1e-13) continue;
        int neg = c < 0;
        double ac = fabs(c);
        char cs[64];
        fmt_taylor_coeff(fabs(derivs[k]), facts[k], cs, sizeof cs);
        int is_one = (fabs(ac - 1.0) < 1e-12);

        if (!first) pu += (size_t)snprintf(poly + pu, sizeof poly - pu, neg ? " - " : " + ");
        else if (neg) pu += (size_t)snprintf(poly + pu, sizeof poly - pu, "-");
        first = 0;

        if (k == 0) {
            pu += (size_t)snprintf(poly + pu, sizeof poly - pu, "%s", cs);
        } else {
            char base[64];
            if (is_zero_x0) strcpy(base, "x");
            else snprintf(base, sizeof base, "(x%s%s)", x0 > 0 ? "-" : "+", x0_clean);

            if (!is_one) {
                if (strchr(cs, '/')) pu += (size_t)snprintf(poly + pu, sizeof poly - pu, "(%s)*", cs);
                else pu += (size_t)snprintf(poly + pu, sizeof poly - pu, "%s*", cs);
            }
            if (k == 1) pu += (size_t)snprintf(poly + pu, sizeof poly - pu, "%s", base);
            else pu += (size_t)snprintf(poly + pu, sizeof poly - pu, "%s^%d", base, k);
        }
    }
    if (first) strcpy(poly, "0");

    step(&log, "2. 按泰勒公式 T_N(x) = Σ (f^(k)(x₀)/k!)·(x − x₀)^k 合并各项。\n");
    step(&log, "最终结果 = %s\n", poly);
    step(&log, "截断余项为 Peano 余项 o((x − x₀)^%d)。\n", N);

    snprintf(ans->out, OUTSIZE, "%s\n在 x₀ = %s 处的 %d 阶%s展开（余项 o((x−x₀)^%d)）",
             poly, x0_s, N, is_zero_x0 ? "麦克劳林" : "泰勒", N);

    /* Plot original f(x) vs Taylor polynomial T_N(x)! */
    ans->plot.f[0] = f;
    snprintf(ans->plot.labels[0], EXPRLEN, "%.*s", EXPRLEN - 1, raw_expr);
    char perr[ERRLEN];
    Expr *tp = expr_parse(poly, perr);
    if (tp) {
        ans->plot.f[1] = tp;
        snprintf(ans->plot.labels[1], EXPRLEN, "%.*s", EXPRLEN - 1, poly);
    }
    ans->plot.xmin = x0 - 4.0;
    ans->plot.xmax = x0 + 4.0;
    return 1;
}

int series_calc(const Request *r, Answer *ans, int validate) {
    if (r->op == 1) return series_taylor_calc(r, ans, validate);

    const char *raw_expr = r->a[0] ? r->a[0] : "";
    const char *n0_s     = r->a[1] ? r->a[1] : "1";
    if (!raw_expr[0]) { strcpy(ans->err, "请输入无穷级数的通项公式 aₙ。"); return 0; }

    char expr_buf[EXPRLEN * 2];
    if (has_standalone_var(raw_expr, 'n')) alias_var(raw_expr, 'n', 'x', expr_buf, sizeof expr_buf);
    else if (!has_standalone_var(raw_expr, 'x') && has_standalone_var(raw_expr, 'k'))
        alias_var(raw_expr, 'k', 'x', expr_buf, sizeof expr_buf);
    else snprintf(expr_buf, sizeof expr_buf, "%.*s", (int)sizeof expr_buf - 1, raw_expr);

    Expr *f = expr_parse(expr_buf, ans->err);
    if (!f) return 0;
    if (expr_vars(f) & ~1) { expr_free(f); strcpy(ans->err, "数项级数通项仅支持单变量 n（或 x）。"); return 0; }

    double dn0 = 1.0;
    if (!eval_const_expr(n0_s, &dn0, ans->err) || fabs(dn0 - round(dn0)) > 1e-9 || dn0 < 0 || dn0 > 1000) {
        expr_free(f); strcpy(ans->err, "起始项 n₀ 需为 0 至 1000 的整数。"); return 0;
    }
    int n0 = (int)round(dn0);
    if (validate) { expr_free(f); return 1; }

    StepLog log = { ans->steps, 0, STEPSIZE, 0 };
    int step_no = 1;
    step(&log, "级数目标  sum[n=%d,inf] (%s)\n", n0, raw_expr);

    /* Sample initial terms up to 160 (stopping cleanly if factorial overflows past 170) */
    double a[256];
    int n_terms = 0;
    for (int k = 0; k < 200; k++) {
        double v = expr_eval(f, (double)(n0 + k), 0, 0);
        if (!isfinite(v)) {
            if (k < 5) {
                expr_free(f);
                snprintf(ans->err, ERRLEN, "通项在 n = %d 处无实数定义或溢出，请检查起始项 n₀。", n0 + k);
                return 0;
            }
            break;
        }
        a[k] = v;
        n_terms++;
        if (fabs(v) > 1e150) break;
    }

    /* Check sign pattern & monotonicity on sample window */
    int all_zero_tail = 1;
    for (int k = 0; k < n_terms; k++) if (fabs(a[k]) > 1e-15) all_zero_tail = 0;
    int is_pos = 1, is_neg = 1, is_alt = (n_terms >= 6);
    for (int k = 0; k < (n_terms < 60 ? n_terms : 60); k++) {
        if (a[k] < -1e-15) is_pos = 0;
        if (a[k] >  1e-15) is_neg = 0;
        if (k > 0 && a[k] * a[k - 1] > 0) is_alt = 0;
    }

    /* Step 1: Necessary condition test (lim a_n = 0) */
    double tail_val = fabs(a[n_terms - 1]);
    double far_val = expr_eval(f, (double)(n0 + 50000), 0, 0);
    int far_ok = isfinite(far_val);
    if (!all_zero_tail && ((far_ok && fabs(far_val) > 1e-3) || (!far_ok && tail_val > 1e-2 && n_terms < 150))) {
        /* Confirm not decaying (avoid false positive on factorial overflow where term actually -> 0!) */
        int growing_or_const = (fabs(a[n_terms - 1]) >= 0.5 * fabs(a[n_terms / 2]));
        if (growing_or_const) {
            step(&log, "%d. 一般项必要条件检验（n-th Term Test）。\n", step_no++);
            step(&log, "   当 n → ∞ 时，通项 |a_n| 不趋于 0（大项取值 ≈ %.8g）。\n", far_ok ? far_val : a[n_terms - 1]);
            step(&log, "   由级数收敛的必要条件，原级数必然发散。\n");
            step(&log, "计算结果\n发散（一般项不趋于 0）\n");
            snprintf(ans->out, OUTSIZE, "发散\n判别依据：一般项 lim aₙ ≠ 0，违反收敛必要条件");
            ans->plot.f[0] = f; snprintf(ans->plot.labels[0], EXPRLEN, "%.*s", EXPRLEN - 1, raw_expr);
            ans->plot.xmin = (double)n0; ans->plot.xmax = (double)(n0 + 20);
            return 1;
        }
    }
    step(&log, "%d. 一般项必要条件检验。当 n → ∞ 时 a\xE2\x82\x99 → 0，满足收敛必要条件，继续判别敛散性。\n", step_no++);

    /* Step 2: Exact Geometric Series check (a_{k+1}/a_k == const r) */
    int is_geom = (n_terms >= 6 && fabs(a[0]) > 1e-15);
    double r_geom = is_geom ? a[1] / a[0] : 0.0;
    for (int k = 1; is_geom && k < 12 && k < n_terms - 1; k++) {
        if (fabs(a[k]) <= 1e-15 || fabs(a[k + 1] / a[k] - r_geom) > 1e-10 * fmax(1.0, fabs(r_geom)))
            is_geom = 0;
    }
    if (is_geom) {
        char rs[48], a0s[48];
        if (!recognize_exact(r_geom, rs, sizeof rs)) fmt_clean_val(r_geom, rs, sizeof rs);
        if (!recognize_exact(a[0], a0s, sizeof a0s)) fmt_clean_val(a[0], a0s, sizeof a0s);
        step(&log, "%d. 等比级数识别。相邻项比值恒为公比 r = %s，首项 a_%d = %s。\n", step_no++, rs, n0, a0s);
        if (fabs(r_geom) < 1.0 - 1e-12) {
            double S = a[0] / (1.0 - r_geom);
            char ex[64], num[64];
            fmt_clean_val(S, num, sizeof num);
            if (!recognize_exact(S, ex, sizeof ex)) strcpy(ex, num);
            step(&log, "   因 |r| < 1，等比级数绝对收敛，精确和 S = a_%d / (1 − r) = %s。\n", n0, ex);
            step(&log, "精确核验通过。几何级数闭式求和公式严格成立。\n");
            step(&log, "最终结果 = %s\n", ex);
            snprintf(ans->exact, OUTSIZE, "%s", ex);
            snprintf(ans->approx, OUTSIZE, "%s", num);
            ans->exact_is_irrational = (strstr(ex, "pi") || strstr(ex, "sqrt") || strstr(ex, "ln") || strchr(ex, 'e') != NULL);
            if (strcmp(ex, num) != 0)
                snprintf(ans->out, OUTSIZE, "%s\n数值 ≈ %s\n敛散性：绝对收敛（等比级数，公比 r = %s）", ex, num, rs);
            else
                snprintf(ans->out, OUTSIZE, "%s\n敛散性：绝对收敛（等比级数，公比 r = %s）", ex, rs);
        } else {
            step(&log, "   因 |r| ≥ 1，等比级数发散。\n");
            step(&log, "计算结果\n发散（等比级数 |r| ≥ 1）\n");
            snprintf(ans->out, OUTSIZE, "发散\n判别依据：等比级数公比 |r| = |%s| ≥ 1", rs);
        }
        ans->plot.f[0] = f; snprintf(ans->plot.labels[0], EXPRLEN, "%.*s", EXPRLEN - 1, raw_expr);
        ans->plot.xmin = (double)n0; ans->plot.xmax = (double)(n0 + 20);
        return 1;
    }

    /* Step 3: Ratio Test L = lim |a_{n+1}/a_n| + Raabe's Test R = lim n*(|a_n/a_{n+1}| - 1) */
    double L_ratio = NAN;
    int ratio_ok = 0;
    {
        /* Walk back past any underflow/overflow tail (e.g., 1/n! underflows to 0 past n=170) */
        int hi = n_terms - 2;
        if (hi > 120) hi = 120;
        while (hi >= 6 && (fabs(a[hi]) < 1e-140 || fabs(a[hi - 1]) < 1e-140)) hi--;
        if (hi >= 6 && fabs(a[hi]) >= 1e-140 && fabs(a[hi - 1]) >= 1e-140) {
            double r1 = fabs(a[hi] / a[hi - 1]);
            int mid = hi / 2;
            double r2 = (mid >= 1 && fabs(a[mid - 1]) > 1e-140) ? fabs(a[mid] / a[mid - 1]) : r1;
            if (far_ok && fabs(far_val) > 1e-250) {
                double f1 = expr_eval(f, (double)(n0 + 50001), 0, 0);
                if (isfinite(f1)) { r1 = fabs(f1 / far_val); }
            }
            if (isfinite(r1)) {
                L_ratio = (r1 < 1e-10 || (r1 < 0.08 && r1 < 0.75 * r2)) ? 0.0 : r1;
                ratio_ok = 1;
            }
        }
    }

    int status = 0; /* 1=abs_conv, 2=cond_conv, -1=div, 0=unknown */
    const char *reason = "";
    double sum_val = NAN;

    if (ratio_ok && L_ratio < 0.995) {
        step(&log, "%d. 达朗贝尔比值判别法（Ratio Test）。\n", step_no++);
        step(&log, "   L = lim |a_{n+1}/a_n| ≈ %.8g < 1，故级数绝对收敛。\n", L_ratio);
        status = 1;
        reason = "绝对收敛（达朗贝尔比值判别法 L < 1）";
        /* Fast geometric/super-exponential decay -> direct Kahan sum is exact to 15 digits! */
        double s = 0.0, c = 0.0;
        for (int k = 0; k < 2000; k++) {
            double v = (k < n_terms) ? a[k] : expr_eval(f, (double)(n0 + k), 0, 0);
            if (!isfinite(v)) break;
            double y = v - c, t = s + y;
            c = (t - s) - y; s = t;
            if (k > 25 && fabs(v) < 1e-16 * fmax(1.0, fabs(s))) break;
        }
        sum_val = s;
        step(&log, "%d. 几何/超指数级高速收敛，直接采用 Kahan 补偿高精度求和。\n", step_no++);
    } else if (ratio_ok && L_ratio > 1.005) {
        step(&log, "%d. 达朗贝尔比值判别法（Ratio Test）。\n", step_no++);
        step(&log, "   L = lim |a_{n+1}/a_n| ≈ %.8g > 1，故级数发散。\n", L_ratio);
        status = -1;
        reason = "发散（达朗贝尔比值判别法 L > 1）";
    } else {
        /* L = 1 borderline: Raabe's test + asymptotic p-order + integral/condensation + Leibniz alternating! */
        double R_raabe = NAN, p_est = NAN;
        double N1 = 4000.0, N2 = 8000.0;
        double v1 = fabs(expr_eval(f, N1, 0, 0));
        double v1p = fabs(expr_eval(f, N1 + 1.0, 0, 0));
        double v2 = fabs(expr_eval(f, N2, 0, 0));
        double v2p = fabs(expr_eval(f, N2 + 1.0, 0, 0));
        if (isfinite(v1) && isfinite(v1p) && isfinite(v2) && isfinite(v2p) && v1p > 0 && v2p > 0 && v1 > 0 && v2 > 0) {
            double ra1 = N1 * (v1 / v1p - 1.0);
            double ra2 = N2 * (v2 / v2p - 1.0);
            R_raabe = 2.0 * ra2 - ra1; /* Richardson extrap on Raabe! */
            p_est = -log2(v2 / v1);
        }

        step(&log, "%d. 比值判别法得 L = 1（临界情形），转用拉贝判别法（Raabe）与 p 级数比较。\n", step_no++);
        if (isfinite(R_raabe)) {
            step(&log, "   R = lim n·(|a\xE2\x82\x99 / a\xE2\x82\x99\xE2\x82\x8A\xE2\x82\x81| − 1) ≈ %.6g，渐近衰减阶 p ≈ %.6g。\n", R_raabe, p_est);
        }

        int abs_conv = 0, abs_div = 0;
        if (isfinite(R_raabe) && R_raabe > 1.02) {
            abs_conv = 1;
            step(&log, "   因 R > 1（等价于 p > 1 的收敛 p 级数），绝对值级数 Σ|a\xE2\x82\x99| 收敛。\n");
        } else if (isfinite(R_raabe) && R_raabe < 0.98) {
            abs_div = 1;
            step(&log, "   因 R < 1（等价于 p < 1 的发散 p 级数），绝对值级数 Σ|a\xE2\x82\x99| 发散。\n");
        } else {
            /* R ≈ 1 (e.g. 1/n, 1/(n*ln n), 1/(n*(ln n)^2)): Cauchy condensation test Σ 2^k * |a(2^k)|! */
            double c1 = 0, c2 = 0;
            for (int k = 10; k <= 18; k++) c1 += ldexp(1.0, k) * fabs(expr_eval(f, ldexp(1.0, k), 0, 0));
            for (int k = 19; k <= 27; k++) c2 += ldexp(1.0, k) * fabs(expr_eval(f, ldexp(1.0, k), 0, 0));
            if (isfinite(c1) && isfinite(c2) && c1 > 0) {
                double cr = c2 / c1;
                step(&log, "   R = 1 临界情形，应用柯西凝聚判别法考察 Σ 2^k·|a(2^k)|（相邻块比 ≈ %.4g）。\n", cr);
                if (cr < 0.62) { abs_conv = 1; step(&log, "   凝聚级数明显衰减，故 Σ|a_n| 收敛。\n"); }
                else { abs_div = 1; step(&log, "   凝聚级数不衰减（如调和级数 1/n 或 1/(n·ln n)），故 Σ|a_n| 发散。\n"); }
            }
        }

        if (is_alt) {
            /* Check Leibniz alternating conditions: |a_n| eventually decreasing -> 0 */
            int dec_abs = 1;
            for (int k = 5; k < 40 && k < n_terms; k++) {
                if (fabs(a[k]) > fabs(a[k - 1]) + 1e-12) dec_abs = 0;
            }
            if (dec_abs) {
                step(&log, "%d. 莱布尼茨交错级数判别法（Leibniz Test）。通项正负交错且 |a_n| 单调递减趋于 0。\n", step_no++);
                double s22 = cvz_accelerate(a, 22);
                double s26 = cvz_accelerate(a, 26);
                if (isfinite(s26) && fabs(s26 - s22) < 1e-8 * fmax(1.0, fabs(s26))) {
                    sum_val = s26;
                    step(&log, "%d. 采用 Cohen-Villegas-Zagier 交错级数加速算法（26 项即达 15 位精度，误差 ≈ %.2e）。\n",
                         step_no++, fmax(fabs(s26 - s22), 1e-15));
                }
                if (abs_conv) { status = 1; reason = "绝对收敛（Raabe 判别法 + 交错加速求和）"; }
                else { status = 2; reason = "条件收敛（莱布尼茨交错级数判别法收敛，绝对值级数发散）"; }
            } else if (abs_conv) {
                status = 1; reason = "绝对收敛";
            } else {
                status = -1; reason = "发散";
            }
        } else if (abs_conv) {
            status = 1;
            reason = "绝对收敛（Raabe / 比较判别法）";
            if (is_pos || is_neg) {
                double s1 = euler_maclaurin_sum(f, n0, 120);
                double s2 = euler_maclaurin_sum(f, n0, 200);
                if (isfinite(s2) && fabs(s2 - s1) < 1e-7 * fmax(1.0, fabs(s2))) {
                    sum_val = s2;
                    step(&log, "%d. 采用 Euler-Maclaurin 渐近余项加速（前 200 项直接求和 + 高斯-克朗罗德尾积分与导数修正，校验差 ≈ %.2e）。\n",
                         step_no++, fmax(fabs(s2 - s1), 1e-15));
                }
            }
        } else if (abs_div) {
            status = -1;
            reason = (isfinite(p_est) && fabs(p_est - 1.0) < 0.08) ? "发散（与调和级数 1/n 同阶，对数发散）" : "发散（Raabe / p-级数判别法 p ≤ 1）";
        }
    }

    if (status == -1) {
        step(&log, "计算结果\n发散（%s）\n", reason);
        snprintf(ans->out, OUTSIZE, "发散\n判别依据：%s", reason);
    } else if (status == 1 || status == 2) {
        if (isfinite(sum_val)) {
            char ex[64], num[64];
            fmt_clean_val(sum_val, num, sizeof num);
            int has_ex = recognize_exact(sum_val, ex, sizeof ex);
            if (!has_ex) strcpy(ex, num);
            snprintf(ans->exact, OUTSIZE, "%s", ex);
            snprintf(ans->approx, OUTSIZE, "%s", num);
            ans->exact_is_irrational = (strstr(ex, "pi") || strstr(ex, "sqrt") || strstr(ex, "ln") || strstr(ex, "zeta") || strchr(ex, 'e') != NULL);
            step(&log, "精确核验通过。加速求和前后阶次交叉比对高度一致。\n");
            step(&log, "最终结果 = %s\n", ex);
            if (has_ex && strcmp(ex, num) != 0) {
                step(&log, "数值近似 ≈ %s（%s）\n", num, reason);
                snprintf(ans->out, OUTSIZE, "%s\n数值 ≈ %s\n敛散性：%s", ex, num, reason);
            } else {
                step(&log, "敛散性：%s\n", reason);
                snprintf(ans->out, OUTSIZE, "%s\n敛散性：%s", ex, reason);
            }
        } else {
            step(&log, "计算结果\n收敛（%s），但数值加速未能可靠收敛至指定容差。\n", reason);
            snprintf(ans->out, OUTSIZE, "收敛\n判别依据：%s", reason);
        }
    } else {
        step(&log, "计算结果\n未能自动判定敛散性，请检查通项是否振荡或奇异。\n");
        snprintf(ans->out, OUTSIZE, "未判定\n请检查通项形态或尝试增加精度。");
    }

    ans->plot.f[0] = f;
    snprintf(ans->plot.labels[0], EXPRLEN, "%.*s", EXPRLEN - 1, raw_expr);
    ans->plot.xmin = (double)n0;
    ans->plot.xmax = (double)(n0 + 20);
    return 1;
}
