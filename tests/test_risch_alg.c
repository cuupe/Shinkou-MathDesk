#include "risch_alg.h"
#include "risch.h"
#include "exact.h"
#include <math.h>
#include <stdio.h>
#include <string.h>

static int fail = 0, total = 0;

static int numeric_check(const Expr *f, const Expr *F, int var) {
    static const double pts[] = {0.37, 0.73, 1.31, 1.87, 2.41, 3.17, -0.43, 0.59, 1.13};
    int ok_pts = 0;
    for (size_t i = 0; i < sizeof(pts) / sizeof(pts[0]); i++) {
        double x = pts[i], h = 1e-6;
        double v[3] = {0.5, 0.7, 1.1};
        v[var] = x;
        double fx = expr_eval(f, v[0], v[1], v[2]);
        if (!isfinite(fx)) continue;
        v[var] = x + h;
        double fp = expr_eval(F, v[0], v[1], v[2]);
        v[var] = x - h;
        double fm = expr_eval(F, v[0], v[1], v[2]);
        if (!isfinite(fp) || !isfinite(fm)) continue;
        double df = (fp - fm) / (2.0 * h);
        double scale = fabs(fx) > 1.0 ? fabs(fx) : 1.0;
        if (fabs(df - fx) > 1e-4 * scale) {
            fprintf(stderr, "    numeric mismatch at x=%.3f: dF=%.8g vs f=%.8g\n", x, df, fx);
            return 0;
        }
        ok_pts++;
    }
    return ok_pts >= 2;
}

static void check_case(const char *src, int expect_st) {
    total++;
    char err[ERRLEN] = {0}, out[RESLEN] = {0}, lbuf[8192] = {0};
    StepLog log = {lbuf, 0, sizeof lbuf, 0};
    Expr *e = expr_symbolic(src, err);
    if (!e) {
        fprintf(stderr, "FAIL parse [%s]: %s\n", src, err);
        fail++;
        return;
    }
    int st = risch_full_integrate(e, 0, out, sizeof out, &log);
    if (st != expect_st) {
        fprintf(stderr, "FAIL [%s]: got st=%d (expected %d), out=[%s]\nLog:\n%s\n",
                src, st, expect_st, out, lbuf);
        fail++;
        expr_free(e);
        return;
    }
    if (st == 1) {
        Expr *F = expr_symbolic(out, err);
        if (!F) {
            fprintf(stderr, "FAIL output parse [%s] -> [%s]: %s\n", src, out, err);
            fail++;
            expr_free(e);
            return;
        }
        int ec = exact_check(e, F, 0, NULL);
        int nc = numeric_check(e, F, 0);
        if (ec == -1 || !nc) {
            fprintf(stderr, "FAIL verify [%s] -> [%s] (exact=%d, num=%d)\n", src, out, ec, nc);
            fail++;
        } else {
            printf("  OK [%2d] %-44s -> %s  (exact=%d)\n", total, src, out, ec);
        }
        expr_free(F);
    } else if (st == -1) {
        printf("  OK [%2d] %-44s -> PROVED NON-ELEMENTARY\n", total, src);
    } else {
        printf("  OK [%2d] %-44s -> st=%d (%s)\n", total, src, st, out);
    }
    expr_free(e);
}

int main(void) {
    /* 1. Chebyshev Binomial Differentials */
    check_case("x^3 * cbrt(1 + x^2)", 1);
    check_case("x^5 / sqrt(1 + x^3)", 1);
    check_case("1 / (x^3 * (2 + 3*x^3)^(1/3))", 1);
    check_case("sqrt(x) / (3 + 2*x)^(5/2)", 1);
    check_case("1 / (1 + x^4)^(1/4)", 1);
    check_case("cbrt(1 + x^2)", -1);
    check_case("sqrt(1 + x^3)", -1);
    check_case("sqrt(1 + x^4)", -1);
    check_case("1 / (1 + x^4)^(3/4)", -1);
    check_case("x / sqrt(1 + x^3)", -1);

    /* 2. Genus-0 Linear, Quadratic (incl. non-squares & negative leading coeff) & Mobius Radicals */
    check_case("1 / sqrt(x^2 + 1)", 1);
    check_case("1 / sqrt(2*x^2 + 3)", 1);
    check_case("1 / sqrt(-2*x^2 + 5)", 1);
    check_case("sqrt(2*x^2 + 3)", 1);
    check_case("1 / ((x + 1) * sqrt(2*x^2 + 3))", 1);
    check_case("1 / ((x^2 + 1) * sqrt(x^2 + 2))", 1);
    check_case("x^3 / sqrt(3*x^2 + 2*x + 5)", 1);
    check_case("1 / (x^2 + 1)^(3/2)", 1);
    check_case("sqrt((x + 1) / (x - 1))", 1);
    check_case("1 / (x * cbrt(x + 1))", 1);

    /* 3. Trager Hyperelliptic (Genus >= 1): Purely Algebraic, Pseudo-Elliptic Pell, Non-Elementary */
    check_case("(2 - x^3) / (2 * (x^3 + 1)^(3/2))", 1);
    check_case("(3*x + 2) / sqrt(x^4 + 2*x^3 + x^2 + 2*x + 2)", 1);
    check_case("(3*x + 2) / sqrt(2*x^4 + 4*x^3 + 2*x^2 + 4*x + 4)", 1);
    check_case("1 / sqrt(x^3 + 1)", -1);
    check_case("1 / sqrt(x^4 + 2*x^3 + x^2 + 2*x + 2)", -1);
    check_case("x / sqrt(x^4 + 2*x^3 + x^2 + 2*x + 2)", -1);
    check_case("1 / sqrt(x^5 + x + 1)", -1);
    check_case("x^2 / sqrt(x^4 + 1)", -1);
    check_case("1 / ((x - 1) * sqrt(x^3 + 3))", -1);

    /* 4. Mixed Algebraic-Transcendental */
    check_case("((2*x + 1)*exp(x) + 1) / (2*sqrt(x + exp(-x)))", 1);
    check_case("(2*x*exp(x^2) + 1) / (2*sqrt(x + exp(x^2)))", 1);
    check_case("exp(sqrt(x))", 1);
    check_case("sin(sqrt(x))", 1);
    check_case("ln(x) / sqrt(x)", 1);
    check_case("exp(sqrt(x)) / x", -1);
    check_case("sin(sqrt(x)) / x", -1);
    check_case("exp(sqrt(x)^3)", -1);
    check_case("sqrt(1 + exp(x))", 1);
    check_case("1 / sqrt(1 + exp(3*x))", 1);
    check_case("exp(x) / sqrt(1 + exp(3*x))", -1);
    check_case("1 / sqrt(1 + exp(3*x)) * exp(x)", -1);
    check_case("1 / sqrt(1 + exp(x) + exp(3*x))", -1);
    check_case("asin(x)", 1);
    check_case("x^2 * asin(x)", 1);
    check_case("acos(x)", 1);

    printf("Algebraic & Mixed Risch engine: %d checks, %d failures\n", total, fail);
    return fail ? 1 : 0;
}
