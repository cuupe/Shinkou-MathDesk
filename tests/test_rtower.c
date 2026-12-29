#include "../src/rtower.h"
#include "../src/risch.h"
#include <assert.h>
#include <stdio.h>
#include <string.h>

static void build_check(const char *src, int var, int expect_ok, int expect_trans_gens) {
    char err[ERRLEN] = {0};
    Expr *e = expr_symbolic(src, err);
    assert(e);
    RischArena ar;
    ra_init(&ar, 16u * 1024u * 1024u, 5000000LL);
    RTBuild b;
    int ok = rt_build_transcendental(&ar, e, var, &b, NULL);
    if (ok != expect_ok) {
        fprintf(stderr, "rt_build %s: expected ok=%d got %d (alg=%d unsup=%d abort=%d)\n",
                src, expect_ok, ok, b.has_algebraic, b.has_unsupported, ar.aborted);
        assert(0);
    }
    if (ok && expect_trans_gens >= 0) {
        int ng = b.T.nlevels - 1 - b.T.var_level;
        if (ng != expect_trans_gens) {
            fprintf(stderr, "rt_build %s: expected %d trans gens, got %d\n",
                    src, expect_trans_gens, ng);
            assert(0);
        }
    }
    ra_destroy(&ar);
    expr_free(e);
}

int main(void) {
    /* 1. Risch Structure Theorem collapses dependent logs & exps! */
    build_check("exp(ln(x))", 0, 1, 1); /* ln(x) adjoined, exp(ln(x)) = x -> 1 gen (ln(x)), integrand = x */
    build_check("ln(x^2) - 2*ln(x)", 0, 1, 1); /* collapses to 0! */
    build_check("ln(x^2 - 1) - ln(x - 1) - ln(x + 1)", 0, 1, 2);
    build_check("exp(x) + exp(2*x) + exp(3*x/2)", 0, 1, 1); /* base-rooted to exp(x/2)! */
    build_check("sin(x) + cos(2*x) + tan(x/2)", 0, 1, 1); /* base-rooted to exp(i*x/2)! */
    build_check("exp(x) + exp(x^2)", 0, 1, 2); /* independent! */
    build_check("exp(x + x^2) / (exp(x) * exp(x^2))", 0, 1, 2); /* collapses to 1! */
    build_check("1/(exp(x) + ln(x))", 0, 1, 2);
    build_check("exp(x^2) + sin(exp(x^2))", 0, 1, 2); /* t1=exp(x^2), t2=exp(i*t1)! */
    build_check("x^x", 0, 1, 2); /* t1=ln(x), t2=exp(x*t1)! */
    build_check("exp(y*x) * sin(z*x)", 0, 1, 2); /* with symbolic params y, z in C! */
    build_check("atan(x) + atan(1/x)", 0, 1, 1); /* Structure Theorem detects atan(1/x) = -atan(x) + const! */
    build_check("sqrt(x^2 + 1)", 0, 0, -1); /* algebraic! */
    build_check("exp(ln(x)/2)", 0, 0, -1); /* Structure Theorem detects hidden algebraic sqrt(x)! */

    /* Verify exact collapse of ln(x^2) - 2*ln(x) == 0 */
    {
        char err[ERRLEN] = {0};
        Expr *e = expr_symbolic("ln(x^2) - 2*ln(x)", err);
        RischArena ar;
        ra_init(&ar, 8u * 1024u * 1024u, 2000000LL);
        RTBuild b;
        assert(rt_build_transcendental(&ar, e, 0, &b, NULL));
        assert(df_is_zero(b.integrand));
        ra_destroy(&ar);
        expr_free(e);
    }

    /* Verify exact collapse of exp(x + x^2)/(exp(x)*exp(x^2)) == 1 */
    {
        char err[ERRLEN] = {0};
        Expr *e = expr_symbolic("exp(x + x^2)/(exp(x)*exp(x^2))", err);
        RischArena ar;
        ra_init(&ar, 8u * 1024u * 1024u, 2000000LL);
        RTBuild b;
        assert(rt_build_transcendental(&ar, e, 0, &b, NULL));
        assert(df_is_one(b.integrand));
        ra_destroy(&ar);
        expr_free(e);
    }

    /* Verify realification of (-1/4 - i/4)*exp(x)*exp(i*x) + (-1/4 + i/4)*exp(x)*exp(-i*x) */
    {
        char err[ERRLEN] = {0};
        Expr *e = expr_symbolic("exp(x)*sin(x)", err);
        RischArena ar;
        ra_init(&ar, 8u * 1024u * 1024u, 2000000LL);
        RTBuild b;
        assert(rt_build_transcendental(&ar, e, 0, &b, NULL));
        char buf[1024];
        assert(rt_format_elem(&b.T, b.integrand, 1, buf, sizeof buf));
        Expr *re_e = expr_symbolic(buf, err);
        assert(re_e);
        /* Verify realified form equals exp(x)*sin(x) numerically at x=0.7 */
        double diff = expr_eval(e, 0.7, 0, 0) - expr_eval(re_e, 0.7, 0, 0);
        if (diff < 0) diff = -diff;
        assert(diff < 1e-12);
        expr_free(re_e);
        ra_destroy(&ar);
        expr_free(e);
    }

    puts("AST tower compiler, Risch Structure Theorem, and realifier passed.");
    return 0;
}
