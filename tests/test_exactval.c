#include "../src/work.h"
#include "../src/exactval.h"
#include "../src/matrix.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static int checks;
static Answer *ans;

#define CHECK(cond) do { ++checks; if (!(cond)) { \
    fprintf(stderr, "test_exactval:%d FAIL: %s\n  out=[%s]\n  exact=[%s]\n  approx=[%s]\n  err=[%s]\n", \
            __LINE__, #cond, ans ? ans->out : "", ans ? ans->exact : "", ans ? ans->approx : "", ans ? ans->err : ""); \
    exit(1); \
}} while (0)

static int run_req(int mode, int op, const char *a0, const char *a1, const char *a2, const char *a3) {
    discard(ans);
    ans = calloc(1, sizeof *ans);
    if (!ans) exit(2);
    Request r = { mode, op, { a0, a1, a2, a3, NULL, NULL, NULL, NULL } };
    return calculate(&r, ans, 0);
}

static void test_eval_exact(void) {
    ExactVal ev;
    /* 1. Pure rational arithmetic */
    CHECK(exact_eval_expr("1/3 + 1/7", "0", "0", "0", &ev) && ev.ok && ev.is_rational);
    CHECK(strcmp(ev.exact, "10/21") == 0);

    CHECK(exact_eval_expr("(2/5)*(15/8) - 1/4", "0", "0", "0", &ev) && ev.ok && ev.is_rational);
    CHECK(strcmp(ev.exact, "1/2") == 0);

    /* 2. Quadratic surds & denominator rationalization */
    CHECK(exact_eval_expr("sin(pi/6) + sqrt(2) + x^2", "3", "0", "0", &ev) && ev.ok && !ev.is_rational);
    CHECK(strcmp(ev.exact, "19/2 + sqrt(2)") == 0);

    CHECK(exact_eval_expr("1/(1 + sqrt(2))", "0", "0", "0", &ev) && ev.ok && !ev.is_rational);
    CHECK(strcmp(ev.exact, "-1 + sqrt(2)") == 0 || strcmp(ev.exact, "sqrt(2) - 1") == 0);
    CHECK(fabs(ev.val - (sqrt(2.0) - 1.0)) < 1e-12);

    CHECK(exact_eval_expr("sqrt(8) + sqrt(18)", "0", "0", "0", &ev) && ev.ok && !ev.is_rational);
    CHECK(strcmp(ev.exact, "5*sqrt(2)") == 0);

    /* 3. Special trig & inverse trig */
    CHECK(exact_eval_expr("sin(pi/4)", "0", "0", "0", &ev) && ev.ok && !ev.is_rational);
    CHECK(strcmp(ev.exact, "sqrt(2)/2") == 0);

    CHECK(exact_eval_expr("cos(pi/3) + sin(pi/6)", "0", "0", "0", &ev) && ev.ok && ev.is_rational);
    CHECK(strcmp(ev.exact, "1") == 0);

    CHECK(exact_eval_expr("atan(1)", "0", "0", "0", &ev) && ev.ok && !ev.is_rational);
    CHECK(strcmp(ev.exact, "pi/4") == 0);

    CHECK(exact_eval_expr("sin(rad(30))", "0", "0", "0", &ev) && ev.ok && ev.is_rational);
    CHECK(strcmp(ev.exact, "1/2") == 0);

    /* 4. Discrete probability & combinatorics exact fractions (binom(n,k,p)) */
    CHECK(exact_eval_expr("binom(10, 3, 1/2)", "0", "0", "0", &ev) && ev.ok && ev.is_rational);
    CHECK(strcmp(ev.exact, "15/128") == 0);

    CHECK(exact_eval_expr("binomcdf(5, 2, 1/3)", "0", "0", "0", &ev) && ev.ok && ev.is_rational);
    CHECK(strcmp(ev.exact, "64/81") == 0);

    CHECK(exact_eval_expr("comb(10,3)/comb(20,3)", "0", "0", "0", &ev) && ev.ok && ev.is_rational);
    CHECK(strcmp(ev.exact, "2/19") == 0);

    CHECK(exact_eval_expr("normcdf(0, 0, 1)", "0", "0", "0", &ev) && ev.ok && ev.is_rational);
    CHECK(strcmp(ev.exact, "1/2") == 0);

    /* 5. General unsimplifiable irrational returns ok=0 -> decimal default */
    CHECK(!exact_eval_expr("cos(1)", "0", "0", "0", &ev) || !ev.ok);
    CHECK(!exact_eval_expr("normcdf(1.96, 0, 1)", "0", "0", "0", &ev) || !ev.ok);
}

static void test_complex_exact(void) {
    ExactComplex ec;
    CHECK(exact_eval_complex("(1+i)/(2-i)", "0", &ec) && ec.ok && ec.is_rational);
    CHECK(strstr(ec.exact, "1/5") && strstr(ec.exact, "3/5"));

    CHECK(exact_eval_complex("ln(-1)", "0", &ec) && ec.ok && !ec.is_rational);
    CHECK(strcmp(ec.exact, "pi*i") == 0);

    CHECK(exact_eval_complex("exp(i*pi/3)", "0", &ec) && ec.ok && !ec.is_rational);
    CHECK(strstr(ec.exact, "1/2") && strstr(ec.exact, "sqrt(3)/2"));

    CHECK(run_req(M_CPLX, 0, "(1+i)/(2-i)", "0", NULL, NULL));
    CHECK(ans->exact[0] && strstr(ans->exact, "1/5") && strstr(ans->exact, "3/5"));
    CHECK(ans->approx[0] && strstr(ans->approx, "0.2") && strstr(ans->approx, "0.6"));
    CHECK(!ans->exact_is_irrational);
}

static void test_work_modes_exact(void) {
    /* EVAL rational vs irrational */
    CHECK(run_req(EVAL, 0, "1/3 + 1/7", "0", "0", "0"));
    CHECK(strcmp(ans->exact, "10/21") == 0 && !ans->exact_is_irrational);
    CHECK(strstr(ans->approx, "0.47619"));

    CHECK(run_req(EVAL, 0, "cos(1)", "0", "0", "0"));
    CHECK(ans->exact[0] == 0 && strstr(ans->approx, "0.540302"));

    /* PROB exact rational vs continuous irrational */
    CHECK(run_req(PROB, 0, "binom(10,3,1/2)", "0", NULL, NULL));
    CHECK(strcmp(ans->exact, "15/128") == 0 && !ans->exact_is_irrational);
    CHECK(strstr(ans->approx, "0.1171875"));
    CHECK(ans->steps[0] != 0);

    CHECK(run_req(PROB, 0, "normcdf(x,0,1)", "1.96", NULL, NULL));
    CHECK(ans->exact[0] == 0 && strstr(ans->approx, "0.975002"));
    CHECK(ans->plot.f[0] != NULL);

    /* MATRIX exact rational inverse & determinant */
    CHECK(run_req(MATRIX, 3, "4 1 2\n1 3 0\n2 0 5", NULL, NULL, NULL));
    CHECK(strstr(ans->exact, "15/43") && strstr(ans->exact, "-5/43") && !ans->exact_is_irrational);
    CHECK(strstr(ans->approx, "0.348837"));
    CHECK(ans->steps[0] != 0 && strstr(ans->steps, "43"));

    CHECK(run_req(MATRIX, 4, "1/2 1/3\n1/4 1/5", NULL, NULL, NULL));
    CHECK(strstr(ans->exact, "1/60"));

    /* INT1 exact rational & exact symbolic pi/4 & irrational decimal */
    CHECK(run_req(INT1, 0, "x^2", "0", "1", "1e-9"));
    CHECK(strcmp(ans->exact, "1/3") == 0 && !ans->exact_is_irrational);

    CHECK(run_req(INT1, 0, "1/(1+x^2)", "0", "1", "1e-9"));
    CHECK(strcmp(ans->exact, "pi/4") == 0 && ans->exact_is_irrational);

    CHECK(run_req(INT1, 0, "exp(-x^2)", "0", "1", "1e-8"));
    CHECK(ans->exact[0] == 0 && strstr(ans->approx, "0.746824"));

    /* STATS exact rational fractions & simplified radical std dev */
    CHECK(run_req(STATS, 0, "1/2, 2/3, 3/4, 5/6, 1", NULL, NULL, NULL));
    CHECK(ans->stats.valid && ans->stats.exact_avail && ans->stats.n == 5);
    CHECK(strcmp(ans->stats.ex_sum, "15/4") == 0);
    CHECK(strcmp(ans->stats.ex_mean, "3/4") == 0);
    CHECK(strcmp(ans->stats.ex_med, "3/4") == 0);
    CHECK(strcmp(ans->stats.ex_range, "1/2") == 0);
    CHECK(ans->stats.ex_pvar[0] != 0 && ans->stats.ex_sstd[0] != 0);
    CHECK(ans->stats.nbins >= 5 && ans->steps[0] != 0);

    /* POLY exact rational & quadratic radical roots */
    CHECK(run_req(POLY, 1, "2*x^2 - 3*x + 1", NULL, NULL, NULL));
    CHECK(strstr(ans->exact, "1/2") && strstr(ans->exact, "1"));

    CHECK(run_req(POLY, 1, "x^2 - 2", NULL, NULL, NULL));
    CHECK(strstr(ans->exact, "sqrt(2)"));

    /* LIMIT & SERIES exact + approx */
    CHECK(run_req(LIMIT, 0, "(1-cos(x))/x^2", "0", NULL, NULL));
    CHECK(strcmp(ans->exact, "1/2") == 0 && !ans->exact_is_irrational);

    CHECK(run_req(SERIES, 0, "1/n^2", "1", NULL, NULL));
    CHECK(strcmp(ans->exact, "pi^2/6") == 0 && ans->exact_is_irrational);
    CHECK(strstr(ans->approx, "1.64493"));
}

int main(void) {
    matrix_init();
    test_eval_exact();
    test_complex_exact();
    test_work_modes_exact();
    discard(ans);
    printf("test_exactval: %d checks passed\n", checks);
    return 0;
}
