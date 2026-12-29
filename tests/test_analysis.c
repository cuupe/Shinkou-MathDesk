#include "work.h"
#include "mathfmt.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int fail_count = 0;
static int pass_count = 0;

static void check_req(const char *name, Request r, const char *expect_out, const char *expect_step) {
    Answer *a = calloc(1, sizeof *a);
    if (!a) { fail_count++; return; }
    int ok = calculate(&r, a, 0);
    int o1 = ok && (!expect_out || strstr(a->out, expect_out) != NULL);
    int o2 = ok && (!expect_step || strstr(a->steps, expect_step) != NULL);
    if (o1 && o2) {
        pass_count++;
    } else {
        fail_count++;
        fprintf(stderr, "[FAIL] %s\n  ok=%d err='%s'\n  out='%s'\n  expect_out='%s' expect_step='%s'\n",
                name, ok, a->err, a->out, expect_out ? expect_out : "", expect_step ? expect_step : "");
    }
    discard(a);
}

static void check_mtree(void) {
    MTree t; mtree_init(&t);
    int ok = mtree_parse(&t, "sin(x)/x");
    int pt = mtree_add_node(&t, MN_NUM, 0, 0, 0, "0");
    int rhs = mtree_add_node(&t, MN_NUM, 0, 0, 0, "1");
    mtree_wrap_limit(&t, t.root, "x+", pt, rhs);
    char tex[256] = {0}, uni[256] = {0};
    ok = ok && mtree_to_latex(&t, 0, tex, sizeof tex) && strstr(tex, "\\lim_{x \\to 0^{+}}") != NULL;
    ok = ok && mtree_to_unicode(&t, 0, uni, sizeof uni) && strstr(uni, "lim[x→0⁺]") != NULL;
    mtree_free(&t);

    mtree_init(&t);
    ok = ok && mtree_parse(&t, "1/n^2");
    int lo = mtree_add_node(&t, MN_NUM, 0, 0, 0, "1");
    int hi = mtree_add_node(&t, MN_SYM, 0, 0, 0, "inf");
    int s_rhs = mtree_add_node(&t, MN_FUNC, mtree_add_node(&t, MN_NUM, 0, 0, 0, "3"), 0, 0, "\xCE\xB6");
    mtree_wrap_sum(&t, t.root, "n", lo, hi, s_rhs);
    ok = ok && mtree_to_latex(&t, 0, tex, sizeof tex) && strstr(tex, "\\sum_{n=1}^{\\infty}") != NULL && strstr(tex, "\\zeta") != NULL;
    ok = ok && mtree_to_unicode(&t, 0, uni, sizeof uni) && strstr(uni, "∑[n=1..∞]") != NULL;
    mtree_free(&t);

    if (ok) pass_count++;
    else { fail_count++; fprintf(stderr, "[FAIL] mtree_wrap_limit / mtree_wrap_sum LaTeX/Unicode\n"); }
}

int main(void) {
    /* ---- 1. Limits ---- */
    check_req("lim sin(x)/x at 0",           (Request){LIMIT, 0, {"sin(x)/x", "0"}},          "1", "洛必达");
    check_req("lim (1-cos(x))/x^2 at 0",     (Request){LIMIT, 0, {"(1-cos(x))/x^2", "0"}},    "1/2", "洛必达");
    check_req("lim (tan(x)-x)/x^3 at 0",     (Request){LIMIT, 0, {"(tan(x)-x)/x^3", "0"}},    "1/3", "洛必达");
    check_req("lim (1+1/x)^x at inf",        (Request){LIMIT, 0, {"(1+1/x)^x", "inf"}},       "e", "幂指型");
    check_req("lim (1+2/x)^x at inf",        (Request){LIMIT, 0, {"(1+2/x)^x", "inf"}},       "e^2", "幂指型");
    check_req("lim x^x at 0+",               (Request){LIMIT, 1, {"x^x", "0"}},               "1", "0^0");
    check_req("lim rational eq deg at inf",  (Request){LIMIT, 0, {"(3*x^2+1)/(2*x^2-5)", "inf"}}, "3/2", "最高次项");
    check_req("lim rational deg< at -inf",   (Request){LIMIT, 0, {"(x+5)/(x^2+1)", "-inf"}},  "0", "最高次项");
    check_req("lim sqrt(x^2+x)-x at inf",    (Request){LIMIT, 0, {"sqrt(x^2+x)-x", "inf"}},   "1/2", "Richardson");
    check_req("lim abs(x)/x at 0 DNE",       (Request){LIMIT, 0, {"abs(x)/x", "0"}},          "极限不存在", "左极限");
    check_req("lim abs(x)/x at 0+",          (Request){LIMIT, 1, {"abs(x)/x", "0"}},          "1", NULL);
    check_req("lim abs(x)/x at 0-",          (Request){LIMIT, 2, {"abs(x)/x", "0"}},          "-1", NULL);
    check_req("lim sin(1/x) at 0 oscillate", (Request){LIMIT, 0, {"sin(1/x)", "0"}},          "振荡", NULL);
    check_req("lim 1/x^2 at 0 = +inf",       (Request){LIMIT, 0, {"1/x^2", "0"}},             "+∞", NULL);
    check_req("lim continuous poly",         (Request){LIMIT, 0, {"x^2+3*x-1", "2"}},         "9", "直接代入");
    check_req("lim with var n",              (Request){LIMIT, 0, {"(1+1/n)^n", "inf"}},       "e", NULL);

    /* ---- 2. Sequences ---- */
    check_req("seq (1+1/n)^n -> e",          (Request){SEQ, 0, {"(1+1/n)^n", "1", "10"}},     "e", "渐近极限");
    check_req("seq arithmetic 2*n+1",        (Request){SEQ, 0, {"2*n+1", "1", "10"}},         "等差数列", "公差 d = 2");
    check_req("seq geometric 3*(1/2)^n",     (Request){SEQ, 0, {"3*(1/2)^n", "1", "10"}},     "等比数列", "公比 q = 0.5");
    check_req("seq recur1 Newton sqrt(2)",   (Request){SEQ, 1, {"(x+2/x)/2", "2", "10"}},     "sqrt(2)", NULL);
    check_req("seq recur2 Fibonacci phi",    (Request){SEQ, 2, {"x+y", "1", "1"}},            "(1+sqrt(5))/2", NULL);

    /* ---- 3. Infinite Series & Taylor ---- */
    check_req("series 1/n^2 = pi^2/6",       (Request){SERIES, 0, {"1/n^2", "1"}},            "pi^2/6", "Euler-Maclaurin");
    check_req("series 1/n^3 = zeta(3)",      (Request){SERIES, 0, {"1/n^3", "1"}},            "zeta(3)", "绝对收敛");
    check_req("series 1/n^4 = pi^4/90",      (Request){SERIES, 0, {"1/n^4", "1"}},            "pi^4/90", "绝对收敛");
    check_req("series 1/2^n = 1 (geom)",     (Request){SERIES, 0, {"1/2^n", "1"}},            "等比级数", "绝对收敛");
    check_req("series 1/n! from 0 = e",      (Request){SERIES, 0, {"1/n!", "0"}},             "e", "比值判别法");
    check_req("series 1/n! from 1 = e - 1",  (Request){SERIES, 0, {"1/n!", "1"}},             "e - 1", "比值判别法");
    check_req("series (-1)^(n+1)/n = ln(2)", (Request){SERIES, 0, {"(-1)^(n+1)/n", "1"}},     "ln(2)", "条件收敛");
    check_req("series (-1)^n/(2n+1) = pi/4", (Request){SERIES, 0, {"(-1)^n/(2*n+1)", "0"}},   "pi/4", "条件收敛");
    check_req("series (-1)^n/n^2 = -pi^2/12",(Request){SERIES, 0, {"(-1)^n/n^2", "1"}},       "-pi^2/12", "绝对收敛");
    check_req("series 1/n harmonic diverge", (Request){SERIES, 0, {"1/n", "1"}},              "发散", "凝聚");
    check_req("series n/(n+1) nth term div", (Request){SERIES, 0, {"n/(n+1)", "1"}},          "发散", "必要条件");
    check_req("series 1/(n*(n+1)) = 1",      (Request){SERIES, 0, {"1/(n*(n+1))", "1"}},      "1", "绝对收敛");
    check_req("taylor sin(x) order 7",       (Request){SERIES, 1, {"sin(x)", "0", "7"}},      "1/5040", "泰勒公式");
    check_req("taylor exp(x) order 5",       (Request){SERIES, 1, {"exp(x)", "0", "5"}},      "1/120", "泰勒公式");
    check_req("taylor ln(1+x) order 5",      (Request){SERIES, 1, {"ln(1+x)", "0", "5"}},     "1/5", "泰勒公式");

    /* ---- 4. 2D Typesetting AST & LaTeX ---- */
    check_mtree();

    printf("test_analysis: %d passed, %d failed\n", pass_count, fail_count);
    return fail_count == 0 ? 0 : 1;
}
