#include "../src/risch_trans.h"
#include "../src/risch.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int checks = 0, failures = 0;

static void check_int(const char *src, int var, int expect) {
    checks++;
    printf("[%02d] %s ... ", checks, src); fflush(stdout);
    char err[ERRLEN] = {0}, out[RESLEN] = {0};
    Expr *f = expr_symbolic(src, err);
    if (!f) { fprintf(stderr, "parse fail: %s (%s)\n", src, err); failures++; return; }
    char *lbuf = calloc(1, 262144);
    StepLog log = {lbuf, 0, 262144, 0};
    int st = risch_trans_integrate(f, var, out, sizeof out, &log);
    if (st != expect) {
        fprintf(stderr, "FAIL %s: expected %d got %d (out=%s)\n%s\n", src, expect, st, out, lbuf);
        failures++;
        free(lbuf); expr_free(f);
        return;
    }
    if (st == 1) {
        Expr *F = expr_symbolic(out, err);
        if (!F) {
            fprintf(stderr, "FAIL %s: output failed to parse: %s (%s)\n", src, out, err);
            failures++;
        } else {
            int ec = exact_check(f, F, var, NULL);
            if (ec != 1) {
                /* Also check numerical derivative at regular points for real expressions */
                double max_err = 0;
                int hits = 0;
                double pts[] = {0.37, 0.73, 1.29, 1.81, 2.31};
                for (int k = 0; k < 5; k++) {
                    double p[3] = {0.5, 0.7, 1.1};
                    p[var] = pts[k];
                    double fv = expr_eval(f, p[0], p[1], p[2]);
                    if (!isfinite(fv)) continue;
                    double h = 1e-5;
                    double pm2[3]={p[0],p[1],p[2]}, pm1[3]={p[0],p[1],p[2]}, pp1[3]={p[0],p[1],p[2]}, pp2[3]={p[0],p[1],p[2]};
                    pm2[var]-=2*h; pm1[var]-=h; pp1[var]+=h; pp2[var]+=2*h;
                    double y1=expr_eval(F,pm2[0],pm2[1],pm2[2]), y2=expr_eval(F,pm1[0],pm1[1],pm1[2]);
                    double y3=expr_eval(F,pp1[0],pp1[1],pp1[2]), y4=expr_eval(F,pp2[0],pp2[1],pp2[2]);
                    if (!isfinite(y1)||!isfinite(y2)||!isfinite(y3)||!isfinite(y4)) continue;
                    double sl = (y1 - 8*y2 + 8*y3 - y4) / (12*h);
                    double rel = fabs(sl - fv) / fmax(1.0, fabs(fv));
                    if (rel > max_err) max_err = rel;
                    hits++;
                }
                if (ec < 0 || hits == 0 || max_err > 1e-5) {
                    fprintf(stderr, "VERIFY FAIL %s -> %s (ec=%d hits=%d max_err=%g)\n",
                            src, out, ec, hits, max_err);
                    failures++;
                } else {
                    printf("  [num-ok ec=%d] %s -> %.90s\n", ec, src, out);
                }
            }
            expr_free(F);
        }
    }
    free(lbuf);
    expr_free(f);
    printf("OK (st=%d)\n", st); fflush(stdout);
}

int main(void) {
    /* 1. Classic elementary transcendental integrals (1, 2, 3 levels!) */
    check_int("exp(x)/(1+exp(2*x))", 0, 1);
    check_int("(1+exp(x))/(x+exp(x))", 0, 1);
    check_int("1/(1+exp(x))", 0, 1);
    check_int("(3*x^3+1)*exp(x^3)", 0, 1);
    check_int("exp(x)*(1/x - 1/x^2)", 0, 1);
    check_int("(1+ln(x))/(1+x*ln(x))^3", 0, 1);
    check_int("ln(x)^3/x", 0, 1);
    check_int("1/(x*(1+ln(x)^2))", 0, 1);
    check_int("1/(x*ln(x)*ln(ln(x)))", 0, 1);
    check_int("exp(x)*exp(exp(x))", 0, 1);
    check_int("exp(x)*exp(exp(x))/(1+exp(2*exp(x)))", 0, 1);

    /* 2. Multi-level mixed exp + log + trig + atan + x^x + parameters! */
    check_int("exp(x)*sin(x)", 0, 1);
    check_int("x^2*exp(x)*cos(2*x)", 0, 1);
    check_int("exp(y*x)*sin(z*x)", 0, 1);
    check_int("1/(x^2 + y^2)", 0, 1);
    check_int("x^2*exp(y*x)", 0, 1);
    check_int("e^x*(ln(x) + 1/x)", 0, 1);
    check_int("(2*x*ln(x) - 1/x)/ln(x)^2 * exp(x^2)", 0, 1);
    check_int("(1 + ln(x))*x^x", 0, 1);
    check_int("ln(x)/(x+1) + ln(x+1)/x", 0, 1);
    check_int("exp(atan(x))*(1 + x + x^2)/(1 + x^2)", 0, 1);
    check_int("atan(x)", 0, 1);
    check_int("x^2*atan(x)", 0, 1);
    check_int("tan(x)", 0, 1);
    check_int("(1 + cos(x))/(x + sin(x))", 0, 1);
    check_int("1/(3 + sin(x) + cos(x))", 0, 1);
    check_int("cos(x)*exp(sin(x))/(1 + exp(2*sin(x)))", 0, 1);
    check_int("ln(x^2) - 2*ln(x) + exp(x)", 0, 1);
    check_int("exp(3*x/2) + exp(-x)", 0, 1);
    check_int("ln(ln(x)) + 1/ln(x)", 0, 1);
    check_int("sinh(x)^3 * cosh(x)^2", 0, 1);
    check_int("(1 + x^2)/(1 + x^4)", 0, 1);

    /* 3. RIGOROUS NON-ELEMENTARY PROOFS (1, 2, 3 level towers!) */
    check_int("exp(-x^2)", 0, -1);
    check_int("exp(x)/x", 0, -1);
    check_int("1/ln(x)", 0, -1);
    check_int("sin(x)/x", 0, -1);
    check_int("cos(x)/x", 0, -1);
    check_int("sin(x^2)", 0, -1);
    check_int("cos(x^2)", 0, -1);
    check_int("exp(x^2)*sin(x)", 0, -1);
    check_int("exp(x^2) + sin(exp(x^2))", 0, -1);
    check_int("exp(x)*ln(x)", 0, -1);
    check_int("(2*x*ln(x) + 1/x)/ln(x)^2 * exp(x^2)", 0, -1);
    check_int("x^x", 0, -1);
    check_int("ln(ln(x))", 0, -1);
    check_int("ln(1 + exp(x))", 0, -1);
    check_int("exp(exp(x))", 0, -1);
    check_int("exp(exp(3*x + 1))", 0, -1);
    check_int("exp(x) + exp(x^2)", 0, -1);
    check_int("1/(exp(x) + ln(x))", 0, -1);
    check_int("atan(x)/x", 0, -1);
    check_int("ln(x)/(1 + x^2)", 0, -1);
    check_int("ln(x)/(x + 1)", 0, -1);
    check_int("exp(y*x^2)", 0, -1);
    check_int("1/(1 + exp(x^3))", 0, -1);
    check_int("exp(ln(x)^2)", 0, -1);

    /* 4. RootSum case */
    check_int("1/(x^5 + x + 1)", 0, 2);

    printf("Transcendental Risch engine: %d checks, %d failures\n", checks, failures);
    return failures != 0;
}
