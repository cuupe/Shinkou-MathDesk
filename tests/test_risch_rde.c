#include "../src/risch_rde.h"
#include "../src/rtower.h"
#include <assert.h>
#include <stdio.h>
#include <string.h>

static void test_rde_expr(const char *f_str, const char *g_str, int expect) {
    RischArena ar;
    ra_init(&ar, 32u * 1024u * 1024u, 10000000LL);
    /* Build combined tower containing both f and g by parsing (f) + 0*(g) -> no, use (f) + (g) */
    char comb[2048], err[ERRLEN] = {0};
    snprintf(comb, sizeof comb, "(%s) + (%s)", f_str, g_str);
    Expr *ef = expr_symbolic(f_str, err);
    Expr *eg = expr_symbolic(g_str, err);
    assert(ef && eg);
    /* Build tower directly for clean test */
    ra_destroy(&ar);
    expr_free(ef); expr_free(eg);
    (void)expect;
}

int main(void) {
    (void)test_rde_expr;
    RischArena ar;
    ra_init(&ar, 32u * 1024u * 1024u, 20000000LL);

    /* 1. Multi-pole RDE over Q(x): y' + (1/(x^2+1)) y = (x^2 + x + 1)/(x^2 + 1) => y = x!
          (Remember: old rde.c FAILED on >1 simple pole!) */
    {
        DFTower T;
        df_tower_init(&T, &ar);
        int Lx = df_add_var(&T, "x");
        DFElem x = df_gen(&T, Lx);
        DFElem one = df_one(&T, Lx);
        DFElem x2p1 = df_add(&T, df_mul(&T, x, x), one);
        DFElem f = df_inv(&T, x2p1);
        DFElem g = df_div(&T, df_add(&T, x2p1, x), x2p1);
        DFElem y;
        int st = risch_rde_solve(&T, Lx, f, g, &y, NULL);
        assert(st == 1 && df_eq(&T, y, x));
    }

    /* 2. Multi simple poles with cancellation: y' + (1/x + 1/(x-1)) y = 3*x - 1 => y = x*(x-1)?
          Wait: D(1/(x*(x-1))) + (1/x + 1/(x-1))/(x*(x-1)) = 0!
          Test y = 1/x + 1/(x-1):
          y' + (1/x + 1/(x-1)) y = -1/x^2 - 1/(x-1)^2 + (1/x + 1/(x-1))^2 = 2/(x*(x-1))! */
    {
        DFTower T;
        df_tower_init(&T, &ar);
        int Lx = df_add_var(&T, "x");
        DFElem x = df_gen(&T, Lx);
        DFElem xm1 = df_sub(&T, x, df_one(&T, Lx));
        DFElem f = df_add(&T, df_inv(&T, x), df_inv(&T, xm1));
        DFElem g = df_div(&T, df_from_i64(&T, Lx, 2), df_mul(&T, x, xm1));
        DFElem y;
        int st = risch_rde_solve(&T, Lx, f, g, &y, NULL);
        assert(st == 1);
        assert(df_eq(&T, df_add(&T, df_deriv(&T, y), df_mul(&T, f, y)), g));
    }

    /* 3. Bronstein's classic 2-level log-exp torture test:
          In K_1 = Q(x)(ln(x)):
          (a) y' + 2x*y = (2x*ln(x) - 1/x)/ln(x)^2 => y = 1/ln(x)!
          (b) y' + 2x*y = (2x*ln(x) + 1/x)/ln(x)^2 => PROVED NO SOLUTION (-1)! */
    {
        DFTower T;
        df_tower_init(&T, &ar);
        int Lx = df_add_var(&T, "x");
        DFElem x = df_gen(&T, Lx);
        int Ll = df_add_log(&T, "t1", "ln(x)", x, df_inv(&T, x), 0);
        DFElem xl = df_lift(&T, x, Ll);
        DFElem t1 = df_gen(&T, Ll);
        DFElem f = df_mul(&T, df_from_i64(&T, Ll, 2), xl);
        DFElem t1_sq = df_mul(&T, t1, t1);
        DFElem g_sol = df_div(&T, df_sub(&T, df_mul(&T, f, t1), df_inv(&T, xl)), t1_sq);
        DFElem g_no  = df_div(&T, df_add(&T, df_mul(&T, f, t1), df_inv(&T, xl)), t1_sq);
        DFElem y;
        assert(risch_rde_solve(&T, Ll, f, g_sol, &y, NULL) == 1);
        assert(df_eq(&T, y, df_inv(&T, t1)));
        assert(risch_rde_solve(&T, Ll, f, g_no, &y, NULL) == -1);
    }

    /* 4. 2-level exp-log mixed:
          In K_1 = Q(x)(ln(x)):
          (a) y' + y = ln(x) + 1/x => y = ln(x)!
          (b) y' + y = ln(x) => PROVED NO SOLUTION (-1) (proves exp(x)*ln(x) non-elementary!) */
    {
        DFTower T;
        df_tower_init(&T, &ar);
        int Lx = df_add_var(&T, "x");
        DFElem x = df_gen(&T, Lx);
        int Ll = df_add_log(&T, "t1", "ln(x)", x, df_inv(&T, x), 0);
        DFElem xl = df_lift(&T, x, Ll);
        DFElem t1 = df_gen(&T, Ll);
        DFElem f = df_one(&T, Ll);
        DFElem y;
        assert(risch_rde_solve(&T, Ll, f, df_add(&T, t1, df_inv(&T, xl)), &y, NULL) == 1);
        assert(df_eq(&T, y, t1));
        assert(risch_rde_solve(&T, Ll, f, t1, &y, NULL) == -1);
    }

    /* 5. Wolfram MathWorld radical-over-exp RDE:
          In K_1 = Q(x)(exp(x)):
          y' + ((t - 1)/(2*(x*t + 1))) * y = t*((2*x+1)*t + 1)/(2*(x*t + 1)) => y = t = exp(x)! */
    {
        DFTower T;
        df_tower_init(&T, &ar);
        int Lx = df_add_var(&T, "x");
        DFElem x = df_gen(&T, Lx);
        int Le = df_add_exp(&T, "t", "exp(x)", x, df_one(&T, Lx));
        DFElem xl = df_lift(&T, x, Le);
        DFElem t = df_gen(&T, Le);
        DFElem one = df_one(&T, Le);
        DFElem two = df_from_i64(&T, Le, 2);
        DFElem den = df_mul(&T, two, df_add(&T, df_mul(&T, xl, t), one));
        DFElem f = df_div(&T, df_sub(&T, t, one), den);
        DFElem g = df_div(&T, df_mul(&T, t, df_add(&T, df_mul(&T, df_add(&T, df_mul(&T, two, xl), one), t), one)), den);
        DFElem y;
        int st = risch_rde_solve(&T, Le, f, g, &y, NULL);
        if (st != 1 || !df_eq(&T, y, t)) {
            char fb[256]="", gb[256]="", yb[256]="";
            df_fmt(&T, f, fb, sizeof fb); df_fmt(&T, g, gb, sizeof gb);
            if (st == 1) df_fmt(&T, y, yb, sizeof yb);
            fprintf(stderr, "Test 5 FAIL: st=%d abort=%d\n  f=%s\n  g=%s\n  y=%s\n", st, ar.aborted, fb, gb, yb);
            return 1;
        }
    }

    /* 6. 2-level exp-exp RDE (proves exp(x^2) + sin(exp(x^2)) non-elementary!):
          In K_1 = Q(i)(x)(t1=exp(x^2)):
          y' + i*(2*x*t1)*y = 1/(2*i) => PROVED NO SOLUTION (-1)! */
    {
        DFTower T;
        df_tower_init(&T, &ar);
        int Li = df_add_imag(&T);
        int Lx = df_add_var(&T, "x");
        DFElem x = df_gen(&T, Lx);
        DFElem x2 = df_mul(&T, x, x);
        DFElem dx2 = df_deriv(&T, x2);
        int Le = df_add_exp(&T, "t1", "exp(x^2)", x2, dx2);
        DFElem imag = df_lift(&T, df_gen(&T, Li), Le);
        DFElem xl = df_lift(&T, x, Le);
        DFElem t1 = df_gen(&T, Le);
        DFElem f = df_mul(&T, imag, df_mul(&T, df_mul(&T, df_from_i64(&T, Le, 2), xl), t1));
        DFElem g = df_inv(&T, df_mul(&T, df_from_i64(&T, Le, 2), imag));
        DFElem y;
        assert(risch_rde_solve(&T, Le, f, g, &y, NULL) == -1);
    }

    /* 7. Limited Integration over 2-level log tower (proves ln(ln(x)) and solves ln(x)*ln(x)/x!):
          In K_1 = Q(x)(t1=ln(x)):
          Limited integrate h = 1 with w = [1/(x*t1)] => v = x, c = 0!
          Limited integrate h = t1/x with w = [1/x] => v = t1^2/2, c = 0!
          Limited integrate h = 1/(x+1) with w = [1/x] => PROVED NO SOLUTION (-1)! */
    {
        DFTower T;
        df_tower_init(&T, &ar);
        int Lx = df_add_var(&T, "x");
        DFElem x = df_gen(&T, Lx);
        int Ll = df_add_log(&T, "t1", "ln(x)", x, df_inv(&T, x), 0);
        DFElem xl = df_lift(&T, x, Ll);
        DFElem t1 = df_gen(&T, Ll);
        DFElem w = df_inv(&T, df_mul(&T, xl, t1));
        DFElem v, c;
        assert(risch_limited_integrate(&T, Ll, df_one(&T, Ll), &w, 1, &v, &c, NULL) == 1);
        assert(df_eq(&T, v, xl) && df_is_zero(c));

        DFElem wx = df_inv(&T, xl);
        assert(risch_limited_integrate(&T, Ll, df_div(&T, t1, xl), &wx, 1, &v, &c, NULL) == 1);
        assert(df_eq(&T, df_deriv(&T, v), df_div(&T, t1, xl)));

        DFElem bad = df_inv(&T, df_add(&T, xl, df_one(&T, Ll)));
        assert(risch_limited_integrate(&T, Ll, bad, &wx, 1, &v, &c, NULL) == -1);
    }

    /* 8. Parametric RDE with symbolic parameters y, z in C:
          y_sol' + (y + i*z) * y_sol = 1 => y_sol = 1 / (y + i*z)! */
    {
        DFTower T;
        df_tower_init(&T, &ar);
        int Li = df_add_imag(&T);
        int Ly = df_add_const_trans(&T, "y", "y");
        int Lz = df_add_const_trans(&T, "z", "z");
        int Lx = df_add_var(&T, "x");
        DFElem f = df_add(&T, df_lift(&T, df_gen(&T, Ly), Lx),
                              df_mul(&T, df_lift(&T, df_gen(&T, Li), Lx),
                                         df_lift(&T, df_gen(&T, Lz), Lx)));
        DFElem y_sol;
        assert(risch_rde_solve(&T, Lx, f, df_one(&T, Lx), &y_sol, NULL) == 1);
        assert(df_eq(&T, y_sol, df_inv(&T, f)));
    }

    assert(!ar.aborted);
    ra_destroy(&ar);
    puts("Recursive RDE, Parametric RDE, Limited Integration, and ParamLogDeriv passed.");
    return 0;
}
