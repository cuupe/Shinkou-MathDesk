#include "../src/dfield.h"
#include <assert.h>
#include <stdio.h>
#include <string.h>

int main(void) {
    RischArena ar;
    ra_init(&ar, 32u * 1024u * 1024u, 10000000LL);
    DFTower T;
    df_tower_init(&T, &ar);

    /* Build tower Q < Q(i) < Q(i)(x) < Q(i)(x)(ln(x)) < Q(i)(x)(ln(x))(exp(x^2)) */
    int Li = df_add_imag(&T);
    int Lx = df_add_var(&T, "x");
    DFElem x = df_gen(&T, Lx);
    DFElem inv_x = df_inv(&T, x);
    int Ll = df_add_log(&T, "t1", "ln(x)", x, inv_x, 0);
    DFElem x2 = df_mul(&T, x, x);
    DFElem dx2 = df_deriv(&T, x2);
    int Le = df_add_exp(&T, "t2", "exp(x^2)", df_lift(&T, x2, Ll), df_lift(&T, dx2, Ll));

    /* Check i^2 = -1 */
    DFElem imag = df_gen(&T, Li);
    assert(df_eq(&T, df_mul(&T, imag, imag), df_from_i64(&T, Li, -1)));

    /* Check derivative D(t1 * t2 / x) */
    DFElem t1 = df_lift(&T, df_gen(&T, Ll), Le);
    DFElem t2 = df_gen(&T, Le);
    DFElem xl = df_lift(&T, x, Le);
    DFElem f = df_div(&T, df_mul(&T, t1, t2), xl);
    DFElem df = df_deriv(&T, f);
    /* Expected: (1/x^2 + 2*t1 - t1/x^2) * t2 */
    DFElem exp_df = df_mul(&T, t2,
        df_sub(&T, df_add(&T, df_inv(&T, df_mul(&T, xl, xl)), df_mul(&T, df_from_i64(&T, Le, 2), t1)),
               df_div(&T, t1, df_mul(&T, xl, xl))));
    assert(df_eq(&T, df, exp_df));

    /* Check Rothstein-Trager resultant on t2/(t2^2 + 1) with Dt2 = 2x*t2 */
    /* B = t2^2 + 1, A = t2, C = DB = 4x*t2^2 -> Res = 16x^2 c^2 + 1 */
    DPoly B = dp_add(&T, dp_pow(&T, dp_var(&T, Le), 2), dp_one(&T, Le));
    DPoly A = dp_var(&T, Le);
    DPoly DB = dp_deriv_D(&T, B);
    DParamPoly res = dp_rothstein_resultant(&T, B, A, DB);
    assert(res.deg == 2);
    DParamPoly mon = dpp_monic(&T, res);
    /* Coefficient of c^0 in monic resultant is 1/(16x^2), NOT constant! */
    assert(!df_is_const(&T, mon.c[0]));

    /* Check Rothstein-Trager resultant on t/(t^2+1) with Dt = t (where B=t^2+1, A=t, DB=2t^2) */
    DFTower T2;
    df_tower_init(&T2, &ar);
    int Lx2 = df_add_var(&T2, "x");
    int Le2 = df_add_exp(&T2, "t", "exp(x)", df_gen(&T2, Lx2), df_one(&T2, Lx2));
    DPoly B2 = dp_add(&T2, dp_pow(&T2, dp_var(&T2, Le2), 2), dp_one(&T2, Le2));
    DPoly A2 = dp_var(&T2, Le2);
    DPoly DB2 = dp_deriv_D(&T2, B2);
    DParamPoly res2 = dp_rothstein_resultant(&T2, B2, A2, DB2);
    res2 = dpp_monic(&T2, res2);
    /* Must be c^2 + 1/4, all coeffs constant! */
    assert(res2.deg == 2 && df_is_const(&T2, res2.c[0]) && df_is_zero(res2.c[1]));
    BigQ c0;
    assert(df_to_q(&T2, res2.c[0], &c0) && bq_eq(c0, bq_from_frac(&ar, 1, 4)));

    /* Dynamic splitting GCD */
    DSplitGCD *pieces = NULL;
    int np = dp_modular_gcd_split(&T2, B2, A2, DB2, res2, &pieces);
    assert(np == 1 && pieces[0].G.deg_t == 1);

    /* Exact Q[x] factorization: x^4 + 4 = (x^2 - 2x + 2)(x^2 + 2x + 2) */
    BQPoly p4 = {4, ra_calloc(&ar, 5, sizeof(BigQ))};
    p4.c[0] = bq_from_i64(4); p4.c[4] = bq_one();
    BQPoly *facs = NULL; int *mults = NULL;
    int nf = bqp_factor_q(&ar, p4, &facs, &mults);
    assert(nf == 2 && facs[0].deg == 2 && facs[1].deg == 2 && mults[0] == 1 && mults[1] == 1);
    BQPoly check4 = bqp_mul(&ar, facs[0], facs[1]);
    assert(check4.deg == 4 && bq_eq(check4.c[0], bq_from_i64(4)) && bq_is_zero(check4.c[2]));

    /* Exact Q[x] factorization: x^6 - 1 = (x-1)(x+1)(x^2-x+1)(x^2+x+1) */
    BQPoly p6 = {6, ra_calloc(&ar, 7, sizeof(BigQ))};
    p6.c[0] = bq_from_i64(-1); p6.c[6] = bq_one();
    nf = bqp_factor_q(&ar, p6, &facs, &mults);
    assert(nf == 4);

    /* Exact Q[x] factorization: irreducible x^5 + x + 1 -> (x^2+x+1)(x^3-x^2+1) */
    BQPoly p5 = {5, ra_calloc(&ar, 6, sizeof(BigQ))};
    p5.c[0] = bq_one(); p5.c[1] = bq_one(); p5.c[5] = bq_one();
    nf = bqp_factor_q(&ar, p5, &facs, &mults);
    assert(nf == 2 && ((facs[0].deg == 2 && facs[1].deg == 3) || (facs[0].deg == 3 && facs[1].deg == 2)));

    /* Exact Q-linear dependence test */
    DFElem basis[2] = { df_lift(&T, inv_x, Le), df_lift(&T, dx2, Le) };
    DFElem target = df_add(&T, df_mul(&T, df_from_i64(&T, Le, 3), basis[0]),
                               df_mul(&T, df_from_q(&T, Le, bq_from_frac(&ar, -1, 2)), basis[1]));
    BigQ sol[2];
    assert(df_solve_q_linear(&T, Le, target, basis, 2, sol) == 1);
    assert(bq_eq(sol[0], bq_from_i64(3)) && bq_eq(sol[1], bq_from_frac(&ar, -1, 2)));

    /* Integer roots test: (z - 3)*(z + 2)*(2z - 1) = 2z^3 - 3z^2 - 11z + 6 */
    BQPoly pr = {3, ra_calloc(&ar, 4, sizeof(BigQ))};
    pr.c[0] = bq_from_i64(6); pr.c[1] = bq_from_i64(-11);
    pr.c[2] = bq_from_i64(-3); pr.c[3] = bq_from_i64(2);
    DParamPoly dpr = bqp_to_dpp(&T2, Lx2, pr);
    int *iroots = NULL;
    int nir = dpp_integer_roots(&T2, dpr, 1, &iroots);
    assert(nir == 1 && iroots[0] == 3);
    nir = dpp_integer_roots(&T2, dpr, 0, &iroots);
    assert(nir == 2);

    assert(!ar.aborted);
    ra_destroy(&ar);
    puts("Differential field tower, subresultant PRS, and Q[x] factoring passed.");
    return 0;
}
