/* Complete Recursive Transcendental Risch Differential Equation (RDE),
   Parametric RDE (Bronstein Chapters 6 & 7), Parametric Logarithmic Derivative,
   and Hermite Reduction over arbitrary-height differential field towers. */
#include "risch_rde.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ==================== Hermite Reduction (Bronstein §5.3) ==================== */

int risch_hermite_reduce(const DFTower *T, int L, DPoly A, DPoly B,
                         DFElem *g_out, DPoly *A_rem, DPoly *B_rem, StepLog *log) {
    A = dp_trim(A);
    B = dp_monic(T, B);
    if (g_out) *g_out = df_zero(T, L);
    if (dp_is_zero(A) || B.deg <= 0) {
        if (A_rem) *A_rem = dp_zero(L);
        if (B_rem) *B_rem = dp_one(T, L);
        return !T->ar->aborted;
    }
    DFSqFreeItem *sq = NULL;
    int nsq = dp_sqfree(T, B, &sq);
    if (nsq < 0 || T->ar->aborted) return 0;

    DFElem g_acc = df_zero(T, L);
    for (int idx = 0; idx < nsq && !T->ar->aborted; idx++) {
        int mult = sq[idx].mult;
        if (mult < 2) continue;
        DPoly V = sq[idx].poly;
        DPoly DV = dp_deriv_D(T, V);
        DPoly Vpow = dp_pow(T, V, mult);
        DPoly U = dp_quo(T, B, Vpow);
        for (int j = mult; j >= 2 && !T->ar->aborted; j--) {
            /* Solve (1 - j) * U * DV * P + V * Q = A with deg(P) < deg(V) */
            DPoly coeff = dp_scale(T, dp_mul(T, U, DV), df_from_i64(T, L - 1, 1 - j));
            DPoly P, Q;
            if (!dp_diophantine(T, coeff, V, A, &P, &Q)) return 0;
            if (!dp_is_zero(P)) {
                DPoly Vjm1 = dp_pow(T, V, j - 1);
                g_acc = df_add(T, g_acc, df_from_frac(T, L, P, Vjm1));
                /* A_new = Q - U * DP / ... wait: verify exact identity!
                   A = (1 - j) U DV P + V Q
                   D(P / V^(j-1)) = (DP * V - (j-1) P DV) / V^j
                   A / (U V^j) - D(P / V^(j-1)) = (A - U (DP * V - (j-1) P DV)) / (U V^j)
                                                = (V Q - U DP V) / (U V^j) = (Q - U DP) / (U V^(j-1))! */
                DPoly DP = dp_deriv_D(T, P);
                A = dp_sub(T, Q, dp_mul(T, U, DP));
            } else {
                A = Q;
            }
            B = dp_quo(T, B, V);
        }
    }
    if (T->ar->aborted) return 0;
    /* Reduce A mod B in case polynomial part appeared */
    DPoly quo_p, rem_p;
    dp_divrem(T, A, B, &quo_p, &rem_p);
    /* Wait: if deg(A) < deg(B) originally and we subtract D(P/V^(j-1)), for DF_EXP
       deg(DP) <= deg(P) < deg(V), so deg(U*DP) < deg(U*V) <= deg(B), hence quo_p is always 0! */
    if (!dp_is_zero(quo_p)) return 0;
    /* Re-reduce rem_p / B by gcd in case A became divisible by a factor of B */
    if (!dp_is_zero(rem_p) && B.deg > 0) {
        DPoly g = dp_gcd(T, rem_p, B);
        if (g.deg > 0) {
            rem_p = dp_quo(T, rem_p, g);
            B = dp_monic(T, dp_quo(T, B, g));
        }
    } else if (dp_is_zero(rem_p)) {
        B = dp_one(T, L);
    }
    if (log && !df_is_zero(g_acc)) {
        char gs[512];
        if (df_fmt(T, g_acc, gs, sizeof gs))
            step(log, "  Hermite 降阶提取有理部分：%s\n", gs);
    }
    if (g_out) *g_out = g_acc;
    if (A_rem) *A_rem = rem_p;
    if (B_rem) *B_rem = B;
    return !T->ar->aborted;
}

/* Helper: canonical split of f in F_L into:
   f = poly_part + spec_num/spec_den + norm_num/norm_den
   where norm_num/norm_den is proper (deg < deg(norm_den)) and norm_den is monic normal,
   spec_num/spec_den is proper with spec_den = t^m (only for DF_EXP). */
static int canonical_split(const DFTower *T, int L, DFElem f,
                           DPoly *poly_part, DPoly *spec_num, DPoly *spec_den,
                           DPoly *norm_num, DPoly *norm_den) {
    f = df_lift(T, f, L);
    DPoly q, r;
    dp_divrem(T, f.num, f.den, &q, &r);
    DPoly dn, ds;
    dp_split(T, f.den, &dn, &ds);
    dn = dp_monic(T, dn);
    ds = dp_monic(T, ds);
    DPoly an = dp_zero(L), as = dp_zero(L);
    if (!dp_is_zero(r)) {
        if (ds.deg == 0) {
            an = r;
        } else if (dn.deg == 0) {
            as = r;
        } else {
            /* r / (dn * ds) = an / dn + as / ds => an * ds + as * dn = r */
            if (!dp_diophantine(T, ds, dn, r, &an, &as)) return 0;
            /* Reduce as mod ds, adding any quotient to poly_part */
            DPoly q2, r2;
            dp_divrem(T, as, ds, &q2, &r2);
            q = dp_add(T, q, q2);
            as = r2;
        }
    }
    if (poly_part) *poly_part = q;
    if (spec_num) *spec_num = as;
    if (spec_den) *spec_den = ds;
    if (norm_num) *norm_num = an;
    if (norm_den) *norm_den = dn;
    return !T->ar->aborted;
}

/* ==================== Parametric Logarithmic Derivative (Bronstein §7.3) ==================== */

/* Trace of H(t) in K[t]/(B(t)) via Newton sums (B monic) */
static DFElem poly_trace(const DFTower *T, DPoly H, DPoly B) {
    int subL = B.level - 1;
    if (B.deg <= 0 || dp_is_zero(H)) return df_zero(T, subL);
    int n = B.deg;
    DFElem *p = ra_alloc(T->ar, (size_t)(H.deg + 2) * sizeof(DFElem));
    if (!p) return df_zero(T, subL);
    p[0] = df_from_i64(T, subL, n);
    DFElem res = df_mul(T, H.c[0], p[0]);
    for (int j = 1; j <= H.deg && !T->ar->aborted; j++) {
        DFElem pj = df_mul(T, df_from_i64(T, subL, -j), dp_coeff(T, B, n - j));
        for (int k = 1; k < j; k++) {
            pj = df_sub(T, pj, df_mul(T, dp_coeff(T, B, n - k), p[j - k]));
        }
        p[j] = pj;
        if (!df_is_zero(H.c[j])) res = df_add(T, res, df_mul(T, H.c[j], pj));
    }
    return res;
}

/* Check if a proper normal square-free fraction A/B in F_{L-1}(t_L) is a logarithmic
   derivative DU/U with U in K[t_L] (i.e. all Rothstein-Trager residues are integers!).
   Returns +1 and sets *U_out = prod G_r^r (in F_L) if yes, -1 if no, 0 if aborted. */
static int normal_is_log_deriv(const DFTower *T, int L, DPoly A, DPoly B, DFElem *U_out) {
    if (dp_is_zero(A) || B.deg <= 0) {
        if (U_out) *U_out = df_one(T, L);
        return 1;
    }
    DPoly DB = dp_deriv_D(T, B);
    DParamPoly R = dp_rothstein_resultant(T, B, A, DB);
    if (T->ar->aborted || R.deg <= 0) return 0;
    R = dpp_monic(T, R);
    /* Every coefficient of monic R(z) MUST be a rational number (in Q), and R(z) must
       split completely into integer linear factors (z - r_i) over Q[z]! */
    BQPoly rq;
    if (!dpp_to_bqp(T, R, &rq)) return -1;
    BQPoly *facs = NULL;
    int *mults = NULL;
    int nf = bqp_factor_q(T->ar, rq, &facs, &mults);
    if (nf < 0 || T->ar->aborted) return 0;

    DFElem U = df_one(T, L);
    int deg_covered = 0;
    for (int i = 0; i < nf && !T->ar->aborted; i++) {
        if (facs[i].deg != 1) return -1; /* non-rational residue! */
        BigQ rt = bq_neg(facs[i].c[0]);
        int64_t r = 0;
        if (!bq_to_i64(rt, &r) || r == 0 || r < -200 || r > 200) return -1;
        DPoly Gr = dp_gcd(T, B, dp_sub(T, A, dp_scale(T, DB, df_from_i64(T, L - 1, r))));
        if (Gr.deg <= 0) return -1;
        deg_covered += Gr.deg;
        U = df_mul(T, U, df_pow(T, df_from_poly(T, L, Gr), (int)r));
    }
    if (T->ar->aborted) return 0;
    if (deg_covered != B.deg) return -1;
    if (U_out) *U_out = U;
    return 1;
}

/* Flatten a collection of DFElem's at level L over Q and solve
   vec[0] + sum_{j=0}^{s-1} m_j * vec[j+1] = 0 for m in Q^s.
   Actually, returns affine solution space:
     m = m0 + sum_{k=0}^{free_dim-1} lam_k * dir[k],
   Returns 1 if consistent (writing m0[0..s-1], free_dim, dir[k*s + j]), 0 if inconsistent, -1 on abort. */
typedef struct {
    int s;
    int free_dim;
    BigQ *m0;    /* length s */
    BigQ *dir;   /* free_dim x s */
} QAffineSpace;

/* Clean standalone recursive flattener into BigQ augmented rows [a_0 ... a_{s-1} | -target] */
typedef struct {
    const DFTower *T;
    int s;
    BigQ *mat;
    int rows, cap;
} QRowAcc;

static void qacc_push(QRowAcc *acc, const DFElem *elems_q) {
    /* elems_q[0..s-1] are column coeffs in F_0, elems_q[s] is target in F_0;
       equation is sum c_j m_j = -target */
    int all_zero = 1;
    for (int j = 0; j <= acc->s; j++) if (!bq_is_zero(elems_q[j].q)) { all_zero = 0; break; }
    if (all_zero) return;
    if (acc->rows >= acc->cap) {
        int ncap = acc->cap ? acc->cap * 2 : 64;
        if (ncap > 8192) { acc->T->ar->aborted = 1; return; }
        BigQ *nm = ra_alloc(acc->T->ar, (size_t)ncap * (size_t)(acc->s + 1) * sizeof(BigQ));
        if (!nm) return;
        if (acc->rows) memcpy(nm, acc->mat, (size_t)acc->rows * (size_t)(acc->s + 1) * sizeof(BigQ));
        acc->mat = nm;
        acc->cap = ncap;
    }
    BigQ *row = acc->mat + (size_t)acc->rows * (size_t)(acc->s + 1);
    for (int j = 0; j < acc->s; j++) row[j] = elems_q[j].q;
    row[acc->s] = bq_neg(elems_q[acc->s].q);
    acc->rows++;
}

static void qacc_flatten(QRowAcc *acc, int L, DFElem *elems) {
    const DFTower *T = acc->T;
    if (T->ar->aborted) return;
    int n = acc->s + 1;
    if (L == 0) { qacc_push(acc, elems); return; }
    DPoly *nums = ra_alloc(T->ar, (size_t)n * sizeof(DPoly));
    if (!nums) return;
    int max_deg = -1;
    if (df_is_alg_level(T, L)) {
        for (int i = 0; i < n; i++) {
            nums[i] = elems[i].num;
            if (nums[i].deg > max_deg) max_deg = nums[i].deg;
        }
    } else {
        DPoly common = dp_one(T, L);
        for (int i = 0; i < n && !T->ar->aborted; i++)
            if (!df_is_zero(elems[i]) && elems[i].den.deg > 0)
                common = dp_lcm(T, common, elems[i].den);
        for (int i = 0; i < n && !T->ar->aborted; i++) {
            if (df_is_zero(elems[i])) nums[i] = dp_zero(L);
            else if (dp_eq(T, common, elems[i].den)) nums[i] = elems[i].num;
            else nums[i] = dp_mul(T, elems[i].num, dp_quo(T, common, elems[i].den));
            if (nums[i].deg > max_deg) max_deg = nums[i].deg;
        }
    }
    if (T->ar->aborted || max_deg < 0) return;
    DFElem *sub = ra_alloc(T->ar, (size_t)n * sizeof(DFElem));
    if (!sub) return;
    for (int d = 0; d <= max_deg && !T->ar->aborted; d++) {
        int any = 0;
        for (int i = 0; i < n; i++) {
            sub[i] = dp_coeff(T, nums[i], d);
            if (!df_is_zero(sub[i])) any = 1;
        }
        if (any) qacc_flatten(acc, L - 1, sub);
    }
}

static int qacc_solve(QRowAcc *acc, QAffineSpace *out) {
    RischArena *ar = acc->T->ar;
    int s = acc->s;
    out->s = s;
    if (s == 0) {
        for (int r = 0; r < acc->rows; r++)
            if (!bq_is_zero(acc->mat[r])) return 0;
        out->free_dim = 0; out->m0 = NULL; out->dir = NULL;
        return 1;
    }
    out->m0 = ra_alloc(ar, (size_t)s * sizeof(BigQ));
    out->dir = ra_alloc(ar, (size_t)s * (size_t)s * sizeof(BigQ));
    if (!out->m0 || !out->dir) return -1;
    for (int i = 0; i < s; i++) out->m0[i] = bq_zero();
    for (int i = 0; i < s * s; i++) out->dir[i] = bq_zero();
    if (acc->rows == 0) {
        out->free_dim = s;
        for (int i = 0; i < s; i++) out->dir[i * s + i] = bq_one();
        return 1;
    }
    int cols = s + 1;
    int *piv = ra_alloc(ar, (size_t)(acc->rows + 1) * sizeof(int));
    int *is_piv = ra_calloc(ar, (size_t)s, sizeof(int));
    if (!piv || !is_piv) return -1;
    int rank = bq_rref(ar, acc->mat, acc->rows, cols, piv);
    if (rank < 0) return -1;
    for (int i = 0; i < rank; i++) {
        if (piv[i] == s) return 0; /* inconsistent */
        is_piv[piv[i]] = 1;
        out->m0[piv[i]] = acc->mat[i * cols + s];
    }
    int fd = 0;
    for (int c = 0; c < s; c++) {
        if (is_piv[c]) continue;
        BigQ *v = out->dir + (size_t)fd * (size_t)s;
        v[c] = bq_one();
        for (int i = 0; i < rank; i++) v[piv[i]] = bq_neg(acc->mat[i * cols + c]);
        fd++;
    }
    out->free_dim = fd;
    return 1;
}

static void qacc_add_block(QRowAcc *acc, int L, DFElem target, const DFElem *col_elems) {
    DFElem *v = ra_alloc(acc->T->ar, (size_t)(acc->s + 1) * sizeof(DFElem));
    if (!v) return;
    for (int j = 0; j < acc->s; j++) v[j] = df_lift(acc->T, col_elems[j], L);
    v[acc->s] = df_lift(acc->T, target, L);
    qacc_flatten(acc, L, v);
}

int risch_param_log_deriv(const DFTower *T, int L, DFElem f,
                          const DFElem *shifts, int nshifts,
                          int *m_out, DFElem *w_out) {
    RischArena *ar = T->ar;
    if (ar->aborted) return 0;
    f = df_lift(T, f, L);

    /* Base case: constant field (D == 0) */
    if (L < T->var_level) {
        if (nshifts == 0) {
            if (df_is_zero(f)) {
                if (w_out) *w_out = df_one(T, L);
                return 1;
            }
            return -1;
        }
        QRowAcc acc = {T, nshifts, NULL, 0, 0};
        qacc_add_block(&acc, L, f, shifts);
        if (ar->aborted) return 0;
        QAffineSpace sp;
        int ok = qacc_solve(&acc, &sp);
        if (ok < 0) return 0;
        if (ok == 0) return -1;
        /* If free_dim == 0, check unique solution is integer */
        if (sp.free_dim == 0) {
            for (int j = 0; j < nshifts; j++) {
                int64_t iv = 0;
                if (!bq_to_i64(sp.m0[j], &iv) || iv < -10000 || iv > 10000) return -1;
                if (m_out) m_out[j] = (int)iv;
            }
            if (w_out) *w_out = df_one(T, L);
            return 1;
        }
        /* Try particular solution m0 if all entries are integers */
        int all_int = 1;
        for (int j = 0; j < nshifts; j++) {
            int64_t iv = 0;
            if (!bq_to_i64(sp.m0[j], &iv) || iv < -10000 || iv > 10000) { all_int = 0; break; }
        }
        if (all_int) {
            for (int j = 0; j < nshifts; j++) {
                int64_t iv = 0; bq_to_i64(sp.m0[j], &iv);
                if (m_out) m_out[j] = (int)iv;
            }
            if (w_out) *w_out = df_one(T, L);
            return 1;
        }
        return 0;
    }

    /* Fast path when nshifts == 0: check directly if f = Dw/w in F_L */
    if (nshifts == 0) {
        DPoly fp, fs_n, fs_d, fn_n, fn_d;
        if (!canonical_split(T, L, f, &fp, &fs_n, &fs_d, &fn_n, &fn_d)) return 0;
        /* Dw/w cannot have poly deg >= 1 or special negative powers */
        if (fp.deg >= 1 || !dp_is_zero(fs_n)) return -1;
        DFElem herm_g;
        DPoly A_rem, B_rem;
        if (!risch_hermite_reduce(T, L, fn_n, fn_d, &herm_g, &A_rem, &B_rem, NULL)) return 0;
        if (!df_is_zero(herm_g)) return -1; /* higher-order normal poles! */
        DFElem U;
        int nr = normal_is_log_deriv(T, L, A_rem, B_rem, &U);
        if (nr != 1) return nr;
        DFElem rem = df_sub(T, f, df_div(T, df_deriv(T, U), U));
        DFElem rem_low;
        if (!df_project(T, rem, L - 1, &rem_low)) return -1;
        if (T->gen[L].kind == DF_EXP) {
            /* rem_low = Dc0/c0 + m_s * eta_L => rem_low + m_s * (-eta_L) = Dc0/c0 */
            DFElem neg_eta = df_neg(T, T->gen[L].dt);
            int ms = 0;
            DFElem c0;
            int sub_r = risch_param_log_deriv(T, L - 1, rem_low, &neg_eta, 1, &ms, &c0);
            if (sub_r != 1) return sub_r;
            DFElem w = df_mul(T, U, df_mul(T, df_pow(T, df_gen(T, L), ms), df_lift(T, c0, L)));
            if (!df_eq(T, df_div(T, df_deriv(T, w), w), f)) return 0;
            if (w_out) *w_out = w;
            return 1;
        } else {
            DFElem c0;
            int sub_r = risch_param_log_deriv(T, L - 1, rem_low, NULL, 0, NULL, &c0);
            if (sub_r != 1) return sub_r;
            DFElem w = df_mul(T, U, df_lift(T, c0, L));
            if (!df_eq(T, df_div(T, df_deriv(T, w), w), f)) return 0;
            if (w_out) *w_out = w;
            return 1;
        }
    }

    /* General parametric case: nshifts >= 1 */
    int ntot = nshifts + 1;
    DPoly *pp = ra_alloc(ar, (size_t)ntot * sizeof(DPoly));
    DPoly *sn = ra_alloc(ar, (size_t)ntot * sizeof(DPoly));
    DPoly *sd = ra_alloc(ar, (size_t)ntot * sizeof(DPoly));
    DPoly *an = ra_alloc(ar, (size_t)ntot * sizeof(DPoly));
    DPoly *bn = ra_alloc(ar, (size_t)ntot * sizeof(DPoly));
    DFElem *hg = ra_alloc(ar, (size_t)ntot * sizeof(DFElem));
    if (!pp || !sn || !sd || !an || !bn || !hg) return 0;

    DPoly Blcm = dp_one(T, L);
    for (int i = 0; i < ntot && !ar->aborted; i++) {
        DFElem cur = (i == 0) ? f : df_lift(T, shifts[i - 1], L);
        DPoly nn, nd;
        if (!canonical_split(T, L, cur, &pp[i], &sn[i], &sd[i], &nn, &nd)) return 0;
        if (!risch_hermite_reduce(T, L, nn, nd, &hg[i], &an[i], &bn[i], NULL)) return 0;
        if (bn[i].deg > 0) Blcm = dp_lcm(T, Blcm, bn[i]);
    }
    if (ar->aborted) return 0;

    /* Collect Q-linear constraints on m[0..nshifts-1]:
       1. poly part of degree >= 1 must vanish
       2. special negative part sn/sd must vanish
       3. Hermite rational part hg must vanish
       4. non-constant residue derivative along Blcm must vanish */
    QRowAcc acc = {T, nshifts, NULL, 0, 0};

    /* 1. Poly terms of deg >= 1 */
    int max_pdeg = 0;
    for (int i = 0; i < ntot; i++) if (pp[i].deg > max_pdeg) max_pdeg = pp[i].deg;
    DFElem *col_tmp = ra_alloc(ar, (size_t)nshifts * sizeof(DFElem));
    if (!col_tmp) return 0;
    for (int d = 1; d <= max_pdeg && !ar->aborted; d++) {
        DFElem t0 = dp_coeff(T, pp[0], d);
        for (int j = 0; j < nshifts; j++) col_tmp[j] = dp_coeff(T, pp[j + 1], d);
        qacc_add_block(&acc, L - 1, t0, col_tmp);
    }

    /* 2. Special negative part */
    {
        DFElem s0 = df_from_frac(T, L, sn[0], sd[0]);
        for (int j = 0; j < nshifts; j++) col_tmp[j] = df_from_frac(T, L, sn[j + 1], sd[j + 1]);
        qacc_add_block(&acc, L, s0, col_tmp);
    }

    /* 3. Hermite part */
    qacc_add_block(&acc, L, hg[0], hg + 1);

    /* 4. Simple normal pole residue constancy along Blcm */
    DPoly *Hs = NULL;
    if (Blcm.deg > 0) {
        Hs = ra_alloc(ar, (size_t)ntot * sizeof(DPoly));
        if (!Hs) return 0;
        DPoly DBlcm = dp_deriv_D(T, Blcm);
        DPoly Blcm_t = dp_deriv_t(T, Blcm);
        DPoly Blcm_D = dp_deriv_coeff(T, Blcm);
        DPoly inv_DB, dummy;
        DPoly g = dp_xgcd(T, DBlcm, Blcm, &inv_DB, &dummy);
        if (g.deg != 0 || ar->aborted) return 0;
        for (int i = 0; i < ntot; i++) {
            DPoly num_i = dp_mul(T, an[i], dp_quo(T, Blcm, bn[i]));
            Hs[i] = dp_rem(T, dp_mul(T, num_i, inv_DB), Blcm);
        }
        /* Residue derivative numerator: (H^D * B_t - H_t * B^D) mod B */
        DPoly *Rs = ra_alloc(ar, (size_t)ntot * sizeof(DPoly));
        if (!Rs) return 0;
        for (int i = 0; i < ntot; i++) {
            DPoly hd = dp_deriv_coeff(T, Hs[i]);
            DPoly ht = dp_deriv_t(T, Hs[i]);
            Rs[i] = dp_rem(T, dp_sub(T, dp_mul(T, hd, Blcm_t), dp_mul(T, ht, Blcm_D)), Blcm);
        }
        for (int d = 0; d < Blcm.deg && !ar->aborted; d++) {
            DFElem t0 = dp_coeff(T, Rs[0], d);
            for (int j = 0; j < nshifts; j++) col_tmp[j] = dp_coeff(T, Rs[j + 1], d);
            qacc_add_block(&acc, L - 1, t0, col_tmp);
        }
    }
    if (ar->aborted) return 0;

    QAffineSpace sp;
    int ok = qacc_solve(&acc, &sp);
    if (ok < 0) return 0;
    if (ok == 0) return -1; /* Contradiction! */

    /* Case A: m is uniquely determined (free_dim == 0) */
    if (sp.free_dim == 0) {
        int *m_cand = ra_alloc(ar, (size_t)nshifts * sizeof(int));
        if (!m_cand) return 0;
        DFElem combined = f;
        for (int j = 0; j < nshifts; j++) {
            int64_t iv = 0;
            if (!bq_to_i64(sp.m0[j], &iv) || iv < -10000 || iv > 10000) return -1;
            m_cand[j] = (int)iv;
            if (iv != 0)
                combined = df_add(T, combined, df_mul(T, df_from_i64(T, L, iv), df_lift(T, shifts[j], L)));
        }
        DFElem w;
        int r0 = risch_param_log_deriv(T, L, combined, NULL, 0, NULL, &w);
        if (r0 != 1) return r0;
        if (m_out) for (int j = 0; j < nshifts; j++) m_out[j] = m_cand[j];
        if (w_out) *w_out = w;
        return 1;
    }

    /* Case B: free_dim > 0. Reduce to level L-1 using the affine parametrization!
       Note: m = m0 + sum_{k=0}^{d-1} lam_k * dir[k].
       Let scale_D = lcm of denominators in m0 and dir so integer mu_k = lam_k (wait: solve over Z
       by first pushing degree-0 part down to L-1 when m0 & dir are integers, or rational-scaled!). */
    BigInt lcm_den = bi_one();
    for (int j = 0; j < nshifts; j++) lcm_den = bi_lcm(ar, lcm_den, sp.m0[j].den);
    for (int k = 0; k < sp.free_dim; k++)
        for (int j = 0; j < nshifts; j++)
            lcm_den = bi_lcm(ar, lcm_den, sp.dir[k * nshifts + j].den);
    int64_t ld_val = 1;
    if (!bi_fits_i64(lcm_den, &ld_val) || ld_val > 64) return 0;

    /* Build degree-0 target & shift vectors at level L-1 (adjusting by -eta_L * trace(H) if DF_EXP) */
    DFElem base_terms[32];
    memset(base_terms, 0, sizeof base_terms);
    if (ntot > 32) return 0;
    for (int i = 0; i < ntot; i++) {
        base_terms[i] = dp_coeff(T, pp[i], 0);
        if (Blcm.deg > 0 && T->gen[L].kind == DF_EXP) {
            DFElem tr = poly_trace(T, Hs[i], Blcm);
            base_terms[i] = df_sub(T, base_terms[i], df_mul(T, T->gen[L].dt, tr));
        }
    }

    /* Form f_low = sum (m0_j * base_terms[j+1]) + base_terms[0] */
    DFElem f_low = base_terms[0];
    for (int j = 0; j < nshifts; j++) {
        if (!bq_is_zero(sp.m0[j]))
            f_low = df_add(T, f_low, df_mul(T, df_from_q(T, L - 1, sp.m0[j]), base_terms[j + 1]));
    }
    int is_exp = (T->gen[L].kind == DF_EXP);
    int sub_s = sp.free_dim + (is_exp ? 1 : 0);
    DFElem *sub_shifts = ra_alloc(ar, (size_t)(sub_s ? sub_s : 1) * sizeof(DFElem));
    int *sub_m = ra_alloc(ar, (size_t)(sub_s ? sub_s : 1) * sizeof(int));
    if (!sub_shifts || !sub_m) return 0;
    for (int k = 0; k < sp.free_dim; k++) {
        DFElem v = df_zero(T, L - 1);
        for (int j = 0; j < nshifts; j++) {
            BigQ dkj = sp.dir[k * nshifts + j];
            if (!bq_is_zero(dkj))
                v = df_add(T, v, df_mul(T, df_from_q(T, L - 1, dkj), base_terms[j + 1]));
        }
        sub_shifts[k] = v;
    }
    if (is_exp) sub_shifts[sp.free_dim] = df_neg(T, T->gen[L].dt);

    /* Wait: if ld_val == 1 (all m0 and dir are integers, which is 99.9% of cases including B_lcm==1),
       recurse directly! */
    if (ld_val == 1) {
        DFElem c0;
        int sr = risch_param_log_deriv(T, L - 1, f_low, sub_shifts, sub_s, sub_m, &c0);
        if (sr != 1) return sr;
        int *m_cand = ra_alloc(ar, (size_t)nshifts * sizeof(int));
        if (!m_cand) return 0;
        DFElem combined = f;
        for (int j = 0; j < nshifts; j++) {
            BigQ mj = sp.m0[j];
            for (int k = 0; k < sp.free_dim; k++)
                mj = bq_add(ar, mj, bq_mul(ar, bq_from_i64(sub_m[k]), sp.dir[k * nshifts + j]));
            int64_t iv = 0;
            if (!bq_to_i64(mj, &iv) || iv < -10000 || iv > 10000) return -1;
            m_cand[j] = (int)iv;
            if (iv != 0)
                combined = df_add(T, combined, df_mul(T, df_from_i64(T, L, iv), df_lift(T, shifts[j], L)));
        }
        DFElem w;
        int vr = risch_param_log_deriv(T, L, combined, NULL, 0, NULL, &w);
        if (vr != 1) return vr;
        if (m_out) for (int j = 0; j < nshifts; j++) m_out[j] = m_cand[j];
        if (w_out) *w_out = w;
        return 1;
    }
    return 0;
}

/* ==================== Parametric Risch Differential Equation (Bronstein §7.1) ==================== */

/* Helper: apply a linear subspace transform M (new_m x old_m in C) to an array of old_m DFElems or DPolys.
   new_vec[k] = sum_{i=0}^{old_m-1} M[k * old_m + i] * old_vec[i]. */
static DPoly *transform_dpoly_vec(const DFTower *T, int L, const DPoly *old_v, int old_m,
                                  const DFElem *M, int new_m) {
    DPoly *nv = ra_alloc(T->ar, (size_t)(new_m ? new_m : 1) * sizeof(DPoly));
    if (!nv) return NULL;
    for (int k = 0; k < new_m; k++) {
        DPoly acc = dp_zero(L);
        for (int i = 0; i < old_m; i++) {
            DFElem ck = M[k * old_m + i];
            if (!df_is_zero(ck) && !dp_is_zero(old_v[i]))
                acc = dp_add(T, acc, dp_scale(T, old_v[i], df_lift(T, ck, L - 1)));
        }
        nv[k] = acc;
    }
    return nv;
}

static DFElem *compose_c_matrices(const DFTower *T, int const_L,
                                  const DFElem *M1, int r1, int mid,
                                  const DFElem *M2, int c2) {
    /* Returns M1 * M2 of shape r1 x c2 (zeros when mid == 0) */
    DFElem *res = ra_alloc(T->ar, (size_t)(r1 ? r1 : 1) * (size_t)(c2 ? c2 : 1) * sizeof(DFElem));
    if (!res) return NULL;
    for (int i = 0; i < r1; i++) {
        for (int j = 0; j < c2; j++) {
            DFElem s = df_zero(T, const_L);
            for (int k = 0; k < mid; k++) {
                DFElem a = M1[i * mid + k], b = M2[k * c2 + j];
                if (!df_is_zero(a) && !df_is_zero(b)) s = df_add(T, s, df_mul(T, a, b));
            }
            res[i * c2 + j] = s;
        }
    }
    return res;
}

/* Compute C-nullspace of a list of m DPolys at level L (treating each poly as a DFElem in F_L) */
static int dpoly_c_nullspace(const DFTower *T, int L, const DPoly *polys, int m, DFElem **basis_out) {
    if (m <= 0) { *basis_out = NULL; return 0; }
    DFElem *elems = ra_alloc(T->ar, (size_t)m * sizeof(DFElem));
    if (!elems) return -1;
    for (int i = 0; i < m; i++) elems[i] = df_from_poly(T, L, polys[i]);
    return df_c_nullspace(T, L, elems, m, basis_out);
}

/* Solve Monic Parametric Polynomial RDE:
   D(q) + B * q = sum_{i=0}^{m-1} c_i * C[i],   deg(q) <= n,   B, C[i] in F_{L-1}[t_L].
   Output basis vectors have q[k] in F_{L-1}[t_L] and c[k * m + i] in C. */
typedef struct {
    int dim;
    int m;
    DPoly *q;
    DFElem *c;
} PolyParamSol;

static int param_monic_poly_rde(const DFTower *T, int L, DPoly B, const DPoly *C_in, int m,
                                int n, PolyParamSol *out, StepLog *log) {
    RischArena *ar = T->ar;
    int const_L = T->var_level - 1;
    B = dp_trim(B);

    if (n < 0) {
        /* q must be 0; solve sum c_i C[i] = 0 */
        DFElem *ns = NULL;
        int dim = dpoly_c_nullspace(T, L, C_in, m, &ns);
        if (dim < 0) return 0;
        out->dim = dim; out->m = m;
        out->q = ra_alloc(ar, (size_t)(dim ? dim : 1) * sizeof(DPoly));
        out->c = ns;
        if (!out->q) return 0;
        for (int k = 0; k < dim; k++) out->q[k] = dp_zero(L);
        return 1;
    }

    /* Active parameter subspace: cur_C[0..r-1] = sum cur_M[k*m + i] * C_in[i] */
    int r = m;
    DFElem *cur_M = ra_alloc(ar, (size_t)(m ? m : 1) * (size_t)(m ? m : 1) * sizeof(DFElem));
    DPoly *cur_C = ra_alloc(ar, (size_t)(m ? m : 1) * sizeof(DPoly));
    if (!cur_M || !cur_C) return 0;
    for (int i = 0; i < m; i++) {
        cur_C[i] = dp_trim(C_in[i]);
        for (int j = 0; j < m; j++)
            cur_M[i * m + j] = (i == j) ? df_one(T, const_L) : df_zero(T, const_L);
    }

    /* Eliminate excess degree terms > max(n, n + deg(B)) */
    int max_lhs_deg = B.deg > 0 ? n + B.deg : n;
    int max_c_deg = -1;
    for (int i = 0; i < r; i++) if (cur_C[i].deg > max_c_deg) max_c_deg = cur_C[i].deg;
    if (max_c_deg > max_lhs_deg && r > 0) {
        DPoly *tails = ra_alloc(ar, (size_t)r * sizeof(DPoly));
        if (!tails) return 0;
        for (int i = 0; i < r; i++) {
            if (cur_C[i].deg <= max_lhs_deg) {
                tails[i] = dp_zero(L);
            } else {
                int td = cur_C[i].deg - (max_lhs_deg + 1);
                DPoly tp = {L, td, ra_alloc(ar, (size_t)(td + 1) * sizeof(DFElem))};
                if (!tp.c) return 0;
                for (int d = 0; d <= td; d++) tp.c[d] = cur_C[i].c[max_lhs_deg + 1 + d];
                tails[i] = dp_trim(tp);
            }
        }
        DFElem *ns = NULL;
        int nr = dpoly_c_nullspace(T, L, tails, r, &ns);
        if (nr < 0) return 0;
        cur_C = transform_dpoly_vec(T, L, cur_C, r, ns, nr);
        cur_M = compose_c_matrices(T, const_L, ns, nr, r, cur_M, m);
        r = nr;
        if (ar->aborted) return 0;
    }

    /* Case 1: deg(B) > 0 (top-down exact division; homogeneous kernel is 0!) */
    if (B.deg > 0) {
        int dB = B.deg;
        DFElem inv_bH = df_inv(T, B.c[dB]);
        DPoly *cur_Q = ra_alloc(ar, (size_t)(r ? r : 1) * sizeof(DPoly));
        if (!cur_Q) return 0;
        for (int k = 0; k < r; k++) cur_Q[k] = dp_zero(L);

        for (int j = n; j >= 0 && !ar->aborted; j--) {
            for (int k = 0; k < r; k++) {
                DFElem cj = dp_coeff(T, cur_C[k], j + dB);
                if (df_is_zero(cj)) continue;
                DFElem qj = df_mul(T, cj, inv_bH);
                DPoly mono = dp_scale(T, dp_pow(T, dp_var(T, L), j), qj);
                cur_Q[k] = dp_add(T, cur_Q[k], mono);
                DPoly contrib = dp_add(T, dp_deriv_D(T, mono), dp_mul(T, B, mono));
                cur_C[k] = dp_sub(T, cur_C[k], contrib);
            }
        }
        if (ar->aborted) return 0;
        /* Residual cur_C must vanish! */
        DFElem *ns = NULL;
        int dim = dpoly_c_nullspace(T, L, cur_C, r, &ns);
        if (dim < 0) return 0;
        out->dim = dim; out->m = m;
        out->q = transform_dpoly_vec(T, L, cur_Q, r, ns, dim);
        out->c = compose_c_matrices(T, const_L, ns, dim, r, cur_M, m);
        return !ar->aborted;
    }

    /* Case 2: deg(B) <= 0 => B = b in F_{L-1} */
    DFElem b = dp_coeff(T, B, 0);

    /* Subcase 2a: Base variable DF_VAR (t = x, Dx = 1, F_{L-1} = C) -> direct linear system over C! */
    if (T->gen[L].kind == DF_VAR) {
        /* Unknowns: u = [q_0, q_1, ..., q_n, lam_0, ..., lam_{r-1}] in C^(n+1+r).
           Equations for each power j = 0..n:
             (j+1)*q_{j+1} + b*q_j - sum_{k=0}^{r-1} lam_k * cur_C[k][j] = 0. */
        int ncols = (n + 1) + r;
        int nrows = n + 1;
        DFElem *mat = ra_alloc(ar, (size_t)nrows * (size_t)ncols * sizeof(DFElem));
        int *piv = ra_alloc(ar, (size_t)(nrows + 1) * sizeof(int));
        int *is_piv = ra_calloc(ar, (size_t)ncols, sizeof(int));
        if (!mat || !piv || !is_piv) return 0;
        for (int j = 0; j < nrows; j++) {
            for (int c = 0; c < ncols; c++) mat[j * ncols + c] = df_zero(T, const_L);
            mat[j * ncols + j] = b;
            if (j + 1 <= n) mat[j * ncols + (j + 1)] = df_from_i64(T, const_L, j + 1);
            for (int k = 0; k < r; k++) {
                DFElem ck = dp_coeff(T, cur_C[k], j);
                if (!df_is_zero(ck)) mat[j * ncols + (n + 1) + k] = df_neg(T, ck);
            }
        }
        int rank = df_c_rref(T, const_L, mat, nrows, ncols, piv);
        if (rank < 0) return 0;
        for (int i = 0; i < rank; i++) is_piv[piv[i]] = 1;
        int nullity = ncols - rank;
        out->dim = nullity; out->m = m;
        out->q = ra_alloc(ar, (size_t)(nullity ? nullity : 1) * sizeof(DPoly));
        DFElem *lam_mat = ra_alloc(ar, (size_t)(nullity ? nullity : 1) * (size_t)(r ? r : 1) * sizeof(DFElem));
        if (!out->q || !lam_mat) return 0;
        int bi = 0;
        for (int col = 0; col < ncols; col++) {
            if (is_piv[col]) continue;
            DFElem *vec = ra_alloc(ar, (size_t)ncols * sizeof(DFElem));
            if (!vec) return 0;
            for (int c = 0; c < ncols; c++) vec[c] = df_zero(T, const_L);
            vec[col] = df_one(T, const_L);
            for (int i = 0; i < rank; i++) vec[piv[i]] = df_neg(T, mat[i * ncols + col]);
            DPoly qp = {L, n, ra_alloc(ar, (size_t)(n + 1) * sizeof(DFElem))};
            if (!qp.c) return 0;
            for (int j = 0; j <= n; j++) qp.c[j] = vec[j];
            out->q[bi] = dp_trim(qp);
            for (int k = 0; k < r; k++) lam_mat[bi * r + k] = vec[(n + 1) + k];
            bi++;
        }
        out->c = (m > 0) ? compose_c_matrices(T, const_L, lam_mat, nullity, r, cur_M, m) : NULL;
        return !ar->aborted;
    }

    /* Subcase 2b: DF_EXP (Dt = eta * t) -> powers j = 0..n COMPLETELY DECOUPLE! */
    if (T->gen[L].kind == DF_EXP) {
        DFElem eta = T->gen[L].dt;
        /* Track both active inhomogeneous basis (r vectors) and accumulated homogeneous solutions */
        DPoly *cur_Q = ra_alloc(ar, (size_t)(r ? r : 1) * sizeof(DPoly));
        DPoly *hom_Q = ra_alloc(ar, (size_t)(n + 4) * sizeof(DPoly));
        if (!cur_Q || !hom_Q) return 0;
        for (int k = 0; k < r; k++) cur_Q[k] = dp_zero(L);
        int nhom = 0;

        for (int j = 0; j <= n && !ar->aborted; j++) {
            DFElem bj = df_add(T, b, df_mul(T, df_from_i64(T, L - 1, j), eta));
            DFElem *hj = ra_alloc(ar, (size_t)(r ? r : 1) * sizeof(DFElem));
            if (!hj) return 0;
            for (int k = 0; k < r; k++) hj[k] = dp_coeff(T, cur_C[k], j);
            ParamRDESol sub;
            if (!risch_param_rde(T, L - 1, bj, hj, r, &sub, log)) return 0;

            /* Separate homogeneous vectors (all c == 0) from inhomogeneous subspace vectors */
            DPoly tj = dp_pow(T, dp_var(T, L), j);
            int next_r = 0;
            DFElem *sub_M = ra_alloc(ar, (size_t)(sub.dim ? sub.dim : 1) * (size_t)(r ? r : 1) * sizeof(DFElem));
            DFElem *sub_y = ra_alloc(ar, (size_t)(sub.dim ? sub.dim : 1) * sizeof(DFElem));
            if (!sub_M || !sub_y) return 0;
            for (int k = 0; k < sub.dim; k++) {
                int all_zero = 1;
                for (int i = 0; i < r; i++) {
                    if (!df_is_zero(sub.c[k * r + i])) { all_zero = 0; break; }
                }
                if (all_zero) {
                    if (!df_is_zero(sub.y[k]) && nhom < n + 4)
                        hom_Q[nhom++] = dp_scale(T, tj, sub.y[k]);
                } else {
                    for (int i = 0; i < r; i++) sub_M[next_r * r + i] = sub.c[k * r + i];
                    sub_y[next_r] = sub.y[k];
                    next_r++;
                }
            }
            DPoly *next_Q = transform_dpoly_vec(T, L, cur_Q, r, sub_M, next_r);
            for (int k = 0; k < next_r; k++) {
                if (!df_is_zero(sub_y[k]))
                    next_Q[k] = dp_add(T, next_Q[k], dp_scale(T, tj, sub_y[k]));
            }
            cur_C = transform_dpoly_vec(T, L, cur_C, r, sub_M, next_r);
            cur_M = compose_c_matrices(T, const_L, sub_M, next_r, r, cur_M, m);
            cur_Q = next_Q;
            r = next_r;
        }
        if (ar->aborted) return 0;
        int tot = nhom + r;
        out->dim = tot; out->m = m;
        out->q = ra_alloc(ar, (size_t)(tot ? tot : 1) * sizeof(DPoly));
        out->c = ra_alloc(ar, (size_t)(tot ? tot : 1) * (size_t)(m ? m : 1) * sizeof(DFElem));
        if (!out->q || !out->c) return 0;
        for (int k = 0; k < nhom; k++) {
            out->q[k] = hom_Q[k];
            for (int i = 0; i < m; i++) out->c[k * m + i] = df_zero(T, const_L);
        }
        for (int k = 0; k < r; k++) {
            out->q[nhom + k] = cur_Q[k];
            for (int i = 0; i < m; i++) out->c[(nhom + k) * m + i] = cur_M[k * m + i];
        }
        return !ar->aborted;
    }

    /* Subcase 2c: DF_LOG (Dt = theta in F_{L-1}) -> unified top-down recursive ParamRDE! */
    {
        DFElem theta = T->gen[L].dt;
        /* Optional gauge transformation if b != 0 and -b = Dw/w in F_{L-1} */
        DFElem gauge = df_one(T, L - 1);
        int gauged = 0;
        if (!df_is_zero(b)) {
            DFElem w0;
            int lr = risch_param_log_deriv(T, L - 1, df_neg(T, b), NULL, 0, NULL, &w0);
            if (lr == 0) return 0;
            if (lr == 1) {
                gauge = w0;
                gauged = 1;
                DFElem inv_w = df_inv(T, w0);
                for (int k = 0; k < r; k++) cur_C[k] = dp_scale(T, cur_C[k], inv_w);
                b = df_zero(T, L - 1);
            }
        }
        DPoly *cur_Q = ra_alloc(ar, (size_t)(r ? r : 1) * sizeof(DPoly));
        if (!cur_Q) return 0;
        for (int k = 0; k < r; k++) cur_Q[k] = dp_zero(L);

        for (int j = n; j >= 0 && !ar->aborted; j--) {
            DFElem *hj = ra_alloc(ar, (size_t)(r ? r : 1) * sizeof(DFElem));
            if (!hj) return 0;
            for (int k = 0; k < r; k++) hj[k] = dp_coeff(T, cur_C[k], j);
            ParamRDESol sub;
            if (!risch_param_rde(T, L - 1, b, hj, r, &sub, log)) return 0;

            /* Keep ALL basis vectors (including homogeneous kernel y=1 when b==0!) */
            int next_r = sub.dim;
            DPoly *next_Q = transform_dpoly_vec(T, L, cur_Q, r, sub.c, next_r);
            DPoly *next_C = transform_dpoly_vec(T, L, cur_C, r, sub.c, next_r);
            DFElem *next_M = compose_c_matrices(T, const_L, sub.c, next_r, r, cur_M, m);
            DPoly tj = dp_pow(T, dp_var(T, L), j);
            DPoly tjm1 = j > 0 ? dp_pow(T, dp_var(T, L), j - 1) : dp_zero(L);

            for (int k = 0; k < next_r; k++) {
                if (!df_is_zero(sub.y[k])) {
                    next_Q[k] = dp_add(T, next_Q[k], dp_scale(T, tj, sub.y[k]));
                    if (j > 0) {
                        DFElem shift = df_mul(T, df_from_i64(T, L - 1, j), df_mul(T, theta, sub.y[k]));
                        next_C[k] = dp_sub(T, next_C[k], dp_scale(T, tjm1, shift));
                    }
                }
            }
            cur_Q = next_Q;
            cur_C = next_C;
            cur_M = next_M;
            r = next_r;
        }
        if (ar->aborted) return 0;
        if (gauged) {
            for (int k = 0; k < r; k++) cur_Q[k] = dp_scale(T, cur_Q[k], gauge);
        }
        out->dim = r; out->m = m;
        out->q = cur_Q;
        out->c = cur_M;
        return !ar->aborted;
    }
}

/* Parametric SPDE (Bronstein §7.1):
   Solve A * D(q) + B * q = sum_{i=0}^{m-1} c_i * C[i] with deg(q) <= n. */
static int param_spde(const DFTower *T, int L, DPoly A, DPoly B, const DPoly *C_in, int m,
                      int n, PolyParamSol *out, StepLog *log) {
    RischArena *ar = T->ar;
    int const_L = T->var_level - 1;
    A = dp_trim(A);
    B = dp_trim(B);
    if (A.deg < 0) return 0;

    if (n < 0) {
        DFElem *ns = NULL;
        int dim = dpoly_c_nullspace(T, L, C_in, m, &ns);
        if (dim < 0) return 0;
        out->dim = dim; out->m = m;
        out->q = ra_alloc(ar, (size_t)(dim ? dim : 1) * sizeof(DPoly));
        out->c = ns;
        if (!out->q) return 0;
        for (int k = 0; k < dim; k++) out->q[k] = dp_zero(L);
        return 1;
    }

    if (A.deg == 0) {
        DFElem inv_a = df_inv(T, A.c[0]);
        DPoly Bn = dp_scale(T, B, inv_a);
        DPoly *Cn = ra_alloc(ar, (size_t)(m ? m : 1) * sizeof(DPoly));
        if (!Cn) return 0;
        for (int i = 0; i < m; i++) Cn[i] = dp_scale(T, C_in[i], inv_a);
        return param_monic_poly_rde(T, L, Bn, Cn, m, n, out, log);
    }

    /* Check G = gcd(A, B) */
    DPoly G = dp_gcd(T, A, B);
    int r = m;
    DFElem *cur_M = ra_alloc(ar, (size_t)(m ? m : 1) * (size_t)(m ? m : 1) * sizeof(DFElem));
    DPoly *cur_C = ra_alloc(ar, (size_t)(m ? m : 1) * sizeof(DPoly));
    if (!cur_M || !cur_C) return 0;
    for (int i = 0; i < m; i++) {
        cur_C[i] = dp_trim(C_in[i]);
        for (int j = 0; j < m; j++)
            cur_M[i * m + j] = (i == j) ? df_one(T, const_L) : df_zero(T, const_L);
    }
    if (G.deg > 0) {
        DPoly *rems = ra_alloc(ar, (size_t)(r ? r : 1) * sizeof(DPoly));
        if (!rems) return 0;
        for (int i = 0; i < r; i++) rems[i] = dp_rem(T, cur_C[i], G);
        DFElem *ns = NULL;
        int nr = dpoly_c_nullspace(T, L, rems, r, &ns);
        if (nr < 0) return 0;
        cur_C = transform_dpoly_vec(T, L, cur_C, r, ns, nr);
        cur_M = compose_c_matrices(T, const_L, ns, nr, r, cur_M, m);
        r = nr;
        A = dp_quo(T, A, G);
        B = dp_quo(T, B, G);
        for (int i = 0; i < r; i++) cur_C[i] = dp_quo(T, cur_C[i], G);
        if (ar->aborted) return 0;
    }

    if (A.deg == 0) {
        PolyParamSol sub;
        DFElem inv_a = df_inv(T, A.c[0]);
        DPoly Bn = dp_scale(T, B, inv_a);
        for (int i = 0; i < r; i++) cur_C[i] = dp_scale(T, cur_C[i], inv_a);
        if (!param_monic_poly_rde(T, L, Bn, cur_C, r, n, &sub, log)) return 0;
        out->dim = sub.dim; out->m = m;
        out->q = sub.q;
        out->c = (m > 0) ? compose_c_matrices(T, const_L, sub.c, sub.dim, r, cur_M, m) : NULL;
        return !ar->aborted;
    }

    /* Now gcd(A, B) = 1 and deg(A) > 0: solve B * R_i + A * Z_i = cur_C[i] */
    DPoly *R = ra_alloc(ar, (size_t)(r ? r : 1) * sizeof(DPoly));
    DPoly *next_C = ra_alloc(ar, (size_t)(r ? r : 1) * sizeof(DPoly));
    if (!R || !next_C) return 0;
    for (int i = 0; i < r && !ar->aborted; i++) {
        DPoly Z;
        if (!dp_diophantine(T, B, A, cur_C[i], &R[i], &Z)) return 0;
        next_C[i] = dp_sub(T, Z, dp_deriv_D(T, R[i]));
    }
    if (ar->aborted) return 0;

    DPoly next_B = dp_add(T, B, dp_deriv_D(T, A));
    PolyParamSol sub;
    if (!param_spde(T, L, A, next_B, next_C, r, n - A.deg, &sub, log)) return 0;

    /* Reconstruct q[k] = A * sub.q[k] + sum_{i=0}^{r-1} sub.c[k*r + i] * R[i] */
    out->dim = sub.dim; out->m = m;
    out->q = ra_alloc(ar, (size_t)(sub.dim ? sub.dim : 1) * sizeof(DPoly));
    if (!out->q) return 0;
    for (int k = 0; k < sub.dim; k++) {
        DPoly qk = dp_mul(T, A, sub.q[k]);
        for (int i = 0; i < r; i++) {
            DFElem ck = sub.c[k * r + i];
            if (!df_is_zero(ck) && !dp_is_zero(R[i]))
                qk = dp_add(T, qk, dp_scale(T, R[i], df_lift(T, ck, L - 1)));
        }
        out->q[k] = qk;
    }
    out->c = (m > 0) ? compose_c_matrices(T, const_L, sub.c, sub.dim, r, cur_M, m) : NULL;
    return !ar->aborted;
}

/* Normal denominator bound H in F_{L-1}[t_L] (Bronstein §6.1 & §7.1) */
static int compute_normal_denom_bound(const DFTower *T, int L, DFElem f,
                                      const DFElem *g, int m, DPoly *H_out) {
    DPoly dn, ds;
    dp_split(T, f.den, &dn, &ds);
    dn = dp_monic(T, dn);
    ds = dp_monic(T, ds);

    DPoly en = dp_one(T, L);
    for (int i = 0; i < m && !T->ar->aborted; i++) {
        if (df_is_zero(g[i])) continue;
        DPoly gn, gs;
        dp_split(T, g[i].den, &gn, &gs);
        if (gn.deg > 0) en = dp_lcm(T, en, gn);
    }
    if (T->ar->aborted) return 0;

    DFSqFreeItem *dfac = NULL, *efac = NULL;
    int nd = dp_sqfree(T, dn, &dfac);
    int ne = dp_sqfree(T, en, &efac);
    if (nd < 0 || ne < 0 || T->ar->aborted) return 0;

    DPoly H = dp_one(T, L);
    for (int i = 0; i < ne && !T->ar->aborted; i++) {
        DPoly Ej = efac[i].poly;
        int j = efac[i].mult;
        for (int k = 0; k < nd && Ej.deg > 0; k++) {
            DPoly w = dp_gcd(T, Ej, dfac[k].poly);
            if (w.deg > 0) {
                int r = dfac[k].mult;
                int exp_b = j - (r > 1 ? r : 1);
                if (exp_b > 0) H = dp_mul(T, H, dp_pow(T, w, exp_b));
                Ej = dp_quo(T, Ej, w);
            }
        }
        if (Ej.deg > 0 && j > 1) H = dp_mul(T, H, dp_pow(T, Ej, j - 1));
    }

    /* Check simple normal poles of f (mult == 1 in dfac) for cancellation via Rothstein-Trager resultant */
    DPoly D1 = dp_one(T, L);
    for (int k = 0; k < nd; k++) if (dfac[k].mult == 1) { D1 = dfac[k].poly; break; }
    if (D1.deg > 0 && !T->ar->aborted) {
        DPoly Dtilde = dp_mul(T, dp_quo(T, dn, D1), ds);
        DPoly DD1 = dp_deriv_D(T, D1);
        DPoly C = dp_mul(T, Dtilde, DD1);
        DParamPoly res = dp_rothstein_resultant(T, D1, f.num, C);
        if (T->ar->aborted) return 0;
        int *roots = NULL;
        int nr = dpp_integer_roots(T, res, 1, &roots);
        if (nr < 0) return 0;
        for (int i = 0; i < nr && !T->ar->aborted; i++) {
            int k = roots[i];
            if (k <= 0 || k > 64) { T->ar->aborted = 1; return 0; }
            DPoly Wk = dp_gcd(T, D1, dp_sub(T, f.num, dp_scale(T, C, df_from_i64(T, L - 1, k))));
            if (Wk.deg > 0) H = dp_lcm(T, H, dp_pow(T, Wk, k));
        }
    }
    *H_out = dp_monic(T, H);
    return !T->ar->aborted;
}

int risch_param_rde(const DFTower *T, int L, DFElem f,
                    const DFElem *g_in, int m, ParamRDESol *sol, StepLog *log) {
    RischArena *ar = T->ar;
    if (ar->aborted) return 0;
    int const_L = T->var_level > 0 ? T->var_level - 1 : 0;
    f = df_lift(T, f, L);
    DFElem *g = ra_alloc(ar, (size_t)(m ? m : 1) * sizeof(DFElem));
    if (!g) return 0;
    for (int i = 0; i < m; i++) g[i] = df_lift(T, g_in[i], L);

    /* Base case: L < var_level (constant field C, D == 0) */
    if (L < T->var_level) {
        if (!df_is_zero(f)) {
            DFElem inv_f = df_inv(T, f);
            sol->dim = m; sol->m = m;
            sol->y = ra_alloc(ar, (size_t)(m ? m : 1) * sizeof(DFElem));
            sol->c = ra_alloc(ar, (size_t)(m ? m : 1) * (size_t)(m ? m : 1) * sizeof(DFElem));
            if (!sol->y || !sol->c) return 0;
            for (int i = 0; i < m; i++) {
                sol->y[i] = df_mul(T, g[i], inv_f);
                for (int j = 0; j < m; j++)
                    sol->c[i * m + j] = (i == j) ? df_one(T, const_L) : df_zero(T, const_L);
            }
            return !ar->aborted;
        } else {
            DFElem *ns = NULL;
            int nullity = df_c_nullspace(T, L, g, m, &ns);
            if (nullity < 0) return 0;
            int tot = 1 + nullity;
            sol->dim = tot; sol->m = m;
            sol->y = ra_alloc(ar, (size_t)tot * sizeof(DFElem));
            sol->c = ra_alloc(ar, (size_t)tot * (size_t)(m ? m : 1) * sizeof(DFElem));
            if (!sol->y || !sol->c) return 0;
            sol->y[0] = df_one(T, L);
            for (int j = 0; j < m; j++) sol->c[j] = df_zero(T, const_L);
            for (int k = 0; k < nullity; k++) {
                sol->y[1 + k] = df_zero(T, L);
                for (int j = 0; j < m; j++) sol->c[(1 + k) * m + j] = ns[k * m + j];
            }
            return !ar->aborted;
        }
    }

    /* Stage 1: Normal denominator bound H */
    DPoly H;
    if (!compute_normal_denom_bound(T, L, f, g, m, &H)) return 0;

    /* Substitute y = q / H => D(q) + (f - DH/H) q = sum c_i (H * g_i) */
    DFElem H_el = df_from_poly(T, L, H);
    DFElem f_shifted = df_sub(T, f, df_from_frac(T, L, dp_deriv_D(T, H), H));
    DPoly A = f_shifted.den, B = f_shifted.num; /* A*Dq + B*q = sum c_i (A * H * g_i) */
    DFElem A_el = df_from_poly(T, L, A);

    DFElem *rhs = ra_alloc(ar, (size_t)(m ? m : 1) * sizeof(DFElem));
    DFElem *norm_parts = ra_alloc(ar, (size_t)(m ? m : 1) * sizeof(DFElem));
    if (!rhs || !norm_parts) return 0;
    int any_norm_pole = 0;
    for (int i = 0; i < m && !ar->aborted; i++) {
        rhs[i] = df_mul(T, A_el, df_mul(T, H_el, g[i]));
        DPoly pp, sn, sd, nn, nd;
        if (!canonical_split(T, L, rhs[i], &pp, &sn, &sd, &nn, &nd)) return 0;
        norm_parts[i] = df_from_frac(T, L, nn, nd);
        if (!df_is_zero(norm_parts[i])) any_norm_pole = 1;
    }
    if (ar->aborted) return 0;

    /* Restrict c to subspace where all normal poles cancel! */
    int r = m;
    DFElem *cur_M = ra_alloc(ar, (size_t)(m ? m : 1) * (size_t)(m ? m : 1) * sizeof(DFElem));
    if (!cur_M) return 0;
    for (int i = 0; i < m; i++)
        for (int j = 0; j < m; j++)
            cur_M[i * m + j] = (i == j) ? df_one(T, const_L) : df_zero(T, const_L);

    if (any_norm_pole && r > 0) {
        DFElem *ns = NULL;
        int nr = df_c_nullspace(T, L, norm_parts, r, &ns);
        if (nr < 0) return 0;
        DFElem *new_rhs = ra_alloc(ar, (size_t)(nr ? nr : 1) * sizeof(DFElem));
        if (!new_rhs) return 0;
        for (int k = 0; k < nr; k++) {
            DFElem acc = df_zero(T, L);
            for (int i = 0; i < r; i++) {
                DFElem ck = ns[k * r + i];
                if (!df_is_zero(ck)) acc = df_add(T, acc, df_mul(T, df_lift(T, ck, L), rhs[i]));
            }
            new_rhs[k] = acc;
        }
        rhs = new_rhs;
        cur_M = compose_c_matrices(T, const_L, ns, nr, r, cur_M, m);
        r = nr;
        if (ar->aborted) return 0;
    }

    /* Stage 2: Special denominator bound nb <= 0 (DF_EXP only) */
    int nb = 0;
    if (T->gen[L].kind == DF_EXP) {
        int nu_A = 0; while (nu_A <= A.deg && df_is_zero(A.c[nu_A])) nu_A++;
        int nu_B = B.deg < 0 ? 1000000 : 0;
        if (B.deg >= 0) while (nu_B <= B.deg && df_is_zero(B.c[nu_B])) nu_B++;
        int nu_C = 1000000;
        for (int i = 0; i < r; i++) {
            if (df_is_zero(rhs[i])) continue;
            int vnum = 0; while (vnum <= rhs[i].num.deg && df_is_zero(rhs[i].num.c[vnum])) vnum++;
            int vden = rhs[i].den.deg; /* pure power of t since normal part is 0 */
            int vc = vnum - vden;
            if (vc < nu_C) nu_C = vc;
        }
        if (nu_C == 1000000) nu_C = 0;
        if (nu_A < nu_B) nb = nu_C - nu_A;
        else if (nu_B < nu_A) nb = nu_C - nu_B;
        else {
            nb = nu_C - nu_A;
            DFElem rho = df_neg(T, df_div(T, B.c[nu_B], A.c[nu_A]));
            DFElem neg_eta = df_neg(T, T->gen[L].dt);
            int n0 = 0;
            DFElem w0;
            int lr = risch_param_log_deriv(T, L - 1, rho, &neg_eta, 1, &n0, &w0);
            if (lr == 0) return 0;
            if (lr == 1 && n0 < nb) nb = n0;
        }
        if (nb > 0) nb = 0;
        if (nb < -128) { ar->aborted = 1; return 0; }
        if (nb < 0) {
            /* Substitute q = t^nb * q_tilde */
            B = dp_add(T, B, dp_scale(T, A, df_mul(T, df_from_i64(T, L - 1, nb), T->gen[L].dt)));
            DFElem t_shift = df_pow(T, df_gen(T, L), -nb);
            for (int i = 0; i < r; i++) rhs[i] = df_mul(T, rhs[i], t_shift);
        }
        /* Check if any rhs[i] STILL has negative powers of t (den.deg > 0) -> constrain c! */
        DFElem *neg_parts = ra_alloc(ar, (size_t)(r ? r : 1) * sizeof(DFElem));
        if (!neg_parts) return 0;
        int any_neg = 0;
        for (int i = 0; i < r; i++) {
            DPoly pp, sn, sd, nn, nd;
            if (!canonical_split(T, L, rhs[i], &pp, &sn, &sd, &nn, &nd)) return 0;
            neg_parts[i] = df_from_frac(T, L, sn, sd);
            if (!df_is_zero(neg_parts[i])) any_neg = 1;
        }
        if (any_neg && r > 0) {
            DFElem *ns = NULL;
            int nr = df_c_nullspace(T, L, neg_parts, r, &ns);
            if (nr < 0) return 0;
            DFElem *new_rhs = ra_alloc(ar, (size_t)(nr ? nr : 1) * sizeof(DFElem));
            if (!new_rhs) return 0;
            for (int k = 0; k < nr; k++) {
                DFElem acc = df_zero(T, L);
                for (int i = 0; i < r; i++) {
                    DFElem ck = ns[k * r + i];
                    if (!df_is_zero(ck)) acc = df_add(T, acc, df_mul(T, df_lift(T, ck, L), rhs[i]));
                }
                new_rhs[k] = acc;
            }
            rhs = new_rhs;
            cur_M = compose_c_matrices(T, const_L, ns, nr, r, cur_M, m);
            r = nr;
        }
    }
    if (ar->aborted) return 0;

    /* Extract pure polynomials C[0..r-1] in F_{L-1}[t_L] */
    DPoly *C = ra_alloc(ar, (size_t)(r ? r : 1) * sizeof(DPoly));
    if (!C) return 0;
    for (int i = 0; i < r; i++) {
        if (!df_is_poly(T, rhs[i])) return 0;
        C[i] = rhs[i].num;
    }

    /* Stage 3: Polynomial degree bound n (Bronstein §6.3 & §7.1) */
    DFElem log_gauge = df_one(T, L - 1);
    int log_gauged = 0;
    int dA = A.deg, dB = B.deg, dC = -1;
    for (int i = 0; i < r; i++) if (C[i].deg > dC) dC = C[i].deg;
    int deg_bound = -1;

    if (T->gen[L].kind == DF_VAR) {
        if (dB < 0) deg_bound = (dC >= 0) ? (dC - dA + 1 > 0 ? dC - dA + 1 : 0) : 0;
        else if (dB > dA - 1) deg_bound = (dC >= 0) ? dC - dB : -1;
        else if (dB < dA - 1) deg_bound = (dC >= 0 && dC - dA + 1 > 0) ? dC - dA + 1 : 0;
        else {
            deg_bound = (dC >= 0 && dC - dB > 0) ? dC - dB : 0;
            BigQ ratio;
            if (df_to_q(T, df_neg(T, df_div(T, B.c[dB], A.c[dA])), &ratio)) {
                int64_t k = 0;
                if (bq_to_i64(ratio, &k) && k > deg_bound && k <= 256) deg_bound = (int)k;
            }
        }
    } else if (T->gen[L].kind == DF_EXP) {
        if (dB < 0) deg_bound = (dC >= 0 && dC - dA > 0) ? dC - dA : 0;
        else if (dB > dA) deg_bound = (dC >= 0) ? dC - dB : -1;
        else if (dB < dA) deg_bound = (dC >= 0 && dC - dA > 0) ? dC - dA : 0;
        else {
            deg_bound = (dC >= 0) ? dC - dA : -1;
            DFElem rho = df_neg(T, df_div(T, B.c[dB], A.c[dA]));
            DFElem neg_eta = df_neg(T, T->gen[L].dt);
            int n0 = 0;
            DFElem w0;
            int lr = risch_param_log_deriv(T, L - 1, rho, &neg_eta, 1, &n0, &w0);
            if (lr == 0) return 0;
            if (lr == 1 && n0 >= 0 && n0 > deg_bound) deg_bound = n0;
        }
    } else if (T->gen[L].kind == DF_LOG) {
        if (dB >= 0 && dB == dA) {
            DFElem rho = df_neg(T, df_div(T, B.c[dB], A.c[dA]));
            DFElem w0;
            int lr = risch_param_log_deriv(T, L - 1, rho, NULL, 0, NULL, &w0);
            if (lr == 0) return 0;
            if (lr == 1) {
                /* Gauge transform q = w0 * q_hat to cancel top term of B! */
                log_gauge = w0;
                log_gauged = 1;
                DFElem inv_w = df_inv(T, w0);
                B = dp_add(T, B, dp_scale(T, A, rho));
                for (int i = 0; i < r; i++) C[i] = dp_scale(T, C[i], inv_w);
                dB = B.deg;
            } else {
                deg_bound = (dC >= 0) ? dC - dA : -1;
            }
        }
        if (dB > dA) {
            deg_bound = (dC >= 0) ? dC - dB : -1;
        } else if (dB < dA) {
            deg_bound = (dC >= 0 && dC - dA + 1 > 0) ? dC - dA + 1 : 0;
            if (dB >= 0 && dB == dA - 1) {
                DFElem rho = df_neg(T, df_div(T, B.c[dB], A.c[dA]));
                DFElem theta = T->gen[L].dt;
                DFElem v_tmp, r_const;
                int lr = risch_limited_integrate(T, L - 1, rho, &theta, 1, &v_tmp, &r_const, NULL);
                if (lr == 0) return 0;
                if (lr == 1) {
                    BigQ rq;
                    int64_t k = 0;
                    if (df_to_q(T, r_const, &rq) && bq_to_i64(rq, &k) && k >= 0 && k <= 256) {
                        if ((int)k > deg_bound) deg_bound = (int)k;
                    }
                }
            }
        }
    }
    if (deg_bound > 256) { ar->aborted = 1; return 0; }

    /* Stage 4 & 5: Parametric SPDE + Monic Poly RDE */
    PolyParamSol psol;
    if (!param_spde(T, L, A, B, C, r, deg_bound, &psol, log)) return 0;

    /* Reconstruct y[k] = (log_gauge * t^nb * psol.q[k]) / H */
    sol->dim = psol.dim;
    sol->m = m;
    sol->y = ra_alloc(ar, (size_t)(psol.dim ? psol.dim : 1) * sizeof(DFElem));
    if (!sol->y) return 0;
    DFElem t_nb = (nb < 0) ? df_pow(T, df_gen(T, L), nb) : df_one(T, L);
    DFElem lg_lift = log_gauged ? df_lift(T, log_gauge, L) : df_one(T, L);
    for (int k = 0; k < psol.dim; k++) {
        DFElem yk = df_from_frac(T, L, psol.q[k], H);
        if (nb < 0) yk = df_mul(T, yk, t_nb);
        if (log_gauged) yk = df_mul(T, yk, lg_lift);
        sol->y[k] = yk;
    }
    sol->c = (m > 0) ? compose_c_matrices(T, const_L, psol.c, psol.dim, r, cur_M, m) : NULL;
    return !ar->aborted;
}

/* ==================== Standard RDE & Limited Integration Wrappers ==================== */

int risch_rde_solve(const DFTower *T, int L, DFElem f, DFElem g,
                    DFElem *y_out, StepLog *log) {
    f = df_lift(T, f, L);
    g = df_lift(T, g, L);
    if (df_is_zero(g)) {
        if (y_out) *y_out = df_zero(T, L);
        return 1;
    }
    ParamRDESol sol;
    if (!risch_param_rde(T, L, f, &g, 1, &sol, log)) return 0;
    for (int k = 0; k < sol.dim; k++) {
        DFElem c0 = sol.c[k];
        if (!df_is_zero(c0)) {
            DFElem y = df_div(T, sol.y[k], df_lift(T, c0, L));
            /* Independently verify D(y) + f * y == g! */
            DFElem lhs = df_add(T, df_deriv(T, y), df_mul(T, f, y));
            if (!df_eq(T, lhs, g)) return 0;
            if (y_out) *y_out = y;
            return 1;
        }
    }
    return -1; /* Every solution has c0 == 0 => proved no solution in F_L! */
}

int risch_limited_integrate(const DFTower *T, int L, DFElem h,
                            const DFElem *w, int s,
                            DFElem *v_out, DFElem *c_out, StepLog *log) {
    int m = s + 1;
    DFElem *G = ra_alloc(T->ar, (size_t)m * sizeof(DFElem));
    if (!G) return 0;
    G[0] = df_lift(T, h, L);
    for (int j = 0; j < s; j++) G[j + 1] = df_neg(T, df_lift(T, w[j], L));

    ParamRDESol sol;
    if (!risch_param_rde(T, L, df_zero(T, L), G, m, &sol, log)) return 0;
    int const_L = T->var_level - 1;
    for (int k = 0; k < sol.dim; k++) {
        DFElem c0 = sol.c[k * m + 0];
        if (!df_is_zero(c0)) {
            DFElem inv_c0 = df_inv(T, c0);
            DFElem v = df_mul(T, sol.y[k], df_lift(T, inv_c0, L));
            DFElem check = df_deriv(T, v);
            for (int j = 0; j < s; j++) {
                DFElem cj = df_mul(T, sol.c[k * m + (j + 1)], inv_c0);
                if (c_out) c_out[j] = df_lift(T, cj, const_L);
                check = df_add(T, check, df_mul(T, df_lift(T, cj, L), df_lift(T, w[j], L)));
            }
            if (!df_eq(T, check, G[0])) return 0;
            if (v_out) *v_out = v;
            return 1;
        }
    }
    return -1;
}
