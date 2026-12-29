#ifndef MD_RISCH_RDE_H
#define MD_RISCH_RDE_H
#include "calc.h"
#include "dfield.h"

/* Solution basis over constant field C = F_{var_level - 1} for Parametric RDE:
   D(y) + f * y = sum_{i=0}^{m-1} c_i * g_i,   y in F_L, c_i in C.
   Basis has `dim` vectors: for k in 0..dim-1,
     y[k] is in F_L,
     c[k * m + i] is in C = F_{var_level - 1}. */
typedef struct {
    int dim;
    int m;
    DFElem *y;
    DFElem *c;
} ParamRDESol;

/* Parametric Logarithmic Derivative (Bronstein §7.3):
   Find integers m[0..nshifts-1] and w in F_L* such that
     f + sum_{j=0}^{nshifts-1} m[j] * shifts[j] = D(w) / w.
   Returns +1 if found, -1 if rigorously proved no solution exists, 0 if aborted/inconclusive. */
int risch_param_log_deriv(const DFTower *T, int L, DFElem f,
                          const DFElem *shifts, int nshifts,
                          int *m_out, DFElem *w_out);

/* Parametric Risch Differential Equation (Bronstein §7.1):
   Compute a complete C-basis of all (y, c_0, ..., c_{m-1}) in F_L x C^m satisfying
     D(y) + f * y = sum_{i=0}^{m-1} c_i * g[i].
   Returns 1 on success (sol->dim may be 0), 0 if aborted/inconclusive. */
int risch_param_rde(const DFTower *T, int L, DFElem f,
                    const DFElem *g, int m, ParamRDESol *sol, StepLog *log);

/* Standard Risch Differential Equation (Bronstein Ch. 6 & 7):
   Solve D(y) + f * y = g for y in F_L.
   Returns +1 if exact solution found (verified D(y) + f*y == g),
           -1 if rigorously proved NO solution exists in F_L,
            0 if aborted/inconclusive. */
int risch_rde_solve(const DFTower *T, int L, DFElem f, DFElem g,
                    DFElem *y_out, StepLog *log);

/* Limited Integration Problem (Bronstein §5.8 & §7.2):
   Find v in F_L and constants c[0..s-1] in C such that
     D(v) + sum_{j=0}^{s-1} c[j] * w[j] = h.
   Returns +1 if found (verified), -1 if rigorously proved NO solution exists, 0 if inconclusive. */
int risch_limited_integrate(const DFTower *T, int L, DFElem h,
                            const DFElem *w, int s,
                            DFElem *v_out, DFElem *c_out, StepLog *log);

/* Hermite reduction on a proper normal fraction A/B in F_{L-1}(t_L):
   Writes A/B = D(g) + A_rem/B_rem where B_rem is square-free, monic, normal, deg(A_rem) < deg(B_rem).
   Returns 1 on success, 0 on abort. */
int risch_hermite_reduce(const DFTower *T, int L, DPoly A, DPoly B,
                         DFElem *g_out, DPoly *A_rem, DPoly *B_rem, StepLog *log);

#endif
