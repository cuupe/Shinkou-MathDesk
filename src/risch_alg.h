#ifndef MD_RISCH_ALG_H
#define MD_RISCH_ALG_H
#include "risch_trans.h"

/* Complete Algebraic & Mixed Risch Integration Engine:
   1. Chebyshev's Binomial Differential Decision Procedure: x^m * (a + b*x^n)^p
   2. Complete Genus-0 Radical Integration: R(x, ((a*x+b)/(c*x+d))^(1/n)) and
      R(x, sqrt(a*x^2+b*x+c)) for arbitrary rational a, b, c (including non-squares!)
   3. Trager's Hyperelliptic Integration Algorithm for R(x, sqrt(S(x))), deg(S) >= 3:
      - Algebraic Hermite Reduction (finite + branch poles) & Reduction at Infinity
      - Continued-Fraction Pell Solver + Good-Reduction mod p1, p2 Torsion Proof
      - Cantor's Algorithm in Mumford representation for finite simple poles
   4. Mixed Algebraic-Transcendental Integration:
      - Radical-over-Transcendental RDE: f0 + f1 * R^(p/q) over K = C(x)(t_1,...,t_n)
      - Bijective radical pullback u = (a*x+b)^(1/n) into Transcendental Risch
      - Bijective exp/log pullback into Algebraic Risch
      - Exact asin/acos integration

   Returns:
     +1 : exact elementary closed-form antiderivative in `out` (no "+ C")
     +2 : exact elementary antiderivative containing RootSum in `out` (no "+ C")
     -1 : RIGOROUSLY PROVED NO ELEMENTARY ANTIDERIVATIVE EXISTS
      0 : inconclusive */
int risch_alg_integrate(const Expr *e, int var, char *out, size_t cap, StepLog *log);

/* Unified Full Risch Entry Point (Transcendental + Algebraic + Mixed). */
int risch_full_integrate(const Expr *e, int var, char *out, size_t cap, StepLog *log);

#endif
