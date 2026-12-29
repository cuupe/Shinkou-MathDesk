#ifndef MD_RISCH_TRANS_H
#define MD_RISCH_TRANS_H
#include "rtower.h"
#include "risch_rde.h"

/* Complete Transcendental Risch Integration Engine (Bronstein Ch. 5–9).
   Takes an Expr AST and integration variable (0=x, 1=y, 2=z).
   Returns:
     +1 : exact elementary closed-form antiderivative written to `out` (no "+ C")
     +2 : exact elementary antiderivative containing RootSum written to `out` (no "+ C")
     -1 : RIGOROUSLY PROVED NO ELEMENTARY ANTIDERIVATIVE EXISTS (proof logged to `log`)
      0 : inconclusive (algebraic radicals, unsupported ops, or resource budget exceeded) */
int risch_trans_integrate(const Expr *e, int var, char *out, size_t cap, StepLog *log);

/* Low-level entry point on an already-built RTBuild tower (also used by mixed/pullback engine). */
int risch_trans_integrate_build(const RTBuild *B, char *out, size_t cap, StepLog *log);

#endif
