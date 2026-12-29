#ifndef MD_ANALYSIS_H
#define MD_ANALYSIS_H
#include "work.h"

/* Limits (two-sided, right, left; finite points & +-infinity):
   Symbolic L'Hopital + rational leading-term + exponential 1^inf/0^0 + Richardson/Neville + oscillation detection. */
int limit_calc(const Request *r, Answer *ans, int validate);

/* Sequences (explicit a_n, 1st-order recurrence, 2nd-order recurrence):
   Term table, partial sums, arithmetic/geometric pattern detection, monotonicity, bounds, limit/growth ratio. */
int seq_calc(const Request *r, Answer *ans, int validate);

/* Infinite Series & Taylor/Maclaurin Expansions:
   op=0: convergence tests (n-th term, geometric, Ratio, Root, Raabe/p-series, Leibniz alternating, integral)
         + CVZ & Euler-Maclaurin 15-digit accelerated summation + exact constant recognition.
   op=1: symbolic Taylor / Maclaurin expansion up to order 12 + dual-curve comparison plot. */
int series_calc(const Request *r, Answer *ans, int validate);

#endif
