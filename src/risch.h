#ifndef MD_RISCH_H
#define MD_RISCH_H
#include "exact.h"
/* 0 inconclusive, 1 elementary closed expression (no +C), 2 exact
   finite root sum (no +C), -1 proved non-elementary. */
int rat_integrate(QF f,const char *var,char *out,size_t cap,StepLog *log);
int rde_solve(QF coeff,QF rhs,QF *result,const char *var,StepLog *log);
int rde_integrate(const Expr *e,int var,char *out,size_t cap,StepLog *log);
int exact_check(const Expr *orig,const Expr *primitive,int var,StepLog *log);
int logcoef(QF h,QF g,QF *y,Q *c,const char *var,StepLog *log);
int euler_integrate(const Expr *e,int var,char *out,size_t cap,StepLog *log);
int tower_integrate(const Expr *e,int var,char *out,size_t cap,StepLog *log);
int symbolic_report(const Expr *f,const char *source,int var,int strict,char *out,char *str,char *err,StepLog *log);
int expr_text(const Expr *e,int node,char *dst,size_t cap);
int ansatz_integrate(const Expr *e,int var,char *out,size_t cap,StepLog *log);
int weier_integrate(const Expr *e,int var,char *out,size_t cap,StepLog *log);
int risch_full_integrate(const Expr *e,int var,char *out,size_t cap,StepLog *log);
#endif
