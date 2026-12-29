#ifndef CALC_H
#define CALC_H
#include <stddef.h>
#define ERRLEN 256
#define EXPRLEN 1024
#define RESLEN 16384
typedef struct Expr Expr;
/* UTF-8. 1=success, 0=error for int returns, except expr_vars (x=1,y=2,z=4). */
Expr *expr_parse(const char *s, char *err);
Expr *expr_symbolic(const char *s,char *err); /* mask 16 denotes the imaginary unit */
void expr_free(Expr *e);
int expr_vars(const Expr *e);
int expr_as_x(Expr *e,int var); /* rebind a univariate tree in place */
double expr_eval(const Expr *e,double x,double y,double z); /* NaN if undefined */
int expr_diff(const Expr *e,int var,char *out,size_t cap,char *err); /* 0=x,1=y,2=z */
int expr_anti(const Expr *e,int var,char *out,size_t cap,char *err); /* omit +C */
int expr_poly(const Expr *e,double *coef,int maxdeg,int *deg,char *err); /* ascending, in x */
/* Integrals: outer x, y bounds may use x, z bounds may use x and y */
typedef struct { double value, error; int evals; } Integral;
int integrate(const Expr *f,int dim,const Expr *bounds[6],double tol,Integral *res,char *err);
int derivative(const Expr *f,int var,int order,const double point[3],double *out,char *err);
int solve(const Expr *f,double a,double b,double *roots,int cap,int *n,char *err);
/* Probability functions: 1-3 args, NaN if invalid or unknown */
int prob_arity(const char *name); /* 0=unknown */
double prob_eval(const char *name,double a,double b,double c);
int stats(const char *s,char *out,size_t cap,char *err);
int poly_report(const Expr *p,const Expr *q,const char *op,double x,char *out,size_t cap,char *err);
typedef struct { char *buf; size_t len,cap; int full; } StepLog;
void step(StepLog *log,const char *fmt,...);
int expr_nth(const Expr *e,int var,unsigned order,char *out,size_t cap,char *err,StepLog *log);
int expr_mixed(const Expr *e,const char *axes,char *out,size_t cap,char *err,StepLog *log);
int expr_integral(const Expr *e,int var,char *out,size_t cap,char *err,StepLog *log);
int integrate_steps(const Expr *f,int dim,const Expr *bounds[6],double tol,Integral *res,char *err,StepLog *log);
int derivative_steps(const Expr *f,int var,int order,const double point[3],double *out,char *err,StepLog *log);
int expr_layer(const Expr *e,int var,const Expr *lo,const Expr *hi,char *out,size_t cap,char *err,StepLog *log);
int big_calc(const char *expr,int precision,char *out,size_t cap,char *err);
int complex_calc(const char *formula,const char *ztext,char *out,size_t cap,char *err);
double md_ei(double x);
double md_ci(double x);
double md_erfi(double x);
double md_fresnel_s(double x);
double md_fresnel_c(double x);
double md_li2(double x);
double md_ti2(double x);
double md_cl2(double x);
int logistic_primitive(const Expr *f,int var,char *out,size_t cap,char *err,StepLog *log);
int log_primitive(const Expr *f,int var,char *out,size_t cap,char *err,StepLog *log);
int entire_primitive(const Expr *f,int var,char *out,size_t cap,char *err,StepLog *log);
#endif
