#ifndef WORK_H
#define WORK_H
#include "calc.h"
#define NARGS 8
#define OUTSIZE (512*1024)
#define STEPSIZE (1024*1024)
#define MAXROOTS 256
enum ModeId { EVAL,PLOT,SOLVE,POLY,DIFF,DVAL,GRAD,ANTI,INT1,INT2,INT3,PROB,STATS,MATRIX,MIXED,MULTI,VECTOR,IMPLICIT,PARAM,M_CPLX,M_BIG,FAMILY,JET,NEWTON,LINEINT,RISCH,LIMIT,SEQ,SERIES,MODES };
typedef struct {
    const char *cmd,*title,*hint;
    const char *labels[NARGS], *initial[NARGS];
    const char *ops[11],*choices[11];
} Mode;
extern const Mode modes[MODES];
typedef struct { int mode,op; const char *a[NARGS]; } Request;
typedef struct {
    Expr *f[3];
    char labels[3][EXPRLEN];
    double xmin,xmax,point[3],roots[MAXROOTS];
    int nroots,area,mark;
} Plot;
typedef struct {
    int valid;
    int n;
    int exact_avail;
    double sum, mean, min_v, q1, median, q3, max_v, range, iqr;
    double pop_var, pop_std, samp_var, samp_std, cv, skew;
    int nbins;
    double bin_lo, bin_hi;
    int bin_cnt[16];
    int bin_max;
    char ex_sum[64], ex_mean[64], ex_min[64], ex_q1[64], ex_med[64], ex_q3[64], ex_max[64];
    char ex_range[64], ex_iqr[64], ex_pvar[64], ex_pstd[64], ex_svar[64], ex_sstd[64];
    int pstd_rat, sstd_rat;
} StatsReport;
typedef struct {
    Plot plot;
    StatsReport stats;
    char err[ERRLEN],out[OUTSIZE],steps[STEPSIZE];
    char exact[OUTSIZE],approx[OUTSIZE];
    int exact_is_irrational;
} Answer;
int calculate(const Request *r,Answer *a,int validate);
int has_parameter_t(const char *s);
int family_calc(const Request *r,Answer *ans,int validate);
int precision_mode(int m);
int calculate_digits(const Request *r,Answer *ans,int validate,int digits);
void discard(Answer *a);
double plot_at(const Plot *p,int i,double x);
int multi_calculus(int m,int op,const Expr *f[3],const double pt[3],const double dir[3],
                   char *output,char *err,StepLog *log);
int complex_check(const char *formula,const char *primitive,int var,StepLog *log,char *err);
int check_primitive(const Expr *f,int var,const char *formula,StepLog *log,char *err);
void check_layers(const Expr *f,int dim,const Expr *bounds[6],const char **v,const Integral *res,StepLog *log);
int check_layers_exact(const Expr *f,int dim,const Expr *bounds[6],const char **v,const Integral *res,StepLog *log,char *exact_expr,size_t ecap);
int stats_full(const char *s,Answer *ans);
int poly_report_exact(const Expr *p,const Expr *q,const char *op,const char *x_str,double x,char *exact_out,size_t ecap,char *approx_out,size_t acap,char *err);
#endif
