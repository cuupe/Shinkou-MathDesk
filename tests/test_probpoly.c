#include "../src/calc.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static char out[RESLEN],err[ERRLEN];
static int checks;
#define CHECK(condition) do {++checks; if(!(condition)) { \
    fprintf(stderr,"test_probpoly:%d: %s\n%s\n%s\n",__LINE__,#condition,err,out); exit(1); \
}} while(0)

static void close_to(double actual,double reference,double tol) {
    CHECK(isfinite(actual) && fabs(actual-reference)<=tol);
}
static void probability(void) {
    Expr *e;
    CHECK(prob_arity("asin")==0 && prob_arity("invphi")==1 &&
          prob_arity("comb")==2 && prob_arity("normcdf")==3);
    close_to(prob_eval("comb",52,5,0),2598960,0);
    close_to(prob_eval("perm",8,3,0),336,0);
    close_to(prob_eval("ncr",10000,9999,0),10000,0);
    close_to(prob_eval("npr",0,0,0),1,0);
    CHECK(isnan(prob_eval("perm",7,2.5,0)));
    CHECK(isnan(prob_eval("comb",3,4,0)));
    CHECK(isnan(prob_eval("comb",5000,2500,0)));
    close_to(prob_eval("binom",4,2,.5),.375,1e-14);
    close_to(prob_eval("binomcdf",4,2,.5),.6875,1e-14);
    close_to(prob_eval("binomcdf",1000000,500000,.5),.5003989421806654,1e-9);
    close_to(prob_eval("binom",4,0,0),1,0);
    close_to(prob_eval("binom",4,4,1),1,0);
    close_to(prob_eval("binomcdf",0,0,1),1,0);
    close_to(prob_eval("binomcdf",4,8,.7),1,0);
    CHECK(isnan(prob_eval("binom",10,2,1.1)));
    close_to(prob_eval("poisson",2,3,0),4*exp(-2)/3,1e-14);
    close_to(prob_eval("poissoncdf",2,2,0),5*exp(-2),1e-14);
    close_to(prob_eval("poissoncdf",100000,100000,0),.50084104309934,1e-9);
    close_to(prob_eval("poisson",0,0,0),1,0);
    CHECK(isnan(prob_eval("poisson",-1,0,0)));
    close_to(prob_eval("normpdf",0,0,1),.3989422804014327,1e-14);
    close_to(prob_eval("normcdf",4,2,2),.8413447460685429,1e-14);
    close_to(prob_eval("norminv",.975,1,2),4.919927969080108,1e-12);
    close_to(prob_eval("invphi",1e-300,0,0),-37.0470962993612,1e-11);
    CHECK(isnan(prob_eval("normpdf",1,1,0)));
    CHECK(isnan(prob_eval("invphi",1,0,0)));
    close_to(prob_eval("expdf",2,3,0),3*exp(-6),1e-14);
    close_to(prob_eval("expcdf",2,3,0),1-exp(-6),1e-14);
    close_to(prob_eval("tcdf",1,1,0),.75,1e-14);
    close_to(prob_eval("tcdf",-1,1,0),.25,1e-14);
    close_to(prob_eval("tcdf",-1e180,1,0),3.183098861837907e-181,1e-194);
    close_to(prob_eval("chi2cdf",4,2,0),1-exp(-2),1e-14);
    CHECK(isnan(prob_eval("tcdf",1,0,0)));
    CHECK(isnan(prob_eval("chi2cdf",1,-1,0)));
    e=expr_parse("normcdf(x,0,1)+binom(4,2,0.5)+chi2cdf(0,2)",err);
    CHECK(e!=NULL);
    close_to(expr_eval(e,0,0,0),.875,1e-13);
    expr_free(e);
}
static void descriptive(void) {
    CHECK(stats("1,2 3;4\n5",out,sizeof out,err));
    CHECK(strstr(out,"中位数 = 3") && strstr(out,"总体方差 = 2\n") &&
          strstr(out,"样本方差 = 2.5"));
    CHECK(stats("3， 4、 2； 1",out,sizeof out,err));
    CHECK(strstr(out,"Q1 = 1.75") && strstr(out,"中位数 = 2.5") && strstr(out,"Q3 = 3.25"));
    CHECK(stats("100000000001 100000000002 100000000003",out,sizeof out,err));
    CHECK(strstr(out,"样本方差 = 1\n"));
    CHECK(stats("-1.0e-2",out,sizeof out,err));
    CHECK(stats("1e40 1 -1e40",out,sizeof out,err) && strstr(out,"总和 = 1\n"));
    CHECK(!stats("1 2 3",out,6,err));
    CHECK(!stats("",out,sizeof out,err));
    CHECK(!stats("1,,3",out,sizeof out,err));
    CHECK(!stats("1 2 3,",out,sizeof out,err));
    CHECK(!stats("1 xyz 3",out,sizeof out,err));
    CHECK(!stats("1 1e999",out,sizeof out,err));
}
static int report(const char *op,const char *a,const char *b,size_t cap) {
    int ok;
    Expr *p=expr_parse(a,err),*q;
    CHECK(p!=NULL);
    q=b?expr_parse(b,err):NULL;
    CHECK(!b || q);
    ok=poly_report(p,q,op,2,out,cap,err);
    expr_free(p); if(q) expr_free(q);
    return ok;
}
static void polynomials(void) {
    CHECK(report("info","(x+1)^2",NULL,sizeof out));
    CHECK(strstr(out,"P(2) = 9") && strstr(out,"P'(x) = 2*x + 2") && strstr(out,"[1, 2, 1]"));
    CHECK(report("add","x-1","x+1",sizeof out) && strstr(out,"= 2*x"));
    CHECK(report("sub","x-1","x+1",sizeof out) && strstr(out,"= -2"));
    CHECK(report("mul","x-1","x+1",sizeof out) && strstr(out,"= x^2 - 1"));
    CHECK(report("div","x^3+1","x-1",sizeof out) &&
          strstr(out,"商 = x^2 + x + 1") && strstr(out,"余式 = 2"));
    CHECK(report("div","1","x+1",sizeof out) && strstr(out,"商 = 0") && strstr(out,"余式 = 1"));
    CHECK(!report("div","1","0",sizeof out));
    CHECK(!report("info","sin(x)",NULL,sizeof out));
    CHECK(!report("info","x^65",NULL,sizeof out));
    CHECK(report("mul","x^64","x^64",sizeof out) && strstr(out,"x^128"));
    CHECK(!report("info","x",NULL,2));
    CHECK(report("roots","0",NULL,sizeof out) && strstr(out,"任意复数"));
    CHECK(report("roots","4",NULL,sizeof out) && strstr(out,"无根"));
    CHECK(report("roots","x^2+1",NULL,sizeof out) && strstr(out,"0 + 1i") && strstr(out,"0 - 1i"));
    CHECK(report("roots","x^3-6*x^2+11*x-6",NULL,sizeof out) &&
          strstr(out,"x1 = 1\nx2 = 2\nx3 = 3\n"));
    CHECK(report("roots","(x-1)^5*(x+1)^3",NULL,sizeof out) && strstr(out,"x3 = -1\nx4 = 1"));
    CHECK(report("roots","x^32-1",NULL,sizeof out) && strstr(out,"x32 = 1"));
    CHECK(!report("roots","x^33-1",NULL,sizeof out));
}
int main(void) {
    probability();
    descriptive();
    polynomials();
    printf("Probability, statistics and polynomials: %d checks passed.\n",checks);
    return 0;
}
