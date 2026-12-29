/* Compare the computed antiderivatives to an independent five-point
   difference. For selected cases, also differentiate the symbolic answer. */
#include "../src/calc.h"
#include <stdio.h>
#include <string.h>
#include <math.h>
#include <stdlib.h>

static int checks,failed;
static char err[ERRLEN],trace[65536],result[RESLEN],plain[RESLEN];
static const char *input;
#define CHECK(a) do {checks++;if(!(a)){failed++;fprintf(stderr,"integral line %d, %s: %s (%s)\n",__LINE__,input,#a,err);}} while(0)
static double at(Expr *e,int v,double t)
{
    double pt[3]={.4,.8,1.3};
    pt[v]=t;
    return expr_eval(e,pt[0],pt[1],pt[2]);
}
static void check_one(const char *s,int v,const char *method,int verify)
{
    StepLog log={trace,0,sizeof trace,0};
    input=s;trace[0]=0;
    Expr *e=expr_parse(s,err),*g,*d=NULL;
    CHECK(e);
    if (!e) return;
    int ok=expr_integral(e,v,result,sizeof result,err,&log);
    CHECK(ok);
    if (!ok) {expr_free(e);return;}
    CHECK(log.len>24 && log.len==strlen(trace) && !log.full);
    if (method) CHECK(strstr(trace,method)!=NULL);
    CHECK(expr_anti(e,v,plain,sizeof plain,err) && !strcmp(result,plain));
    g=expr_parse(result,err);
    CHECK(g);
    if (!g) {fprintf(stderr,"invalid primitive: %s\n",result);expr_free(e);return;}
    if (verify) {
        int can=expr_diff(g,v,plain,sizeof plain,err);
        CHECK(can);
        if (can) d=expr_parse(plain,err);
        CHECK(d);
    }
    int hits=0;
    static const double points[]={-.79,-.42,.26,.41,.67,1.43,2.13};
    for (size_t i=0;i<sizeof points/sizeof(points[0]);i++) {
        double x=points[i],h=.00012;
        double f=at(e,v,x);
        if (!isfinite(f)) continue;
        double slope=(8*(at(g,v,x+h)-at(g,v,x-h))-(at(g,v,x+2*h)-at(g,v,x-2*h)))/(12*h);
        ok=isfinite(slope) && fabs(f-slope)<5e-7*(1+fabs(f));
        if (!ok) fprintf(stderr,"  F=%s at %.5g, f=%.15g, F'=%.15g\n",result,x,f,slope);
        CHECK(ok);
        if (d) CHECK(fabs(at(d,v,x)-f)<1e-9*(1+fabs(f)));
        ++hits;
    }
    CHECK(hits>=2);
    expr_free(e);expr_free(g);expr_free(d);
}
int main(void)
{
    static const char *const works[]={
        "exp(-x^2)","exp(-2*x^2+3*x-1)","e^(-(3*x+1)^2)","erf(x)","erfc(x)","Si(x)",
        "sin(2*x)/x","sin(2*x+1)/(2*x+1)","sin(x^2)/x","sin(x^2)*2*x/(x^2)",
        "exp(2*x-1)*sin(3*x+2)","cos(x)*e^x","exp(-x)*cos(x)","sin(x)*exp(y*x)",
        "sin(x)^3","cos(2*x)^4","sin(x)^4*cos(x)^2","sin(2*x)^3*cos(2*x)^3",
        "sin(x)*sin(x)","sin(x)*cos(3*x)","cos(2*x)*cos(3*x)","sin(2*x)*sin(3*x)",
        "cos(x)*sin(x+1)","ln(x)^2","ln(abs(2*x))^3","ln(x)^3/x","1/(x*ln(x))",
        "x/(x^4+1)","cos(x)/(2+sin(x)^2)","exp(x)/(1+exp(2*x))","x/(1-x^4)",
        "(2*x+1)*cos(x^2+x)","(2*x+1)/(x^2+x+3)","(2*x+1)*exp((x+1)*x)",
        "sqrt(4-x^2)","sqrt(x^2+1)","sqrt(x^2-1)","1/sqrt(3-2*x^2+x)","1/sqrt(x^2+1)",
        "1/(x^3+1)","(2*x+1)/(x^3-x)","1/(x^4+1)","1/(x^4-1)",
        "1/(1+x^2)^2","(x+3)/((x-1)^2*(x+2))","(x+1)/(x^2+x+1)^3",
        "(x^5+2*x^3+1)/((x+2)*(x^2+1))","1/((x^2+1)*(x^2+2))",
        "1/(2*x+3)^3","(x+2)/((2*x+1)*(x^2-2))","(3*x+2)/((x^2+1)^2*(x+2))",
        "1/(x^2+2*x+1)^2","(x^3+1)/(x^2+1)","1/(x^2+1)","3*x^2+cos(2*x)",NULL
    };
    for (int i=0;works[i];i++) check_one(works[i],0,NULL,0);
    check_one("x^y",0,"参数条件",1);
    check_one("1/(x+2)^z",0,"参数条件",1);
    check_one("tan(x)^4",0,"三角降幂",1);
    check_one("cot(y)^3",1,"三角降幂",1);
    check_one("ln(x^2+1)",0,"分部积分",1);
    check_one("x^2*ln(x+3)",0,"分部积分",1);
    check_one("1/(y^2+x^2)",0,"基本原函数",1);
    check_one("1/(x^2-y^2)",1,"基本原函数",1);
    check_one("1/sqrt(z^2-x^2)",0,"圆弧换元",1);
    check_one("sqrt(z^2-y^2)",1,"圆弧换元",1);
    check_one("exp(-x^2)",0,"误差函数",1);
    check_one("sin(3*y)/y",1,"正弦积分",1);
    check_one("exp(3*z)*sin(2*z)",2,"两次分部积分",1);
    check_one("x^2*cos(x)",0,"第 3 轮",1);
    check_one("ln(x)^3",0,"分部积分",1);
    check_one("sin(x)^4",0,"三角降幂",1);
    check_one("x*sin(y)^3*cos(y)^2",1,"三角降幂",1);
    check_one("z/(z^4+1)",2,"复合换元",1);
    check_one("1/((x+2)*(x-1)^2)",0,"部分分式",1);
    check_one("sqrt(4-x^2)",0,"根式配方",1);
    check_one("2*x*exp(x^2)",0,"换元",1);
    check_one("2*x/(x^2+1)",0,"对数换元",1);
    check_one("x^3/(x^2+1)",0,"长除法",1);
    input="negative and size checks";
    Expr *e=expr_parse("exp(x^3)",err);
    CHECK(e && !expr_anti(e,0,result,sizeof result,err) && *err);
    expr_free(e);
    e=expr_parse("exp(x)*sin(x)",err);
    StepLog tiny={trace,0,20,0};
    CHECK(e && expr_integral(e,0,result,sizeof result,err,&tiny) && tiny.full && tiny.len<tiny.cap);
    CHECK(!expr_integral(e,0,result,3,err,NULL) && *err);
    expr_free(e);
    printf("Symbolic integration: %d checks, %d failures\n",checks,failed);
    return failed!=0;
}
