/* Verify the constructed primitive by both symbolic differentiation and
   an independent centered five-point difference on regular open intervals. */
#include "../src/calc.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static char err[ERRLEN],text[RESLEN],d[RESLEN],steps[65536];
static int checks;
#define ASSERT(test) do { checks++; if(!(test)){fprintf(stderr,"line %d: %s\n%s\n%s\n%s\n%s\n",__LINE__,#test,err,text,d,steps);exit(1);} }while(0)
static double evaluate(const Expr *f,int axis,double x)
{
    double c[3]={.3,.4,.5};
    c[axis]=x;
    return expr_eval(f,c[0],c[1],c[2]);
}
static void primitive(const char *s,int v,const char *expected)
{
    StepLog log={steps,0,sizeof steps,0};
    Expr *f=expr_parse(s,err);
    ASSERT(f);
    int ok=expr_integral(f,v,text,sizeof text,err,&log);
    if (!ok)fprintf(stderr,"Unable to integrate %s\n",s);
    ASSERT(ok&&*text&&!*err);
    ASSERT(!log.full&&log.len==strlen(steps));
    if (expected)ASSERT(strstr(text,expected));
    ASSERT(strstr(steps,"待定系数"));
    Expr *g=expr_parse(text,err);ASSERT(g);
    ASSERT(expr_diff(g,v,d,sizeof d,err));
    Expr *gprime=expr_parse(d,err);ASSERT(gprime);
    for (int i=0;i<6;i++){
        double x=.19+i*.11,h=.0002;
        double original=evaluate(f,v,x),symbol=evaluate(gprime,v,x);
        double diff=(evaluate(g,v,x-2*h)-8*evaluate(g,v,x-h)+8*evaluate(g,v,x+h)-evaluate(g,v,x+2*h))/(12*h);
        ASSERT(isfinite(original)&&isfinite(diff)&&isfinite(symbol));
        ASSERT(fabs(symbol-original)<=1e-9*(1+fabs(original)));
        ASSERT(fabs(diff-original)<=4e-8*(1+fabs(original)));
    }
    expr_free(f);expr_free(g);expr_free(gprime);
}
static void unsupported(const char *s)
{
    Expr *e=expr_parse(s,err);ASSERT(e);
    ASSERT(!expr_anti(e,0,text,sizeof text,err)&&*err&&!*text);
    expr_free(e);
}
int main(void)
{
    primitive("x^2*exp(-x^2)",0,"erf");
    primitive("x^2*e^(2*x^2+1)",0,"erfi");
    primitive("x^3*exp(-x^2)",0,NULL);
    primitive("(x^4-2*x+3)*exp(-2*x^2+3*x-1)",0,"erf");
    primitive("(1+3*x^3)*exp(x^3)",0,NULL);
    primitive("exp(x^4+2*x)*(2*x+(4*x^3+2)*x^2)",0,NULL);
    primitive("x^2*sin(x^2)",0,"fresnelc");
    primitive("x^2*cos(x^2)",0,"fresnels");
    primitive("(x^2+2)*sin(-2*x^2+3*x+1)",0,"fresnel");
    primitive("(x^3+1)*cos(2*x^2+3*x+1)",0,"fresnel");
    primitive("(x^2+1)*exp(2*x)*sin(3*x+1)",0,NULL);
    primitive("cos(2*x+1)*x*exp(-3*x)",0,NULL);
    primitive("(x-1)*exp(x)/x^2",0,NULL);
    primitive("exp(x)*(x-1)/x^2",0,NULL);
    primitive("((x^2+1)-2*x)*exp(x)/(x^2+1)^2",0,NULL);
    primitive("(2*x^2-1)*exp(x^2)/x^2",0,NULL);
    primitive("exp(x)/x^2",0,"ei");
    primitive("exp(2*x-1)/(x+1)^3",0,"ei");
    primitive("(x^3+2)*exp(2*x-1)/(x+1)^2",0,"ei");
    primitive("(x^2+1)*exp(-x)/(2*x-4)^3",0,"ei");
    primitive("y^2*exp(-y^2)",1,"erf");
    primitive("z^2*sin(z^2)",2,"fresnelc");
    unsupported("(1+3*x^3+0.01*x)*exp(x^3)");
    unsupported("x*exp(x^3)");
    unsupported("x^2*sin(x^4)");
    unsupported("x^2*exp(-x^2)*sin(x^2)");
    printf("Polynomial ansatz integrals: %d checks passed.\n",checks);
    return 0;
}
