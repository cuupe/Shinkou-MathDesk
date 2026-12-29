#include "../src/risch.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static double at(Expr *e,int var,double x)
{
    double p[3]={0};
    p[var]=x;
    return expr_eval(e,p[0],p[1],p[2]);
}
static void check(const char *s,int var,int status,const char *fragment)
{
    char err[ERRLEN]={0},out[RESLEN],text[65536]="begin\n";
    StepLog log={text,6,sizeof text,0};
    Expr *e=expr_symbolic(s,err);assert(e);
    int n=euler_integrate(e,var,out,sizeof out,&log);
    if(n!=status||!strstr(out,fragment))
        fprintf(stderr,"For %s got %d %s\n%s\n",s,n,out,text);
    assert(n==status&&strstr(out,fragment));
    expr_free(e);
    if(!n){
        assert(!out[0]&&log.len==6&&!strcmp(text,"begin\n"));
        return;
    }
    assert(!log.full&&strstr(text,"精确求导核验通过")&&strstr(text,"T(X,U) = t"));
    if(n==2){
        assert(strstr(out,"RootSum(")&&strstr(out,"Log((sqrt(")&&strstr(text,"K(A,A)"));
        return;
    }
    Expr *f=expr_parse(s,err),*g=expr_parse(out,err);
    assert(f&&g);
    const double sample[]={-3.31,-2.56,-0.72,-0.35,0.15,0.33,0.76,1.23,2.81};
    const double h=0.00002;
    int count=0;
    for(int j=0;j<9;j++){
        double x=sample[j],expect=at(f,var,x);
        if(!isfinite(expect))continue;
        double actual=(at(g,var,x-2*h)-8*at(g,var,x-h)+8*at(g,var,x+h)-at(g,var,x+2*h))/(12*h);
        if(!(fabs(actual-expect)<2e-6*(1+fabs(expect)))){
            fprintf(stderr,"%s -> %s at x=%g got %g expected %g\n",s,out,x,actual,expect);
            assert(0);
        }
        ++count;
    }
    assert(count>=3);
    expr_free(f);expr_free(g);
}
int main(void)
{
    check("1/sqrt(x^2+1)",0,1,"ln(abs(");
    check("sqrt(1+x^2)",0,1,"ln(abs(");
    check("x^2/sqrt(x^2+1)",0,1,"sqrt(x^2+1)+x");
    check("1/(x+sqrt(x^2+1))",0,1,"ln");
    check("1/(sqrt(x^2+1)-x)^2",0,1,"1/6");
    check("(x+1)/sqrt(4*x^2+3*x+2)",0,1,"sqrt(4*x^2+3*x+2)+2*x");
    check("1/sqrt(1/4*x^2+1/3)",0,1,"1/2*x");
    check("1/sqrt(1-x^2)",0,1,"atan");
    check("1/(1+sqrt(1-y^2))",1,1,"atan");
    check("1/sqrt(2*x^2+x+1/9)",0,1,"1/3");
    check("1/sqrt(2*x^2+3*x-2)",0,1,"x-1/2");
    check("1/sqrt(2*z+5)",2,1,"sqrt(2*z+5)");
    check("sqrt(3*x-2)",0,1,"2/9");
    check("sqrt(2*x+3)/(x+1)",0,1,"ln");
    check("(x+1)^(-1/2)",0,1,"sqrt(x+1)");
    check("1/(x^2+1)^(3/2)",0,1,"sqrt(x^2+1)");
    check("1/(sqrt(4*x^2+4)+sqrt(x^2+1))",0,1,"1/3");
    check("1/(x^2+sqrt(x^2+1))",0,2,"α^4");
    check("1/(1+(x^2+1)^(3/2))",0,2,"α^4");
    check("sqrt(x^2+2*x+1)",0,0,"");
    check("1/sqrt(x^3+x)",0,0,"");
    check("1/sqrt(2*x^2-1)",0,0,"");
    check("sqrt(x+1)+sqrt(x+2)",0,0,"");
    check("sqrt(x+y)",0,0,"");
    check("sin(sqrt(x))",0,0,"");
    check("x^2+1",0,0,"");
    char err[ERRLEN],tiny[4];
    Expr *f=expr_symbolic("1/sqrt(x+1)",err);
    assert(f&&!euler_integrate(f,0,tiny,sizeof tiny,NULL)&&!*tiny);
    expr_free(f);
    puts("Euler rational parametrization passed.");
    return 0;
}
