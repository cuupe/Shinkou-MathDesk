/* Public symbolic differentiation API tests. Build with expr.c and prob.c. */
#include "../src/calc.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <limits.h>
#include <string.h>

static int checks;
static char out[RESLEN],err[ERRLEN],steps[65536];
#define ASSERT(t) do { ++checks; if (!(t)) {fprintf(stderr,"line %d, %s\n%s\n%s\n%s\n",__LINE__,#t,err,out,steps);exit(1);} } while(0)
static Expr *parse(const char *f)
{
    Expr *e=expr_parse(f,err);ASSERT(e);return e;
}
static void expect(const char *fn,int var,unsigned n,const char *axes,const char *want,const char *rule)
{
    StepLog trace={steps,0,sizeof steps,0};
    Expr *e=parse(fn);
    steps[0]=0;
    int ok=axes?expr_mixed(e,axes,out,sizeof out,err,&trace):expr_nth(e,var,n,out,sizeof out,err,&trace);
    if(!ok)fprintf(stderr,"Failed on %s, order %u\n",fn,n);
    ASSERT(ok && *out && !*err);
    ASSERT(!trace.full && trace.len==strlen(steps));
    ASSERT(strstr(steps,"最终结果"));
    if(rule)ASSERT(strstr(steps,rule));
    Expr *actual=parse(out),*truth=parse(want);
    for(int i=0;i<5;++i){
        double x=.43+.14*i,y=.87-.13*i,z=-.45+.15*i;
        double a=expr_eval(actual,x,y,z),b=expr_eval(truth,x,y,z);
        if(fabs(a-b)>1e-9*(1+fabs(b)))
            fprintf(stderr,"%s → %s  expected %s at %.9g, got %.12g / %.12g\n",fn,out,want,x,a,b);
        ASSERT(isfinite(a)&&isfinite(b)&&fabs(a-b)<=1e-9*(1+fabs(b)));
    }
    expr_free(actual);expr_free(truth);expr_free(e);
}
static void nth(const char *fn,unsigned n,const char *want,const char *rule)
{
    expect(fn,0,n,NULL,want,rule);
}
static void exact_text(const char *f,unsigned n,const char *fragment)
{
    Expr *e=parse(f);
    StepLog trace={steps,0,sizeof steps,0};
    ASSERT(expr_nth(e,0,n,out,sizeof out,err,&trace));
    ASSERT(strstr(out,fragment));
    ASSERT(strstr(steps,"符号形式"));
    expr_free(e);
}
static void invalid(void)
{
    Expr *e=parse("sin(x^2)");
    char large[EXPRLEN+10];
    memset(large,'x',sizeof large-1);large[sizeof large-1]=0;
    ASSERT(!expr_mixed(e,"xyq",out,sizeof out,err,NULL)&&*err&&!*out);
    ASSERT(!expr_mixed(e,large,out,sizeof out,err,NULL)&&*err&&!*out);
    ASSERT(!expr_mixed(e,"",out,sizeof out,err,NULL)&&*err&&!*out);
    ASSERT(!expr_nth(e,0,0,out,sizeof out,err,NULL)&&*err&&!*out);
    ASSERT(!expr_nth(e,3,2,out,sizeof out,err,NULL)&&*err&&!*out);
    ASSERT(!expr_nth(e,0,3,out,3,err,NULL)&&*err&&!*out);
    ASSERT(!expr_nth(e,0,UINT_MAX,out,sizeof out,err,NULL)&&*err&&!*out);
    StepLog shortlog={steps,0,80,0};
    ASSERT(expr_nth(e,0,2,out,sizeof out,err,&shortlog)&&shortlog.full&&*out);
    expr_free(e);
    e=parse("floor(x)");
    ASSERT(!expr_nth(e,0,1,out,sizeof out,err,NULL)&&*err&&!*out);
    expr_free(e);
}
int main(void)
{
    nth("sin(x^2)*exp(x)",1,"exp(x)*(2*x*cos(x^2)+sin(x^2))","乘积法则");
    nth("cos(exp(x))",2,"-cos(exp(x))*exp(2*x)-sin(exp(x))*exp(x)","链式法则");
    nth("(x+1)/(x+2)",1,"1/(x+2)^2","商法则");
    nth("x^x",2,"x^x*((ln(x)+1)^2+1/x)","对数求导");
    nth("ln(x)",3,"2/x^3","第 3 步");
    nth("1/x^3",3,"-60/x^6",NULL);
    nth("erf(2*x)",1,"4*exp(-4*x^2)/sqrt(pi)",NULL);
    nth("erfc(x)",2,"4*x*exp(-x^2)/sqrt(pi)",NULL);
    nth("si(x^2)",1,"2*sin(x^2)/x",NULL);
    nth("ei(x^2)",1,"2*exp(x^2)/x","Ei");
    nth("ci(2*x)",1,"cos(2*x)/x","Ci");
    nth("erfi(x^2)",1,"4*x*exp(x^4)/sqrt(pi)","erfi");
    nth("fresnels(3*x)",1,"3*sin(pi*9*x^2/2)","基本定理");
    nth("fresnelc(x^2)",1,"2*x*cos(pi*x^4/2)","基本定理");
    nth("sin(x)",1000000,"sin(x)","余数为 0");
    nth("cos(x)",UINT_MAX,"sin(x)",NULL);
    nth("sin(-x+2)",101,"-cos(2-x)",NULL);
    nth("cos(2x+y)",11,"2048*sin(2*x+y)",NULL);
    nth("sin(x*y+z)",5,"y^5*cos(x*y+z)",NULL);
    nth("sinh(2*x)",8,"256*sinh(2*x)",NULL);
    nth("cosh(x)",7,"sinh(x)",NULL);
    nth("exp(x)+e^x",1000000,"2*exp(x)",NULL);
    nth("exp(-x)",999999,"-exp(-x)",NULL);
    nth("2^(3*x+2)",8,"(3*ln(2))^8*2^(3*x+2)",NULL);
    nth("ln(2*x+1)",8,"-5040*(2/(2*x+1))^8",NULL);
    nth("log2(x)",6,"-120/(x^6*ln(2))",NULL);
    nth("1/(2*x+3)",8,"40320*256/(2*x+3)^9",NULL);
    nth("3/(x-2)^4",5,"-3*6720/(x-2)^9",NULL);
    nth("x^100",100,"100!",NULL);
    nth("1/(1+x^2)",4,"24*(5*x^4-10*x^2+1)/(1+x^2)^5","多项式");
    nth("atan(x)",5,"24*(5*x^4-10*x^2+1)/(1+x^2)^5","链式法则");
    nth("ln(1+x^2)",4,"-12*(x^4-6*x^2+1)/(1+x^2)^4",NULL);
    nth("sqrt(1+x^2)",4,"(12*x^2-3)/(1+x^2)^3.5",NULL);
    nth("sqrt(x)",5,"105/32/x^4.5",NULL);
    nth("sin(x)*cos(x)",8,"128*sin(2*x)","积化和差");
    nth("sin(x)*sin(x)",4,"-8*cos(2*x)",NULL);
    nth("cos(x)*sin(2*x)",4,"(81*sin(3*x)+sin(x))/2",NULL);
    nth("cos(x)*cos(2*x)",4,"(81*cos(3*x)+cos(x))/2",NULL);
    nth("(x+1)^6",5,"720*(x+1)",NULL);
    nth("x^3-2*x+1",UINT_MAX,"0",NULL);
    nth("x^y",5,"y*(y-1)*(y-2)*(y-3)*(y-4)*x^(y-5)",NULL);
    nth("exp(x)*sin(x)",8,"16*exp(x)*sin(x)","递推");
    nth("cos(2*x)*exp(3*x)",4,"exp(3*x)*(-119*cos(2*x)-120*sin(2*x))",NULL);
    nth("exp(-x^2)",6,"(64*x^6-480*x^4+720*x^2-120)*exp(-x^2)","递推");
    nth("sin(x^2)",4,"(16*x^4-12)*sin(x^2)-48*x^2*cos(x^2)",NULL);
    nth("x^2*exp(x)",24,"(x^2+48*x+24*23)*exp(x)",NULL);
    nth("x*sin(x)",1000000,"x*sin(x)-1000000*cos(x)","莱布尼茨");
    nth("x^3*exp(x)",800,"exp(x)*(x^3+2400*x^2+3*800*799*x+800*799*798)",NULL);
    expect("x^2*y^3*z+sin(x*y)",0,0,"xxy","6*y^2*z-2*y*sin(x*y)-x*y^2*cos(x*y)","第 3 步");
    expect("exp(x+y+z)",0,0,"xyzzyx","exp(x+y+z)",NULL);
    expect("x*y^7*z",1,6,NULL,"5040*x*y*z",NULL);
    expect("z^7*x^6*y^5",0,0,"xxxxxyyyzzzz","720*60*840*x*y^2*z^3",NULL);
    expect("sin(x*y)",0,0,"xxxxy","4*y^3*sin(x*y)+x*y^4*cos(x*y)",NULL);
    expect("x*y",0,0,"xyzxy","0",NULL);
    exact_text("x^1000",1000,"1000!");
    exact_text("sin(2*x)",1000000,"2^1000000");
    exact_text("exp(-x/2)",2000,"2000");
    exact_text("ln(x)",1000,"999!");
    exact_text("sqrt(x)",1000,"1998!");
    invalid();
    printf("Higher and mixed derivatives: %d checks passed.\n",checks);
    return 0;
}
