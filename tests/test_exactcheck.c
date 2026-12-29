#include "../src/risch.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char err[ERRLEN],text[65536];
static int checks;
#define CHECK(test) do{checks++;if(!(test)){fprintf(stderr,"exact_check line %d: %s\n%s\n%.1800s\n",__LINE__,#test,err,text);exit(1);}}while(0)
static void verify(const char *f,const char *F,int var,int expected)
{
    Expr *a=expr_symbolic(f,err);CHECK(a);
    Expr *b=expr_symbolic(F,err);CHECK(b);
    StepLog log={text,0,sizeof text,0};
    text[0]=0;
    int result=exact_check(a,b,var,&log);
    if(result!=expected)fprintf(stderr,"%s <- %s, expected %d, got %d\n",f,F,expected,result);
    CHECK(result==expected);
    CHECK(!log.full&&log.len==strlen(text));
    CHECK(exact_check(a,b,var,NULL)==expected);
    if(result==1)CHECK(strstr(text,"A*Q - P*B = 0")&&strstr(text,"恒等于 0"));
    if(result==-1)CHECK(strstr(text,"不正确"));
    expr_free(a);expr_free(b);
}
#define YES(f,F) verify(f,F,0,1)
int main(void)
{
    CHECK(!exact_check(NULL,NULL,0,NULL));
    YES("0","y+z");
    YES("x","x^2/2");
    YES("0.3*x","(0.1+0.2)*x^2/2");
    YES("9007199254740993*x","9007199254740993*x^2/2");
    YES("1/(x-2)^3","-1/(2*(x-2)^2)");
    YES("1/x","ln(abs(x))");
    CHECK(strstr(text,"实函数"));
    YES("1/(x*ln(x))","ln(abs(ln(x)))");
    YES("x^2*ln(x)","x^3*(ln(x)/3-1/9)");
    YES("ln(abs(x))","x*ln(abs(x))-x");
    YES("exp(exp(x)+x)","exp(exp(x))");
    CHECK(strstr(text,"链式法则")&&strstr(text,"T1 = exp(x)"));
    YES("exp(1/x+1/x^2)/(exp(1/x)*x^3)","-exp(1/x^2)/2");
    YES("exp(x)/(exp(x)+1)","ln(1+exp(x))");
    YES("1/(1+exp(x))","x-ln(1+exp(x))");
    YES("exp(3*x+1)","exp(x)^3*e/3");
    YES("exp(x)","exp(3*x/2)*exp(-x/2)");
    YES("0","ln(exp(x))-x");
    YES("0","exp(ln(x))-x");
    YES("(1+ln(x))*x^x","x^x");
    YES("x^y","x^(y+1)/(y+1)");
    YES("x^0.5","2*x^(3/2)/3");
    YES("sqrt(x)","2*x*sqrt(x)/3");
    YES("sqrt(x^2+1)","(x*sqrt(x^2+1)+ln(x+sqrt(x^2+1)))/2");
    YES("sqrt(4-x^2)","x*sqrt(4-x^2)/2+2*asin(x/2)");
    YES("1/sqrt(3-2*x^2+x)","-asin((1-4*x)/5)/sqrt(2)");
    YES("1/(1+x^2)","atan(x)");
    YES("exp(x)*sin(x)","exp(x)*(sin(x)-cos(x))/2");
    CHECK(strstr(text,"乘积法则"));
    YES("sin(x)^2","x/2-sin(2*x)/4");
    YES("tan(x)","-ln(abs(cos(x)))");
    YES("cot(x)","ln(abs(sin(x)))");
    YES("tanh(x)","ln(cosh(x))");
    YES("(exp(x)+exp(-x))/2","sinh(x)");
    YES("cos(x)+i*sin(x)","-i*exp(i*x)");
    YES("0","sin(x)^2+cos(x)^2");
    YES("0","exp(-x)*exp(x)");
    YES("sin(x)/x","si(x)");
    YES("cos(x)/x","ci(x)");
    YES("exp(x)/x","ei(x)");
    YES("atan(x)/x","ti2(x)");
    YES("-ln(1-x)/x","li2(x)");
    YES("-ln(abs(2*sin(x/2)))","cl2(x)");
    YES("exp(-x^2)","sqrt(pi)*erf(x)/2");
    YES("exp((x+1)^2)","sqrt(pi)*erfi(x+1)/2");
    YES("cos(x^2)","sqrt(pi/2)*fresnelc(sqrt(2/pi)*x)");
    YES("sin(x^2)","sqrt(pi/2)*fresnels(sqrt(2/pi)*x)");
    YES("(1+x^2)/(1+x^4)","(atan(sqrt(2)*x-1)+atan(sqrt(2)*x+1))/sqrt(2)");
    CHECK(strstr(text,"降幂"));
    YES("1/(1+x^5)","(ln(abs(x+1))+sqrt((5-sqrt(5))/2)*atan((2*x-(sqrt(5)+1)/2)/sqrt((5-sqrt(5))/2))"
        "-(sqrt(5)+1)*ln(x^2-(sqrt(5)+1)*x/2+1)/4+sqrt((5+sqrt(5))/2)*atan((2*x+(sqrt(5)-1)/2)"
        "/sqrt((5+sqrt(5))/2))+(sqrt(5)-1)*ln(x^2+(sqrt(5)-1)*x/2+1)/4)/5");
    verify("exp(z/10)*exp(0.2*z)","10/3*exp(3/10*z)",2,1);
    verify("x*exp(x*y)","exp(x*y)",1,1);
    /* Only an unconditional rational mismatch is a disproof. */
    verify("9007199254740993","9007199254740992*x",0,-1);
    verify("0.30000000000000001","0.3*x",0,-1);
    verify("1/(x+1)","1/(x+1)",0,-1);
    verify("i","-i*x",0,-1);
    verify("x*y","x^2/2",0,0);
    verify("1","sqrt(x^2)",0,0);
    verify("1","abs(x)",0,0);
    verify("cos(x)","-sin(x)",0,0);
    verify("exp(x)","exp(y)",0,0);
    verify("cos(x)+i*sin(x)","-i*exp(-i*x)",0,0);
    verify("i+1/x","i*x+ln(abs(x))",0,0);
    verify("0","floor(x)",0,0);
    verify("0","1/(x-x)",0,0);
    verify("0","ln(x-x)",0,0);
    verify("0","x^100000",0,0);
    verify("0","123456789123456789123456789123456789*x",0,0);
    verify("0","(x+1)^10000",0,0);
    Expr *a=expr_parse("x",err),*b=expr_parse("x*x/2",err);
    CHECK(a&&b);
    StepLog short_log={text,0,20,0};
    CHECK(exact_check(a,b,0,&short_log)==1&&short_log.full);
    CHECK(exact_check(a,b,-1,NULL)==0&&exact_check(a,b,3,NULL)==0);
    expr_free(a);expr_free(b);
    printf("Exact symbolic back-substitution: %d checks passed\n",checks);
    return 0;
}
