#include "../src/risch.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int checks;
static char err[ERRLEN],out[EXPRLEN],text[16384];
static const char *current;
#define CHECK(x) do {checks++;if(!(x)){fprintf(stderr,"ansatz line %d for %s, %s, %s\n%s\n%s\n",__LINE__,current,#x,err,out,text);exit(1);}}while(0)
static void example(const char *s,int var,const char *fragment)
{
    current=s;
    Expr *f=expr_symbolic(s,err);
    CHECK(f);
    StepLog log={text,0,sizeof text,0};text[0]=0;
    step(&log,"prefix\n");
    int ok=ansatz_integrate(f,var,out,sizeof out,&log);
    if(fragment){
        CHECK(ok&&!log.full&&strstr(out,fragment));
        CHECK(strstr(text,"乘积法则")&&strstr(text,"系数方程")&&strstr(text,"精确通分"));
        Expr *F=expr_symbolic(out,err);
        CHECK(F&&exact_check(f,F,var,NULL)==1);
        expr_free(F);
        char second[EXPRLEN];
        CHECK(ansatz_integrate(f,var,second,sizeof second,NULL)&&!strcmp(second,out));
    }else{
        CHECK(!ok&&!*out&&!strcmp(text,"prefix\n")&&log.len==7);
    }
    expr_free(f);
}
int main(void)
{
    example("((2*x+1)*exp(x)+1)/(2*sqrt(x+exp(-x)))",0,"exp(x)*sqrt(x+exp(-x))");
    example("((6*y+1)*exp(3*y)+3)/(2*sqrt(y+exp(-3*y)))",1,"exp(3*y)*sqrt");
    example("((2*x^2+2*x)*exp(x)+1)/(2*sqrt(x^2+exp(-x)))",0,"sqrt(x^2+exp(-x))");
    example("2*x*exp(x^2)*sqrt(x)+exp(x^2)/(2*sqrt(x))",0,"exp(x^2)*sqrt(x)");
    example("exp(x)*ln(x)+exp(x)/x",0,"exp(x)*ln(x)");
    example("exp(x)*(ln(x)-1/x)/ln(x)^2",0,"exp(x)/ln(x)");
    example("ln(x)/x",0,"ln(x)^2");
    example("2*sin(x)*cos(x)",0,"sin(x)^2");
    example("x*exp(2*x)",0,"1/2*x-1/4");
    example("exp(x)*(x-2)/x^3",0,"exp(x)/x^2");
    example("exp(x)*(x-2)/(x-1)^2",0,"exp(x)/(x-1)");
    example("exp(z)*(cos(z)+sin(z))",2,"exp(z)*sin(z)");
    example("exp(sin(x))*cos(x)",0,"exp(sin(x))");
    example("exp(x)*ln(x)*sin(x)+exp(x)*ln(x)*cos(x)+exp(x)*sin(x)/x",0,"exp(x)*ln(x)*sin(x)");
    example("exp(i*x)",0,"i");
    example("exp(x^2)",0,NULL);
    example("1/ln(x)",0,NULL);
    example("exp(x)/x",0,NULL);
    example("sin(x)+exp(x^4)+tan(x)+ln(x)+sqrt(x+1)+cos(x)+atan(x)",0,NULL);
    example("x^3+2",0,NULL);
    example("exp(x)",1,NULL);
    example("exp((x+1)^10000)",0,NULL);
    example("exp(x)/(x-x)",0,NULL);
    current="buffer bounds";
    Expr *f=expr_parse("x*exp(2*x)",err);CHECK(f);
    StepLog log={text,0,12,0};
    CHECK(!ansatz_integrate(f,0,out,2,&log)&&!*out&&!log.len);
    CHECK(ansatz_integrate(f,0,out,sizeof out,&log)&&log.full);
    CHECK(!ansatz_integrate(NULL,0,out,sizeof out,NULL));
    CHECK(!ansatz_integrate(f,3,out,sizeof out,NULL));
    expr_free(f);
    printf("Constructive antiderivative search: %d checks passed\n",checks);
    return 0;
}
