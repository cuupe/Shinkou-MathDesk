/* Every returned series must have a complete infinite coefficient rule.
   The rounded prefix is checked independently via its analytic derivative. */
#include "../src/calc.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static char err[ERRLEN],body[32768],notes[32768];
static int failed,checks;
static const char *test;
#define CHECK(q) do {++checks;if (!(q)) {++failed;fprintf(stderr,"series %d, %s: %s (%s)\n",__LINE__,test,#q,err);}}while(0)
static void example(const char *s,int var,const char *key)
{
    test=s;
    StepLog log={notes,0,sizeof notes,0};
    Expr *f=expr_parse(s,err);
    CHECK(f);
    if (!f) return;
    int ok=entire_primitive(f,var,body,sizeof body,err,&log);
    CHECK(ok);
    if (!ok) {expr_free(f);return;}
    CHECK(strstr(body,"C + Σ") && strstr(body,"∞") && strstr(body,"精确定义"));
    CHECK(strstr(body,key));
    CHECK(strstr(notes,"逐项积分") && strstr(notes,"一致收敛") && !log.full);
    CHECK(log.len==strlen(notes));
    const char *start=strstr(body,"数值预览");
    CHECK(start);
    const char *part=start?strstr(start,"\nC"):NULL;
    CHECK(part);
    if (part) {
        double xs[]={-.07,.055};
        for (int j=0;j<2;j++) {
            const char *at=part+2;
            int n=0,previous=0;
            double x=xs[j],d=0;
            while (*at) {
                char sign=0,sym=0;
                double c=0;
                int skip=0,p=1;
                if (sscanf(at," %c %lf %c%n",&sign,&c,&sym,&skip)!=3) break;
                at+=skip;
                if (*at=='^') {
                    char *end=NULL;
                    p=(int)strtol(at+1,&end,10);
                    at=end;
                }
                CHECK((sign=='+'||sign=='-') && sym=='x'+var && c>0 && p>previous);
                previous=p;n++;
                d+=(sign=='+'?1:-1)*c*p*pow(x,p-1);
            }
            double point[3]={0};point[var]=x;
            double expected=expr_eval(f,point[0],point[1],point[2]);
            CHECK(n>=8);
            CHECK(isfinite(d)&&fabs(d-expected)<1e-8*(1+fabs(expected)));
        }
    }
    CHECK(entire_primitive(f,var,body,sizeof body,err,NULL));
    CHECK(!entire_primitive(f,var,body,60,err,NULL)&&!body[0]&&err[0]);
    expr_free(f);
}
int main(void)
{
    static const char *const unsupported[]={"abs(x)","tan(x)","1/(1+x^2)","exp(x*y)",
        "exp(x^(-2))","sin(sqrt(x))","x^x","ln(1+x)","exp(x^0.5)","exp(x^1000001)",
        "sqrt(x^2)","x/(2-x)","exp(1/x)","sin(x)^y",NULL};
    example("exp(x^3)",0,"3k+1");
    example("sin(x^3)",0,"2k+1");
    example("exp(sin(x))",0,"exp(A");
    example("exp(x^1000)",0,"1000k+1");
    example("e^(x^3)",0,"3k+1");
    example("cos(y^4)",1,"(-1)^k");
    example("sinh(z^3)",2,"sinh(A");
    example("cosh(x^2)",0,"cosh(A");
    example("exp(x)*sin(x^3)",0,"Σ(k=0..n)");
    example("cosh(sin(x)/2)",0,"cosh(A");
    example("exp(cos(x))-sin(sinh(x))",0,"sinh(A");
    example("exp((1+x)^2)",0,"Σ(k=0..n)");
    example("exp(-x^3+2*x)",0,"exp(A");
    for (int i=0;unsupported[i];i++) {
        test=unsupported[i];
        Expr *f=expr_parse(test,err);
        CHECK(f);
        if (f) {
            CHECK(!entire_primitive(f,0,body,sizeof body,err,NULL) && *err && !*body);
            expr_free(f);
        }
    }
    test="constant and finite series";
    Expr *f=expr_parse("x^2+2*x-1",err);
    CHECK(f&&entire_primitive(f,0,body,sizeof body,err,NULL));
    CHECK(strstr(body,"x^3")&&strstr(body,"x^2"));
    expr_free(f);
    printf("Entire-series primitives: %d checks, %d failures\n",checks,failed);
    return failed!=0;
}
