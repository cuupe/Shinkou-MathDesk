#include "../src/risch.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int checks;
static char out[RESLEN],text[65536],err[ERRLEN];
static const char *tag;
#define CHECK(x) do { checks++; if(!(x)){fprintf(stderr,"weier line %d (%s) %s\n",__LINE__,tag,#x);exit(1);} }while(0)

static double at(const Expr *f,int var,double x)
{
    double p[3]={0};
    p[var]=x;
    return expr_eval(f,p[0],p[1],p[2]);
}

static void probe(const char *formula,int var,int status,const char *fragment)
{
    tag=formula;
    Expr *e=expr_symbolic(formula,err);
    CHECK(e);
    StepLog log={text,0,sizeof text,0};
    step(&log,"test\n");
    int got=weier_integrate(e,var,out,sizeof out,&log);
    if(got!=status)fprintf(stderr,"%s, expected %d got %d\n%s\n",formula,status,got,text);
    CHECK(got==status&&!log.full);
    if(!status){
        CHECK(!*out&&!strcmp(text,"test\n")&&log.len==5);
    }else{
        CHECK(*out&&(!fragment||strstr(out,fragment)));
        CHECK(strstr(text,"有理函数")&&strstr(text,"链式法则")&&strstr(text,"逐系数验证"));
        CHECK(strstr(text,"双曲函数")||(strstr(text,"Weierstrass")&&strstr(text,"分界点")));
        size_t before=log.len;
        char tiny[2];
        if(strlen(out)>1){
            CHECK(!weier_integrate(e,var,tiny,sizeof tiny,&log));
            CHECK(!*tiny&&before==log.len&&strlen(text)==before);
        }
        if(status==1){
            Expr *f=expr_parse(out,err);
            CHECK(f);
            static const double points[]={.17,.39,.61,1.11,-.47};
            for(size_t i=0;i<sizeof points/sizeof *points;i++){
                double x=points[i],h=2e-5;
                double df=(at(f,var,x-2*h)-8*at(f,var,x-h)+8*at(f,var,x+h)-at(f,var,x+2*h))/(12*h);
                double want=at(e,var,x);
                CHECK(isfinite(df)&&isfinite(want)&&fabs(df-want)<5e-7*(1+fabs(want)));
            }
            expr_free(f);
        }else CHECK(strstr(out,"RootSum(")&&strstr(out,"Log("));
    }
    expr_free(e);
}

int main(void)
{
    probe("1/(2+sin(x))",0,1,"atan");
    probe("1/(1+cos(x))",0,1,"tan(");
    probe("1/(2+sin(-2*x+1))",0,1,"-2*x+1");
    probe("1/(2+cos(x))",0,1,"sqrt(");
    probe("1/(sin(x)+2*cos(x))",0,1,"ln(abs(");
    probe("sin(x)^2/(2+cos(x))",0,1,"atan");
    probe("sin(y)^2+cos(y)^2",1,1,"tan(");
    probe("1/(1+tan(z)^2)",2,1,"atan");
    probe("tan(x)+cot(x)",0,1,"ln(abs(");
    probe("sin(x)-sin(-x)",0,1,"tan(");
    probe("sin(3*x+3)+cos(2*x+2)",0,1,"x+1");
    probe("sin(x/2)+cos(2*x/3)",0,1,"1/6*x");
    probe("sin(0.1*x)+cos(0.2*x)",0,1,"1/10*x");
    probe("sin(x)^2*sin(x)^(-2)",0,1,"atan");
    probe("1/(3+sin(x)+cos(2*x))",0,2,"tan(");
    probe("1/(2+tan(x)^(-2))",0,2,"tan(");
    probe("1/(1+cosh(x))",0,1,"exp(");
    probe("1/(2+sinh(y))",1,1,"exp(y)");
    probe("1/(2+cosh(3*z-2))",2,1,"exp(3*z-2)");
    probe("tanh(2*x)+sinh(x)",0,1,"exp(");
    probe("1/(sinh(x)+cosh(x))",0,1,"exp(");
    probe("cosh(x)^2-sinh(x)^2",0,1,"exp(");
    probe("1/(2+cosh(x)+sinh(2*x))",0,2,"exp(");
    probe("x*sin(x)",0,0,NULL);
    probe("sin(x)+cos(x+1)",0,0,NULL);
    probe("sin(x)+sinh(x)",0,0,NULL);
    probe("sin(x)+cos(y)",0,0,NULL);
    probe("sin(2*x+1)+cos(4*x+1)",0,0,NULL);
    probe("sin(x^2)",0,0,NULL);
    probe("sin(x)+sin(24*x)",0,0,NULL);
    probe("sin(x)^(1/2)",0,0,NULL);
    probe("1/(sin(x)^2+cos(x)^2-1)",0,0,NULL);
    probe("sin(x)^49",0,0,NULL);
    probe("sin(pi*x)",0,0,NULL);
    probe("sinh(x+1)+tanh(x)",0,0,NULL);
    probe("sin(x)+cos(0.1*x+1e-14)",0,0,NULL);
    puts("Weierstrass exact substitution tests passed");
    printf("%d checks\n",checks);
    return 0;
}
