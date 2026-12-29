/* The trace must reproduce the actual numerical method, remain bounded,
   and leave arithmetic results and evaluation counts unchanged. */
#include "../src/calc.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static unsigned checks;
static char error[ERRLEN], detail[16384];
static StepLog logbuf;
#define CHECK(test) do { ++checks; if (!(test)) { \
    fprintf(stderr,"test_numsteps.c:%d: %s\n%s\n%s\n",__LINE__,#test,error,detail); \
    exit(1); \
} } while(0)

static Expr *parse(const char *src)
{
    Expr *e=expr_parse(src,error);
    CHECK(e);
    return e;
}
static void clear_trace(void)
{
    detail[0]=0;
    logbuf=(StepLog){detail,0,sizeof detail,0};
}
static int has(const char *s){return strstr(detail,s)!=NULL;}

static void quad(const char *formula,int dim,const char **limits,double expected)
{
    const Expr *bounds[6]={0};
    Expr *f=parse(formula);
    Integral a,b;
    int i;
    clear_trace();
    for(i=0;i<dim*2;i++)bounds[i]=parse(limits[i]);
    int ok=integrate_steps(f,dim,bounds,1e-9,&a,error,&logbuf);
    if(isnan(expected)){
        CHECK(!ok && error[0] && has("未完成"));
    }else{
        CHECK(ok && fabs(a.value-expected)<1e-8);
        CHECK(integrate(f,dim,bounds,1e-9,&b,error));
        CHECK(a.value==b.value && a.error==b.error && a.evals==b.evals);
        CHECK(has("积分值") && has("估计绝对误差") && has("被积函数共求值"));
        if(a.evals)CHECK(has("G7") && has("K15") && has("误差估计"));
        char text[64];
        snprintf(text,sizeof text,"被积函数共求值 %d 次",a.evals);
        CHECK(has(text));
    }
    CHECK(!logbuf.full && logbuf.len==strlen(detail));
    for(i=0;i<dim*2;i++)expr_free((Expr*)bounds[i]);
    expr_free(f);
}
static void deriv(const char *formula,int var,int order,double want)
{
    double x[3]={0,2,1},a,b;
    Expr *f=parse(formula);
    clear_trace();
    int ok=derivative_steps(f,var,order,x,&a,error,&logbuf);
    if(isnan(want))CHECK(!ok && error[0] && has("无法可靠估算"));
    else{
        CHECK(ok && fabs(a-want)<1e-8);
        CHECK(derivative(f,var,order,x,&b,error) && a==b);
        if(expr_vars(f)&(1<<var))
            CHECK(has("Richardson") && has("中心差分") && has("F(j)") && has("通过稳定性检查"));
        else CHECK(has("常量"));
    }
    CHECK(!logbuf.full && logbuf.len==strlen(detail));
    expr_free(f);
}
int main(void)
{
    const char *triangle[4]={"0","1","0","1-x"};
    const char *tetra[6]={"0","1","0","1-x","0","1-x-y"};
    quad("x^2",1,(const char *[]){"0","1"},1.0/3);
    CHECK(has("中点 m = 0.125") && has("第 4 段") && has("求值 60 次"));
    quad("sin(x)",1,(const char *[]){"pi","0"},-2);
    CHECK(has("交换上下限") && has("已取反"));
    quad("exp(x)",1,(const char *[]){"1","1"},0);
    CHECK(has("上下限相同") && !has("K15"));
    quad("1/sqrt(x)",1,triangle,2);
    CHECK(has("局部求积误差") && has("二分"));
    quad("x+y",2,triangle,1.0/3);
    CHECK(has("y → x") && has("固定 x = 0.25，y 从 0 到 0.75"));
    quad("1",3,tetra,1.0/6);
    CHECK(has("z → y → x") && has("y = 0.25，z 从 0 到 0.25"));
    quad("sqrt(x)",1,(const char *[]){"-1","1"},NAN);
    deriv("x+sin(x)",0,1,2);
    deriv("x*y+y^3",1,2,12);
    CHECK(has("对 y 求 2 阶导数") && has("12h^2"));
    deriv("sin(x)",2,1,0);
    deriv("abs(x)",0,1,NAN);

    /* A caller with almost no space still receives a valid result. */
    Expr *f=parse("sin(x)");
    double x[3]={0},a;
    char tiny[16]={0};
    tiny[15]='!';
    StepLog log={tiny,0,15,0};
    CHECK(derivative_steps(f,0,1,x,&a,error,&log));
    CHECK(log.full && tiny[15]=='!' && fabs(a-1)<1e-9);
    expr_free(f);
    printf("Numerical calculus traces: %u checks passed.\n",checks);
    return 0;
}
