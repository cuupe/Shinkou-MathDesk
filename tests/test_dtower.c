#include "../src/risch.h"
#include "../src/work.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
static int tests,failed;
static void check(const char *src,int var,int expect,const char *trace){
    char err[ERRLEN],res[RESLEN];Expr *f=expr_symbolic(src,err);
    char *buf=calloc(1,STEPSIZE);
    StepLog log={buf,0,STEPSIZE,0};
    int r=tower_integrate(f,var,res,sizeof res,&log);
    int ok=f&&r==expect&&!log.full&&(!trace||strstr(buf,trace));
    if(r==1){
        Expr *F=expr_symbolic(res,err);
        int c=exact_check(f,F,var,NULL);
        if(c!=1)ok=0;
        expr_free(F);
    }else if(r<1&&*res)ok=0;
    if(!ok){
        fprintf(stderr,"tower %s expected %d got %d: %.200s\n",src,expect,r,res);
        failed++;
    }
    tests++;free(buf);expr_free(f);
}
static void api(const char *src,const char *word){
    Request request={RISCH,0,{src}};
    Answer *a=calloc(1,sizeof *a);
    if(!a||!calculate(&request,a,0)||!strstr(a->out,word)||a->err[0]){
        fprintf(stderr,"workflow %s: %.180s\n",src,a?a->out:"OOM");failed++;
    }
    tests++;discard(a);
}
int main(void){
    check("ln(x)/x",0,1,"系数方程");
    check("ln(x)/(x+1)",0,-1,"矛盾");
    check("1/ln(y)",1,-1,"非常数");
    check("1/(1+exp(1/x))",0,-1,"留数");
    check("1/(x*(1+ln(x)^2))",0,1,"共轭");
    check("1/(x*(ln(x)^2-4))",0,1,"对数的差");
    check("exp(x)/(1+exp(2*x))",0,1,"共轭");
    check("exp(3*x/2)+exp(-x)",0,1,"特殊因子");
    check("exp(x^2)+exp(-x^2)",0,-1,"Liouville");
    check("exp(x)+exp(x^2)",0,0,NULL);
    check("(1+exp(x))/(x+exp(x))",0,1,"Newton");
    check("x^2*exp(x)+1/exp(x)^2+1",0,1,"系数");
    check("exp(x)/(1+exp(5*x))",0,2,"代数根");
    check("ln(x)^63",0,0,NULL);
    check("x/(ln(x)-ln(x))",0,0,NULL);
    check("exp(ln(x))",0,0,NULL);
    check("1/(exp(x)+ln(x))",0,0,NULL);
    check("exp(x)/(1+exp(x))^2",0,1,"Hermite");
    check("ln(abs(z))^3/z",2,1,"系数方程");
    for(int j=1;j<=4;j++)for(int a=1;a<=4;a++){
        char buf[1024];
        /* d(1/(a*x+t)^j) and d(x*t^j), t=ln(x) or exp(x) */
        for(int k=0;k<2;k++){
            char *t=k?"ln(x)":"exp(x)",*d=k?"1/x":"exp(x)";
            snprintf(buf,sizeof buf,"-%d*(%d+%s)/(%d*x+%s)^%d",j,a,d,a,t,j+1);
            check(buf,0,1,"Hermite");
            snprintf(buf,sizeof buf,"%d*%s^%d+%d*x*%s^%d*(%s)",a,t,j,j*a,t,j-1,d);
            check(buf,0,1,"系数");
        }
        snprintf(buf,sizeof buf,"1/(ln(x)+%d*x^%d)",a,j);
        check(buf,0,-1,"留数");
        snprintf(buf,sizeof buf,"1/(%d+exp(x^%d))",a,j+1);
        check(buf,0,-1,"Liouville");
    }
    api("9007199254740993*x","9007199254740993/2");
    api("1/(3+sin(x)+cos(x))","求导验算");
    api("exp(exp(3*x+1))","无初等原函数");
    api("ln(ln(x))","无初等原函数");
    api("ln(1+exp(x))","无初等原函数");
    api("exp(ln(x)^2)","无初等原函数");
    api("exp(x)*exp(exp(x))","精确求导");
    api("ln(exp(x)+x)","无初等原函数");
    api("exp(x^2)","已证明无初等原函数");
    api("1/(x*ln(x)*ln(ln(x)))","精确求导");
    api("cos(x)*exp(sin(x))/(1+exp(2*sin(x)))","精确求导");
    api("exp(x)*exp(exp(x))/(1+exp(2*exp(x)))","精确求导");
    api("exp(x^2)+sin(exp(x^2))","无初等原函数");
    api("1/(1+x^5)","精确求导");
    api("1/(1+x^5+x)","有限根和");
    api("ln(x)/(x+1)","无初等原函数");
    api("1/sqrt(x^2+1)","精确求导");
    api("((2*x+1)*exp(x)+1)/(2*sqrt(x+exp(-x)))","精确求导");
    printf("Differential extension and workflow: %d checks, %d failures\n",tests,failed);
    return failed!=0;
}
