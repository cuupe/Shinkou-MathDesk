/* Cross-module checks through the same interface used by the Win32 worker. */
#include "../src/work.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <math.h>
static int fail,total;
#define CHECK(c,msg) do { total++; if(!(c)){fail++;fprintf(stderr,"line %d: %s\n",__LINE__,(msg));}}while(0)
static void run(Request r,const char *result,const char *how)
{
    Answer *a=calloc(1,sizeof *a);
    if(!a)exit(2);
    int ok=calculate(&r,a,0);
    if(!ok && result)fprintf(stderr,"%s => %s\n",r.a[0],a->err);
    CHECK(ok==!!result,r.a[0]);
    if(ok && result){
        CHECK(strstr(a->out,result),r.a[0]);
        CHECK(!how||strstr(a->steps,how),r.a[0]);
        CHECK(!a->err[0],r.a[0]);
    }
    discard(a);
}
static double series(double x)
{
    /* I[n,n]/n! after expanding x^x. */
    double s=0;
    for(int n=0;n<=38;n++){
        double w=1/(n+1.),u=w,L=log(x);
        for(int k=1;k<=n;k++){w*=L/k;u=w-u/(n+1.);}
        s+=u*pow(x,n+1);
    }
    return s;
}
int main(void)
{
    static const char *const f[]={
        "sin(x)*ln(cos(x))","1/(2+cos(x))","1/(1+exp(x))",
        "2*x/(1+sin(x^2))","2*x*exp(x^2)*sin(x^2)","1/(1+x^6)",
        "exp(x)/x","cos(x)/x","exp(x^2)","sin(x)/x","sin(x^2)","cos(x^2)",
        "ln(1+x)/x","atan(x)/x","ln(x)/(1+x^2)","ln(sin(x))",
        "ln(abs(cos(x)))","ln(1+exp(x))","ln(x)/(1+x)","ln(ln(x))",
        "ei(x)","ci(x)","ti2(x)","li2(x)","erfi(x)","fresnels(x)","fresnelc(x)",
        "1/((x-1)^2*(x+2))","1/(x^4+1)","x^2*exp(-x^2)",NULL};
    for(int i=0;f[i];i++)run((Request){ANTI,0,{f[i]}},"+ C","最大比例误差");
    run((Request){ANTI,1,{"exp(y^3)"}},"3k+1","逐项积分");
    run((Request){ANTI,2,{"exp(sin(z))"}},"精确幂级数","递推");
    run((Request){ANTI,0,{"x^x"}},"n-j","分部积分");
    run((Request){ANTI,1,{"y^(y^2+2*y)"}},"a[n,m]","多项式乘法");
    run((Request){ANTI,0,{"1/(1+exp(x^2))"}},"误差函数级数","一致收敛");
    run((Request){ANTI,0,{"1/(1+exp(x^3))"}},"无初等原函数","留数");
    run((Request){DIFF,0,{"sin(x)","1000000"}},"sin(x)","余数");
    run((Request){DIFF,0,{"sin(x)^2","1000000"}},"cos(2*x)","1000000");
    run((Request){MIXED,0,{"x^3*y^2","xxy","1","2","0"}},"点值 = 24","代入");
    run((Request){MULTI,2,{"x^2+y^2","1","2","0","3","4","0"}},"4.4",NULL);
    run((Request){MULTI,0,{"x^2*y+sin(y*z)","1","2","0"}},"海森矩阵",NULL);
    run((Request){VECTOR,2,{"-y","x","0","1","2","0"}},"(0, 0, 2)",NULL);
    run((Request){IMPLICIT,0,{"x^2+y^2=25","3","4","0"}},"-0.75",NULL);
    run((Request){PARAM,0,{"x*y","0","z"}},"y*z^2/2","连续");
    run((Request){PARAM,1,{"y^2","0","3"}},"3^3/3","数值积分核对");
    run((Request){PARAM,2,{"cos(z)","0","pi"}},"sin(pi)","数值积分核对");
    run((Request){PARAM,1,{"1/y","-1","1"}},NULL,NULL);
    run((Request){INT3,0,{"1","0","1","0","1-x","0","1-x-y","1e-8"}},"0.166666666","逐层代入得到");
    run((Request){M_CPLX,0,{"z^2","3+4i"}},"-7 + 24i",NULL);
    run((Request){M_BIG,0,{"1000!","0"}},"402387260077093773543","2568");
    CHECK(fabs(md_li2(.5)-.5822405264650125)<1e-14,"Li2");
    CHECK(fabs(md_ti2(1)-.915965594177219)<1e-14,"Ti2");
    CHECK(fabs(md_cl2(acos(0))-.915965594177219)<1e-14,"Cl2");
    char buf[RESLEN],err[ERRLEN];
    Expr *u=expr_parse("exp(x^2+100*x-1500)",err);
    CHECK(u&&!expr_anti(u,0,buf,sizeof buf,err),"completion of square underflow");expr_free(u);
    u=expr_parse("exp(-900)",err);CHECK(!u,"constant underflow");expr_free(u);
    u=expr_parse("(1/2)^1000000",err);CHECK(!u,"power underflow");expr_free(u);
    for(int j=1;j<=25;j++){
        double x=j*.1,h=1e-5;
        CHECK(fabs((series(x+h)-series(x-h))/(2*h)-pow(x,x))<2e-8,"x^x logarithmic series");
    }
    printf("Advanced workflows: %d checks, %d failures\n",total,fail);
    return !!fail;
}
