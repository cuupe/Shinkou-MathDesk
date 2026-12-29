#include "../src/calc.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int count;
#define CHECK(c) do{count++;if(!(c)){fprintf(stderr,"logistic %d, %s\n",__LINE__,#c);exit(1);}}while(0)
static char out[RESLEN],notes[RESLEN],err[ERRLEN];
static void test(const char *formula,int var,int ok)
{
    Expr *e=expr_symbolic(formula,err);
    StepLog log={notes,0,sizeof notes,0};
    CHECK(e);
    int yes=logistic_primitive(e,var,out,sizeof out,err,&log);
    CHECK(yes==ok);
    if(yes){
        CHECK(!*err&&strstr(out,"C + K")&&strstr(out,"erf(")&&strstr(out,"一致收敛"));
        CHECK(strstr(notes,"逐项积分")&&strstr(notes,"二项式")&&strstr(notes,"余项"));
        char tiny[20];
        CHECK(!logistic_primitive(e,var,tiny,sizeof tiny,err,NULL)&&!*tiny);
    }
    expr_free(e);
}

static double partial(double x,double k,double a,double b,double alpha,double h,double d,int n)
{
    double rho=a/(a+b*exp(d)),r=1,sum=0;
    for(int i=0;i<=n;i++){
        double c=1,s=0;
        for(int j=0;j<=i;j++){
            double root=sqrt(j+1);
            s+=c*erf(root*alpha*(x+h))/root;
            c*=-(double)(i-j)/(j+1);
        }
        sum+=r*s;
        r*=rho;
    }
    return k*sqrt(acos(-1))/(2*alpha*(a+b*exp(d)))*sum;
}

static void verify(const char *formula,double k,double a,double b,double alpha,double h,double d)
{
    test(formula,0,1);
    Expr *e=expr_parse(formula,err);
    CHECK(e);
    for(int j=-10;j<=10;j++){
        double x=j*0.2,dx=1e-5;
        double estimate=(partial(x+dx,k,a,b,alpha,h,d,30)-partial(x-dx,k,a,b,alpha,h,d,30))/(2*dx);
        CHECK(fabs(estimate-expr_eval(e,x,0,0))<5e-8);
        double integral=0,stepx=(x+h)/2000;
        for(int i=0;i<=2000;i++)
            integral+=(i==0||i==2000?1:i%2?4:2)*expr_eval(e,i*stepx-h,0,0);
        integral*=stepx/3;
        double l=b*exp(d),rho=a/(a+l);
        for(int n=0;n<=12;n++)
            CHECK(fabs(integral-partial(x,k,a,b,alpha,h,d,n))<=fabs((x+h)*k)*pow(rho,n+1)/l+1e-11);
    }
    expr_free(e);
}

int main(void)
{
    verify("1/(1+exp(x^2))",1,1,1,1,0,0);
    CHECK(strstr(out,"sqrt(pi)/4")&&strstr(out,"|x|/2^(N+1)"));
    verify("-3/(2+5*exp(4*x^2+8*x+4))",-3,2,5,2,1,0);
    verify("pi/(exp((2*x-1)^2+1)*2+1)",acos(-1),1,2,2,-.5,1);
    test("1/(e^(y*y)+1)",1,1);
    CHECK(strstr(out,"F(y)")&&strstr(out,"u = y"));
    test("-(3/(2+sqrt(5)*exp((z+1)^2/3-7)))",2,1);
    CHECK(strstr(out,"k = -(3)")&&strstr(out,"Q(z)"));
    test("x/(1+exp(x^2))",0,0);
    test("1/(-2+exp(x^2))",0,0);
    test("1/(1+(-5)*exp(x^2))",0,0);
    test("1/(1+exp(x^3))",0,0);
    test("1/(1+exp(-x^2))",0,0);
    test("1/(1+exp(x^2-x*x+1))",0,0);
    test("1/(1+exp(x^2+i))",0,0);
    test("1/(1+exp((x+y)^2))",0,0);
    test("1/(1+exp(y^2))",0,0);
    printf("logistic series: %d checks passed\n",count);
    return 0;
}
