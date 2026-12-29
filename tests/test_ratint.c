#include "../src/risch.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

static QF parse_fraction(const char *s,int var)
{
    char err[ERRLEN]={0};
    Expr *e=expr_symbolic(s,err);assert(e);
    QF q=qfparse(e->nodes,e->root,var);
    expr_free(e);
    return q;
}
/* Independent numerical differentiation in addition to the exact
   coefficient identities checked inside rat_integrate. */
static void numerical(const char *s,const char *result)
{
    char err[ERRLEN]={0};
    Expr *f=expr_parse(s,err),*g=expr_parse(result,err);
    if(!f||!g)fprintf(stderr,"Cannot parse %s: %s\n",result,err);
    assert(f&&g);
    const double sample[]={-1.83,-0.71,-0.31,0.37,0.84,1.69};
    const double h=0.00002;
    for(int k=0;k<6;k++){
        double x=sample[k],expected=expr_eval(f,x,0,0);
        double slope=(expr_eval(g,x-2*h,0,0)-8*expr_eval(g,x-h,0,0)
                    +8*expr_eval(g,x+h,0,0)-expr_eval(g,x+2*h,0,0))/(12*h);
        if(!(fabs(slope-expected)<2e-6*(1+fabs(expected)))){
            fprintf(stderr,"%s -> %s, x=%g: %g expected %g\n",s,result,x,slope,expected);
            assert(0);
        }
    }
    expr_free(f);expr_free(g);
}
static void check(const char *s,int status,const char *fragment)
{
    char output[RESLEN],text[65536]={0};
    StepLog log={text,0,sizeof text,0};
    QF q=parse_fraction(s,0);
    int n=rat_integrate(q,"x",output,sizeof output,&log);
    if(n!=status||!strstr(output,fragment))
        fprintf(stderr,"For %s got %d %s\n%s\n",s,n,output,text);
    assert(n==status&&strstr(output,fragment));
    assert(!log.full&&strstr(text,"精确求导核验通过"));
    if(n==1)numerical(s,output);
    if(n==2)assert(strstr(output,"RootSum(")&&strstr(text,"K(A,A)")&&strstr(text,"插值唯一性"));
}
int main(void)
{
    check("0",1,"0");
    check("x^48",1,"1/49*x^49");
    check("2*x^4-3*x-1/3",1,"2/5*x^5");
    check("1/(x-2)^3",1,"-1/2");
    check("1/(2*x+1)",1,"1/2*ln");
    check("1/(x^2+1)^2",1,"1/2*atan(x)");
    check("1/(x^2-1)",1,"ln(abs((x-1)/(x+1)))");
    check("1/(x^2-2)",1,"sqrt(8)");
    check("1/(4*x^2+4*x+3)",1,"sqrt(2)");
    check("1/(x^4+5*x^2+4)",1,"atan(1/2*x)");
    check("(5*x^4-1)/(x^5-x+1)",1,"ln(abs(x^5-x+1))");
    check("(x^2+1)/(x^4+2*x^2+1)",1,"atan(x)");
    check("1/((x-1)^5*(x+2)^2)",1,"ln");
    check("(x+2)/((x-1)^2*(x^2+1)^3)",1,"11/16*atan");
    check("(x^9+x^3+1)/(x^2+1)^3",1,"1/4*x^4");
    check("1/((x^2+1)^3*(x^2+2)^2)",1,"19/8*atan");
    check("(2*x+1)/((2*x-1)*(x^2+3))",1,"ln(abs(x-1/2))");
    check("1/(x^5-x+1)",2,"((1)/(5*α^4-1))*Log(x-α)");
    check("1/(x^5+x+1)",2,"α^3-α^2+1=0");
    check("1/(x^4+x+1)^2",2,"36/229");
    check("1/(x^48+1)",2,"48*α^47");
    char out[RESLEN],text[8192]="prefix";
    StepLog log={text,6,sizeof text,0};
    QF q=parse_fraction("1/(y^2+1)^2",1);
    assert(rat_integrate(q,"y",out,4,&log)==0&&!out[0]&&!strcmp(text,"prefix")&&log.len==6);
    assert(rat_integrate(q,"t",out,sizeof out,NULL)==1&&strstr(out,"atan(t)"));
    assert(rat_integrate(q,"y",out,sizeof out,NULL)==1&&strstr(out,"atan(y)"));
    q=parse_fraction("1/(x^5-x+1)",0);
    assert(rat_integrate(q,"t",out,sizeof out,NULL)==2&&strstr(out,"Log(t-α)"));
    q=parse_fraction("x^49",0);
    assert(!rat_integrate(q,"x",out,sizeof out,NULL)&&!*out);
    q.p=qpconst(qi(1));q.d=qpconst(qi(0));
    assert(!rat_integrate(q,"x",out,sizeof out,NULL)&&!*out);
    q.p=qpscale(qpx(),qfrac(1,INT64_MAX));q.d=qpconst(qi(1));
    assert(!rat_integrate(q,"x",out,sizeof out,NULL)&&!*out);
    puts("Exact rational Hermite integration passed.");
    return 0;
}
