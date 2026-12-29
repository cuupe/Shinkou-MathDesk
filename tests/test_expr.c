/* Link with expr.c and prob.c. Symbolic results are parsed again and
 * compared with independent central differences at regular points. */
#include "../src/calc.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static char err[ERRLEN];
static int checks,failures;
#define CHECK(test) do { ++checks; if (!(test)) { ++failures; \
    fprintf(stderr,"line %d: %s, %s\n",__LINE__,#test,err); \
} } while (0)
static Expr *parse(const char *s)
{
    Expr *e=expr_parse(s,err);
    if (!e) { fprintf(stderr,"Parse failed for %s (%s)\n",s,err); exit(2); }
    return e;
}
static void invalid(const char *s)
{
    Expr *e=expr_parse(s,err);
    if (e) fprintf(stderr,"Expected invalid: %s\n",s);
    CHECK(!e && *err);
    expr_free(e);
}
static void value(const char *s,double expected)
{
    Expr *e=parse(s);
    double v=expr_eval(e,2,3,-5);
    int ok=isnan(expected) ? isnan(v) : fabs(v-expected)<1e-12*(1+fabs(expected));
    if (!ok) fprintf(stderr,"%s returned %.17g instead of %.17g\n",s,v,expected);
    CHECK(ok);
    expr_free(e);
}
static void algebra(const char *s,int variable,int is_anti)
{
    char text[RESLEN];
    Expr *e=parse(s),*r;
    int i,ok=is_anti ? expr_anti(e,variable,text,sizeof text,err)
                     : expr_diff(e,variable,text,sizeof text,err);
    if (!ok) fprintf(stderr,"Symbolic calculation failed for %s\n",s);
    CHECK(ok);
    if (!ok) { expr_free(e); return; }
    r=parse(text);
    for (i=0;i<3;i++) {
        double p[]={.25+i*.19,.74-i*.1,.47+i*.08};
        double h=1e-5,a,b,want,slope;
        const Expr *to_diff=is_anti ? r:e;
        want=expr_eval(is_anti ? e:r,p[0],p[1],p[2]);
        p[variable]-=h; a=expr_eval(to_diff,p[0],p[1],p[2]);
        p[variable]+=2*h; b=expr_eval(to_diff,p[0],p[1],p[2]);
        slope=(b-a)/(2*h);
        ok=fabs(slope-want)<2e-7*(1+fabs(want));
        if (!ok) fprintf(stderr,"f=%s, %s=%s, slope %.15g, expected %.15g\n",
                         s,is_anti ? "anti":"diff",text,slope,want);
        CHECK(ok);
    }
    expr_free(r); expr_free(e);
}
static void symbolic_tests(void)
{
    static const char *const shared[]={
        "1","x","x^3-2x+4","2x+pi","(x+2)(3-x)","pow(x+1,4)",
        "x^(-1)","x^-2","sin(3x+2)","cos(x/2)","tan(x)","cot(x)",
        "log(x)","ln(2x+1)","log10(x)","log2(x)","sqrt(x)","cbrt(-x)",
        "exp(3x-1)","2^(3x)","e^x","asin(x)","acos(x)","atan(x)",
        "sinh(x)","cosh(x)","tanh(x)","abs(2*x-0.2)","rad(x)","deg(x)",
        "1/x","1/(2x+3)","2x/(1+x^2)","1/(x^2+4)","1/(x^2-1)",
        "1/(x-1)^2","1/sqrt(1-x^2)","1/sqrt(x)","2x/(1+x^2)^3",
        "1/cos(x)^2","1/sin(x)^2","sin(x)^2","cos(2x)^2","ln(abs(x))",
        "x*exp(x^2)","2x*cos(x^2)","x*sin(x)","x^2*cos(3*x+1)",
        "x^3*exp(-2x)","(1+x)*(2+x)^2","x*sin(y)","sin(y*x+z)","x*y+z",
        "x*ln(x)","x^3*log10(2*x)","(x+1)*ln(abs(x))","x*e^x","1/exp(x)",
        "cos(x)^-1","1/sin(x)","1/tan(x)","1/cot(x)","1/cos(x)",
        "x^2/(x+1)","(x^3+2*x+1)/(x^2+2*x+3)","(x+1)/(x^2-2*x+1)",
        "(x+1)/(x^2-4)","x^2/(x^2+1)","1/(x^2+2x+1)",NULL
    };
    static const char *const derivatives[]={
        "x^x","x^(-x)","x^y","x^(x^2)","tan(x^2+2)","(x^2+1)/(2x+1)",
        "atan2(x,y)","hypot(x,2x)","phi(x)","sin(exp(x^2))","x*comb(5,2)",
        "x*normpdf(y,0,1)","(x+1)^(x-1)","abs(x-1)",NULL
    };
    int i;
    for (i=0;shared[i];i++) { algebra(shared[i],0,0); algebra(shared[i],0,1); }
    for (i=0;derivatives[i];i++) algebra(derivatives[i],0,0);
    algebra("x*y^3+z*sin(2*y)",1,0);
    algebra("x*y^3+z*sin(2*y)",1,1);
    algebra("x*exp(z)+y*z",2,0);
    algebra("x*exp(z)+y*z",2,1);
    {
        char text[128];
        Expr *e=parse("exp(x^3)");
        CHECK(!expr_anti(e,0,text,sizeof text,err) && *err && !*text);
        CHECK(!expr_diff(e,0,text,3,err) && *err && !*text);
        expr_free(e);
        e=parse("floor(x)");
        CHECK(!expr_diff(e,0,text,sizeof text,err) && *err);
        expr_free(e);
    }
}
static void polynomial_tests(void)
{
    double c[65];
    int d=-1;
    Expr *e=parse("(x+1)^4-(3x+1)(x-2)/2");
    CHECK(expr_poly(e,c,64,&d,err) && d==4);
    CHECK(c[0]==2 && c[1]==6.5 && c[2]==4.5 && c[3]==4 && c[4]==1 && c[5]==0);
    CHECK(!expr_poly(e,c,3,&d,err) && *err);
    expr_free(e);
    e=parse("x^64+pi");
    CHECK(expr_poly(e,c,64,&d,err) && d==64 && c[64]==1 && c[63]==0);
    expr_free(e);
    e=parse("x^2-x*x");
    CHECK(expr_poly(e,c,2,&d,err) && d==0 && c[0]==0);
    expr_free(e);
    e=parse("cos(0)+sin(x)");
    CHECK(!expr_poly(e,c,64,&d,err) && *err);
    expr_free(e);
    e=parse("1/(x+1)");
    CHECK(!expr_poly(e,c,64,&d,err) && *err);
    expr_free(e);
    e=parse("x+y");
    CHECK(!expr_poly(e,c,64,&d,err) && *err);
    expr_free(e);
}
int main(void)
{
    static const char *const bad[]={""," ","(",")","()","x+","*x","x**2","x^",
        "sin(","cos()","sqrt(-1)","ln(0)","1/0","x/0","0^0","1e999","1e-999",
        "1..4","1 2","2,3","(4+1","f(x)","min(1)","min(1,2,3)","min(,1)",
        "171!","(-1)!","2.5!","tan(pi/2)","cot(0)","normpdf(1,0,0)","binom(2,1)",
        "comb(1,3,5)","x=1","@","1/","sqrt x","1e+","x..","2.3.4",NULL};
    char big[EXPRLEN+2];
    int i;
    Expr *e;
    value("2+3*4^2",50); value("2^3^2",512); value("-2^2",-4);
    value("(-2)^2",4); value("2^-3",.125); value("2^3!",64);
    value("2x^2+x y+xyz",-16); value("(x+1)(x-1)",3);
    value("2pi/pi+2e/e",4); value("sin(π÷2)×3−1",2);
    value("２（ｘ＋１）",6); value("cos(RAD(60))+SIN(pi/2)",1.5);
    value("4E-2+.02+1.e2",100.06); value("log(e)+log2(8)+log10(100)",6);
    value("5!-3%2",119); value("max(-1,min(5,3))",3);
    value("hypot(3,4)",5); value("sign(-2)+ceil(1.1)+round(1.5)+floor(-1.1)",1);
    value("pow(x,3)+abs(z)+cbrt(-8)",11);
    value("comb(5,x)+perm(4,2)",22); value("binom(2,1,.5)+normcdf(0,0,1)",1);
    value("sqrt(z)",NAN); value("1/(x-2)",NAN); value("(-2)^(.1*x)",NAN);
    value("exp(1000*x)",NAN); value("min(0,sqrt(z))",NAN);
    value("normcdf(x,y,z)",NAN); value("phi(x-x)",.5);
    for (i=0;bad[i];i++) invalid(bad[i]);
    memset(big,'-',sizeof big); big[EXPRLEN]=0; invalid(big);
    big[500]='1'; big[501]=0; invalid(big);
    e=parse("x+y+z"); CHECK(expr_vars(e)==7); expr_free(e);
    e=parse("2pi+tau"); CHECK(expr_vars(e)==0); expr_free(e);
    symbolic_tests();
    polynomial_tests();
    printf("Expression engine: %d checks, %d failures\n",checks,failures);
    return failures!=0;
}
