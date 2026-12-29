/* Link with numeric.c, expr.c and the probability functions. */
#include "../src/calc.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#define PI 3.14159265358979323846
#define CHECK(q) do { ++checks; if (!(q)) { \
    fprintf(stderr,"line %d: %s failed [%s]\n",__LINE__,#q,last); ++failed; \
} } while(0)

static int checks, failed;
static char last[ERRLEN];

static Expr *parse(const char *s)
{
    Expr *e = expr_parse(s,last);
    if (!e) {
        fprintf(stderr, "Parse failure: %s (%s)\n",s,last);
        exit(2);
    }
    return e;
}

static void integral_test(const char *f, const char *a, const char *b, const char *c,
                          const char *d, const char *u, const char *v, double expected)
{
    const char *limits[6] = {a,b,c,d,u,v};
    const Expr *bounds[6] = {0};
    Expr *fun = parse(f);
    Integral res;
    int i, ok, dim = u ? 3 : c ? 2 : 1;
    for (i = 0; i < dim*2; ++i) bounds[i] = parse(limits[i]);
    ok = integrate(fun,dim,bounds,1e-9,&res,last);
    if (isnan(expected)) {
        CHECK(!ok && *last);
    } else {
        if (!ok || fabs(res.value-expected) > 1e-8)
            fprintf(stderr,"Integral of %s: got %.16g, expected %.16g, evals %d\n",
                    f,res.value,expected,res.evals);
        CHECK(ok && fabs(res.value-expected) <= 1e-8);
        CHECK(res.error >= 0 && res.error <= 1e-9*fmax(1,fabs(res.value)));
    }
    for (i = 0; i < dim*2; ++i) expr_free((Expr *)bounds[i]);
    expr_free(fun);
}

static void derivative_test(const char *f, int axis, int order, double x, double expected)
{
    double point[3] = {x,2,3}, result = NAN;
    Expr *fun = parse(f);
    int ok = derivative(fun,axis,order,point,&result,last);
    if (isnan(expected)) {
        if (ok) fprintf(stderr,"Unexpected derivative of %s at %g: %.16g\n",f,x,result);
        CHECK(!ok && *last);
    } else {
        double eps = (order == 1 ? 1e-8 : 1e-6)*fmax(1,fabs(expected));
        if (!ok || fabs(result-expected)>eps)
            fprintf(stderr,"Derivative of %s at %g: %.16g, expected %.16g\n",f,x,result,expected);
        CHECK(ok && fabs(result-expected) <= eps);
    }
    expr_free(fun);
}

static void roots_test(const char *f, double a, double b, int count, const double *want)
{
    Expr *fun = parse(f);
    int i,n;
    double x[32];
    int ok = solve(fun,a,b,x,32,&n,last);
    if (count < 0) {
        CHECK(!ok && *last);
    } else {
        if (!ok || n != count) {
            fprintf(stderr,"%s: got %d roots, expected %d\n",f,n,count);
            for (i = 0; i < n; ++i) fprintf(stderr," %.16g\n",x[i]);
        }
        CHECK(ok && n == count);
        for (i = 0; i < n && i < count; ++i) {
            if (fabs(x[i]-want[i])>2e-8)
                fprintf(stderr,"Root of %s: %.16g, expected %.16g\n",f,x[i],want[i]);
            CHECK(fabs(x[i]-want[i])<=2e-8);
        }
    }
    expr_free(fun);
}

int main(void)
{
    integral_test("sin(x)","0","pi",0,0,0,0,2);
    integral_test("exp(-x^2)","-5","5",0,0,0,0,1.77245385090279);
    integral_test("x^2","3","-1",0,0,0,0,-28.0/3);
    integral_test("x^2","1","1",0,0,0,0,0);
    integral_test("1/sqrt(x)","0","1",0,0,0,0,2);
    integral_test("ln(x)","0","1",0,0,0,0,-1);
    integral_test("x+y","0","1","0","1-x",0,0,1.0/3);
    integral_test("1","-1","1","-sqrt(1-x^2)","sqrt(1-x^2)",0,0,PI);
    integral_test("x+y+z","0","1","0","1-x","0","1-x-y",1.0/8);
    integral_test("x*y*z","0","1","0","1","0","1",1.0/8);
    integral_test("x*y","0","1",0,0,0,0,NAN);
    integral_test("x","x","1",0,0,0,0,NAN);
    integral_test("x+y","0","1","z","1",0,0,NAN);
    integral_test("1/x","-1","1",0,0,0,0,NAN);
    integral_test("sqrt(x)","-1","1",0,0,0,0,NAN);

    derivative_test("sin(x)",0,1,1,cos(1));
    derivative_test("sin(x)",0,2,1,-sin(1));
    derivative_test("sin(65536*pi*x)",0,1,0,65536*PI);
    derivative_test("cos(65536*pi*x)",0,2,0,-65536.*65536.*PI*PI);
    derivative_test("x^3",0,1,-2,12);
    derivative_test("x^3",0,2,-2,-12);
    derivative_test("x*y*z",1,1,1,3);
    derivative_test("x*y*z^2",2,2,1,4);
    derivative_test("abs(x)",0,1,0,NAN);
    derivative_test("abs(x)",0,2,0,NAN);
    derivative_test("x*abs(x)",0,2,0,NAN);
    derivative_test("sqrt(x)",0,1,0,NAN);
    derivative_test("1/x",0,1,0,NAN);
    derivative_test("sin(y)",0,1,0,0);

    roots_test("x^2-2",-5,5,2,(double[]){-sqrt(2),sqrt(2)});
    roots_test("(x-1.2345)^2*(x+1)",-5,5,2,(double[]){-1,1.2345});
    roots_test("(x-1)*(x-1.00001)",-5,5,2,(double[]){1,1.00001});
    roots_test("x^2+1",-5,5,0,0);
    roots_test("abs(sin(x))",-5,5,3,(double[]){-PI,0,PI});
    roots_test("(x-1)^2+1e-20",-5,5,0,0);
    roots_test("(x-1)^2+1e-26",0,1,0,0);
    roots_test("1/(x-0.1234)",-5,5,0,0);
    roots_test("tan(x)",-4,4,3,(double[]){-PI,0,PI});
    roots_test("sin(x)",-PI,PI,3,(double[]){-PI,0,PI});
    roots_test("sin(x)",0,2*PI,3,(double[]){0,PI,2*PI});
    roots_test("cos(x)-1",-8,8,3,(double[]){-2*PI,0,2*PI});
    roots_test("sqrt(x-0.321)",0,1,1,(double[]){.321});
    roots_test("x+1e-20",0,1,0,0);
    roots_test("x+1",-5,-1,1,(double[]){-1});
    roots_test("x-x",-5,5,-1,0);
    roots_test("x+y",-5,5,-1,0);
    roots_test("sqrt(x)",-5,-1,-1,0);
    roots_test("sin(100*x)",-10,10,-1,0);
    printf("numeric: %d checks, %d failures\n", checks, failed);
    return failed != 0;
}
