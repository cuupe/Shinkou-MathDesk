/* Verify public antiderivatives for the full binomial denominator family.
 * Simpler members may also be handled by substitution or rational division. */
#include "../src/calc.h"
#include <stdio.h>
#include <string.h>
#include <math.h>

static int checks,failures,maxlen;
static char err[ERRLEN],out[RESLEN],notes[32768];
#define CHECK(b) do {++checks;if(!(b)){++failures;fprintf(stderr,"%s  line %d, %s: %s\n",s,__LINE__,#b,err);}}while(0)
static double at(const Expr *f,int var,double x)
{
    double point[3]={0};
    point[var]=x;
    return expr_eval(f,point[0],point[1],point[2]);
}
static void example(const char *s,int var,int want_log)
{
    double points[]={-.742,-.351,.228,.635,1.392,-1.58};
    Expr *e=expr_parse(s,err);
    CHECK(e);
    if (!e) return;
    StepLog log={notes,0,sizeof notes,0};
    int ok=expr_integral(e,var,out,sizeof out,err,&log);
    CHECK(ok);
    if (!ok) {expr_free(e);return;}
    CHECK(strlen(out)<1000);
    if ((int)strlen(out)>maxlen) maxlen=(int)strlen(out);
    if (want_log) CHECK(strstr(notes,"共轭") && strstr(notes,"单根"));
    Expr *r=expr_parse(out,err);
    CHECK(r);
    if (r) for (int i=0;i<6;i++) {
        double x=points[i],h=.0001;
        double slope=(8*(at(r,var,x+h)-at(r,var,x-h))-(at(r,var,x+2*h)-at(r,var,x-2*h)))/(12*h);
        double expected=at(e,var,x);
        if (!isfinite(slope)||fabs(slope-expected)>1.e-7*(1+fabs(expected))) {
            fprintf(stderr,"  F=%s, computed slope %.12g, expected %.12g at %.10g\n",out,slope,expected,x);
        }
        CHECK(fabs(slope-expected)<1.e-7*(1+fabs(expected)));
    }
    expr_free(e);expr_free(r);
}
int main(void)
{
    char text[120];
    for (int n=3;n<=18;n++) for(int m=0;m<n;m++) for(int sign=0;sign<2;sign++) {
        if(m)snprintf(text,sizeof text,"x^%d/(1%c x^%d)",m,sign?'-':'+',n);
        else snprintf(text,sizeof text,"1/(1%c x^%d)",sign?'-':'+',n);
        example(text,0,0);
    }
    example("1/(1+x^6)",0,1);
    example("x^2/(1+x^8)",0,1);
    example("2*x^3/(7-3*x^9)",0,0);
    example("-3*y^2/(1+64*y^6)",1,0);
    example("z^3/(-2-3*z^7)",2,0);
    printf("Binomial primitives: %d checks, %d failures, longest result %d characters\n",checks,failures,maxlen);
    return failures!=0;
}
