#include "../src/htree.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>

static unsigned checks;
static const char *expr;
static char trace[16384];
#define CHECK(c) do {checks++;if(!(c)){fprintf(stderr, \
    "test_hjet.c:%d %s on %s\n%s\n%s\n",__LINE__,#c,expr,h.err,trace);exit(1);}}while(0)

/* Check agreement to 55 decimal places or 55 significant digits for
   large results. The comparison also stays inside the decimal engine. */
static void run(const char *s,const char *x,const char *y,const char *z,
                int nx,int ny,int nz,const char *expected)
{
    HP h;expr=s;trace[0]=0;
    CHECK(hp_init(&h,75,36));
    HTree *t=ht_parse(&h,s);CHECK(t);
    H pt[3]={x?ht_const(&h,x):NULL,y?ht_const(&h,y):NULL,z?ht_const(&h,z):NULL};
    int ord[3]={nx,ny,nz};
    StepLog log={trace,0,sizeof trace,0};
    CHECK(!*h.err);
    H r=ht_diff(&h,t,pt,ord,&log);
    if(expected){
        CHECK(r&&!*h.err);
        CHECK(log.len&&log.len==strlen(trace));
        H ref=ht_const(&h,expected);CHECK(ref);
        H delta=hp_sub(&h,r,ref),dist=hp_fn(&h,"abs",delta);
        H norm=hp_fn(&h,"abs",ref),unit=hp_int(&h,1);
        H scale=hp_add(&h,norm,unit),eps=hp_str(&h,"1e-55",NULL);
        H bound=hp_mul(&h,scale,eps);
        uint32_t status=0;
        CHECK(dist && bound && mpd_qcmp(dist->r,bound->r,&status)<=0 && !status);
        H no_steps=ht_diff(&h,t,pt,ord,NULL);
        CHECK(no_steps && mpd_qcmp(no_steps->r,r->r,&status)==0 &&
              mpd_qcmp(no_steps->i,r->i,&status)==0 && !status);
        hp_drop(no_steps);hp_drop(bound);hp_drop(eps);hp_drop(scale);
        hp_drop(unit);hp_drop(norm);hp_drop(dist);hp_drop(delta);hp_drop(ref);
    }else CHECK(!r && *h.err);
    hp_drop(r);
    for(int j=0;j<3;j++)hp_drop(pt[j]);
    ht_free(t);hp_end(&h);
}
static void single(const char *f,int n,const char *point,const char *want)
{
    run(f,point,NULL,NULL,n,0,0,want);
}
int main(void)
{
    single("1.0000000000000000000000000000000000000000000000000000000123*x",1,
           "1e-40","1.0000000000000000000000000000000000000000000000000000000123");
    single("x",1,"3","1");
    single("x",0,"pi","pi");
    single("4",10000000,NULL,"0");
    single("x+3",1000000,NULL,"0");
    single("sin(x)*exp(i*x)",47,"0","-70368744177664");
    single("sin(x)*exp(i*x)",48,"0","-140737488355328i");
    single("sin(x)*exp(i*x)",8,"2+i","-128i*exp(2i*(2+i))");
    single("cos(x)",1000001,"2i","-sin(2i)");
    single("sin(x)",1000001,NULL,"1");
    single("exp(i*x)",10001,NULL,"i");
    single("sinh(i*x)",11,NULL,"-i");
    single("cosh(x)",1000001,"1","sinh(1)");
    single("exp(sin(x))",15,"0","-2917888");
    single("exp(x^2)",20,NULL,"670442572800");
    single("exp(x^2)",21,NULL,"0");
    single("ln(x)",8,"2","-19.6875");
    single("log10(x)",2,"3","-1/(9*ln(10))");
    single("sqrt(x)",5,"1","3.28125");
    single("sqrt(x)",2,"1+i","-1/(4*(1+i)*sqrt(1+i))");
    single("sqrt(x^2+1)",4,"0","-3");
    single("tan(x)",9,"0","7936");
    single("tanh(x)",3,"0","-2");
    single("sinh(x)",5,"0","1");
    single("cosh(x)",6,"0","1");
    single("asin(x)",7,"0","225");
    single("acos(x)",7,"0","-225");
    single("atan(x)",5,"0","24");
    single("atan(x)",1,"1+i","1/(1+(1+i)^2)");
    single("x^x",3,"1","3");
    single("1e500*x^(1e-500)",1,"1","1");
    single("x^(-3)",2,"-2","-3/8");
    single("(-x)^3",3,"-2","-6");
    single("x^3",3,NULL,"6");
    single("x^10",3,NULL,"0");
    single("x^7",8,"0","0");
    single("(1+x)^1000",10,"0","1000*999*998*997*996*995*994*993*992*991");
    single("(1+x)^1000",1001,NULL,"0");
    single("1/(1-x)",15,NULL,"1307674368000");
    single("exp(x)",1,"pi*i","-1");
    run("x^2*y+sin(z)","1","3","4",2,1,0,"2");
    run("x^2*y+sin(x*y)","1","2",NULL,2,1,0,"2-4*sin(2)-4*cos(2)");
    run("1/(1-x-y)",NULL,NULL,NULL,4,3,0,"5040");
    run("exp(x*y*z)",NULL,"2","3",2,1,1,"24");
    run("exp(x+y+z)",NULL,NULL,NULL,2,3,4,"1");
    run("(1+x+y)^1000",NULL,NULL,NULL,3,5,0,"972320046755881062960000");
    run("sin(2*x+3*y+4*z)",NULL,NULL,NULL,3,4,2,"2^3*3^4*4^2");
    run("exp(i*x-3*y+z)",NULL,NULL,NULL,2,2,2,"-9");
    run("z^2",NULL,NULL,"1+i",0,0,2,"2");
    run("x^y","2","3",NULL,1,1,0,"4*(1+3*ln(2))");
    run("x^y","-2","3",NULL,2,0,0,"-12");
    run("conj(z)*x",NULL,NULL,"2+i",1,0,0,"2-i");
    single("1/x",1,"0",NULL);
    single("ln(x)",1,"0",NULL);
    single("ln(x)",1,"-1",NULL);
    single("sqrt(x)",1,"-1",NULL);
    single("sqrt(x)",1,"0",NULL);
    single("tan(x)",1,"pi/2",NULL);
    single("atan(x)",1,"i",NULL);
    single("asin(x)",1,"2",NULL);
    single("acos(x)",1,"1",NULL);
    single("x^0.5",1,"0",NULL);
    single("x^0",1,"0",NULL);
    single("x^x",2,"-1",NULL);
    single("x^(-3)",1,"0",NULL);
    single("abs(x)",1,"2",NULL);
    single("conj(x)",1,"i",NULL);
    single("re(x)",1,"1",NULL);
    single("sin(x)",-1,NULL,NULL);
    single("exp(sin(x))",10000000,NULL,NULL);
    run("x+y",NULL,NULL,NULL,INT_MAX,1,0,NULL);
    run("exp(x*y)",NULL,NULL,NULL,100,100,0,NULL);
    printf("Decimal Taylor derivatives: %u checks passed.\n",checks);
    return 0;
}
