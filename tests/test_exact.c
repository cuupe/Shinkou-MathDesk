#include "../src/exact.h"
#include <assert.h>
#include <stdio.h>
#include <string.h>

static QF parse(const char *formula,int var)
{
    char err[ERRLEN]={0};
    Expr *e=expr_symbolic(formula,err);
    if(!e)fprintf(stderr,"Unexpected parse failure for %s: %s\n",formula,err);
    assert(e);
    QF r=qfparse(e->nodes,e->root,var);
    expr_free(e);
    return r;
}
static void check_gcd(QP a,QP b,QP expected)
{
    QP g=qpgcd(a,b);
    assert(qpeq(g,expected)&&qpeq(qpgcd(b,a),expected));
    if(!qpzero(g)){
        assert(qeq(g.c[g.deg],qi(1)));
        assert(qpeq(qpmul(qpdiv(a,g,NULL),g),a));
        assert(qpeq(qpmul(qpdiv(b,g,NULL),g),b));
    }
}
static void polynomial_tests(void)
{
    QP x=qpx(),zero=qpconst(qi(0)),one=qpconst(qi(1));
    QP u=qpsub(x,one),v=qpadd(x,qpconst(qi(2)));
    QP h=qpadd(qpadd(qpmul(x,x),x),one);
    check_gcd(zero,zero,zero);
    check_gcd(zero,qpscale(h,qfrac(-3,7)),h);
    check_gcd(h,qpconst(qfrac(1,3)),one);
    check_gcd(qpscale(u,qfrac(-5,7)),qpscale(v,qfrac(7,13)),one);
    check_gcd(qpmul(h,u),qpmul(h,v),h);
    for(int k=0;k<=3;k++)for(int i=1;i<=4;i++)for(int j=1;j<=4;j++){
        QP common=qppow(h,k);
        QP a=qpscale(qpmul(common,qppow(u,i)),qfrac(-2,7));
        QP b=qpscale(qpmul(common,qppow(v,j)),qfrac(11,5));
        check_gcd(a,b,common);
    }
    /* Modulo 10007 the leading term of the true common factor vanishes.
       A reduction that accepted the smaller degrees could return 1. */
    QP lost=qpadd(qpscale(x,qi(10007)),one);
    QP monic=qpadd(x,qpconst(qfrac(1,10007)));
    check_gcd(qpmul(lost,u),qpmul(lost,v),monic);
    /* Noninvertible interior coefficients force exact rational division. */
    check_gcd(qpmul(monic,u),qpmul(monic,v),monic);
    check_gcd(qpscale(u,qfrac(1,10007)),v,one);
    /* An extra common factor modulo the prime must not be lifted. */
    QP unlucky=qpadd(x,qpconst(qi(10007)));
    check_gcd(x,unlucky,one);
    check_gcd(qpmul(h,x),qpmul(h,unlucky),h);
    /* Sparse polynomials have implicit 0/1 slots. */
    QP a={0},b={0};
    a.deg=QDEG;a.c[QDEG]=qi(1);a.c[0]=qi(1);
    b.deg=QDEG-1;b.c[QDEG-1]=qi(1);b.c[0]=qi(2);
    check_gcd(a,b,one);
    assert(qpgcd(qpconst(qfrac(1,0)),x).deg<0);
}
static void parser_tests(void)
{
    QP x=qpx(),one=qpconst(qi(1));
    QF r=parse("(x^2-1)/(x+1)^2",0);
    assert(qpeq(r.p,qpsub(x,one))&&qpeq(r.d,qpadd(x,one)));
    r=parse("0.1*y+2.5e-3",1);
    assert(qfok(r)&&qeq(r.p.c[1],qfrac(1,10))&&qeq(r.p.c[0],qfrac(1,400)));
    r=parse("9007199254740993-9007199254740992+z",2);
    assert(qpeq(r.p,qpadd(x,one))&&qpeq(r.d,one));
    r=parse("x^(-3)*(x+1)",0);
    assert(qpeq(r.p,qpadd(x,one))&&qpeq(r.d,qppow(x,3)));
    r=parse("x^48",0);
    assert(qpeq(r.p,qppow(x,48))&&qpeq(r.d,one));
    assert(!qfok(parse("x^49",0)));
    assert(!qfok(parse("1/(x-x)",0)));
    assert(!qfok(parse("x+y",0)));
    assert(!qfok(parse("x^(1/2)",0)));
    assert(!qfok(parse("sin(x)",0)));
    assert(!qfok(parse("9223372036854775807*2*x",0)));
    /* The previous rational Euclidean chain overflowed on these coprime
       operands even though the input and normalized result both fit. */
    r=parse("(x^4-3*x^2+x-1)/((4*x+1)^3*(x^2+x+3)^2)",0);
    assert(qfok(r)&&r.d.deg==7&&qeq(r.p.c[4],qfrac(1,64)));
    check_gcd(r.p,r.d,one);
    r=parse("(x^3+4*x-2)/((x^5+4*x-1)^3)",0);
    assert(qfok(r)&&r.d.deg==15&&qeq(r.p.c[0],qi(-2)));
    check_gcd(r.p,r.d,one);
    char repr[4096];
    assert(qffmt(repr,sizeof repr,"x",r));
    QF again=parse(repr,0);
    assert(qpeq(r.p,again.p)&&qpeq(r.d,again.d));
}
int main(void)
{
    polynomial_tests();parser_tests();
    puts("Exact rational parser and polynomial gcd passed.");
    return 0;
}
