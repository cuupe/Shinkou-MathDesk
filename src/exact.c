/* Checked Q, Q[x], Q(x) over original input tokens. No floating-point
   decision in this file. A failed calculation is infectious. */
#include "exact.h"
#include <string.h>
#include <stdio.h>
#include <limits.h>
#include <stdlib.h>
#include <ctype.h>
static Q bad(void){return (Q){0,-1};}
static int64_t ab(int64_t n){return n<0?-n:n;}
static int64_t gcd64(int64_t a,int64_t b)
{
    a=ab(a);b=ab(b);
    while(b){int64_t r=a%b;a=b;b=r;}
    return a?a:1;
}
int qok(Q a){return a.d>=0&&a.n!=INT64_MIN&&(!a.n||a.d>0);}
int qzero(Q a){return !a.n&&a.d>=0;}
int qeq(Q a,Q b){return qok(a)&&qok(b)&&a.n==b.n&&(!a.n||a.d==b.d);}
Q qi(int64_t a){return a==INT64_MIN?bad():(Q){a,1};}
Q qfrac(int64_t n,int64_t d)
{
    if(!d||n==INT64_MIN||d==INT64_MIN)return bad();
    if(!n)return qi(0);
    if(d<0){d=-d;n=-n;}
    int64_t g=gcd64(n,d);return (Q){n/g,d/g};
}
Q qneg(Q a){if(!qok(a))return bad();return (Q){-a.n,a.d};}
static int64_t times(int64_t a,int64_t b)
{
    if(!a||!b)return 0;
    if(ab(a)>INT64_MAX/ab(b))return INT64_MIN;
    return a*b;
}
Q qadd(Q a,Q b)
{
    if(!qok(a)||!qok(b))return bad();
    if(!a.n)return b.n?b:qi(0);
    if(!b.n)return a;
    int64_t g=gcd64(a.d,b.d),u=times(a.n,b.d/g),v=times(b.n,a.d/g);
    if(u==INT64_MIN||v==INT64_MIN||(v>0&&u>INT64_MAX-v)||(v<0&&u< -INT64_MAX-v))return bad();
    int64_t w=u+v;
    if(!w)return qi(0);
    int64_t z=gcd64(w,g);
    return qfrac(w/z,times(a.d/g,b.d/z));
}
Q qsub(Q a,Q b){return qadd(a,qneg(b));}
Q qmul(Q a,Q b)
{
    if(!qok(a)||!qok(b))return bad();
    if(!a.n||!b.n)return qi(0);
    int64_t g=gcd64(a.n,b.d),t=gcd64(a.d,b.n);
    return qfrac(times(a.n/g,b.n/t),times(a.d/t,b.d/g));
}
Q qdiv(Q a,Q b)
{
    if(!qok(b)||!b.n)return bad();
    return qmul(a,qfrac(b.d,b.n));
}
Q qpow(Q a,int p)
{
    if(!qok(a)||(!p&&!a.n)||p==INT_MIN)return bad();
    if(p<0){a=qdiv(qi(1),a);p=-p;}
    Q u=qi(1);
    while(p&&qok(a)){if(p&1)u=qmul(u,a);p>>=1;if(p)a=qmul(a,a);}
    return qok(a)?u:bad();
}
int qsmall(Q a,int *i)
{
    if(!qok(a)||(a.n&&a.d!=1)||ab(a.n)>1000000)return 0;
    if(i)*i=(int)a.n;
    return 1;
}
Q qliteral(const Node *n)
{
    if(!n||n->op!=NUM||!n->name[0])return bad();
    const char *p=n->name;int frac=0,point=0,any=0;
    int64_t a=0;
    while(*p&&*p!='e'&&*p!='E'){
        if(*p=='.'&&!point){++p;point=1;continue;}
        if(!isdigit((unsigned char)*p))return bad();
        any=1;int d=*p++-'0';
        if(a>(INT64_MAX-d)/10)return bad();
        a=10*a+d;frac+=point;
    }
    if(!any)return bad();
    if(!a)return qi(0);
    if(*p){
        p++;int sign=*p=='-'?-1:1;if(*p=='-'||*p=='+')++p;
        int k=0;if(!*p)return bad();
        while(*p){
            if(!isdigit((unsigned char)*p)||k>1000)return bad();
            k=10*k+*p++-'0';
        }
        frac-=sign*k;
    }
    Q r=qi(a);
    while(frac>0&&qok(r)){r=qdiv(r,qi(10));frac--;}
    while(frac<0&&qok(r)){r=qmul(r,qi(10));frac++;}
    return r;
}
Q qnumber(const Node *t,int k)
{
    if(k<=0||t[k].mask)return bad();
    const Node *n=t+k;
    if(n->op==NUM)return qliteral(n);
    if(!n->a)return bad();
    Q a=qnumber(t,n->a);
    if(n->op==NEG)return qneg(a);
    if(n->op==FACT){
        int j;if(!qsmall(a,&j)||j>20||j<0)return bad();
        Q r=qi(1);while(j>1)r=qmul(r,qi(j--));
        return r;
    }
    if(!n->b)return bad();
    Q b=qnumber(t,n->b);int i;
    switch(n->op){
    case ADD:return qadd(a,b);case SUB:return qsub(a,b);case MUL:return qmul(a,b);
    case DIV:return qdiv(a,b);case POWER:return qsmall(b,&i)?qpow(a,i):bad();
    default:return bad();
    }
}
void qfmt(char *out,size_t cap,Q a)
{
    if(!cap)return;
    if(!qok(a))snprintf(out,cap,"?");
    else if(!a.n||a.d==1)snprintf(out,cap,"%lld",(long long)a.n);
    else snprintf(out,cap,"%lld/%lld",(long long)a.n,(long long)a.d);
}
static QP pb(void){QP x={0};x.deg=-1;return x;}
QP qpconst(Q a){QP p={0};if(!qok(a))return pb();p.c[0]=a;return p;}
QP qpx(void){QP p={0};p.deg=1;p.c[1]=qi(1);return p;}
int qpzero(QP a){return !a.deg&&qzero(a.c[0]);}
QP qpfix(QP p)
{
    if(p.deg<0||p.deg>QDEG)return pb();
    for(int i=0;i<=p.deg;i++)if(!qok(p.c[i]))return pb();
    while(p.deg>0&&qzero(p.c[p.deg]))p.deg--;
    for(int i=p.deg+1;i<=QDEG;i++)p.c[i]=qi(0);
    return p;
}
QP qpadd(QP a,QP b)
{
    if(a.deg<0||b.deg<0)return pb();
    for(int i=0;i<=b.deg;i++)a.c[i]=i>a.deg?b.c[i]:qadd(a.c[i],b.c[i]);
    if(a.deg<b.deg)a.deg=b.deg;
    return qpfix(a);
}
QP qpscale(QP a,Q s)
{
    if(!qok(s)||a.deg<0)return pb();
    for(int i=0;i<=a.deg;i++)a.c[i]=qmul(s,a.c[i]);
    return qpfix(a);
}
QP qpsub(QP a,QP b){return qpadd(a,qpscale(b,qi(-1)));}
QP qpmul(QP a,QP b)
{
    QP p={0};if(a.deg<0||b.deg<0||a.deg+b.deg>QDEG)return pb();
    p.deg=a.deg+b.deg;
    for(int i=0;i<=a.deg;i++)if(!qzero(a.c[i]))for(int j=0;j<=b.deg;j++)
        if(!qzero(b.c[j]))p.c[i+j]=qadd(p.c[i+j],qmul(a.c[i],b.c[j]));
    return qpfix(p);
}
QP qpdiv(QP a,QP b,QP *rem)
{
    if(rem)*rem=pb();
    if(a.deg<0||b.deg<0||qpzero(b))return pb();
    QP q={0};if(a.deg>=b.deg)q.deg=a.deg-b.deg;
    for(int j=a.deg-b.deg;j>=0;j--){
        Q v=qdiv(a.c[j+b.deg],b.c[b.deg]);if(!qok(v))return pb();
        q.c[j]=v;
        if(v.n)for(int i=0;i<=b.deg;i++)a.c[i+j]=qsub(a.c[i+j],qmul(v,b.c[i]));
    }
    a=qpfix(a);if(a.deg<0||(!rem&&!qpzero(a)))return pb();
    if(rem)*rem=a;
    return qpfix(q);
}
/* A degree-preserving reduction of both polynomials can certify
   coprimality over Q. After clearing the (invertible) denominators,
   any common primitive factor of positive degree would still have
   positive degree modulo this prime, by Gauss's lemma. A common
   factor *modulo* the prime alone proves nothing over Q. */
enum { GCD_PRIME=10007 };
static int field_inverse(int c)
{
    /* Fermat's identity, used only for nonzero residues. All residue
       products are below 10007^2 and fit even the 32-bit build. */
    int out=1;
    for(int k=GCD_PRIME-2;k;k>>=1){
        if(k&1)out=out*c%GCD_PRIME;
        c=c*c%GCD_PRIME;
    }
    return out;
}
static int reduce_coefficients(const QP *p,int *coeff)
{
    for(int i=0;i<=p->deg;i++){
        Q a=p->c[i];
        if(!qok(a))return 0;
        int d=a.d?(int)(a.d%GCD_PRIME):1; /* implicit zero is 0/1 */
        if(!d)return 0;
        int n=(int)(a.n%GCD_PRIME);
        if(n<0)n+=GCD_PRIME;
        coeff[i]=d==1?n:n*field_inverse(d)%GCD_PRIME;
    }
    return coeff[p->deg]!=0;
}
static int coprime_mod_prime(const QP *a,const QP *b)
{
    int left[QDEG+1],right[QDEG+1];
    if(!reduce_coefficients(a,left)||!reduce_coefficients(b,right))return 0;
    int *u=left,*v=right,m=a->deg,n=b->deg;
    while(n>0){
        if(m>=n){
            int inverse=field_inverse(v[n]);
            for(int k=m-n;k>=0;k--)if(u[n+k]){
                int factor=u[n+k]*inverse%GCD_PRIME;
                for(int j=0;j<=n;j++){
                    int diff=u[j+k]-factor*v[j]%GCD_PRIME;
                    u[j+k]=diff<0?diff+GCD_PRIME:diff;
                }
            }
            while(m>=0&&!u[m])--m;
        }
        int *swap=u;u=v;v=swap;
        int degree=m;m=n;n=degree;
    }
    return n==0&&v[0]!=0;
}
QP qpgcd(QP a,QP b)
{
    if(a.deg<0||b.deg<0||a.deg>QDEG||b.deg>QDEG)return pb();
    if(a.deg&&b.deg&&coprime_mod_prime(&a,&b))return qpconst(qi(1));
    while(!qpzero(b)){
        QP r;if(qpdiv(a,b,&r).deg<0)return pb();
        if(!qpzero(r))r=qpscale(r,qdiv(qi(1),r.c[r.deg]));
        if(r.deg<0)return pb();
        a=b;b=r;
    }
    if(qpzero(a))return a;
    return qpscale(a,qdiv(qi(1),a.c[a.deg]));
}
QP qpder(QP a)
{
    if(a.deg<0)return pb();
    if(!a.deg)return qpconst(qi(0));
    for(int j=0;j<a.deg;j++)a.c[j]=qmul(a.c[j+1],qi(j+1));
    a.deg--;return qpfix(a);
}
QP qppow(QP a,int n)
{
    if(a.deg<0||n<0)return pb();
    QP r=qpconst(qi(1));
    while(n){if(n&1)r=qpmul(r,a);n>>=1;if(n)a=qpmul(a,a);}
    return r;
}
int qpeq(QP a,QP b)
{
    if(a.deg<0||a.deg!=b.deg)return 0;
    for(int j=0;j<=a.deg;j++)if(!qeq(a.c[j],b.c[j]))return 0;
    return 1;
}
static QF fb(void){QF r={0};r.p.deg=r.d.deg=-1;return r;}
int qfok(QF a){return a.p.deg>=0&&a.d.deg>=0&&!qpzero(a.d);}
QF qfnorm(QP p,QP d)
{
    if(d.deg<0||p.deg<0||qpzero(d))return fb();
    if(qpzero(p))return (QF){p,qpconst(qi(1))};
    if(p.deg&&d.deg){
        QP g=qpgcd(p,d);if(g.deg<0)return fb();
        if(g.deg){p=qpdiv(p,g,NULL);d=qpdiv(d,g,NULL);}
    }
    if(d.deg<0||p.deg<0)return fb();
    Q m=qdiv(qi(1),d.c[d.deg]);
    p=qpscale(p,m);d=qpscale(d,m);
    if(p.deg<0||d.deg<0)return fb();
    return (QF){p,d};
}
QF qfadd(QF a,QF b)
{
    if(!qfok(a)||!qfok(b))return fb();
    if(qpeq(a.d,b.d))return qfnorm(qpadd(a.p,b.p),a.d);
    QP g=qpgcd(a.d,b.d),u=qpdiv(a.d,g,NULL),v=qpdiv(b.d,g,NULL);
    return qfnorm(qpadd(qpmul(a.p,v),qpmul(b.p,u)),qpmul(a.d,v));
}
QF qfsub(QF a,QF b){b.p=qpscale(b.p,qi(-1));return qfadd(a,b);}
QF qfmul(QF a,QF b){return qfnorm(qpmul(a.p,b.p),qpmul(a.d,b.d));}
QF qfdiv(QF a,QF b){return qfnorm(qpmul(a.p,b.d),qpmul(a.d,b.p));}
QF qfder(QF a){return qfnorm(qpsub(qpmul(qpder(a.p),a.d),qpmul(a.p,qpder(a.d))),qpmul(a.d,a.d));}
static QF reduce_node(const Node *t,int root,int var,const QF *v)
{
    const Node *n=t+root;
    if(!n->mask)return qfnorm(qpconst(qnumber(t,root)),qpconst(qi(1)));
    if(n->op==X+var)return (QF){qpx(),qpconst(qi(1))};
    if(!n->a)return fb();
    QF a=v[n->a];if(!qfok(a))return fb();
    if(n->op==NEG){a.p=qpscale(a.p,qi(-1));return a;}
    if(!n->b)return fb();
    QF b=v[n->b];int i;
    switch(n->op){
    case ADD:return qfadd(a,b);
    case SUB:return qfsub(a,b);
    case MUL:return qfmul(a,b);
    case DIV:return qfdiv(a,b);
    case POWER:
        if(!qsmall(qnumber(t,n->b),&i)||(!i&&qpzero(a.p)))return fb();
        return i>=0?qfnorm(qppow(a.p,i),qppow(a.d,i)):qfnorm(qppow(a.d,-i),qppow(a.p,-i));
    default:return fb();
    }
}
QF qfparse(const Node *t,int k,int var)
{
    if(k<=0||k>8192||(t[k].mask&~(1<<var)))return fb();
    QF *v=calloc((size_t)k+1,sizeof *v);
    unsigned char *use=calloc((size_t)k+1,1);
    if(!v||!use){free(v);free(use);return fb();}
    use[k]=1;
    for(int i=k;i>0;i--)if(use[i]&&t[i].mask){
        if(t[i].a>=i||t[i].b>=i){free(v);free(use);return fb();}
        use[t[i].a]=use[t[i].b]=1;
    }
    for(int i=1;i<=k;i++)if(use[i])v[i]=reduce_node(t,i,var,v);
    QF r=v[k];free(v);free(use);return r;
}
int qpfmt(char *buf,size_t cap,const char *x,QP p)
{
    if(p.deg<0||!cap)return 0;
    size_t at=0;*buf=0;
    for(int i=p.deg;i>=0;--i){
        Q a=p.c[i];if(qzero(a)&&(i||p.deg))continue;
        char coef[64],pow[32]="";const char *sign=a.n<0?"-":at?"+":"";
        if(a.n<0)a=qneg(a);
        qfmt(coef,sizeof coef,a);
        if(i&&qeq(a,qi(1)))coef[0]=0;
        if(i>1)snprintf(pow,sizeof pow,"^%d",i);
        int n=snprintf(buf+at,cap-at,"%s%s%s%s%s",sign,coef,i&&coef[0]?"*":"",i?x:"",pow);
        if(n<0||(size_t)n>=cap-at)return 0;
        at+=n;
    }
    return 1;
}
int qffmt(char *buf,size_t cap,const char *variable,QF f)
{
    if(!qfok(f))return 0;
    if(f.d.deg==0&&qeq(f.d.c[0],qi(1)))return qpfmt(buf,cap,variable,f.p);
    char p[3072],q[3072];
    if(!qpfmt(p,sizeof p,variable,f.p)||!qpfmt(q,sizeof q,variable,f.d))return 0;
    int len=snprintf(buf,cap,"(%s)/(%s)",p,q);return len>=0&&(size_t)len<cap;
}
