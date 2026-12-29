/* Exact Hermite reduction over Q. Every successful reduction is checked
   against a polynomial identity before it enters the certificate chain.
   Large coefficients, degree overflow and incomplete output are failures. */
#include "risch.h"
#include <stdarg.h>
#include <stdio.h>
#include <string.h>

#define RBUF 3072
typedef struct {
    const char *var;
    char *buf;
    size_t cap,len;
    StepLog *log;
    int checks;
} RI;
static int put(RI *r,const char *fmt,...)
{
    if(r->len>=r->cap)return 0;
    va_list ap;
    va_start(ap,fmt);
    int n=vsnprintf(r->buf+r->len,r->cap-r->len,fmt,ap);
    va_end(ap);
    if(n<0||(size_t)n>=r->cap-r->len)return 0;
    r->len+=(size_t)n;
    return 1;
}
static int next_term(RI *r){return !r->len||put(r,"+");}
static int factor(RI *r,Q c)
{
    char s[64];
    if(!qok(c)||qzero(c))return 0;
    if(c.n<0){
        if(!put(r,"-"))return 0;
        c=qneg(c);
    }else if(!next_term(r))return 0;
    if(!qok(c))return 0;
    if(qeq(c,qi(1)))return 1;
    qfmt(s,sizeof s,c);
    return put(r,"%s*",s);
}
static QP one(void){return qpconst(qi(1));}
static int is_one(QP p){return p.deg==0&&qeq(p.c[0],qi(1));}
static QP rempoly(QP a,QP d)
{
    if(a.deg<0||d.deg<1)return qpconst(qfrac(1,0));
    if(a.deg<d.deg)return a;
    QP r;
    QP quotient=qpdiv(a,d,&r);
    return quotient.deg<0?quotient:r;
}
/* Horner form keeps degree <= deg d even for moduli near the work limit. */
static QP modprod(QP a,QP b,QP d)
{
    if(a.deg<0||b.deg<0||d.deg<1)return qpconst(qfrac(1,0));
    a=rempoly(a,d);b=rempoly(b,d);
    if(a.deg<0)return a;
    if(b.deg<0)return b;
    if(a.deg+b.deg<=QDEG)return rempoly(qpmul(a,b),d);
    QP p=qpconst(qi(0));
    for(int i=a.deg;i>=0&&p.deg>=0;i--){
        p=rempoly(qpmul(p,qpx()),d);
        p=qpadd(p,qpscale(b,a.c[i]));
    }
    return p;
}
/* Extended Euclidean algorithm, retaining the coefficient of a only.
   Coprimality is required. Check the inverse independently modulo d. */
static int inverse(QP a,QP d,QP *result)
{
    QP old=d,b=rempoly(a,d),u=qpconst(qi(0)),v=one();
    while(b.deg>0){
        QP rem;
        QP quotient=qpdiv(old,b,&rem);
        if(quotient.deg<0||rem.deg<0||rem.deg>=b.deg)return 0;
        QP w=qpsub(u,qpmul(quotient,v));
        if(w.deg<0)return 0;
        old=b;b=rem;u=v;v=w;
    }
    if(b.deg!=0||qpzero(b))return 0;
    *result=qpscale(v,qdiv(qi(1),b.c[0]));
    return result->deg>=0&&is_one(modprod(a,*result,d));
}
/* P = H Q + R. Integrate H coefficient by coefficient. */
static int polynomial_part(RI *r,QP p,QP q,QP *rem)
{
    QP poly=qpdiv(p,q,rem);
    if(poly.deg<0||rem->deg<0||
       (!qpzero(*rem)&&rem->deg>=q.deg)||
       !qpeq(qpadd(qpmul(poly,q),*rem),p))return 0;
    /* The primitive can be one degree above the QP storage limit. */
    QP lower=poly,primitive=qpconst(qi(0));
    Q top=qi(0);
    if(poly.deg==QDEG){
        top=qdiv(poly.c[QDEG],qi(QDEG+1));
        if(!qeq(qmul(top,qi(QDEG+1)),poly.c[QDEG]))return 0;
        lower.c[QDEG]=qi(0);lower=qpfix(lower);
    }
    if(!qpzero(lower)){
        primitive.deg=lower.deg+1;
        for(int j=0;j<=lower.deg;j++)
            primitive.c[j+1]=qdiv(lower.c[j],qi(j+1));
        primitive=qpfix(primitive);
    }
    if(primitive.deg<0||!qpeq(qpder(primitive),lower))return 0;
    char a[RBUF],b[RBUF],c[RBUF];
    if(!qpfmt(a,sizeof a,r->var,p)||!qpfmt(b,sizeof b,r->var,q))return 0;
    step(r->log,"1. 在有理数域约分并令分母首一。P = %s，Q = %s。\n",a,b);
    if(!qpfmt(a,sizeof a,r->var,poly)||!qpfmt(b,sizeof b,r->var,*rem)||
       !qpfmt(c,sizeof c,r->var,primitive))return 0;
    if(!qzero(top)&&(!factor(r,top)||!put(r,"%s^%d",r->var,QDEG+1)))return 0;
    if(!qpzero(primitive)&&!put(r,"%s%s",r->len&&*c!='-'?"+":"",c))return 0;
    step(r->log,"   长除得到 P = H·Q + R，H = %s，R = %s。\n"
                "   对 H 的每个 %s^j 项升幂并除以 j+1，得到 %s。\n",
         a,b,r->var,r->len?r->buf:"0");
    r->checks+=2;
    return 1;
}
/* At each step q = A D^j with gcd(A,D)=1. Find the unique deg B < deg D
   satisfying (1-j) A D' B = R mod D, then lower the pole multiplicity:
   R/q = (B/D^(j-1))' + C/(q/D).
   Accumulate B/D^(j-1) for the same D over one common denominator. */
static int lower_poles(RI *r,QP *p,QP *q,QP d,int mult)
{
    QP dp=qpder(d),power=qppow(d,mult),a=qpdiv(*q,power,NULL);
    QP inv,ad=modprod(a,dp,d);
    if(a.deg<0||!inverse(ad,d,&inv))return 0;
    char ds[RBUF],as[RBUF],is[RBUF],bs[RBUF],cs[RBUF];
    if(!qpfmt(ds,sizeof ds,r->var,d)||!qpfmt(as,sizeof as,r->var,a)||
       !qpfmt(is,sizeof is,r->var,inv))return 0;
    step(r->log,"   对 D = %s，当前 Q = A·D^%d，A = %s。\n"
                "   用扩展欧几里得算法求得 A·D′ 在模 D 下的逆元 %s，已验余数为 1。\n",
         ds,mult,as,is);
    QP original=*p,numerator=qpconst(qi(0)),scale=one();
    for(int j=mult;j>=2;j--){
        QP b=qpscale(modprod(*p,inv,d),qfrac(-1,j-1));
        QP t=qpsub(qpmul(qpder(b),d),qpscale(qpmul(b,dp),qi(j-1)));
        QP u=qpmul(a,t),c=qpdiv(qpsub(*p,u),d,NULL);
        QP den=qpdiv(*q,d,NULL);
        if(b.deg<0||b.deg>=d.deg||c.deg<0||den.deg<1||
           !qpeq(qpadd(u,qpmul(c,d)),*p)||!qpeq(qpmul(den,d),*q))return 0;
        numerator=qpadd(numerator,qpmul(scale,b));
        scale=qpmul(scale,d);
        if(numerator.deg<0||scale.deg<0||!qpfmt(bs,sizeof bs,r->var,b)||
           !qpfmt(cs,sizeof cs,r->var,c))return 0;
        step(r->log,"   j = %d。解 −%d·A·D′·B ≡ R (mod D)，取 B = %s。\n"
                    "   C = [R − A(B′D − %d·B·D′)]/D = %s。\n"
                    "   已验证 R/Q = (B/D^%d)′ + C/(Q/D)，将 C 作为新的 R。\n",
             j,j-1,bs,j-1,cs,j-1);
        *p=c;*q=den;r->checks++;
    }
    QP combined=qpsub(qpmul(d,qpder(numerator)),qpscale(qpmul(dp,numerator),qi(mult-1)));
    if(!qpeq(qpmul(scale,d),power)||
       !qpeq(qpadd(qpmul(a,combined),qpmul(*p,scale)),original))return 0;
    r->checks++;
    if(!qpzero(numerator)){
        if(!qpfmt(bs,sizeof bs,r->var,numerator)||!qpfmt(cs,sizeof cs,r->var,scale)||
           !next_term(r)||!put(r,"(%s)/(%s)",bs,cs))return 0;
        step(r->log,"   合并该组有理原函数，得到 (%s)/(%s)。\n",bs,cs);
    }
    return 1;
}
/* Yun's square-free decomposition. On pass j, D contains precisely the
   monic factors of multiplicity j. Reduce that entire group together. */
static int hermite(RI *r,QP *p,QP *q)
{
    QP repeated=qpgcd(*q,qpder(*q));
    QP squarefree=qpdiv(*q,repeated,NULL),w=squarefree;
    if(repeated.deg<0||w.deg<1||!qpeq(qpmul(w,repeated),*q))return 0;
    char a[RBUF],b[RBUF];
    if(!qpfmt(a,sizeof a,r->var,repeated)||!qpfmt(b,sizeof b,r->var,w))return 0;
    step(r->log,"2. 无平方因子分解与 Hermite 约化。\n"
                "   G = gcd(Q,Q′) = %s，W = Q/G = %s。\n"
                "   每轮取 Y = gcd(W,G)，D = W/Y，随后令 W = Y，G = G/Y。\n",a,b);
    for(int j=1;w.deg>0&&j<=QDEG;j++){
        QP y=qpgcd(w,repeated),d=qpdiv(w,y,NULL);
        if(y.deg<0||d.deg<0||!qpeq(qpmul(d,y),w))return 0;
        w=y;repeated=qpdiv(repeated,y,NULL);
        if(repeated.deg<0)return 0;
        if(!d.deg)continue;
        if(!qpfmt(a,sizeof a,r->var,d))return 0;
        step(r->log,"   重数 %d 的因子乘积为 %s。\n",j,a);
        if(j>1&&!lower_poles(r,p,q,d,j))return 0;
    }
    if(!is_one(w)||!is_one(repeated)||!qpeq(*q,squarefree)||
       !is_one(qpgcd(*q,qpder(*q)))||p->deg>=q->deg)return 0;
    if(!qpfmt(a,sizeof a,r->var,*p))return 0;
    step(r->log,"   剩余真分式为 (%s)/(%s)，分母与其导数互素。\n",a,b);
    return 1;
}

/* Look for rational linear and quadratic factors by the rational-root
   theorem and Kronecker's evaluation method. This is a bounded search,
   never a test for irreducibility. Unsplit factors go to the root sum. */
#define NDIV 256
static int divisors(int n,int *out)
{
    int count=0;
    if(n<0)n=-n;
    for(int k=1;k<=n/k&&count<NDIV;k++)if(n%k==0)out[count++]=k;
    int low=count;
    while(low&&count<NDIV){
        int v=out[--low];
        if(n/v!=v)out[count++]=n/v;
    }
    return count;
}
static int small_integer_form(QP s,int *coef)
{
    int lcm=1;
    for(int j=0;j<=s.deg;j++)if(!qzero(s.c[j])){
        if(s.c[j].d>1000000||s.c[j].n< -1000000||s.c[j].n>1000000)return 0;
        int a=lcm,b=(int)s.c[j].d;
        while(b){int t=a%b;a=b;b=t;}
        if(lcm/a>1000000/s.c[j].d)return 0;
        lcm=(lcm/a)*(int)s.c[j].d;
    }
    for(int j=0;j<=s.deg;j++)
        if(!qsmall(qmul(qi(lcm),s.c[j]),coef+j))return 0;
    return 1;
}
/* Cheap rejection by pseudo-remainder modulo 10007. All products here
   use residues below 10007 in magnitude, so two products fit int32.
   Survivors must divide exactly over Q before any result is used. */
static int candidate(const int *coef,int degree,int a,int b,int c,int quadratic)
{
    int u=0,v=0,power=1;
    a%=10007;b%=10007;c%=10007;
    for(int j=degree;j>=0;j--){
        int y=(coef[j]%10007)*power;
        if(quadratic){
            int new_u=(a*v-b*u)%10007;
            v=(y-c*u)%10007;u=new_u;
        }else v=(y-c*v)%10007;
        power=power*a%10007;
    }
    return !u&&!v;
}
static int try_factor(QP s,const int *coef,int a,int b,int c,int quadratic,QP *d)
{
    if(!candidate(coef,s.deg,a,b,c,quadratic))return 0;
    QP factor=qpx(),rem;
    factor.c[0]=qfrac(c,a);
    if(quadratic){
        factor.c[1]=qfrac(b,a);
        factor.c[2]=qi(1);factor.deg=2;
    }
    QP quotient=qpdiv(s,factor,&rem);
    if(quotient.deg<0)return -1;
    if(!qpzero(rem))return 0;
    if(!qpeq(qpmul(factor,quotient),s))return -1;
    *d=factor;return 1;
}
static int find_factor(QP s,QP *d)
{
    if(qzero(s.c[0])){*d=qpx();return 1;}
    int coef[QDEG+1],leading[NDIV],constant[NDIV],value[NDIV];
    if(!small_integer_form(s,coef))return 0;
    int na=divisors(coef[s.deg],leading),nc=divisors(coef[0],constant);
    int sum=0;
    for(int i=0;i<=s.deg;i++)sum+=coef[i];
    /* The integer polynomial's leading and constant coefficients bound
       the possibilities for A,C in A x + C or A x^2 + B x + C. */
    int budget=16000;
    for(int i=0;i<na;i++)for(int j=0;j<nc;j++)for(int sign=-1;sign<=1;sign+=2){
        int matched=try_factor(s,coef,leading[i],0,sign*constant[j],0,d);
        if(matched)return matched;
        if(--budget==0)return 0;
    }
    if(s.deg<4||!sum)return 0;
    int nv=divisors(sum,value);
    for(int i=0;i<na;i++)for(int j=0;j<nc;j++)for(int k=0;k<nv;k++)
        for(int sc=-1;sc<=1;sc+=2)for(int sv=-1;sv<=1;sv+=2){
            int a=leading[i],c=sc*constant[j],b=sv*value[k]-a-c;
            int matched=try_factor(s,coef,a,b,c,1,d);
            if(matched)return matched;
            if(--budget==0)return 0;
        }
    return 0;
}
/* Integer perfect squares are recognized without rounding. */
static int64_t exact_sqrt(int64_t n)
{
    int64_t lo=1,hi=n<3037000499LL?n:3037000499LL;
    while(lo<=hi){
        int64_t mid=lo+(hi-lo)/2;
        if(n/mid==mid&&n%mid==0)return mid;
        if(mid>n/mid)hi=mid-1;
        else lo=mid+1;
    }
    return 0;
}
static int log_term(RI *r,QP d,Q coefficient)
{
    if(qzero(coefficient))return 1;
    char den[RBUF],c[64];
    if(!qpfmt(den,sizeof den,r->var,d)||!factor(r,coefficient))return 0;
    qfmt(c,sizeof c,coefficient);
    step(r->log,"   对数导数项 (%s)·D′/D 的原函数为 (%s)·ln|%s|。\n",c,c,den);
    return put(r,"ln(abs(%s))",den);
}
/* Monic quadratic D=x^2+b x+c, L=D', delta=4c-b^2.
   The two formulas for J'=1/D follow by differentiating atan or
   ln|(L-k)/(L+k)| and using L^2+delta=4D. */
static int quadratic_term(RI *r,QP d,Q mu)
{
    QP l=qpder(d);
    Q delta=qsub(qmul(qi(4),d.c[0]),qmul(d.c[1],d.c[1]));
    if(!qok(delta)||qzero(delta)||
       !qpeq(qpadd(qpmul(l,l),qpconst(delta)),qpscale(d,qi(4))))return 0;
    int atan_case=delta.n>0;
    Q positive=atan_case?delta:qneg(delta);
    Q coeff=atan_case?qmul(qi(2),mu):mu;
    int64_t num=exact_sqrt(positive.n),den=exact_sqrt(positive.d);
    char k[96],ls[RBUF],text[64],ds[64],ms[64];
    if(!qok(coeff)||!qpfmt(ls,sizeof ls,r->var,l))return 0;
    qfmt(ds,sizeof ds,delta);qfmt(ms,sizeof ms,mu);
    Q root=qi(0);
    if(num&&den){
        root=qfrac(num,den);
        if(!qeq(qmul(root,root),positive))return 0;
        qfmt(k,sizeof k,root);coeff=qdiv(coeff,root);
        if(!factor(r,coeff))return 0;
    }else{
        qfmt(text,sizeof text,positive);
        snprintf(k,sizeof k,"sqrt(%s)",text);
        if(!factor(r,coeff))return 0;
    }
    step(r->log,"   令 L = %s，Δ = %s，已验证 L² + Δ = 4D，L′ = 2。\n"
                "   对剩余项 (%s)/D，取 k = √|Δ| = %s。\n",ls,ds,ms,k);
    if(atan_case){
        step(r->log,"   Δ > 0。由 [atan(L/k)]′ = 2k/(L²+k²)，乘以 2·(%s)/k 即得所需原函数。\n",ms);
        if(!qzero(root)){
            QP arg=qpscale(l,qdiv(qi(1),root));
            if(!qpeq(qpscale(arg,root),l)||!qpfmt(ls,sizeof ls,r->var,arg))return 0;
            return put(r,"atan(%s)",ls);
        }
        return put(r,"atan((%s)/%s)/%s",ls,k,k);
    }
    step(r->log,"   Δ < 0。由 [ln|(L−k)/(L+k)|]′ = 4k/(L²−k²)，乘以 (%s)/k 即得所需原函数。\n",ms);
    if(!qzero(root)){
        QP left=qpscale(qpsub(l,qpconst(root)),qfrac(1,2));
        QP right=qpscale(qpadd(l,qpconst(root)),qfrac(1,2));
        char rs[RBUF];
        if(!qpeq(qpmul(left,right),d)||!qpfmt(ls,sizeof ls,r->var,left)||
           !qpfmt(rs,sizeof rs,r->var,right))return 0;
        return put(r,"ln(abs((%s)/(%s)))",ls,rs);
    }
    return put(r,"ln(abs((%s-%s)/(%s+%s)))/%s",ls,k,ls,k,k);
}
/* Integrate U/D for a linear or quadratic D, or a logarithmic derivative
   of a higher-degree D. Check U = lambda D' + mu coefficientwise. */
static int elementary_part(RI *r,QP u,QP d,Q lambda,Q mu)
{
    if(!qok(lambda)||!qok(mu)||(d.deg!=2&&!qzero(mu))||
       !qpeq(qpadd(qpscale(qpder(d),lambda),qpconst(mu)),u))return 0;
    char a[RBUF],b[RBUF],k[64],m[64];
    if(!qpfmt(a,sizeof a,r->var,u)||!qpfmt(b,sizeof b,r->var,d))return 0;
    qfmt(k,sizeof k,lambda);qfmt(m,sizeof m,mu);
    step(r->log,"   对 (%s)/(%s)，记分母为 D。按系数验证分子为 (%s)·D′ + (%s)。\n",a,b,k,m);
    if(!log_term(r,d,lambda)||(!qzero(mu)&&!quadratic_term(r,d,mu)))return 0;
    r->checks++;
    return 1;
}

/* Construct K(X,A)=(S(X)-S(A))/(X-A) as polynomials in A, one
   coefficient of X at a time. Verify the product and the diagonal K(A,A)
   over the rationals. This proves the root-sum residue identity without
   approximating any algebraic number or assuming S is irreducible. */
static int divided_difference_certificate(QP s,QP derivative)
{
    QP x=qpx(),k=qpconst(s.c[s.deg]),diagonal=k;
    for(int j=s.deg-1;j>0;j--){
        QP term=qpconst(s.c[j]),next=qpadd(term,qpmul(x,k));
        if(next.deg<0||!qpeq(qpsub(next,qpmul(x,k)),term))return 0;
        k=next;diagonal=qpadd(qpmul(diagonal,x),k);
        if(diagonal.deg<0)return 0;
    }
    return qpeq(qpmul(x,k),qpsub(s,qpconst(s.c[0])))&&qpeq(diagonal,derivative);
}
static int root_sum(RI *r,QP p,QP s)
{
    QP ds=qpder(s);
    if(ds.deg<0||p.deg>=s.deg||!is_one(qpgcd(s,ds))||
       !divided_difference_certificate(s,ds))return 0;
    char a[RBUF],b[RBUF],c[RBUF];
    if(!qpfmt(a,sizeof a,"α",p)||!qpfmt(b,sizeof b,"α",s)||
       !qpfmt(c,sizeof c,"α",ds)||!next_term(r)||
       !put(r,"RootSum(α | %s=0, ((%s)/(%s))*Log(%s-α))",b,a,c,r->var))return 0;
    step(r->log,"   记 S(α) = %s，R(α) = %s，S′(α) = %s。\n"
                "   gcd(S,S′) = 1。RootSum 表示把 S 的 %d 个不同复根 α 各代入一次并相加。\n"
                "   单根 α 的留数为 R(α)/S′(α)，乘以 Log(%s−α) 后求和，即得有限闭式。\n"
                "   逐系数验证 K(X,A)·(X−A) = S(X)−S(A) 及 K(A,A) = S′(A)。\n"
                "   将该和记为 F。求导得 S(X)F′(X) = Σ R(α)·K(X,α)/S′(α)。\n"
                "   在任一根 β 处，仅 α = β 项可能非零，代入得 R(β)。两边与 R 的次数均小于 %d，\n"
                "   故按多项式插值唯一性有 S·F′ = R。此验证未使用近似根。\n"
                "   Log 在无极点的小区间取连续复对数分支。对于实输入，可取整个和的实部。\n",
         b,a,c,s.deg,r->var,s.deg);
    r->checks++;
    return 2;
}
/* R/S = U/D + V/A. Solve U A = R mod D rather than fitting values. */
static int simple_part(RI *r,QP p,QP s)
{
    while(!qpzero(p)){
        if(s.deg<1||p.deg<0||p.deg>=s.deg)return 0;
        Q lambda=qdiv(p.c[s.deg-1],qi(s.deg));
        QP rest=qpsub(p,qpscale(qpder(s),lambda));
        if(rest.deg<0)return 0;
        if(qpzero(rest)||s.deg<=2)
            return elementary_part(r,p,s,lambda,rest.c[0]);
        QP d;
        int found=find_factor(s,&d);
        if(found<0)return 0;
        if(!found)return root_sum(r,p,s);
        QP a=qpdiv(s,d,NULL),inv;
        if(a.deg<1||!inverse(a,d,&inv))return 0;
        QP u=modprod(p,inv,d),v=qpdiv(qpsub(p,qpmul(u,a)),d,NULL);
        if(u.deg<0||v.deg<0||!qpeq(qpmul(d,a),s)||
           !qpeq(qpadd(qpmul(u,a),qpmul(v,d)),p))return 0;
        char ds[RBUF],as[RBUF],us[RBUF],vs[RBUF];
        if(!qpfmt(ds,sizeof ds,r->var,d)||!qpfmt(as,sizeof as,r->var,a)||
           !qpfmt(us,sizeof us,r->var,u)||!qpfmt(vs,sizeof vs,r->var,v))return 0;
        step(r->log,"   在有理数域试除得 S = D·A，D = %s，A = %s。\n"
                    "   求 U ≡ R·A⁻¹ (mod D) 得 %s，再取 V = (R−UA)/D = %s。\n"
                    "   已验证 UA + VD = R，故拆成 U/D 与 V/A。\n",ds,as,us,vs);
        r->checks++;
        if(!qpzero(u)){
            Q k=qdiv(u.c[d.deg-1],qi(d.deg));
            Q m=qsub(u.c[0],qmul(k,qpder(d).c[0]));
            if(!elementary_part(r,u,d,k,m))return 0;
        }
        p=v;s=a;
    }
    return 1;
}
int rat_integrate(QF f,const char *var,char *out,size_t cap,StepLog *log)
{
    if(!out||!cap)return 0;
    *out=0;
    if(!var||!var[0]||var[1])return 0;
    RI r={var,out,cap,0,log,0};
    size_t saved=log?log->len:0;
    int full=log?log->full:0,status=1;
    f=qfnorm(qpfix(f.p),qpfix(f.d));
    if(!qfok(f))return 0;
    QP p,q=f.d;
    if(!polynomial_part(&r,f.p,q,&p))goto fail;
    if(!qpzero(p)){
        if(!hermite(&r,&p,&q))goto fail;
        if(!qpzero(p)){
            step(log,"3. 对无重根部分作部分分式分解，再逐项取原函数。\n");
            status=simple_part(&r,p,q);
            if(!status)goto fail;
        }else step(log,"   剩余分子为零，无需添加对数项。\n");
    }
    if(!r.len&&!put(&r,"0"))goto fail;
    step(log,"精确求导核验通过。已串联 %d 组多项式恒等式，从各项导数重建原分式。\n"
             "结果只用于原式有定义的各区间，不同区间的积分常数可分别选取。\n",r.checks);
    return status;
fail:
    *out=0;
    if(log){
        log->len=saved;log->full=full;
        if(log->buf&&saved<log->cap)log->buf[saved]=0;
    }
    return 0;
}
