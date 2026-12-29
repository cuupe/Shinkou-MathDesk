/* Independent forward differentiation. Coefficients are exact rationals.
 * Work in a polynomial ring of named functions, modulo ONLY known relations:
 * i^2=-1 and roots raised to their defining powers. Missing identities may
 * leave a residual. They must never be used to disprove an elementary answer. */
#include "risch.h"
#include <setjmp.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

enum { MAX_SYMBOLS=64, MAX_TERMS=4096, MAX_EXPONENT=32767, MAX_RULES=80 };
typedef struct {Q k;uint16_t e[MAX_SYMBOLS];} Term;
typedef struct {Term *v;int n,cap;} Poly;
typedef struct {Poly p,q;} Rat;
typedef struct {Rat v,d;} Jet;
typedef struct {int op,degree;Rat arg,val;Poly relation;} Symbol;
typedef struct Block {struct Block *next;int64_t align;unsigned char data[];} Block;
typedef struct {
    jmp_buf panic;
    Block *blocks;
    size_t bytes;
    int var,complex_case,budget,symbols,formal,rules,reductions,trig,frequency,search;
    StepLog *log;
    const char *reason;
    Rat zero,one,two,vars[3],imag,pi;
    Symbol symbol[MAX_SYMBOLS];
} Check;
static void stop(Check *w,const char *why)
{
    w->reason=why;longjmp(w->panic,1);
}
static void *take(Check *w,size_t bytes)
{
    if(bytes>24u*1024*1024-w->bytes)stop(w,"精确展开超过内存预算");
    if(w->search&&(w->budget-=1+(int)(bytes/256))<0)stop(w,"构造搜索达到预算");
    Block *b=calloc(1,sizeof *b+bytes);
    if(!b)stop(w,"精确展开内存不足");
    w->bytes+=bytes;b->next=w->blocks;w->blocks=b;
    return b->data;
}
static void charge(Check *w,int n)
{
    if((w->budget-=n)<0)stop(w,"稀疏多项式运算超过本次预算");
}
static Q checked(Check *w,Q q)
{
    if(!qok(q))stop(w,"精确有理数超出整数范围或分母为零");
    return q;
}
static Poly single(Check *w,Q k,int idx)
{
    Poly p={0};
    if(qzero(checked(w,k)))return p;
    p.n=p.cap=1;p.v=take(w,sizeof *p.v);p.v->k=k;
    if(idx>=0)p.v->e[idx]=1;
    return p;
}
static int scalar(Poly p)
{
    static const uint16_t blank[MAX_SYMBOLS]={0};
    return p.n==1&&!memcmp(p.v->e,blank,sizeof blank);
}
static int identical(Poly a,Poly b)
{
    if(a.n!=b.n)return 0;
    if(a.v==b.v)return 1;
    for(int j=0;j<a.n;j++)
        if(!qeq(a.v[j].k,b.v[j].k)||memcmp(a.v[j].e,b.v[j].e,sizeof a.v[j].e))return 0;
    return 1;
}
static int isone(Poly a){return scalar(a)&&qeq(a.v->k,qi(1));}
static Poly alloc_poly(Check *w,int n)
{
    if(n>MAX_TERMS)n=MAX_TERMS;
    Poly p={take(w,n*sizeof(Term)),0,n};
    return p;
}
/* Merge by exponent vector, never by a hash or a floating point value. */
static void collect(Check *w,Poly *out,const Term *t)
{
    if(qzero(t->k))return;
    int lo=0,hi=out->n;
    charge(w,1);
    while(lo<hi){
        int m=(lo+hi)/2,j=memcmp(out->v[m].e,t->e,sizeof t->e);
        if(j<0)lo=m+1;
        else if(j>0)hi=m;
        else{
            Q sum=checked(w,qadd(out->v[m].k,t->k));
            if(!qzero(sum))out->v[m].k=sum;
            else{
                --out->n;charge(w,out->n-m);
                memmove(out->v+m,out->v+m+1,(out->n-m)*sizeof *t);
            }
            return;
        }
    }
    if(out->n==out->cap){
        if(out->cap>=MAX_TERMS)stop(w,"展开后的单项式过多");
        Poly larger=alloc_poly(w,2*out->cap+1);
        larger.n=out->n;
        if(out->n)memcpy(larger.v,out->v,out->n*sizeof *t);
        *out=larger;
    }
    charge(w,out->n-lo);
    memmove(out->v+lo+1,out->v+lo,(out->n-lo)*sizeof *t);
    out->v[lo]=*t;out->n++;
}
static Poly scale(Check *w,Poly a,Q k)
{
    if(!a.n||qeq(checked(w,k),qi(1)))return a;
    if(qzero(k))return w->zero.p;
    Poly p=alloc_poly(w,a.n);
    for(int j=0;j<a.n;j++){
        p.v[j]=a.v[j];p.v[j].k=checked(w,qmul(k,a.v[j].k));
    }
    p.n=a.n;return p;
}
static Poly plus(Check *w,Poly a,Poly b)
{
    if(!a.n)return b;
    if(!b.n)return a;
    Poly p=alloc_poly(w,a.n+b.n);
    memcpy(p.v,a.v,a.n*sizeof(Term));p.n=a.n;
    for(int j=0;j<b.n;j++)collect(w,&p,b.v+j);
    return p;
}
static Term combine(Check *w,const Term *a,const Term *b)
{
    Term r=*a;
    r.k=checked(w,qmul(a->k,b->k));
    for(int j=0;j<w->symbols;j++){
        int n=r.e[j]+b->e[j];
        if(n>MAX_EXPONENT)stop(w,"单项式指数超出上限");
        r.e[j]=(uint16_t)n;
    }
    return r;
}
/* A defining polynomial involves earlier symbols only. Reduction always
 * descends in reverse lexicographic order, even for nested radicals. */
static void reduce_term(Check *w,Poly *out,Term *v,int top,int depth)
{
    if(depth>MAX_RULES)stop(w,"根式嵌套化简过深");
    charge(w,1);
    for(int j=top;j>=0;j--){
        Symbol *s=w->symbol+j;
        if(s->degree&&v->e[j]>=s->degree){
            v->e[j]-=s->degree;
            ++w->reductions;
            for(int k=0;k<s->relation.n;k++){
                Term t=combine(w,v,s->relation.v+k);
                reduce_term(w,out,&t,j,depth+1);
            }
            return;
        }
    }
    collect(w,out,v);
}
static Poly times(Check *w,Poly a,Poly b)
{
    if(!a.n||!b.n)return w->zero.p;
    if(scalar(a))return scale(w,b,a.v->k);
    if(scalar(b))return scale(w,a,b.v->k);
    Poly p=alloc_poly(w,a.n*b.n);
    for(int i=0;i<a.n;i++)for(int j=0;j<b.n;j++){
        Term t=combine(w,a.v+i,b.v+j);
        reduce_term(w,&p,&t,w->symbols-1,0);
    }
    return p;
}
static Rat number(Check *w,Q k)
{
    Rat r={single(w,checked(w,k),-1),w->one.q};return r;
}
static Rat integer(Check *w,int k){return number(w,qi(k));}
static Rat fraction(Check *w,Poly p,Poly q)
{
    if(!q.n)stop(w,"出现恒为零的分母，无法核对");
    if(!p.n)return w->zero;
    if(identical(p,q))return w->one;
    /* Select a unique scale, without canceling polynomial factors. */
    Q k=checked(w,qdiv(qi(1),q.v->k));
    Rat r={scale(w,p,k),scale(w,q,k)};
    return r;
}
static Rat add(Check *w,Rat a,Rat b)
{
    if(!a.p.n)return b;
    if(!b.p.n)return a;
    if(identical(a.q,b.q))return fraction(w,plus(w,a.p,b.p),a.q);
    Poly ap=times(w,a.p,b.q),bp=times(w,b.p,a.q);
    return fraction(w,plus(w,ap,bp),times(w,a.q,b.q));
}
static Rat minus(Check *w,Rat a){a.p=scale(w,a.p,qi(-1));return a;}
static Rat sub(Check *w,Rat a,Rat b){return add(w,a,minus(w,b));}
static Rat mul(Check *w,Rat a,Rat b)
{
    if(!a.p.n||!b.p.n)return w->zero;
    if(identical(a.p,b.q))return fraction(w,b.p,a.q);
    if(identical(a.q,b.p))return fraction(w,a.p,b.q);
    return fraction(w,times(w,a.p,b.p),times(w,a.q,b.q));
}
static Rat over(Check *w,Rat a,Rat b)
{
    if(!b.p.n)stop(w,"出现恒为零的分母，无法核对");
    Rat inv={b.q,b.p};return mul(w,a,inv);
}
static Rat square(Check *w,Rat a){return mul(w,a,a);}
static Rat ipower(Check *w,Rat a,int k)
{
    if(!k&&!a.p.n)stop(w,"零的零次方无定义");
    if(k<0){a=over(w,w->one,a);k=-k;}
    Rat r=w->one;
    for(;k;k>>=1){
        if(k&1)r=mul(w,r,a);
        if(k>1)a=square(w,a);
    }
    return r;
}
static int equal_rat(Check *w,Rat a,Rat b)
{
    if(identical(a.q,b.q))return identical(a.p,b.p);
    return identical(times(w,a.p,b.q),times(w,b.p,a.q));
}
static int numeric(Rat a,Q *k)
{
    if(!a.p.n){*k=qi(0);return 1;}
    if(scalar(a.p)&&isone(a.q)){*k=a.p.v->k;return 1;}
    return 0;
}

/* Printable exact normal forms. Symbol names and formulas are independent of
 * the proof; truncating a long trace never truncates algebraic operands. */
typedef struct {char *s;size_t len,cap;} Text;
static void put(Text *t,const char *fmt,...)
{
    if(t->len>=t->cap)return;
    va_list args;va_start(args,fmt);
    int n=vsnprintf(t->s+t->len,t->cap-t->len,fmt,args);
    va_end(args);
    if(n<0||(size_t)n>=t->cap-t->len){
        if(t->cap>=4)memcpy(t->s+t->cap-4,"...",4);
        t->len=t->cap;
    }else t->len+=n;
}
static void show_poly(Text *t,Poly p)
{
    if(!p.n)put(t,"0");
    for(int j=p.n-1;j>=0&&t->len<t->cap;j--){
        const Term *term=p.v+j;
        Q k=term->k;
        if(k.n<0){put(t,"-");k=qneg(k);}
        else if(j<p.n-1)put(t,"+");
        int coeff=!qeq(k,qi(1));
        if(coeff){char f[64];qfmt(f,sizeof f,k);put(t,"%s",f);}
        for(int i=0;i<MAX_SYMBOLS;i++)if(term->e[i]){
            if(coeff)put(t,"*");
            if(i<5)put(t,"%s",((const char *[]){"x","y","z","i","pi"})[i]);
            else put(t,"T%d",i-4);
            if(term->e[i]>1)put(t,"^%d",term->e[i]);
            coeff=1;
        }
        if(!coeff)put(t,"1");
    }
}
static const char *show(Rat a,char *out,size_t size)
{
    Text t={out,0,size};
    if(isone(a.q))show_poly(&t,a.p);
    else{put(&t,"(");show_poly(&t,a.p);put(&t,")/(");show_poly(&t,a.q);put(&t,")");}
    return out;
}
static const char *fn(int op)
{
    switch(op){
    case SIN:return "sin";case COS:return "cos";case TAN:return "tan";case COT:return "cot";
    case SINH:return "sinh";case COSH:return "cosh";case TANH:return "tanh";
    case ASIN:return "asin";case ACOS:return "acos";case ATAN:return "atan";
    case SQRT:return "sqrt";case CBRT:return "cbrt";case ABS:return "abs";
    case EXP:return "exp";case LN:return "ln";case LOG10:return "log10";case LOG2:return "log2";
    case ERF:return "erf";case ERFC:return "erfc";case ERFI:return "erfi";
    case SINEINT:return "si";case CIINT:return "ci";case EIINT:return "ei";
    case FRESNEL_S:return "fresnels";case FRESNEL_C:return "fresnelc";
    case DILOG:return "li2";case ATANINT:return "ti2";case CLAUSEN:return "cl2";
    case DEG:return "deg";case RAD:return "rad";case HYPOT:return "hypot";
    default:return "?";
    }
}
/* For R=(P/Q)^(1/d) introduce T=Q*R, so T^d=P*Q^(d-1).
 * This avoids the unsound choice sqrt(P)/sqrt(Q) on a branch cut. */
static Rat symbol(Check *w,int op,Rat arg,int degree,Poly relation,Poly denominator)
{
    for(int j=5;j<w->symbols;j++){
        Symbol *s=w->symbol+j;
        if(s->op==op&&s->degree==degree&&equal_rat(w,s->arg,arg))return s->val;
    }
    if(w->symbols>=MAX_SYMBOLS)stop(w,"需要引入的辅助符号过多");
    int j=w->symbols++;
    Symbol *s=w->symbol+j;
    s->op=op;s->degree=degree;s->arg=arg;s->relation=relation;
    s->val=fraction(w,single(w,qi(1),j),denominator);
    if(j>=5&&w->log){
        char a[224],b[224],d[224];show(arg,a,sizeof a);
        step(w->log,"  T%d = ",j-4);
        if(!isone(denominator)){
            Rat q={denominator,w->one.q};
            step(w->log,"(%s)*",show(q,d,sizeof d));
        }
        if(op==POWER)step(w->log,"(%s)^(1/%d)",a,degree);
        else step(w->log,"%s(%s)",fn(op),a);
        if(degree){
            Rat r={relation,w->one.q};
            step(w->log,"，按 T%d^%d = %s 降幂",j-4,degree,show(r,b,sizeof b));
        }
        step(w->log,"\n");
    }
    return s->val;
}
static Rat named(Check *w,int op,Rat arg)
{
    return symbol(w,op,arg,0,w->zero.p,w->one.q);
}
static int64_t perfect(int64_t n,int k)
{
    if(n<0)return -1;
    if(n<=1)return n;
    int64_t l=1,r=n;
    while(l<=r){
        int64_t m=l+(r-l)/2,p=1;
        int j=0;
        while(j<k&&p<=n/m){p*=m;j++;}
        if(j<k)r=m-1;
        else if(p==n)return m;
        else l=m+1;
    }
    return -1;
}
static int positive_pi_monomial(Poly p)
{
    if(p.n!=1||p.v[0].k.n<=0)return 0;
    for(int j=0;j<MAX_SYMBOLS;j++)if(j!=4&&p.v[0].e[j])return 0;
    return 1;
}
static Rat root(Check *w,Rat a,int degree,int real_cube)
{
    Q q;
    if(!a.p.n)return w->zero;
    if(numeric(a,&q)){
        if(q.n<0&&!real_cube&&!w->complex_case)stop(w,"根式超出实数定义域");
        int64_t u=perfect(q.n<0&&real_cube?-q.n:q.n,degree);
        int64_t v=perfect(q.d,degree);
        if(u>=0&&v>0)return number(w,qfrac(q.n<0?-u:u,v));
    }
    /* Only split square roots when both factors are certified positive.
       In particular, sqrt(pi/2)*sqrt(2/pi)=1, but sqrt(z^2) need not be z. */
    if(degree==2&&positive_pi_monomial(a.p)&&positive_pi_monomial(a.q)){
        int power=(int)a.p.v->e[4]-a.q.v->e[4];
        Q k=checked(w,qdiv(a.p.v->k,a.q.v->k));
        if(power&&!(power==1&&qeq(k,qi(1)))){
            Rat pi_root=root(w,w->pi,2,0);
            return mul(w,ipower(w,pi_root,power),root(w,number(w,k),2,0));
        }
        if(!power&&k.d!=1){
            Rat top=root(w,number(w,qi(k.n)),2,0);
            Rat bottom=root(w,number(w,qi(k.d)),2,0);
            return over(w,top,bottom);
        }
    }
    if(degree==2&&numeric(a,&q)&&q.n>0&&q.d==1){
        for(int k=2;k<=97&&k*k<=q.n;k++)if(q.n%k==0){
            Rat left=root(w,integer(w,k),2,0);
            Rat right=root(w,number(w,qi(q.n/k)),2,0);
            return mul(w,left,right);
        }
    }
    if(degree==2&&a.p.n>=2){
        /* Reuse an earlier radicand when the ratio is a positive rational.
           This handles completing the square, without treating sqrt(x^2)
           as x or distributing complex roots over arbitrary products. */
        for(int j=5;j<w->symbols;j++){
            Symbol *s=w->symbol+j;
            if(s->op!=SQRT||s->arg.p.n!=a.p.n||!identical(s->arg.q,a.q))continue;
            Q k=qdiv(a.p.v->k,s->arg.p.v->k);
            if(!qok(k)||k.n<=0||qeq(k,qi(1)))continue;
            if(identical(a.p,scale(w,s->arg.p,k)))
                return mul(w,s->val,root(w,number(w,k),2,0));
        }
    }
    Poly rel=a.p;
    if(!isone(a.q))for(int j=1;j<degree;j++)rel=times(w,rel,a.q);
    return symbol(w,real_cube?CBRT:degree==2?SQRT:POWER,a,degree,rel,a.q);
}
static int atomic(Rat a)
{
    if(!isone(a.q)||a.p.n!=1||!qeq(a.p.v->k,qi(1)))return -1;
    int idx=-1;
    for(int j=0;j<MAX_SYMBOLS;j++)if(a.p.v->e[j]){
        if(idx>=0||a.p.v->e[j]!=1)return -1;
        idx=j;
    }
    return idx;
}
static Rat logarithm(Check *w,Rat a)
{
    Q q;
    if(numeric(a,&q)){
        if(qeq(q,qi(1)))return w->zero;
        if(!q.n||(q.n<0&&!w->complex_case))stop(w,"对数超出当前定义域");
    }
    int idx=atomic(a);
    /* log(exp(z))=z is not a complex identity. */
    if(idx>=5&&w->symbol[idx].op==EXP&&!w->complex_case){
        /* The use of Euler's formula can introduce an internal complex
           exponent even in a wholly real input. Only simplify ln(e). */
        Rat arg=w->symbol[idx].arg;
        if(isone(arg.p)&&isone(arg.q))return w->one;
    }
    return named(w,LN,a);
}
/* Normalize exponentials using exp(u+v)=exp(u)exp(v). Integer powers of
 * a common exponential (including reciprocals) share exactly one symbol. */
static Rat exponential(Check *w,Rat a)
{
    Rat product=w->one;
    for(int j=0;j<a.p.n;j++){
        Term t=a.p.v[j];Q k=t.k;
        int n,d=1;
        if(k.d<=32&&k.n>=-4096&&k.n<=4096){
            n=(int)k.n;d=(int)k.d;t.k=qi(1);
        }else{n=k.n<0?-1:1;if(n<0)t.k=qneg(k);}
        Poly p=alloc_poly(w,1);p.v[0]=t;p.n=1;
        Rat part={p,a.q},factor;
        int idx=atomic(part);
        int ipi=isone(part.q)&&t.e[3]==1&&t.e[4]==1&&qeq(t.k,qi(1));
        for(int i=0;i<w->symbols;i++)if(i!=3&&i!=4&&t.e[i])ipi=0;
        if(idx>=5&&w->symbol[idx].op==LN){
            factor=w->symbol[idx].arg;
            if(d>1)factor=root(w,factor,d,0);
        }else if(ipi&&d==2)factor=w->imag;
        else{
            factor=ipi?minus(w,w->one):named(w,EXP,part);
            if(d>1){
                /* exp(u/d)^d=exp(u), without selecting a root of exp(u). */
                if(w->frequency%d==0){n*=w->frequency/d;d=w->frequency;}
                Rat subunit=over(w,part,integer(w,d));
                factor=symbol(w,EXP,subunit,d,factor.p,w->one.q);
            }
        }
        product=mul(w,product,ipower(w,factor,n));
    }
    return product;
}
static Rat trig(Check *w,int op,Rat a)
{
    int hyp=op==SINH||op==COSH||op==TANH;
    if(!w->trig&&w->log)
        step(w->log,"  用 exp(u+v) = exp(u)exp(v) 配对。令 E = exp(i*u)，"
             "sin(u) = (E-1/E)/(2i)，cos(u) = (E+1/E)/2。双曲函数对应 E = exp(u)。\n");
    w->trig=1;
    Rat e=exponential(w,hyp?a:mul(w,w->imag,a)),inv=over(w,w->one,e);
    Rat co=over(w,add(w,e,inv),w->two);
    if(op==COS||op==COSH)return co;
    Rat si=over(w,sub(w,e,inv),hyp?w->two:mul(w,w->two,w->imag));
    if(op==SIN||op==SINH)return si;
    return op==COT?over(w,co,si):over(w,si,co);
}

static Jet power_jet(Check *w,Jet a,Jet b,int diff,int is_e,const char **rule)
{
    Jet y={w->zero,w->zero};
    Q k;int n;
    if(numeric(b.v,&k)&&qsmall(k,&n)){
        y.v=ipower(w,a.v,n);
        if(diff&&n&&a.d.p.n){
            Rat p=n==1?w->one:ipower(w,a.v,n-1);
            y.d=mul(w,number(w,k),mul(w,p,a.d));
        }
        *rule="整数幂法则 n*u^(n-1)*u'";
        return y;
    }
    w->formal=1;
    if(numeric(b.v,&k)&&k.d>=2&&k.d<=32&&k.n>=-32767&&k.n<=32767){
        Rat base=root(w,a.v,(int)k.d,0);
        y.v=ipower(w,base,(int)k.n);
        if(diff&&a.d.p.n)y.d=mul(w,number(w,k),mul(w,ipower(w,base,(int)(k.n-k.d)),a.d));
        *rule="有理幂法则 p*u^(p-1)*u'，在可微分支上计算";
    }else{
        Rat ln=is_e?w->one:logarithm(w,a.v);
        y.v=exponential(w,mul(w,b.v,ln));
        if(diff){
            Rat term=add(w,mul(w,b.d,ln),over(w,mul(w,b.v,a.d),a.v));
            y.d=mul(w,y.v,term);
        }
        *rule="对数求导 u^v*(v'*ln(u)+v*u'/u)，取同一对数分支";
    }
    return y;
}
static Jet function_jet(Check *w,int op,Jet a,int diff,const char **rule)
{
    Rat u=a.v,one=w->one,two=w->two,g=w->zero;
    Jet y={w->zero,w->zero};
    int active=diff&&a.d.p.n;
    w->formal=1;
    switch(op){
    case SIN:case COS:case TAN:case COT:case SINH:case COSH:case TANH:
        y.v=trig(w,op,u);
        if(!active)break;
        if(op==SIN){g=trig(w,COS,u);*rule="链式法则 cos(u)*u'";}
        if(op==COS){g=minus(w,trig(w,SIN,u));*rule="链式法则 -sin(u)*u'";}
        if(op==SINH){g=trig(w,COSH,u);*rule="链式法则 cosh(u)*u'";}
        if(op==COSH){g=trig(w,SINH,u);*rule="链式法则 sinh(u)*u'";}
        if(op==TAN){g=add(w,one,square(w,y.v));*rule="链式法则 (1+tan(u)^2)*u'";}
        if(op==COT){g=minus(w,add(w,one,square(w,y.v)));*rule="链式法则 -(1+cot(u)^2)*u'";}
        if(op==TANH){g=sub(w,one,square(w,y.v));*rule="链式法则 (1-tanh(u)^2)*u'";}
        break;
    case EXP:
        g=y.v=exponential(w,u);*rule="指数链式法则 exp(u)*u'";break;
    case LN:case LOG2:case LOG10:
        y.v=logarithm(w,u);if(active)g=over(w,one,u);
        *rule="对数链式法则 u'/u";
        if(op!=LN){
            Rat c=logarithm(w,integer(w,op==LOG2?2:10));
            y.v=over(w,y.v,c);if(active)g=over(w,g,c);
            *rule="换底公式 u'/(u*ln(b))";
        }
        break;
    case SQRT:case CBRT:{
        if(op==CBRT&&w->complex_case)stop(w,"实立方根不用于复分支核验");
        int m=op==SQRT?2:3;
        y.v=root(w,u,m,op==CBRT);
        if(active)g=over(w,one,mul(w,integer(w,m),ipower(w,y.v,m-1)));
        *rule=op==SQRT?"平方根求导 u'/(2*sqrt(u))":"立方根求导 u'/(3*cbrt(u)^2)";
        break;
    }
    case ABS:
        if(w->complex_case)stop(w,"绝对值的导数规则只用于实函数");
        y.v=root(w,square(w,u),2,0);
        if(active)g=over(w,u,y.v);
        *rule="实数 u 非零时 |u|' = u*u'/|u|";break;
    case DEG:case RAD:
        g=op==DEG?over(w,integer(w,180),w->pi):over(w,w->pi,integer(w,180));
        y.v=mul(w,u,g);*rule="角度单位换算，常量倍法则";break;
    case ASIN:case ACOS:case ATAN:
        y.v=named(w,op,u);
        if(!active)break;
        if(op==ATAN){
            g=over(w,one,add(w,one,square(w,u)));*rule="反正切求导 u'/(1+u^2)";
        }else{
            g=over(w,op==ACOS?minus(w,one):one,root(w,sub(w,one,square(w,u)),2,0));
            *rule=op==ASIN?"反正弦求导 u'/sqrt(1-u^2)":"反余弦求导 -u'/sqrt(1-u^2)";
        }
        break;
    case ERF:case ERFC:case ERFI:{
        y.v=named(w,op,u);
        if(!active)break;
        Rat x2=square(w,u),ex=exponential(w,op==ERFI?x2:minus(w,x2));
        g=over(w,mul(w,op==ERFC?minus(w,two):two,ex),root(w,w->pi,2,0));
        *rule=op==ERFI?"虚误差函数求导 2*exp(u^2)*u'/sqrt(pi)":
            op==ERFC?"余误差函数求导 -2*exp(-u^2)*u'/sqrt(pi)":"误差函数求导 2*exp(-u^2)*u'/sqrt(pi)";
        break;
    }
    case SINEINT:case EIINT:case CIINT:{
        y.v=named(w,op,u);
        if(!active)break;
        Rat numerator=op==EIINT?exponential(w,u):trig(w,op==SINEINT?SIN:COS,u);
        g=over(w,numerator,u);
        *rule=op==EIINT?"指数积分求导 exp(u)*u'/u":
            op==SINEINT?"正弦积分求导 sin(u)*u'/u":"余弦积分求导 cos(u)*u'/u";
        break;
    }
    case FRESNEL_S:case FRESNEL_C:
        y.v=named(w,op,u);
        if(active)g=trig(w,op==FRESNEL_S?SIN:COS,over(w,mul(w,w->pi,square(w,u)),two));
        *rule=op==FRESNEL_S?"菲涅耳正弦积分求导 sin(pi*u^2/2)*u'":"菲涅耳余弦积分求导 cos(pi*u^2/2)*u'";
        break;
    case DILOG:case ATANINT:
        y.v=named(w,op,u);
        if(!active)break;
        if(op==DILOG){
            g=minus(w,over(w,logarithm(w,sub(w,one,u)),u));
            *rule="二重对数求导 -ln(1-u)*u'/u";
        }else{
            g=over(w,named(w,ATAN,u),u);*rule="反正切积分求导 atan(u)*u'/u";
        }
        break;
    case CLAUSEN:
        if(w->complex_case)stop(w,"Clausen 函数的实数规则不适用于复分支");
        y.v=named(w,op,u);
        if(active){
            Rat v=mul(w,two,trig(w,SIN,over(w,u,two)));
            g=minus(w,logarithm(w,root(w,square(w,v),2,0)));
        }
        *rule="Clausen 函数求导 -ln|2*sin(u/2)|*u'";break;
    default:stop(w,"表达式包含当前精确核验器尚未支持的运算");
    }
    if(active)y.d=mul(w,g,a.d);
    return y;
}
static void trace(Check *w,const Node *n,int j,Jet y,const char *rule)
{
    if(!w->log||n->op<=ICON||w->log->full)return;
    if(w->rules++>=2*EXPRLEN){
        if(w->rules==2*EXPRLEN+1)step(w->log,"  余下局部推导从略，继续精确计算。\n");
        return;
    }
    char val[224],der[288],expr[80];
    if(n->op>=ADD&&n->op<=POWER)
        snprintf(expr,sizeof expr,"U%d %c U%d",n->a,"+-*/%^"[n->op-ADD],n->b);
    else if(n->op==NEG)snprintf(expr,sizeof expr,"-U%d",n->a);
    else if(n->op==FACT)snprintf(expr,sizeof expr,"U%d!",n->a);
    else if(n->b)snprintf(expr,sizeof expr,"%s(U%d, U%d)",fn(n->op),n->a,n->b);
    else snprintf(expr,sizeof expr,"%s(U%d)",fn(n->op),n->a);
    step(w->log,"  U%d = %s = %s\n    %s，U%d' = %s\n",j,expr,show(y.v,val,sizeof val),
         rule,j,show(y.d,der,sizeof der));
}
static Jet evaluate(Check *w,const Expr *e,int diff)
{
    Jet *pool=take(w,(size_t)e->count*sizeof *pool);
    pool[0]=(Jet){w->zero,w->zero};
    for(int j=1;j<=e->root;j++){
        const Node *n=e->nodes+j;
        if(n->a<0||n->a>=j||n->b<0||n->b>=j||n->c)stop(w,"节点引用无效或参数过多");
        Jet a=pool[n->a],b=pool[n->b],y=pool[0];
        const char *rule="内层导数为零";
        switch(n->op){
        case NUM:
            y.v=number(w,qliteral(n));break;
        case X:case Y:case Z:
            y.v=w->vars[n->op-X];if(diff&&n->op==X+w->var)y.d=w->one;break;
        case ICON:y.v=w->imag;break;
        case PICON:y.v=w->pi;w->formal=1;break;
        case TAU:y.v=mul(w,w->two,w->pi);w->formal=1;break;
        case ECON:y.v=exponential(w,w->one);w->formal=1;break;
        case NEG:y.v=minus(w,a.v);y.d=minus(w,a.d);rule="负号法则 -u'";break;
        case ADD:y.v=add(w,a.v,b.v);y.d=add(w,a.d,b.d);rule="和法则 u'+v'";break;
        case SUB:y.v=sub(w,a.v,b.v);y.d=sub(w,a.d,b.d);rule="差法则 u'-v'";break;
        case MUL:
            y.v=mul(w,a.v,b.v);
            if(diff)y.d=add(w,mul(w,a.d,b.v),mul(w,a.v,b.d));
            rule="乘积法则 u'*v+u*v'";break;
        case DIV:
            y.v=over(w,a.v,b.v);
            if(diff)y.d=b.d.p.n?over(w,sub(w,mul(w,a.d,b.v),mul(w,a.v,b.d)),square(w,b.v)):over(w,a.d,b.v);
            rule=b.d.p.n?"商法则 (u'*v-u*v')/v^2":"常分母法则 u'/v";break;
        case POWER:y=power_jet(w,a,b,diff,e->nodes[n->a].op==ECON,&rule);break;
        case FACT:{
            Q k;int limit;
            if(n->mask||!numeric(a.v,&k)||!qsmall(k,&limit)||limit<0||limit>20)
                stop(w,"只核验可精确计算的常数阶乘");
            k=qi(1);
            for(int l=2;l<=limit;l++)k=qmul(k,qi(l));
            y.v=number(w,k);rule="常数阶乘的导数为零";break;
        }
        case HYPOT:
            if(w->complex_case)stop(w,"实数范数不用于复分支核验");
            w->formal=1;
            y.v=root(w,add(w,square(w,a.v),square(w,b.v)),2,0);
            if(diff)y.d=over(w,add(w,mul(w,a.v,a.d),mul(w,b.v,b.d)),y.v);
            rule="实数范数求导 (u*u'+v*v')/hypot(u,v)";break;
        default:
            if(n->op==LN&&e->nodes[n->a].op==EXP&&!w->complex_case){
                y=pool[e->nodes[n->a].a];rule="实数恒等式 ln(exp(u)) = u";
            }else if(n->op==LN&&e->nodes[n->a].op==ABS&&!w->complex_case){
                Jet inner=pool[e->nodes[n->a].a];
                y.v=logarithm(w,a.v);
                if(diff)y.d=over(w,inner.d,inner.v);
                rule="实函数在 u 非零时 (ln|u|)' = u'/u";
            }else y=function_jet(w,n->op,a,diff,&rule);
        }
        if(diff&&w->log){
            if(n->op<=ICON&&w->rules<2*EXPRLEN){
                char v[96],d[96];
                step(w->log,"  U%d = %s，U%d' = %s\n",j,show(y.v,v,sizeof v),j,show(y.d,d,sizeof d));
            }else trace(w,n,j,y,rule);
        }
        pool[j]=y;
    }
    return pool[e->root];
}

/* Small rational frequencies can share a common exponential. This
 * optional prepass only chooses a basis, and cannot infer an equality. */
static void frequency_basis(Check *w,const Expr *e)
{
    for(int j=1;j<=e->root;j++){
        const Node *n=e->nodes+j;
        int d=1;
        if(n->op==NUM){
            Q k=qliteral(n);
            if(qok(k)&&k.d>=2&&k.d<=32)d=(int)k.d;
        }else if(n->op==DIV&&n->b>0&&n->b<j&&e->nodes[n->b].op==NUM){
            int k;
            if(qsmall(qliteral(e->nodes+n->b),&k)&&k>=2&&k<=32)d=k;
        }
        int a=w->frequency,b=d;
        while(b){int t=a%b;a=b;b=t;}
        int lcm=w->frequency/a*d;
        if(lcm<=120)w->frequency=lcm;
    }
}
static void initialize(Check *w,const Expr *orig,const Expr *primitive)
{
    w->one.p=w->one.q=single(w,qi(1),-1);
    w->zero.q=w->one.q;
    w->two=integer(w,2);
    for(int j=0;j<3;j++)w->vars[j]=named(w,X+j,w->zero);
    w->imag=symbol(w,ICON,w->zero,2,integer(w,-1).p,w->one.q);
    w->pi=named(w,PICON,w->zero);
    int mask=expr_vars(orig)|expr_vars(primitive);
    w->complex_case=(mask&16)!=0;
    w->frequency=1;frequency_basis(w,orig);frequency_basis(w,primitive);
}
static int prove(Check *w,const Expr *orig,const Expr *primitive)
{
    StepLog *log=w->log;
    initialize(w,orig,primitive);
    int mask=expr_vars(orig)|expr_vars(primitive);
    step(log,"\n精确回代  对原函数 F 逐层求导，再与被积函数 f 比较。\n"
             "1. 按输入字面值构造有理数。对 %c 求导，其余变量视为常数。"
             "每个 U 记录一项子表达式，T 表示引入的辅助量，i^2 = -1。\n",'x'+w->var);
    Jet F=evaluate(w,primitive,1);
    step(log,"2. 将 f 与 F' 写成同一组符号上的有理式，同类项的系数精确相加。\n");
    Rat f=evaluate(w,orig,0).v;
    char d[600],v[600],m[600];
    if(log)step(log,"  F' = %s\n  f  = %s\n",show(F.d,d,sizeof d),show(f,v,sizeof v));
    Poly left=times(w,F.d.p,f.q),right=times(w,f.p,F.d.q);
    Poly residual=plus(w,left,scale(w,right,qi(-1)));
    if(log){
        Rat lhs={left,w->one.q},rhs={right,w->one.q},diff={residual,w->one.q};
        step(log,"3. 设 F' = A/B，f = P/Q。在 B、Q 非零处通分。\n"
            "  A*Q = %s\n  P*B = %s\n  A*Q - P*B = %s\n",
            show(lhs,d,sizeof d),show(rhs,v,sizeof v),show(diff,m,sizeof m));
        if(w->reductions)step(log,"  已按代数关系降幂 %d 次。\n",w->reductions);
    }
    if(!residual.n){
        step(log,"  分子的所有系数均为零，故 F' - f 恒等于 0。"
                 "结论限于原式及求导步骤均有定义的共同可微区间或同一解析分支。\n");
        return 1;
    }
    if(!w->formal&&!(mask&7&~(1<<w->var))){
        step(log,"  非零分子是以 %c 为自变量、系数为有理数或高斯有理数的多项式。"
                 "它不可能在开区间上恒为零，故此原函数不正确。\n",'x'+w->var);
        return -1;
    }
    step(log,"  当前规则未将分子化为零。辅助量可能还有其他恒等关系，不能据此判错。\n");
    return 0;
}
static int valid_tree(const Expr *e)
{
    return e&&e->nodes&&e->root>0&&e->root<e->count&&e->count<=2*EXPRLEN;
}
static void cleanup(Check *w)
{
    while(w->blocks){
        Block *b=w->blocks;w->blocks=b->next;free(b);
    }
    free(w);
}
int exact_check(const Expr *orig,const Expr *primitive,int var,StepLog *log)
{
    if(var<0||var>2||!valid_tree(orig)||!valid_tree(primitive))return 0;
    Check *w=calloc(1,sizeof *w);
    if(!w)return 0;
    w->var=var;w->budget=3000000;w->log=log;
    int result;
    if(setjmp(w->panic)){
        step(log,"  暂无法完成精确回代，%s。\n",w->reason);
        result=0;
    }else result=prove(w,orig,primitive);
    cleanup(w);return result;
}

/* Private construction helper for ansatz.c. Fit a short Laurent polynomial
 * P such that (P B)' = f. Each formal monomial gives one rational equation
 * in seven coefficients. Stream the rows, retaining only independent ones.
 * A failed search proves nothing. Successful fits are separately re-parsed
 * and checked as complete formulas by the caller. */
enum { FIT_COLS=7 };
static const int powers[FIT_COLS]={0,1,2,3,4,-1,-2};
static int solve_fit(Check *w,const Expr *orig,const Expr *basis,QP *result,int *pole,StepLog *log)
{
    initialize(w,orig,basis);
    Jet b=evaluate(w,basis,1);
    Rat f=evaluate(w,orig,0).v;
    if(!f.p.n||!b.v.p.n)return 0;
    Poly a=times(w,times(w,b.v.p,b.d.q),f.q);
    Poly d=times(w,times(w,b.d.p,b.v.q),f.q);
    Poly rhs=times(w,times(w,f.p,b.v.q),b.d.q);
    Poly x=w->vars[w->var].p,xpow[8],columns[FIT_COLS+1];
    xpow[0]=w->one.p;
    for(int j=1;j<=7;j++)xpow[j]=times(w,xpow[j-1],x);
    for(int j=0;j<FIT_COLS;j++){
        int k=powers[j];
        Poly da=times(w,scale(w,a,qi(k)),xpow[k+2]);
        columns[j]=plus(w,da,times(w,d,xpow[k+3]));
    }
    columns[FIT_COLS]=times(w,rhs,xpow[3]);
    int positions[FIT_COLS+1]={0},rank=0,rows=0;
    Q matrix[FIT_COLS][FIT_COLS+1]={0},answer[FIT_COLS]={0};
    if(log)step(log,"  统一分母并乘 %c^3 消去负幂。每个单项式对应一个系数方程，依次消去已有主元。\n",'x'+w->var);
    for(;;){
        Term *first=NULL;
        for(int j=0;j<=FIT_COLS;j++)if(positions[j]<columns[j].n){
            Term *t=columns[j].v+positions[j];
            if(!first||memcmp(t->e,first->e,sizeof t->e)<0)first=t;
        }
        if(!first)break;
        rows++;
        Q row[FIT_COLS+1]={0};
        for(int j=0;j<=FIT_COLS;j++)if(positions[j]<columns[j].n){
            Term *t=columns[j].v+positions[j];
            if(!memcmp(t->e,first->e,sizeof t->e)){row[j]=t->k;positions[j]++;}
        }
        if(log){
            char txt[64];int written=0;
            step(log,"    系数方程 %d    ",rows);
            for(int j=0;j<FIT_COLS;j++)if(!qzero(row[j])){
                Q v=row[j];
                if(v.n<0){step(log,"−");v=qneg(v);}
                else if(written)step(log," + ");
                if(!qeq(v,qi(1))){qfmt(txt,sizeof txt,v);step(log,"%s·",txt);}
                step(log,"c[%d]",powers[j]);written=1;
            }
            qfmt(txt,sizeof txt,row[FIT_COLS]);step(log," = %s\n",txt);
        }
        int p=0;
        for(;p<FIT_COLS;p++){
            if(qzero(row[p]))continue;
            if(qzero(matrix[p][p]))break;
            Q r=row[p];
            if(log){char value[64];qfmt(value,sizeof value,r);
                step(log,"      当前行减去 (%s) × c[%d] 的主元行。\n",value,powers[p]);}
            for(int j=p;j<=FIT_COLS;j++)row[j]=checked(w,qsub(row[j],qmul(r,matrix[p][j])));
        }
        if(p==FIT_COLS){
            if(!qzero(row[p]))return 0;
        }else{
            rank++;
            if(log){char value[64];qfmt(value,sizeof value,row[p]);
                step(log,"      当前行除以 %s，作为 c[%d] 的主元行。\n",value,powers[p]);}
            for(int j=p;j<=FIT_COLS;j++)matrix[p][j]=checked(w,qdiv(row[j],row[p]));
        }
    }
    *pole=0;
    for(int j=FIT_COLS-1;j>=0;j--)if(!qzero(matrix[j][j])){
        Q k=matrix[j][FIT_COLS];
        for(int m=j+1;m<FIT_COLS;m++)k=checked(w,qsub(k,qmul(matrix[j][m],answer[m])));
        answer[j]=k;
        if(!qzero(k)&&powers[j]< -*pole)*pole=-powers[j];
    }
    QP p=qpconst(qi(0));
    for(int j=0;j<FIT_COLS;j++)if(!qzero(answer[j])){
        int degree=powers[j]+*pole;
        p.c[degree]=answer[j];
        if(degree>p.deg)p.deg=degree;
    }
    if(qpzero(p))return 0;
    *result=p;
    if(log){
        step(log,"  各项通分并乘 %c^3 消去负幂，比较 %d 个单项式的系数，得到秩为 %d 的线性方程组。\n",
             'x'+w->var,rows,rank);
        step(log,"  先按 k = 0, 1, 2, 3, 4, -1, -2 的次序消元，再回代，自由系数取零。\n");
        for(int j=FIT_COLS-1;j>=0;j--)if(!qzero(matrix[j][j])){
            char q[64];qfmt(q,sizeof q,answer[j]);
            step(log,"    c[%d] = %s",powers[j],q);
            if(!qeq(answer[j],matrix[j][FIT_COLS])){
                qfmt(q,sizeof q,matrix[j][FIT_COLS]);step(log,"  （由 c[%d]",powers[j]);
                for(int m=j+1;m<FIT_COLS;m++)if(!qzero(matrix[j][m])){
                    qfmt(q,sizeof q,matrix[j][m]);step(log," + (%s)c[%d]",q,powers[m]);
                }
                qfmt(q,sizeof q,matrix[j][FIT_COLS]);step(log," = %s）",q);
            }
            step(log,"\n");
        }
    }
    return 1;
}
int md_fit_prefactor(const Expr *orig,const Expr *basis,int var,QP *result,int *pole,int *budget,StepLog *log)
{
    if(!valid_tree(orig)||!valid_tree(basis)||var<0||var>2||*budget<=0)return 0;
    Check *w=calloc(1,sizeof *w);
    if(!w)return 0;
    const volatile int initial=*budget<40000?*budget:40000;
    w->var=var;w->budget=initial;w->search=1;
    int ok;
    if(setjmp(w->panic))ok=0;
    else ok=solve_fit(w,orig,basis,result,pole,log);
    *budget-=initial-w->budget+64;
    cleanup(w);
    return ok;
}
