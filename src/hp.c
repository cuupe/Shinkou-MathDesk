/* Complex arithmetic at decimal working precision. No conversions to binary
   floating point. A worker owns its context, pi cache and temporary values. */
#include "hp.h"
#include <string.h>
#include <stdio.h>
#include <stdlib.h>

typedef mpd_t D;
#define MAX_EXP 100000
#define BAD_FLAGS (MPD_Errors|MPD_Subnormal|MPD_Underflow|MPD_Overflow)
static H fail(HP *h,const char *msg)
{
    if(h&&!h->err[0])snprintf(h->err,sizeof h->err,"%s",msg);
    return NULL;
}
static int valid(HP *h,uint32_t status)
{
    if(status&MPD_Malloc_error)fail(h,"内存不足。");
    else if(status&MPD_Division_by_zero)fail(h,"除数为零。");
    else if(status&(MPD_Underflow|MPD_Overflow|MPD_Subnormal))
        fail(h,"超出高精度运算的指数范围。");
    else if(status&MPD_Errors)fail(h,"输入不合法或函数无定义。");
    return !h->err[0];
}
int hp_init(HP *h,int digits,int guard)
{
    if(!h)return 0;
    memset(h,0,sizeof *h);
    if(digits<1||digits>10000||guard<0||guard>11000-digits){
        fail(h,"有效位数应在 1 到 10000 之间，含保护位不能超过 11000。");
        return 0;
    }
    h->digits=digits;h->guard=guard;
    mpd_maxcontext(&h->ctx);h->ctx.traps=0;
    h->ctx.prec=digits+guard;h->ctx.emax=MAX_EXP;h->ctx.emin=-MAX_EXP;
    h->ctx.round=MPD_ROUND_HALF_EVEN;
    return 1;
}
void hp_end(HP *h)
{
    if(h&&h->pi){mpd_del(h->pi);h->pi=NULL;}
}
void hp_drop(H x)
{
    if(x){if(x->r)mpd_del(x->r);if(x->i)mpd_del(x->i);free(x);}
}
int hp_real(H x){return x&&mpd_iszero(x->i);}
int hp_zero(H x){return hp_real(x)&&mpd_iszero(x->r);}
static H value(HP *h)
{
    if(!h||h->err[0])return NULL;
    H z=malloc(sizeof *z);
    if(z){
        z->r=mpd_qnew();z->i=mpd_qnew();
        if(z->r&&z->i)return z;
        hp_drop(z);
    }
    return fail(h,"内存不足。");
}
static H finish(HP *h,H z,uint32_t flags)
{
    if(!z)return NULL;
    if(valid(h,flags)&&mpd_isfinite(z->r)&&mpd_isfinite(z->i))return z;
    hp_drop(z);
    return fail(h,"数值必须有限。");
}
H hp_int(HP *h,int32_t n)
{
    H z=value(h);uint32_t flags=0;
    if(!z)return NULL;
    mpd_qset_i32(z->r,n,&h->ctx,&flags);mpd_qset_i32(z->i,0,&h->ctx,&flags);
    return finish(h,z,flags);
}
H hp_str(HP *h,const char *real,const char *imag)
{
    H z=value(h);uint32_t flags=0;
    if(!z)return NULL;
    mpd_qset_string(z->r,real?real:"0",&h->ctx,&flags);
    mpd_qset_string(z->i,imag?imag:"0",&h->ctx,&flags);
    return finish(h,z,flags);
}
H hp_copy(HP *h,H a)
{
    if(!a)return fail(h,"缺少操作数。");
    H z=value(h);uint32_t flags=0;
    if(!z)return NULL;
    mpd_qcopy(z->r,a->r,&flags);mpd_qcopy(z->i,a->i,&flags);
    return finish(h,z,flags);
}
H hp_neg(HP *h,H a)
{
    if(!a)return fail(h,"缺少操作数。");
    H z=value(h);uint32_t flags=0;
    if(!z)return NULL;
    mpd_qminus(z->r,a->r,&h->ctx,&flags);mpd_qminus(z->i,a->i,&h->ctx,&flags);
    return finish(h,z,flags);
}
static H addsub(HP *h,H a,H b,int sub)
{
    if(!a||!b)return fail(h,"缺少操作数。");
    H z=value(h);uint32_t flags=0;
    if(!z)return NULL;
    if(sub){
        mpd_qsub(z->r,a->r,b->r,&h->ctx,&flags);mpd_qsub(z->i,a->i,b->i,&h->ctx,&flags);
    }else{
        mpd_qadd(z->r,a->r,b->r,&h->ctx,&flags);mpd_qadd(z->i,a->i,b->i,&h->ctx,&flags);
    }
    return finish(h,z,flags);
}
H hp_add(HP *h,H a,H b){return addsub(h,a,b,0);}
H hp_sub(HP *h,H a,H b){return addsub(h,a,b,1);}

/* Extra exponent range for squares, products and series terms. Only rounded
   user results are subject to the public exponent bounds. */
static mpd_context_t wide(HP *h,int extra)
{
    mpd_context_t c=h->ctx;
    c.prec+=extra;c.emax=10*MAX_EXP;c.emin=-10*MAX_EXP;
    return c;
}
static int reserve(HP *h,D **t,int n)
{
    for(int j=0;j<n;j++)if(!(t[j]=mpd_qnew())){
        while(j)mpd_del(t[--j]);
        fail(h,"内存不足。");return 0;
    }
    return 1;
}
static void release(D **t,int n){while(n)mpd_del(t[--n]);}
static H rounded(HP *h,H z,uint32_t flags)
{
    mpd_qplus(z->r,z->r,&h->ctx,&flags);mpd_qplus(z->i,z->i,&h->ctx,&flags);
    return finish(h,z,flags);
}
/* Shorthand for the common mpdecimal context and sticky status pointer. */
#define CF c,f
static H muldiv(HP *h,H a,H b,int div)
{
    if(!a||!b)return fail(h,"缺少操作数。");
    if(div&&hp_zero(b))return fail(h,"除数为零。");
    H z=value(h);uint32_t flags=0,*f=&flags;
    if(!z)return NULL;
    if(hp_real(b)||(!div&&hp_real(a))){
        if(div){
            mpd_qdiv(z->r,a->r,b->r,&h->ctx,f);mpd_qdiv(z->i,a->i,b->r,&h->ctx,f);
        }else{
            if(!hp_real(b)){H swap=a;a=b;b=swap;}
            mpd_qmul(z->r,a->r,b->r,&h->ctx,f);mpd_qmul(z->i,a->i,b->r,&h->ctx,f);
        }
        return finish(h,z,flags);
    }
    mpd_context_t ctx=wide(h,(int)h->ctx.prec+2),*c=&ctx;
    D *t[2];
    if(!reserve(h,t,2)){hp_drop(z);return NULL;}
    mpd_qmul(z->r,a->r,b->r,CF);mpd_qmul(t[0],a->i,b->i,CF);
    (div?mpd_qadd:mpd_qsub)(z->r,z->r,t[0],CF);
    mpd_qmul(z->i,a->i,b->r,CF);mpd_qmul(t[0],a->r,b->i,CF);
    (div?mpd_qsub:mpd_qadd)(z->i,z->i,t[0],CF);
    if(div){
        mpd_qmul(t[0],b->r,b->r,CF);mpd_qmul(t[1],b->i,b->i,CF);
        mpd_qadd(t[0],t[0],t[1],CF);
        mpd_qdiv(z->r,z->r,t[0],&h->ctx,f);mpd_qdiv(z->i,z->i,t[0],&h->ctx,f);
    }
    release(t,2);
    return rounded(h,z,flags);
}
H hp_mul(HP *h,H a,H b){return muldiv(h,a,b,0);}
H hp_div(HP *h,H a,H b){return muldiv(h,a,b,1);}

/* Gauss-Legendre iteration. Keep extra places for reducing large arguments. */
static D *pi_cache(HP *h,int prec)
{
    if(h->pi&&h->pi->digits>=prec)return h->pi;
    D *t[6];
    if(!reserve(h,t,6))return NULL;
    D *a=t[0],*b=t[1],*s=t[2],*y=t[3],*z=t[4],*p=t[5];
    mpd_context_t ctx=wide(h,0),*c=&ctx;
    uint32_t flags=0,*f=&flags;
    c->prec=prec+12;
    mpd_qset_i32(a,1,CF);mpd_qset_string(b,"0.5",CF);mpd_qsqrt(b,b,CF);
    mpd_qset_string(s,"0.25",CF);
    for(int k=1;k<2*c->prec&&!(flags&BAD_FLAGS);k*=2){
        mpd_qadd(y,a,b,CF);mpd_qdiv_i32(y,y,2,CF);
        mpd_qsub(z,a,y,CF);mpd_qmul(z,z,z,CF);mpd_qmul_i32(z,z,k,CF);
        mpd_qsub(s,s,z,CF);
        mpd_qmul(b,b,a,CF);mpd_qsqrt(b,b,CF);
        D *swap=y;y=a;a=swap;
    }
    mpd_qadd(p,a,b,CF);mpd_qmul(p,p,p,CF);
    mpd_qmul_i32(s,s,4,CF);mpd_qdiv(p,p,s,CF);
    release(t,5);
    if(!valid(h,flags)){mpd_del(p);return NULL;}
    if(h->pi)mpd_del(h->pi);
    return h->pi=p;
}
H hp_pi(HP *h)
{
    H z=hp_int(h,0);uint32_t flags=0;
    if(!z)return NULL;
    D *p=pi_cache(h,(int)h->ctx.prec+16);
    if(p)mpd_qplus(z->r,p,&h->ctx,&flags);
    return finish(h,z,flags);
}

static int neg(const D *a){return mpd_issigned(a)&&!mpd_iszero(a);}
static void norm2(D *dst,const D *x,const D *y,D *tmp,mpd_context_t *c,uint32_t *f)
{
    mpd_qmul(dst,x,x,CF);mpd_qmul(tmp,y,y,CF);mpd_qadd(dst,dst,tmp,CF);
}
/* Reduce to [-pi/4,pi/4]. The quotient needs as many additional places
   as the integer part of the argument. Recognize only exact multiples of
   the working-precision pi/2, without a numerical zero threshold. */
static int quadrant(HP *h,D *r,const D *x,D **t,mpd_context_t *c,uint32_t *f)
{
    if(mpd_iszero(x)||mpd_adjexp(x)<0){
        mpd_qcopy(r,x,f);
        return 0;
    }
    int n=(int)mpd_adjexp(x);
    if(n>11000){fail(h,"三角函数的自变量过大，无法可靠约化。");return 0;}
    mpd_context_t high=*c;high.prec+=n+12;
    D *p=pi_cache(h,(int)high.prec);
    if(!p)return 0;
    D *half=t[0],*q=t[1],*w=t[2];
    mpd_qdiv_i32(half,p,2,&high,f);mpd_qdiv(q,x,half,&high,f);
    mpd_qround_to_int(q,q,&high,f);
    mpd_qmul(w,q,half,&high,f);mpd_qsub(r,x,w,&high,f);
    if(n<7&&h->ctx.prec>=8){
        /* The three equivalent products have distinct rounding points.
           Check equality to each working-precision calculation. */
        mpd_qplus(half,p,&h->ctx,f);
        mpd_qmul(w,half,q,&h->ctx,f);mpd_qdiv_i32(w,w,2,&h->ctx,f);
        int exact=mpd_qcmp(w,x,f)==0;
        mpd_qdiv_i32(w,half,2,&h->ctx,f);mpd_qmul(w,w,q,&h->ctx,f);
        exact|=mpd_qcmp(w,x,f)==0;
        mpd_qdiv_i32(w,q,2,&h->ctx,f);mpd_qmul(w,w,half,&h->ctx,f);
        if(exact||mpd_qcmp(w,x,f)==0)mpd_qset_i32(r,0,CF);
    }
    mpd_qset_i32(w,4,&high,f);mpd_qrem(half,q,w,&high,f);
    int k=mpd_qget_i32(half,f);
    return (k%4+4)%4;
}
/* Simultaneously sum sin and cos (or sinh and cosh). Binary argument
   reduction balances Taylor terms against the number of double angles. */
static void pair_series(D *s,D *co,const D *x,int hyp,D **t,mpd_context_t *c,uint32_t *f)
{
    D *a=t[0],*b=t[1],*xx=t[2];
    mpd_qset_i32(co,1,CF);mpd_qcopy(s,x,f);
    if(mpd_iszero(x)||2*mpd_adjexp(x)<-c->prec-4)return;
    int k=0;
    while((k+1)*(k+1)<c->prec)k++;
    k+=3*(int)mpd_adjexp(x);
    if(k<0)k=0;
    mpd_ssize_t old=c->prec;
    c->prec+=k/3+4;
    for(int j=k;j>0;j-=28)mpd_qdiv_i32(s,s,1<<(j>28?28:j),CF);
    mpd_qmul(xx,s,s,CF);
    if(!hyp)mpd_qminus(xx,xx,CF);
    mpd_qcopy(a,s,f);mpd_qcopy(b,co,f);
    for(int j=2;j<3*c->prec&& !(*f&BAD_FLAGS);j+=2){
        mpd_qmul(b,b,xx,CF);mpd_qdiv_i32(b,b,j*(j-1),CF);
        mpd_qmul(a,a,xx,CF);mpd_qdiv_i32(a,a,j*(j+1),CF);
        mpd_qadd(s,s,a,CF);mpd_qadd(co,co,b,CF);
        if(mpd_iszero(b)||mpd_adjexp(b)<-c->prec)break;
    }
    while(k--){
        mpd_qmul(a,s,s,CF);mpd_qmul_i32(a,a,hyp?2:-2,CF);
        mpd_qmul(s,s,co,CF);mpd_qmul_i32(s,s,2,CF);
        mpd_qadd_i32(co,a,1,CF);
    }
    c->prec=old;
}
static void trig(HP *h,D *s,D *co,const D *x,D **t,mpd_context_t *c,uint32_t *f)
{
    D *r=t[3];
    int k=quadrant(h,r,x,t,CF);
    if(h->err[0]||(*f&BAD_FLAGS))return;
    if(k%2)pair_series(co,s,r,0,t,CF);
    else pair_series(s,co,r,0,t,CF);
    if(k>=2)mpd_qminus(s,s,CF);
    if(k==1||k==2)mpd_qminus(co,co,CF);
}
static void hyper(D *s,D *co,const D *x,D **t,mpd_context_t *c,uint32_t *f)
{
    if(mpd_iszero(x)||mpd_adjexp(x)<0){pair_series(s,co,x,1,t,CF);return;}
    mpd_qset_i32(t[0],1,CF);mpd_qexp(t[1],x,CF);mpd_qdiv(t[0],t[0],t[1],CF);
    mpd_qadd(co,t[1],t[0],CF);mpd_qdiv_i32(co,co,2,CF);
    mpd_qsub(s,t[1],t[0],CF);mpd_qdiv_i32(s,s,2,CF);
}
static void circular(HP *h,H z,H a,int hyp,int which,D **t,mpd_context_t *c,uint32_t *f)
{
    const D *x=hyp?a->i:a->r,*y=hyp?a->r:a->i;
    D *s=t[0],*co=t[1],*sh=t[2],*ch=t[3];
    trig(h,s,co,x,t+4,CF);
    if(h->err[0]||(*f&BAD_FLAGS))return;
    hyper(sh,ch,y,t+4,CF);
    D *re=hyp?z->i:z->r,*im=hyp?z->r:z->i;
    if(which==0){
        mpd_qmul(re,s,ch,CF);mpd_qmul(im,co,sh,CF);
    }else if(which==1){
        mpd_qmul(z->r,co,ch,CF);mpd_qmul(z->i,s,sh,CF);
        if(!hyp)mpd_qminus(z->i,z->i,CF);
    }else{
        /* cos(x)^2+sinh(y)^2 stays nonnegative at near-poles. */
        norm2(t[4],co,sh,t[5],CF);
        if(mpd_iszero(t[4])){fail(h,"正切函数在该点无定义。");return;}
        mpd_qmul(re,s,co,CF);mpd_qmul(im,sh,ch,CF);
        mpd_qdiv(re,re,t[4],CF);mpd_qdiv(im,im,t[4],CF);
    }
}
/* atan(r) for 0 <= r <= 1. Repeated half-angle transformations move
   even the endpoint 1 into the rapidly convergent Taylor region. */
static void small_atan(D *r,D **t,mpd_context_t *c,uint32_t *f)
{
    if(mpd_iszero(r)||2*mpd_adjexp(r)<-c->prec-4)return;
    D *u=t[0],*a=t[1],*v=t[2];
    int k=2;
    while(k*k*10<c->prec)k++;
    k+=3*((int)mpd_adjexp(r)+1);
    if(k<0)k=0;
    for(int j=0;j<k;j++){
        mpd_qmul(u,r,r,CF);mpd_qadd_i32(u,u,1,CF);
        mpd_qsqrt(u,u,CF);mpd_qadd_i32(u,u,1,CF);mpd_qdiv(r,r,u,CF);
    }
    mpd_qmul(u,r,r,CF);mpd_qminus(u,u,CF);mpd_qcopy(a,r,f);
    for(int j=3;j<4*c->prec+20&&!(*f&BAD_FLAGS);j+=2){
        mpd_qmul(a,a,u,CF);mpd_qdiv_i32(v,a,j,CF);mpd_qadd(r,r,v,CF);
        if(mpd_iszero(v)||mpd_adjexp(v)<mpd_adjexp(r)-c->prec)break;
    }
    for(;k>0;k-=28)mpd_qmul_i32(r,r,1<<(k>28?28:k),CF);
}
static void angle(HP *h,D *r,const D *y,const D *x,D **t,mpd_context_t *c,uint32_t *f)
{
    if(mpd_iszero(x)&&mpd_iszero(y)){fail(h,"零的辐角无定义。");return;}
    mpd_qabs(t[0],x,CF);mpd_qabs(t[1],y,CF);
    int swap=mpd_qcmp(t[1],t[0],f)>0;
    mpd_qdiv(r,t[!swap],t[swap],CF);
    small_atan(r,t,CF);
    if(swap||neg(x)){
        D *p=pi_cache(h,(int)c->prec);
        if(!p)return;
        if(swap){mpd_qdiv_i32(t[0],p,2,CF);mpd_qsub(r,t[0],r,CF);}
        if(neg(x))mpd_qsub(r,p,r,CF);
    }
    if(neg(y))mpd_qminus(r,r,CF);
}

/* Retain small deviations from one. For tiny x, a series avoids losing
   significant digits in the addition 1+x. */
static void log1p_dec(D *r,const D *x,D **t,mpd_context_t *c,uint32_t *f)
{
    if(mpd_iszero(x)){mpd_qset_i32(r,0,CF);return;}
    if(mpd_adjexp(x)>=-8){mpd_qadd_i32(r,x,1,CF);mpd_qln(r,r,CF);return;}
    mpd_qcopy(r,x,f);mpd_qcopy(t[0],x,f);
    for(int j=2;j<c->prec+10&&!(*f&BAD_FLAGS);j++){
        if((j-1)*(mpd_adjexp(x)+1)<-c->prec-2)break;
        mpd_qmul(t[0],t[0],x,CF);mpd_qdiv_i32(t[1],t[0],j,CF);
        (j%2?mpd_qadd:mpd_qsub)(r,r,t[1],CF);
    }
}
static void logarithm(HP *h,H z,H a,int ten,D **t,mpd_context_t *c,uint32_t *f)
{
    if(hp_zero(a)){fail(h,"零的对数无定义。");return;}
    if(hp_real(a)&&!neg(a->r)){
        (ten?mpd_qlog10:mpd_qln)(z->r,a->r,CF);
        return;
    }
    angle(h,z->i,a->i,a->r,t,CF);
    mpd_qmul(t[0],a->r,a->r,CF);mpd_qmul(t[1],a->i,a->i,CF);
    int big=mpd_qcmp(t[1],t[0],f)>0;
    mpd_qadd(t[2],t[0],t[1],CF);
    if(mpd_adjexp(t[2])>=-1&&mpd_adjexp(t[2])<=0){
        mpd_qsub_i32(t[big],t[big],1,CF);mpd_qadd(t[2],t[0],t[1],CF);
        log1p_dec(z->r,t[2],t,CF);
    }else mpd_qln(z->r,t[2],CF);
    mpd_qdiv_i32(z->r,z->r,2,CF);
    if(ten){
        mpd_qset_i32(t[0],10,CF);mpd_qln(t[0],t[0],CF);
        mpd_qdiv(z->r,z->r,t[0],CF);mpd_qdiv(z->i,z->i,t[0],CF);
    }
}
static void root_abs(H z,H a,int root,D **t,mpd_context_t *c,uint32_t *f)
{
    if(hp_real(a)){
        mpd_qabs(t[0],a->r,CF);
        if(root)mpd_qsqrt(neg(a->r)?z->i:z->r,t[0],CF);
        else mpd_qcopy(z->r,t[0],f);
        return;
    }
    norm2(t[0],a->r,a->i,t[1],CF);mpd_qsqrt(t[0],t[0],CF);
    if(!root){mpd_qcopy(z->r,t[0],f);return;}
    D *u=neg(a->r)?z->i:z->r,*v=neg(a->r)?z->r:z->i;
    mpd_qabs(t[1],a->r,CF);mpd_qadd(t[0],t[0],t[1],CF);
    mpd_qdiv_i32(t[0],t[0],2,CF);mpd_qsqrt(u,t[0],CF);
    mpd_qmul_i32(t[0],u,2,CF);mpd_qabs(t[1],a->i,CF);mpd_qdiv(v,t[1],t[0],CF);
    if(neg(a->i))mpd_qminus(z->i,z->i,CF);
}
static void inverse_tan(HP *h,H z,H a,D **t,mpd_context_t *c,uint32_t *f)
{
    if(hp_real(a)){
        mpd_qset_i32(t[0],1,CF);angle(h,z->r,a->r,t[0],t+1,CF);return;
    }
    /* 2 Re = atan2(2x,1-x^2-y^2), 4 |Im| = log1p(4|y|/(x^2+(1-|y|)^2)). */
    mpd_qabs(t[0],a->i,CF);mpd_qsub_i32(t[1],t[0],1,CF);
    norm2(t[2],t[1],a->r,t[3],CF);
    if(mpd_iszero(t[2])){fail(h,"反正切函数在 ±i 处无定义。");return;}
    mpd_qmul_i32(t[3],t[0],4,CF);mpd_qdiv(t[3],t[3],t[2],CF);
    log1p_dec(z->i,t[3],t+4,CF);mpd_qdiv_i32(z->i,z->i,4,CF);
    if(neg(a->i))mpd_qminus(z->i,z->i,CF);
    mpd_qadd_i32(t[0],t[0],1,CF);mpd_qmul(t[1],t[0],t[1],CF);
    mpd_qmul(t[2],a->r,a->r,CF);mpd_qadd(t[1],t[1],t[2],CF);
    mpd_qminus(t[1],t[1],CF);mpd_qmul_i32(t[2],a->r,2,CF);
    angle(h,z->r,t[2],t[1],t+3,CF);mpd_qdiv_i32(z->r,z->r,2,CF);
}
/* Let A=(|z+1|+|z-1|)/2. Rationalize A-max(1,|x|), keeping accuracy
   on both sides of the branch points and for tiny imaginary parts. */
static void inverse_sc(HP *h,H z,H a,int acosine,D **t,mpd_context_t *c,uint32_t *f)
{
    D *x=t[0],*v=t[1],*d=t[2],*delta=t[3],*q=t[4],*u=t[5],*w=t[6];
    mpd_qabs(x,a->r,CF);mpd_qsub_i32(d,x,1,CF);
    mpd_qset_i32(delta,0,CF);
    if(!hp_real(a)){
        mpd_qmul(q,a->i,a->i,CF);
        for(int j=0;j<2;j++){
            if(j)mpd_qabs(u,d,CF);else mpd_qadd_i32(u,x,1,CF);
            mpd_qmul(w,u,u,CF);mpd_qadd(w,w,q,CF);mpd_qsqrt(w,w,CF);
            mpd_qadd(w,w,u,CF);mpd_qdiv(w,q,w,CF);mpd_qadd(delta,delta,w,CF);
        }
        mpd_qdiv_i32(delta,delta,2,CF);
    }
    if(neg(d)){mpd_qcopy(u,delta,f);mpd_qsub(v,delta,d,CF);}
    else {mpd_qadd(u,delta,d,CF);mpd_qcopy(v,delta,f);}
    /* u=A-1 and v=A-|x| */
    mpd_qadd_i32(q,u,1,CF);mpd_qadd(q,q,x,CF);
    mpd_qmul(v,v,q,CF);mpd_qsqrt(v,v,CF);
    mpd_qadd_i32(q,u,2,CF);mpd_qmul(q,q,u,CF);mpd_qsqrt(q,q,CF);
    mpd_qadd(q,q,u,CF);log1p_dec(z->i,q,t+2,CF);
    if(neg(a->i)!=acosine)mpd_qminus(z->i,z->i,CF);
    if(acosine)angle(h,z->r,v,a->r,t+2,CF);
    else angle(h,z->r,a->r,v,t+2,CF);
}
H hp_fn(HP *h,const char *name,H a)
{
    if(!a||!name)return fail(h,"缺少函数或操作数。");
    H z=hp_int(h,0);
    if(!z)return NULL;
    D *t[8];
    if(!reserve(h,t,8)){hp_drop(z);return NULL;}
    mpd_context_t ctx=wide(h,16),*c=&ctx;
    uint32_t flags=0,*f=&flags;
#define IS(fn) (strcmp(name,fn)==0)
    if(IS("re"))mpd_qcopy(z->r,a->r,f);
    else if(IS("im"))mpd_qcopy(z->r,a->i,f);
    else if(IS("conj")){mpd_qcopy(z->r,a->r,f);mpd_qminus(z->i,a->i,CF);}
    else if(IS("abs")||IS("sqrt"))root_abs(z,a,IS("sqrt"),t,CF);
    else if(IS("arg"))angle(h,z->r,a->i,a->r,t,CF);
    else if(IS("ln")||IS("log")||IS("log10"))logarithm(h,z,a,IS("log10"),t,CF);
    else if(IS("exp")){
        if(hp_real(a))mpd_qexp(z->r,a->r,CF);
        else{
            trig(h,z->i,z->r,a->i,t,CF);mpd_qexp(t[0],a->r,CF);
            mpd_qmul(z->r,z->r,t[0],CF);mpd_qmul(z->i,z->i,t[0],CF);
        }
    }else if(IS("sin")||IS("cos")||IS("tan")||IS("sinh")||IS("cosh")||IS("tanh"))
        circular(h,z,a,name[3]=='h',*name=='s'?0:*name=='c'?1:2,t,CF);
    else if(IS("atan"))inverse_tan(h,z,a,t,CF);
    else if(IS("asin")||IS("acos"))inverse_sc(h,z,a,IS("acos"),t,CF);
    else fail(h,"未知的高精度函数。");
#undef IS
    release(t,8);
    return rounded(h,z,flags);
}
static H pow_int(HP *h,H a,int32_t exponent)
{
    H z=hp_int(h,1);
    uint32_t n=exponent<0?0u-(uint32_t)exponent:(uint32_t)exponent;
    H base=exponent<0?hp_div(h,z,a):hp_copy(h,a);
    while(n&&base&&z){
        if(n&1u){H next=hp_mul(h,z,base);hp_drop(z);z=next;}
        n>>=1;
        if(n){H next=hp_mul(h,base,base);hp_drop(base);base=next;}
    }
    hp_drop(base);
    if(h->err[0]){hp_drop(z);return NULL;}
    return z;
}
H hp_pow(HP *h,H a,H b)
{
    if(!a||!b)return fail(h,"缺少幂运算的操作数。");
    if(!h||h->err[0])return NULL;
    if(hp_zero(a)){
        if(!hp_real(b)||neg(b->r)||hp_zero(b))return fail(h,"零的幂要求指数为正实数。");
        return hp_int(h,0);
    }
    if(hp_zero(b))return hp_int(h,1);
    uint32_t flags=0;
    if(hp_real(b)){
        int integer=mpd_isinteger(b->r);
        if(hp_real(a)&&(!neg(a->r)||integer)){
            H z=hp_int(h,0);
            if(z)mpd_qpow(z->r,a->r,b->r,&h->ctx,&flags);
            return finish(h,z,flags);
        }
        if(integer){
            int32_t n=mpd_qget_i32(b->r,&flags);
            if(flags&MPD_Errors)return fail(h,"复数整数幂的指数超出 32 位范围。");
            return pow_int(h,a,n);
        }
        H half=hp_str(h,"0.5",NULL);
        if(!half)return NULL;
        int ishalf=mpd_qcmp(b->r,half->r,&flags)==0;
        hp_drop(half);
        if(ishalf)return hp_fn(h,"sqrt",a);
    }
    H loga=hp_fn(h,"ln",a),power=hp_mul(h,b,loga);
    H result=hp_fn(h,"exp",power);
    hp_drop(loga);hp_drop(power);return result;
}
static char *format_part(HP *h,const D *x,int digits,size_t limit)
{
    D *a=mpd_qnew();
    if(!a){fail(h,"内存不足。");return NULL;}
    mpd_context_t c=h->ctx;c.prec=digits;
    uint32_t flags=0;
    mpd_qreduce(a,x,&c,&flags);
    char *str=NULL;
    if(valid(h,flags)){
        mpd_ssize_t power=mpd_adjexp(a);
        if(mpd_iszero(a))mpd_qset_i32(a,0,&c,&flags);
        if(power>=-24&&power<10000&&power<(mpd_ssize_t)limit)
            str=mpd_qformat(a,"f",&c,&flags);
        else str=mpd_to_sci(a,1);
        if(!str)fail(h,"高精度数字格式化失败。");
    }
    mpd_del(a);
    return str;
}
int hp_fmt(HP *h,H a,int digits,char *dst,size_t cap)
{
    if(dst&&cap)*dst=0;
    if(!h||h->err[0])return 0;
    if(!a||!dst||!cap||digits<1||digits>11000){fail(h,"无效的输出参数。");return 0;}
    int real=hp_real(a),show_r=real||!mpd_iszero(a->r);
    char *re=show_r?format_part(h,a->r,digits,real?cap-1:cap/2):NULL;
    char *im=real?NULL:format_part(h,a->i,digits,show_r?cap/2:cap-1);
    int ok=0;
    if(!h->err[0]){
        const char *sign=show_r&&im&&*im!='-'?"+":"";
        const char *coeff=!im||!strcmp(im,"1")?"":!strcmp(im,"-1")?"-":im;
        int n=snprintf(dst,cap,"%s%s%s%s",re?re:"",sign,coeff,real?"":"i");
        if(n<0||(size_t)n>=cap){dst[0]=0;fail(h,"高精度结果超出输出空间。");}
        else ok=1;
    }
    if(re)mpd_free(re);
    if(im)mpd_free(im);
    return ok;
}
