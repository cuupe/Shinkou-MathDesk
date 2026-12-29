/* Rational functions of circular or hyperbolic functions with a common
   affine phase. All substitution and derivative checks take place in Q(t). */
#include "risch.h"
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define MAX_MULT ((QDEG-1)/2)
typedef struct { Q slope;int used,k; } Mark;
typedef struct { Q a,b;int hyp;QP sine,cosine,den; } Map;

static int family(int op)
{
    if(op==SIN||op==COS||op==TAN||op==COT)return 1;
    if(op==SINH||op==COSH||op==TANH)return 2;
    return 0;
}

/* If V/U = p/q in lowest terms, replace U by U/q. All prior angles
   stay integer multiples. Reject translations not proportional to U. */
static int identify(const Expr *e,int var,Mark *mark,Map *m)
{
    const Node *tree=e->nodes;
    int mode=0;
    mark[e->root].used=1;
    for(int i=e->root;i>0;i--)if(mark[i].used){
        const Node *v=tree+i;
        if(!v->mask)continue;
        int f=family(v->op);
        if(f){
            if(mode&&f!=mode)return 0;
            QF phase=qfparse(tree,v->a,var);
            if(!qfok(phase)||phase.d.deg||phase.p.deg!=1)return 0;
            Q a=phase.p.c[1],b=phase.p.c[0];
            if(!mode){mode=f;m->a=a;m->b=b;}
            Q factor=qdiv(a,m->a);
            if(!qok(factor)||qzero(factor)||factor.d>MAX_MULT||
               !qeq(qmul(factor,m->b),b))return 0;
            m->a=qdiv(m->a,qi(factor.d));
            m->b=qdiv(m->b,qi(factor.d));
            if(!qok(m->a)||!qok(m->b))return 0;
            mark[i].slope=a;
        }else switch(v->op){
        case POWER:
            if(!qsmall(qnumber(tree,v->b),&mark[i].k))return 0;
            mark[v->a].used=1;break;
        case NEG:mark[v->a].used=1;break;
        case ADD:case SUB:case MUL:case DIV:mark[v->a].used=mark[v->b].used=1;break;
        default:return 0;
        }
    }
    if(!mode)return 0;
    for(int i=1;i<=e->root;i++)if(!qzero(mark[i].slope)){
        int k;
        if(!qsmall(qdiv(mark[i].slope,m->a),&k)||!k||k< -MAX_MULT||k>MAX_MULT)return 0;
        mark[i].k=k;
    }
    m->hyp=mode==2;
    QP one=qpconst(qi(1)),t=qpx(),tt=qpmul(t,t),two=qpscale(t,qi(2));
    m->sine=m->hyp?qpsub(tt,one):two;
    m->cosine=m->hyp?qpadd(tt,one):qpsub(one,tt);
    m->den=m->hyp?two:qpadd(one,tt);
    /* cos² U + sin² U = 1 (or cosh² U − sinh² U = 1). */
    QP ss=qpmul(m->sine,m->sine),cc=qpmul(m->cosine,m->cosine);
    return qpeq(m->hyp?qpsub(cc,ss):qpadd(cc,ss),qpmul(m->den,m->den));
}

static const char *name_of(int op)
{
    switch(op){
    case SIN:return "sin";case COS:return "cos";case TAN:return "tan";case COT:return "cot";
    case SINH:return "sinh";case COSH:return "cosh";default:return "tanh";
    }
}

/* sin(kU) = S/D^k and cos(kU) = C/D^k, likewise for hyperbolic functions.
   In both charts dt/dx = a D/2. Cancel D^k before verifying derivatives
   so that no polynomial of degree 4k has to be stored. */
static int angle(const Map *m,int op,int multiple,QF *out,StepLog *log)
{
    int k=multiple<0?-multiple:multiple;
    QP s=m->sine,c=m->cosine,d=m->den;
    for(int i=1;i<k;i++){
        QP ss=qpmul(s,m->sine),cc=qpmul(c,m->cosine);
        s=qpadd(qpmul(s,m->cosine),qpmul(c,m->sine));
        c=m->hyp?qpadd(cc,ss):qpsub(cc,ss);
        d=qpmul(d,m->den);
        if(s.deg<0||c.deg<0||d.deg<0)return 0;
    }
    QP kd=qpscale(qpder(m->den),qi(k));
    QP ds=qpsub(qpmul(qpder(s),m->den),qpmul(s,kd));
    QP dc=qpsub(qpmul(qpder(c),m->den),qpmul(c,kd));
    if(!qpeq(ds,qpscale(c,qi(2*k)))||!qpeq(dc,qpscale(s,qi(m->hyp?2*k:-2*k))))return 0;
    if(multiple<0)s=qpscale(s,qi(-1));
    switch(op){
    case SIN:case SINH:*out=qfnorm(s,d);break;
    case COS:case COSH:*out=qfnorm(c,d);break;
    case COT:*out=qfnorm(c,s);break;
    default:*out=qfnorm(s,c);break;
    }
    if(!qfok(*out))return 0;
    if(log&&!log->full){
        char text[8192];
        if(!qffmt(text,sizeof text,"t",*out))return 0;
        if(multiple==1||multiple==-1)step(log,"   %s(%sU) = %s。\n",name_of(op),multiple<0?"-":"",text);
        else step(log,"   %s(%dU) = %s。\n",name_of(op),multiple,text);
    }
    return 1;
}

static int rationalize(const Expr *e,const Mark *mark,const Map *m,QF *result,StepLog *log)
{
    QF *v=calloc((size_t)e->root+1,sizeof *v);
    if(!v)return 0;
    int ok=0;
    for(int i=1;i<=e->root;i++)if(mark[i].used){
        const Node *p=e->nodes+i;
        if(!p->mask){
            Q val=qnumber(e->nodes,i);
            if(!qok(val))goto done;
            v[i]=(QF){qpconst(val),qpconst(qi(1))};
        }else if(family(p->op)){
            if(!angle(m,p->op,mark[i].k,&v[i],log))goto done;
        }else switch(p->op){
        case ADD:v[i]=qfadd(v[p->a],v[p->b]);break;
        case SUB:v[i]=qfsub(v[p->a],v[p->b]);break;
        case MUL:v[i]=qfmul(v[p->a],v[p->b]);break;
        case DIV:v[i]=qfdiv(v[p->a],v[p->b]);break;
        case NEG:v[i]=v[p->a];v[i].p=qpscale(v[i].p,qi(-1));break;
        case POWER:{
            int k=mark[i].k;
            QF a=v[p->a];
            if(k<=0&&qpzero(a.p))goto done;
            if(k<0)v[i]=qfnorm(qppow(a.d,-k),qppow(a.p,-k));
            else v[i]=qfnorm(qppow(a.p,k),qppow(a.d,k));
            break;
        }
        default:goto done;
        }
        if(!qfok(v[i]))goto done;
    }
    *result=v[e->root];ok=1;
done:
    free(v);return ok;
}

static int replace_t(const char *source,const char *sub,char *out,size_t cap)
{
    size_t at=0,n=strlen(sub);
    for(size_t i=0;source[i];i++){
        int parameter=source[i]=='t'&&(!i||!isalpha((unsigned char)source[i-1]))&&
                      !isalpha((unsigned char)source[i+1]);
        if(parameter){
            if(n>=cap-at)return 0;
            memcpy(out+at,sub,n);at+=n;
        }else{
            if(at+1>=cap)return 0;
            out[at++]=source[i];
        }
    }
    out[at]=0;
    return 1;
}

int weier_integrate(const Expr *e,int var,char *out,size_t cap,StepLog *log)
{
    if(!out||!cap)return 0;
    *out=0;
    if(!e||!e->nodes||var<0||var>2||e->root<1||e->root>=e->count||
       e->root>2*EXPRLEN||e->nodes[e->root].mask!=(1<<var))return 0;
    StepLog old=log?*log:(StepLog){0};
    Mark *mark=calloc((size_t)e->root+1,sizeof *mark);
    char *buf=malloc(RESLEN);
    int status=0;
    Map m={0};
    if(!mark||!buf||!identify(e,var,mark,&m))goto done;
    char x[2]={(char)('x'+var),0},u[192],slope[64],sub[224];
    QP phase=qpscale(qpx(),m.a);
    phase.c[0]=m.b;
    if(!qpfmt(u,sizeof u,x,phase))goto done;
    qfmt(slope,sizeof slope,m.a);
    int len=snprintf(sub,sizeof sub,m.hyp?"exp(%s)":qzero(m.b)?"tan(%s/2)":"tan((%s)/2)",u);
    if(len<0||(size_t)len>=sizeof sub)goto done;
    step(log,"%s。取公共角 U = %s，a = dU/d%s = %s。\n",
         m.hyp?"双曲函数的指数代换":"Weierstrass 万能代换（正切半角代换）",u,x,slope);
    step(log,"令 t = %s。",sub);
    if(m.hyp)step(log,"由指数定义得 sinh(U) = (t²−1)/(2t)，cosh(U) = (t²+1)/(2t)，D = 2t。\n");
    else step(log,"由倍角公式得 sin(U) = 2t/(1+t²)，cos(U) = (1−t²)/(1+t²)，D = 1+t²。\n");
    step(log,"因此 dt/d%s = a D/2，d%s = 2 dt/(a D)。"
             "由加法公式递推各整数倍角，负角按奇偶性处理，正切与余切按商处理。\n",x,x);
    QF f;
    if(!rationalize(e,mark,&m,&f,log))goto done;
    step(log,"对正整数 k，记相应的正弦及余弦为 S/D^k、C/D^k。"
             "已逐系数验证 D S′ − k D′ S = 2k C 及 D C′ − k D′ C = %s2k S，其中撇号表示对 t 求导。\n",
             m.hyp?"":"−");
    QF speed={qpscale(m.den,qdiv(m.a,qi(2))),qpconst(qi(1))};
    if(!qfok(speed)||qpzero(speed.p)||!qffmt(buf,RESLEN,"t",f))goto done;
    step(log,"把原被积函数写成 R(t) = %s。\n",buf);
    QF integrand=qfdiv(f,speed);
    if(!qfok(integrand)||!qffmt(buf,RESLEN,"t",integrand))goto done;
    step(log,"连同微分一起代入，所求积分化为 ∫ (%s) dt。\n",buf);
    QF restored=qfmul(integrand,speed);
    if(!qfok(restored)||!qpeq(restored.p,f.p)||!qpeq(restored.d,f.d))goto done;
    int kind=rat_integrate(integrand,"t",buf,RESLEN,log);
    if(!kind||!replace_t(buf,sub,out,cap))goto done;
    if(kind==1){
        char err[ERRLEN];
        Expr *test=expr_symbolic(out,err);
        if(!test)goto done;
        expr_free(test);
    }
    step(log,"有理函数原函数 H(t) = %s。回代 t = %s。\n"
             "由链式法则，dH/d%s = H′(t) a D/2。已在有理函数域内精确验证该乘积等于 R(t)。\n",
         buf,sub,x);
    if(!m.hyp)step(log,"半角代换在 U = (2n+1)π（n 为整数）处无定义。"
                        "各段分别取积分常数，若原式在分界点连续，可按两侧极限调整常数使原函数连续。\n");
    status=kind;
done:
    free(mark);free(buf);
    if(!status){
        *out=0;
        if(log){
            *log=old;
            if(log->buf&&log->len<log->cap)log->buf[log->len]=0;
        }
    }
    return status;
}
