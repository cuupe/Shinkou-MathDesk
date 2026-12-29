/* Euler substitutions in the real quadratic function field Q(x,u),
   u^2 = a*x^2+b*x+c. Work with exact rational functions of the new
   parameter. No approximate square or numerical identity tests. */
#include "risch.h"
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

typedef struct {
    QP p;
    QF x,u,dx;
    char inverse[1024];
    char var[2];
} EulerMap;
typedef struct {int used,power;Q scale;} Mark;

static QF polynomial(QP p){return (QF){p,qpconst(qi(1))};}
static QF constant(Q c){return polynomial(qpconst(c));}
static QF scaled(QF p,Q c){return qfnorm(qpscale(p.p,c),p.d);}
static int same(QF a,QF b)
{
    return qfok(a)&&qfok(b)&&qpeq(a.p,b.p)&&qpeq(a.d,b.d);
}
static int64_t integer_root(int64_t n)
{
    int64_t lo=1,hi=n<3037000499LL?n:3037000499LL;
    while(lo<=hi){
        int64_t m=lo+(hi-lo)/2;
        if(n/m==m&&n%m==0)return m;
        if(n/m<m)hi=m-1;
        else lo=m+1;
    }
    return 0;
}
static int positive_square(Q c,Q *root)
{
    if(!qok(c)||c.n<=0)return 0;
    int64_t a=integer_root(c.n),b=integer_root(c.d);
    if(!a||!b)return 0;
    *root=qfrac(a,b);
    return qeq(qmul(*root,*root),c);
}
static QF integer_power(QF a,int k)
{
    if(!qfok(a)||(!k&&qpzero(a.p)))return constant(qfrac(1,0));
    return k<0?qfnorm(qppow(a.d,-k),qppow(a.p,-k)):
               qfnorm(qppow(a.p,k),qppow(a.d,k));
}
/* Mark only used subtrees. Treat each radical as an atom. Radicands
   differing by a positive rational square share a single generator. */
static int identify(const Expr *e,int var,Mark *marks,EulerMap *map)
{
    const Node *t=e->nodes;
    marks[e->root].used=1;
    for(int j=e->root;j>0;j--)if(marks[j].used){
        const Node *n=t+j;Mark *m=marks+j;
        if(!n->mask||n->op==X+var)continue;
        if((n->mask&~(1<<var))||n->a<=0||n->a>=j||n->b>=j)return 0;
        if(n->op==SQRT||n->op==POWER){
            Q exponent=n->op==SQRT?qfrac(1,2):qnumber(t,n->b);
            if(qsmall(exponent,&m->power)){marks[n->a].used=1;continue;}
            if(exponent.d!=2||!qsmall(qi(exponent.n),&m->power))return 0;
            QF f=qfparse(t,n->a,var);
            if(!qfok(f)||f.d.deg||f.p.deg<1||f.p.deg>2)return 0;
            if(!map->p.deg)map->p=f.p;
            if(map->p.deg!=f.p.deg)return 0;
            Q ratio=qdiv(f.p.c[f.p.deg],map->p.c[f.p.deg]);
            if(!positive_square(ratio,&m->scale)||!qpeq(qpscale(map->p,ratio),f.p))return 0;
        }else if(n->op==NEG)marks[n->a].used=1;
        else if(n->op==ADD||n->op==SUB||n->op==MUL||n->op==DIV){
            if(n->b<=0)return 0;
            marks[n->a].used=marks[n->b].used=1;
        }else return 0;
    }
    return map->p.deg>0;
}
/* Verify U^2=P(X), T(X,U)=t, and the differentiated relation
   2 U U' = P'(X)X'. Thus the substitution has a rational inverse
   and d/dx on the parametrized field is (1/X') d/dt. */
static int verify_map(EulerMap *m,QF inverse)
{
    if(!qfok(m->x)||!qfok(m->u)||!same(inverse,polynomial(qpx())))return 0;
    Q a=m->p.c[2],b=m->p.c[1],c=m->p.c[0];
    QF px=qfadd(qfmul(qfadd(scaled(m->x,a),constant(b)),m->x),constant(c));
    if(!same(qfmul(m->u,m->u),px))return 0;
    m->dx=qfder(m->x);
    if(!qfok(m->dx)||qpzero(m->dx.p)||!same(qfder(inverse),constant(qi(1))))return 0;
    QF du=qfder(m->u),slope=qfadd(scaled(m->x,qmul(qi(2),a)),constant(b));
    return same(scaled(qfmul(m->u,du),qi(2)),qfmul(slope,m->dx));
}
static int parameterize(EulerMap *m,StepLog *log)
{
    Q a=m->p.c[2],b=m->p.c[1],c=m->p.c[0],d;
    Q delta=qsub(qmul(b,b),qmul(qi(4),qmul(a,c)));
    if(!qok(delta)||qzero(delta))return 0; /* degenerate conic */
    QP t=qpx(),t2=qpmul(t,t);
    QF param=polynomial(t),inverse;
    char p[256],v[256],k[64];
    int n;
    if(!qpfmt(p,sizeof p,m->var,m->p))return 0;
    step(log,"欧拉代换。令 u = sqrt(%s)，在根式为正的区间内计算。\n",p);
    if(m->p.deg==1){
        step(log,"根号内是一次式。令 t = u，解 t² = b·%s + c。\n",m->var);
        m->x=polynomial(qpscale(qpsub(t2,qpconst(c)),qdiv(qi(1),b)));
        m->u=param;inverse=param;
        n=snprintf(m->inverse,sizeof m->inverse,"sqrt(%s)",p);
    }else if(positive_square(a,&d)){
        qfmt(k,sizeof k,d);
        step(log,"二次项系数为 (%s)²。令 t = u + (%s)·%s，将 u = t − (%s)·%s 平方，二次项相消。\n",
             k,k,m->var,k,m->var);
        m->x=qfnorm(qpsub(t2,qpconst(c)),qpadd(qpscale(t,qmul(qi(2),d)),qpconst(b)));
        m->u=qfsub(param,scaled(m->x,d));
        inverse=qfadd(m->u,scaled(m->x,d));
        if(!qpfmt(v,sizeof v,m->var,qpscale(t,d)))return 0;
        n=snprintf(m->inverse,sizeof m->inverse,"sqrt(%s)+%s",p,v);
    }else if(positive_square(c,&d)){
        qfmt(k,sizeof k,d);
        step(log,"常数项为 (%s)²。令 u = (%s) + t·%s，平方后约去一项 %s。\n"
                 "用共轭式将 t 写成 (a·%s+b)/(u+%s)，可避开 %s = 0 时的可去奇点。\n",
             k,k,m->var,m->var,m->var,k,m->var);
        m->x=qfnorm(qpsub(qpconst(b),qpscale(t,qmul(qi(2),d))),qpsub(t2,qpconst(a)));
        m->u=qfadd(constant(d),qfmul(param,m->x));
        inverse=qfdiv(qfadd(scaled(m->x,a),constant(b)),qfadd(m->u,constant(d)));
        if(!qpfmt(v,sizeof v,m->var,qpadd(qpscale(t,a),qpconst(b))))return 0;
        n=snprintf(m->inverse,sizeof m->inverse,"(%s)/(sqrt(%s)+%s)",v,p,k);
    }else if(positive_square(delta,&d)){
        Q root=qdiv(qsub(d,b),qmul(qi(2),a));
        if(!qok(root))return 0;
        qfmt(k,sizeof k,root);
        step(log,"二次式有有理根 r = %s。令 u = t·(%s−r)，平方后约去 %s−r。\n",k,m->var,m->var);
        Q offset=qadd(qmul(a,root),b);
        m->x=qfnorm(qpadd(qpscale(t2,root),qpconst(offset)),qpsub(t2,qpconst(a)));
        QF difference=qfsub(m->x,constant(root));
        m->u=qfmul(param,difference);
        inverse=qfdiv(m->u,difference);
        if(!qpfmt(v,sizeof v,m->var,qpsub(t,qpconst(root))))return 0;
        n=snprintf(m->inverse,sizeof m->inverse,"sqrt(%s)/(%s)",p,v);
    }else return 0;
    if(n<1||(size_t)n>=sizeof m->inverse||!verify_map(m,inverse))return 0;
    char xs[1024],us[1024],dx[1024];
    if(!qffmt(xs,sizeof xs,"t",m->x)||!qffmt(us,sizeof us,"t",m->u)||
       !qffmt(dx,sizeof dx,"t",m->dx))return 0;
    step(log,"解得 %s = X(t) = %s，u = U(t) = %s。\n"
             "对参数求导得 d%s = (%s) dt。\n"
             "有理函数恒等式核验通过。U² = P(X)，原代换 T(X,U) = t，2U·U′ = P′(X)·X′，X′ 不恒为零。\n",
         m->var,xs,us,m->var,dx);
    return 1;
}

static int rationalize(const Expr *e,const Mark *marks,const EulerMap *m,QF *result)
{
    QF *v=calloc((size_t)e->root+1,sizeof *v);
    if(!v)return 0;
    int ok=0;
    for(int j=1;j<=e->root;j++)if(marks[j].used){
        const Node *n=e->nodes+j;const Mark *mark=marks+j;
        if(!n->mask){
            Q c=qnumber(e->nodes,j);
            if(!qok(c)&&n->op==SQRT){
                Q radicand=qnumber(e->nodes,n->a);
                if(qzero(radicand))c=qi(0);
                else if(!positive_square(radicand,&c))goto done;
            }
            v[j]=constant(c);
        }else if(n->op>=X&&n->op<=Z)v[j]=m->x;
        else if(!qzero(mark->scale))
            v[j]=integer_power(scaled(m->u,mark->scale),mark->power);
        else switch(n->op){
        case ADD:v[j]=qfadd(v[n->a],v[n->b]);break;
        case SUB:v[j]=qfsub(v[n->a],v[n->b]);break;
        case MUL:v[j]=qfmul(v[n->a],v[n->b]);break;
        case DIV:v[j]=qfdiv(v[n->a],v[n->b]);break;
        case NEG:v[j]=scaled(v[n->a],qi(-1));break;
        case POWER:v[j]=integer_power(v[n->a],mark->power);break;
        default:goto done;
        }
        if(!qfok(v[j]))goto done;
    }
    *result=v[e->root];ok=1;
done:
    free(v);return ok;
}
/* Substitute a whole parameter token only. In particular the t in atan,
   sqrt, or RootSum is part of that identifier. */
static int replace_parameter(const char *source,const char *value,char *out,size_t cap)
{
    size_t used=0,n=strlen(value);
    for(size_t i=0;source[i];i++){
        if(source[i]=='t'&&(!i||!isalpha((unsigned char)source[i-1]))&&
           !isalpha((unsigned char)source[i+1])){
            if(n+2>=cap-used)return 0;
            out[used++]='(';memcpy(out+used,value,n);used+=n;out[used++]=')';
        }else{
            if(1>=cap-used)return 0;
            out[used++]=source[i];
        }
    }
    out[used]=0;return 1;
}
int euler_integrate(const Expr *e,int var,char *out,size_t cap,StepLog *log)
{
    if(!out||!cap)return 0;
    *out=0;
    if(!e||!e->nodes||var<0||var>2||e->root<1||e->root>8192||
       e->nodes[e->root].mask!=(1<<var))return 0;
    Mark *marks=calloc((size_t)e->root+1,sizeof *marks);
    char *result=malloc(RESLEN);
    int status=0,full=log?log->full:0;
    size_t saved=log?log->len:0;
    EulerMap m={0};m.var[0]=(char)('x'+var);
    QF expr;
    if(!marks||!result||!identify(e,var,marks,&m)||!parameterize(&m,log)||
       !rationalize(e,marks,&m,&expr))goto done;
    QF integrand=qfmul(expr,m.dx);
    if(!qfok(integrand)||!same(qfdiv(integrand,m.dx),expr))goto done;
    if(!qffmt(result,RESLEN,"t",integrand))goto done;
    step(log,"将被积式和微分一并代入，得到有理函数 R(X,U)·X′ = %s。\n",result);
    int kind=rat_integrate(integrand,"t",result,RESLEN,log);
    if(!kind||!replace_parameter(result,m.inverse,out,cap))goto done;
    if(kind==1){
        char err[ERRLEN]={0};
        Expr *parsed=expr_symbolic(out,err);
        if(!parsed)goto done;
        expr_free(parsed);
    }
    step(log,"回代 t = %s。设上面求得的原函数为 H(t)。\n"
             "已精确验证 H′(t)/X′(t) = R(X(t),U(t))，而 T(X(t),U(t)) = t。\n"
             "由链式法则，回代后相对于 %s 的导数即为原被积式。仅在原式、代换和所选分支均有定义的区间使用。\n",
         m.inverse,m.var);
    status=kind;
done:
    free(result);free(marks);
    if(!status){
        *out=0;
        if(log){
            log->len=saved;log->full=full;
            if(log->buf&&saved<log->cap)log->buf[saved]=0;
        }
    }
    return status;
}
