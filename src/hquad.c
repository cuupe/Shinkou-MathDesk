/* High-precision complex line integration.
   z = c + r t, -1 <= t <= 1. For a polynomial the first path extracts
   coefficients in this local coordinate and integrates moments directly.
   Otherwise Gauss-Legendre weights and nodes are built at working precision;
   nested interval comparisons assess convergence, not a rigorous enclosure. */
#include "htree.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define QPOLY_DEG 2048
#define QMAX_ORDER 176
#define QMAX_POINTS 24000
#define QDEPTH 22
#define QZERO (-1000000000)

typedef struct {
    HP *h;
    const HTree *tree;
    H pt[3],half;
    int var,digits,precision,steps,limit;
    int peak,err_exp,segments,bisects,maxdepth;
    StepLog *log;
    int order;
    H x[QMAX_ORDER/2],w[QMAX_ORDER/2];
} Quad;

static H quad_error(Quad *q,const char *msg)
{
    if (!*q->h->err) snprintf(q->h->err,ERRLEN,"%s",msg);
    return NULL;
}
static int imax(int a,int b) {return a>b?a:b;}
static int dexponent(const mpd_t *a)
{
    if (mpd_iszero(a)) return QZERO;
    mpd_ssize_t n=mpd_adjexp(a);
    return n< -450000000?-450000000:n>450000000?450000000:(int)n;
}
static int exponent(H z)
{
    return z?imax(dexponent(z->r),dexponent(z->i)):QZERO;
}
static H combine(HP *h,H a,H b,int subtract)
{
    H r=subtract?hp_sub(h,a,b):hp_add(h,a,b);
    hp_drop(a);return r;
}
static H midpoint(Quad *q,H a,H b,int minus)
{
    H x=minus?hp_sub(q->h,b,a):hp_add(q->h,a,b);
    H y=hp_mul(q->h,x,q->half);
    hp_drop(x);return y;
}
static void describe_num(Quad *q,H z,char *buf,size_t n)
{
    if (!z || !hp_fmt(q->h,z,16,buf,n)) {
        if (n) *buf=0;
    }
}

/* A missing coefficient denotes exact zero. The input tree is postorder
   with no shared children. Never mutate a scalar received from the caller. */
typedef struct {
    int degree;
    H *v;
} QPoly;
static void qpfree(QPoly *p)
{
    if (p->v) {
        for (int j=0;j<=p->degree;j++) hp_drop(p->v[j]);
        free(p->v);p->v=NULL;
    }
}
static int qpalloc(Quad *q,QPoly *p,int n)
{
    p->degree=n;
    p->v=calloc((size_t)n+1,sizeof *p->v);
    if (!p->v) quad_error(q,"多项式积分工作区内存不足。");
    return p->v!=NULL;
}
static int qpdegree(Quad *q)
{
    const HTree *t=q->tree;
    int *d=calloc((size_t)t->count,sizeof *d);
    if (!d) {quad_error(q,"内存不足。");return -1;}
    int value=-1;
    for (int j=0;j<t->count;j++) {
        HNode *n=t->t+j;
        if (!(n->mask&(1<<q->var))) { d[j]=0;continue; }
        if (n->op=='x'+q->var) { d[j]=1;continue; }
        if (n->a<0) goto stop;
        int a=d[n->a],b=n->b<0?0:d[n->b];
        switch (n->op) {
        case '+':case '-':d[j]=imax(a,b);break;
        case '~':d[j]=a;break;
        case '*':d[j]=a+b;break;
        case '/':
            if (b) goto stop;
            d[j]=a;break;
        case '^':{
            H z=t->t[n->b].c;
            if (!z||!hp_real(z)||!mpd_isinteger(z->r)) goto stop;
            uint32_t status=0;
            int count=mpd_qget_i32(z->r,&status);
            if (status || count<0 || count>QPOLY_DEG) goto stop;
            d[j]=a*count;break;
        }
        default: goto stop;
        }
        if (d[j]>QPOLY_DEG) goto stop;
    }
    value=d[t->count-1];
stop:
    free(d);return value;
}
static int qpmul(Quad *q,QPoly *out,const QPoly *a,const QPoly *b,long *budget)
{
    if (!qpalloc(q,out,a->degree+b->degree)) return 0;
    for (int i=0;i<=a->degree;i++) if (a->v[i]) {
        for (int j=0;j<=b->degree;j++) if (b->v[j]) {
            if (--*budget<0) {
                quad_error(q,"多项式展开已达到计算预算，请拆分被积式或降低精度。");
                return 0;
            }
            H v=hp_mul(q->h,a->v[i],b->v[j]);
            if (!v) return 0;
            if (!out->v[i+j]) out->v[i+j]=v;
            else {
                out->v[i+j]=combine(q->h,out->v[i+j],v,0);
                hp_drop(v);
                if (!out->v[i+j]) return 0;
            }
        }
    }
    return 1;
}
static int qppower(Quad *q,QPoly *out,QPoly *a,int n,long *budget)
{
    if (!qpalloc(q,out,0) || !(out->v[0]=hp_int(q->h,1))) return 0;
    while (n) {
        QPoly temp={0};
        if (n&1) {
            if (!qpmul(q,&temp,out,a,budget)) {qpfree(&temp);return 0;}
            qpfree(out);*out=temp;temp.v=NULL;
        }
        n>>=1;
        if (n) {
            if (!qpmul(q,&temp,a,a,budget)) {qpfree(&temp);return 0;}
            qpfree(a);*a=temp;
        }
    }
    return 1;
}
static int qpbuild(Quad *q,QPoly *p,H center,H radius)
{
    const HTree *t=q->tree;HP *h=q->h;
    long budget=30000000L/imax(100,q->digits)+2000L;
    for (int j=0;j<t->count;j++) {
        const HNode *n=t->t+j;
        QPoly *dest=p+j,*a=n->a<0?NULL:p+n->a,*b=n->b<0?NULL:p+n->b;
        int da=a?a->degree:0,db=b?b->degree:0;
        if (n->op=='x'+q->var) {
            if (!qpalloc(q,dest,1)) return 0;
            if (!hp_zero(center)) dest->v[0]=hp_copy(h,center);
            dest->v[1]=hp_copy(h,radius);
        } else if (n->op=='*') {
            if (!qpmul(q,dest,a,b,&budget)) return 0;
        } else if (n->op=='^' && da) {
            uint32_t status=0;
            int count=mpd_qget_i32(b->v[0]->r,&status);
            if (status || !qppower(q,dest,a,count,&budget)) return 0;
        } else if (n->op=='+' || n->op=='-') {
            if (!qpalloc(q,dest,imax(da,db))) return 0;
            for (int k=0;k<=dest->degree;k++) {
                H left=k<=da?a->v[k]:NULL,right=k<=db?b->v[k]:NULL;
                if (left && right) dest->v[k]=n->op=='+'?hp_add(h,left,right):hp_sub(h,left,right);
                else if (left) dest->v[k]=hp_copy(h,left);
                else if (right) dest->v[k]=n->op=='+'?hp_copy(h,right):hp_neg(h,right);
            }
        } else if (n->op=='~' || n->op=='/') {
            if (n->op=='/' && (!b->v[0] || hp_zero(b->v[0]))) {
                quad_error(q,"多项式的常数分母为零。");return 0;
            }
            if (!qpalloc(q,dest,da)) return 0;
            for (int k=0;k<=da;k++) if (a->v[k])
                dest->v[k]=n->op=='~'?hp_neg(h,a->v[k]):hp_div(h,a->v[k],b->v[0]);
        } else {
            if (!qpalloc(q,dest,0)) return 0;
            H value=NULL;
            if (n->op=='n') value=hp_copy(h,n->c);
            else if (n->op=='f') value=hp_fn(h,n->name,a->v[0]);
            else if (n->op=='^') value=hp_pow(h,a->v[0],b->v[0]);
            else if (n->op>='x' && n->op<='z') {
                H fixed=q->pt[n->op-'x'];
                value=fixed?hp_copy(h,fixed):hp_int(h,0);
            }
            dest->v[0]=value;
            if (!value) return 0;
        }
        if (*h->err) return 0;
        if (!dest->degree && !dest->v[0]) dest->v[0]=hp_int(h,0);
        if (a) qpfree(a);
        if (b) qpfree(b);
    }
    return 1;
}
static H quad_poly(Quad *q,H lo,H hi,H delta,int degree)
{
    HP *h=q->h;
    int endpoint=hp_zero(lo)||hp_zero(hi),count=q->tree->count,shown=0,terms=0;
    H c=endpoint?hp_int(h,0):midpoint(q,lo,hi,0);
    H r=endpoint?hp_copy(h,hp_zero(lo)?hi:lo):hp_mul(h,delta,q->half);
    H result=NULL,sum=NULL;
    QPoly *p=calloc((size_t)count,sizeof *p);
    if (!c||!r||!p||!qpbuild(q,p,c,r)) {
        quad_error(q,"构造积分多项式失败。");goto done;
    }
    step(q->log,"2. 多项式次数上界为 %d。用二进制乘幂和系数卷积展开局部变量 t。\n",degree);
    if (endpoint) step(q->log,"   从零端点参数化到非零端点，0 ≤ t ≤ 1。原方向由端点差给出。\n"
                       "   每个 t^k 的积分为 1/(k+1)。\n");
    else step(q->log,"   取线段中点为中心，半差为比例，−1 ≤ t ≤ 1。奇次项积分为零。\n"
              "   对偶次项，t^k 在该区间的平均值为 1/(k+1)。\n");
    sum=hp_int(h,0);
    QPoly *root=p+count-1;
    for (int j=0;j<=root->degree && !*h->err;j+=endpoint?1:2) {
        H val=root->v[j];
        if (!val || hp_zero(val)) continue;
        H divisor=hp_int(h,j+1),part=hp_div(h,val,divisor);
        hp_drop(divisor);
        if (!part) break;
        q->peak=imax(q->peak,exponent(part));
        sum=combine(h,sum,part,0);
        if (q->log && shown<8) {
            char text[2048];
            describe_num(q,val,text,sizeof text);
            step(q->log,"   第 %d 次项贡献  (%s) / %d\n",j,text,j+1);
            shown++;
        }
        hp_drop(part);terms++;
    }
    if (*h->err||!sum) goto done;
    if (shown<terms) step(q->log,"   其余 %d 项按同一公式累计。\n",terms-shown);
    if (q->peak!=QZERO && !hp_zero(sum) && q->peak-exponent(sum)>q->precision-q->digits-6) {
        quad_error(q,"多项式各项发生严重相消，保护位不足。请拆分表达式或变换变量。");
        goto done;
    }
    step(q->log,"3. 将各项平均值相加，乘以有向端点差。此法没有求积离散误差，仍有高精度舍入误差。\n");
    result=hp_mul(h,sum,delta);
done:
    hp_drop(c);hp_drop(r);hp_drop(sum);
    if (p) {for (int j=0;j<count;j++) qpfree(p+j);free(p);}
    return result;
}

/* One positive Gauss-Legendre abscissa. The double value supplies only a
   starting guess; every accepted bit is refined and checked in mpdecimal.
   Let d = n(P_{n-1}(z)-zP_n(z)) = (1-z²)P'_n(z). Then
   Newton's correction is P_n(z)(1-z²)/d, and w = 2(1-z²)/d². */
static int gauss_node(Quad *q,int idx,mpd_t **tmp)
{
    int n=q->order;
    mpd_t *z=q->x[idx]->r,*w=q->w[idx]->r;
    mpd_t *a=tmp[0],*b=tmp[1],*c=tmp[2],*u=tmp[3],*v=tmp[4],*d=tmp[5],*delta=tmp[6];
    mpd_context_t ctx=q->h->ctx;
    uint32_t status=0;
    char start[40];
    double seed=cos(3.141592653589793*(idx+.75)/(n+.5));
    /* A few inexpensive steps put the seed in quadratic convergence. */
    for (int iter=0;iter<4;iter++) {
        double last=1,cur=seed;
        for (int j=2;j<=n;j++) {
            double next=((2*j-1)*seed*cur-(j-1)*last)/j;
            last=cur;cur=next;
        }
        seed-=cur*(1-seed*seed)/(n*(last-seed*cur));
    }
    snprintf(start,sizeof start,"%.17g",seed);
    ctx.prec=q->precision<32?q->precision:32;
    mpd_qset_string(z,start,&ctx,&status);
    for (int iter=0;iter<14;iter++) {
        mpd_qset_i32(a,1,&ctx,&status);mpd_qcopy(b,z,&status);
        for (int j=2;j<=n;j++) {
            mpd_qmul(c,z,b,&ctx,&status);
            mpd_qmul_i32(c,c,2*j-1,&ctx,&status);
            mpd_qmul_i32(u,a,j-1,&ctx,&status);
            mpd_qsub(c,c,u,&ctx,&status);
            mpd_qdiv_i32(c,c,j,&ctx,&status);
            mpd_t *swap=a;a=b;b=c;c=swap;
        }
        mpd_qmul(u,z,b,&ctx,&status);
        mpd_qsub(d,a,u,&ctx,&status);
        mpd_qmul_i32(d,d,n,&ctx,&status);
        mpd_qmul(u,z,z,&ctx,&status);
        mpd_qset_i32(v,1,&ctx,&status);
        mpd_qsub(v,v,u,&ctx,&status);
        mpd_qmul(u,b,v,&ctx,&status);
        mpd_qdiv(delta,u,d,&ctx,&status);
        if (status&(MPD_Errors|MPD_Overflow|MPD_Underflow)) return 0;
        if (ctx.prec==q->precision && dexponent(delta)<=-q->precision+4) {
            mpd_qmul(u,d,d,&ctx,&status);
            mpd_qmul_i32(w,v,2,&ctx,&status);mpd_qdiv(w,w,u,&ctx,&status);
            return !(status&(MPD_Errors|MPD_Overflow|MPD_Underflow)) &&
                   !mpd_iszero(w) && !mpd_isnegative(w) && !mpd_isnegative(z);
        }
        mpd_qsub(z,z,delta,&ctx,&status);
        ctx.prec=ctx.prec*2>q->precision?q->precision:ctx.prec*2;
    }
    return 0;
}
static int build_rule(Quad *q)
{
    HP *h=q->h;int ok=0;
    mpd_t *tmp[7]={0};
    H check=hp_int(h,-1);
    if (!check) return 0;
    for (int i=0;i<7;i++) if (!(tmp[i]=mpd_qnew())) goto done;
    for (int i=0;i<q->order/2;i++) {
        q->x[i]=hp_int(h,0);q->w[i]=hp_int(h,0);
        if (!q->x[i] || !q->w[i] || !gauss_node(q,i,tmp)) goto done;
        check=combine(h,check,q->w[i],0);
        if (!check) goto done;
    }
    /* Half of the symmetric weights must integrate 1 to precisely 1
       up to a small allowance for recurrence and summation roundoff. */
    ok=exponent(check)<=-q->precision+8;
done:
    hp_drop(check);
    for (int i=0;i<7;i++) if (tmp[i]) mpd_del(tmp[i]);
    if (!ok) quad_error(q,"高精度求积节点或权重未通过收敛检查。");
    return ok;
}
static H sample(Quad *q,H z)
{
    if (!z || *q->h->err) return NULL;
    if (q->steps>=q->limit) return quad_error(q,"积分已达到采样上限，请拆分路径或降低精度。");
    q->steps++;
    q->pt[q->var]=z;
    H y=ht_eval(q->h,q->tree,q->pt);
    q->pt[q->var]=NULL;
    if (!y) {
        if (*q->h->err) {
            char reason[ERRLEN];strcpy(reason,q->h->err);
            snprintf(q->h->err,ERRLEN,"路径采样失败，请检查奇点及定义域。%.180s",reason);
        } else quad_error(q,"路径上存在无效函数值。");
    }
    return y;
}
static int probe(Quad *q,H z,int *mag)
{
    H a=sample(q,z);
    if (!a) return 0;
    *mag=exponent(a);hp_drop(a);return 1;
}
typedef struct {H val;int peak,edge,mid;} QPanel;
static int panel(Quad *q,H a,H b,int ea,int eb,QPanel *p)
{
    HP *h=q->h;
    H c=midpoint(q,a,b,0),r=midpoint(q,a,b,1);
    H sum=hp_int(h,0);
    int peak=QZERO,ok=0;
    if (!c||!r||!sum||!probe(q,c,&p->mid)) goto done;
    if (hp_zero(r)) {quad_error(q,"区间过小，工作精度不足以区分端点。");goto done;}
    p->edge=imax(imax(ea,eb),p->mid);
    for (int i=0;i<q->order/2;i++) {
        H u=hp_mul(h,r,q->x[i]);
        H left=hp_sub(h,c,u),right=hp_add(h,c,u);
        hp_drop(u);
        H fl=sample(q,left),fr=sample(q,right);
        hp_drop(left);hp_drop(right);
        if (!fl||!fr) {hp_drop(fl);hp_drop(fr);goto done;}
        peak=imax(peak,imax(exponent(fl),exponent(fr)));
        H both=hp_add(h,fl,fr);hp_drop(fl);hp_drop(fr);
        H weighted=hp_mul(h,q->w[i],both);hp_drop(both);
        sum=combine(h,sum,weighted,0);hp_drop(weighted);
        if (!sum) goto done;
    }
    /* Detect unresolved spikes seen at the end points or midpoint. */
    p->edge=(p->edge!=QZERO && (peak==QZERO || p->edge>peak+2));
    p->peak=peak==QZERO?QZERO:peak+exponent(r)+2;
    p->val=hp_mul(h,sum,r);
    ok=p->val!=NULL;
done:
    hp_drop(c);hp_drop(r);hp_drop(sum);return ok;
}
/* Compare a whole panel with its two children. The coarse estimate is
   borrowed; if refinement is needed, reuse both children on descent. */
static H refine(Quad *q,H a,H b,int ea,int eb,const QPanel *p,int depth)
{
    HP *h=q->h;
    H c=midpoint(q,a,b,0),sum=NULL,diff=NULL,answer=NULL;
    QPanel l={0},r={0};
    q->maxdepth=imax(q->maxdepth,depth+1);
    if (!c || !panel(q,a,c,ea,p->mid,&l) || !panel(q,c,b,p->mid,eb,&r)) goto done;
    sum=hp_add(h,l.val,r.val);diff=hp_sub(h,sum,p->val);
    if (!sum || !diff) goto done;
    int err=exponent(diff),mag=exponent(sum),peak=imax(l.peak,r.peak);
    int goal=(mag<peak-q->digits-5?peak:mag);
    int converged=(err==QZERO || (goal!=QZERO && err<=goal-q->digits-5));
    if (q->log && q->bisects<5) {
        char text[2048];
        describe_num(q,sum,text,sizeof text);
        step(q->log,"   层 %d，两个子区间的合计约为 %s。",depth+1,text);
        if (err==QZERO) step(q->log,"两次计算在工作精度下一致。\n");
        else step(q->log,"实、虚部中较大的改变量小于 10^(%d)。\n",err+1);
    }
    /* Even an exact odd cancellation on the first panel must survive
       separate checks on the two halves before it can be accepted. */
    if (converged && !p->edge && !l.edge && !r.edge &&
        (depth || peak==QZERO || mag>=peak-q->digits-5)) {
        q->segments+=2;
        q->peak=imax(q->peak,peak);
        q->err_exp=imax(q->err_exp,err);
        answer=sum;sum=NULL;
    } else if (depth>=QDEPTH) {
        quad_error(q,"精度目标未达到，路径可能接近奇点、跨越分支切线或振荡过快。");
    } else {
        q->bisects++;
        H left=refine(q,a,c,ea,p->mid,&l,depth+1);
        H right=left?refine(q,c,b,p->mid,eb,&r,depth+1):NULL;
        if (left && right) answer=hp_add(h,left,right);
        hp_drop(left);hp_drop(right);
    }
done:
    hp_drop(c);hp_drop(sum);hp_drop(diff);hp_drop(l.val);hp_drop(r.val);
    return answer;
}

H ht_integrate(HP *h,const HTree *t,H pt[3],int var,H lo,H hi,StepLog *log)
{
    if (!h || *h->err) return NULL;
    Quad q={0};QPanel root={0};
    H delta=NULL,out=NULL;
    int ea,eb;
    q.h=h;q.var=var;q.tree=t;q.log=log;q.precision=(int)h->ctx.prec;
    q.digits=h->digits;q.err_exp=q.peak=QZERO;
    if (!t||!t->t||t->count<1||var<0||var>2||!lo||!hi)
        return quad_error(&q,"请检查积分变量、被积式及两个端点。");
    if (q.precision<q.digits+16) return quad_error(&q,"积分至少需要 16 位保护位。");
    for (int j=0;j<3;j++) if (j!=var && pt) q.pt[j]=pt[j];
    q.half=hp_str(h,"0.5",NULL);delta=hp_sub(h,hi,lo);
    if (!q.half || !delta) goto done;
    if (log) {
        char a[256],b[256];
        describe_num(&q,lo,a,sizeof a);describe_num(&q,hi,b,sizeof b);
        step(log,"1. 沿有向直线段从 a ≈ %s 到 b ≈ %s 对 %c 积分。\n"
                 "   令 %c = a + (b − a)u，0 ≤ u ≤ 1，d%c = (b − a)du。\n",
             a,b,'x'+var,'x'+var,'x'+var);
        int mask=t->t[t->count-1].mask;
        for (int j=0;j<3;j++) if (j!=var && (mask&(1<<j))) {
            if (q.pt[j]) describe_num(&q,q.pt[j],a,sizeof a);
            else strcpy(a,"0");
            step(log,"   固定 %c ≈ %s。\n",'x'+j,a);
        }
        step(log,"   工作精度为 %d 位。复函数按各点主值计算，不追踪跨越分支切线的解析延拓。\n",q.precision);
    }
    if (hp_zero(delta)) {
        step(log,"2. 两个端点重合，按零长度路径返回零。\n");
        out=hp_int(h,0);goto done;
    }
    int degree=qpdegree(&q);
    if (*h->err) goto done;
    if (degree>=0) {out=quad_poly(&q,lo,hi,delta,degree);goto done;}
    if (q.digits>200) {
        quad_error(&q,"一般函数的自适应求积支持 1 至 200 位。更高精度仅支持可直接展开的多项式。");
        goto done;
    }
    q.digits=imax(16,q.digits);
    q.order=2*((3*q.digits/4+9)/2);
    q.limit=imax(7*(q.order+1)+2,2000000/t->count);
    if (q.limit>QMAX_POINTS) q.limit=QMAX_POINTS;
    step(log,"2. 先检查端点，再用牛顿法计算 %d 阶勒让德多项式的零点 tⱼ。\n"
             "   高斯权重 wⱼ = 2/[(1−tⱼ²)P′(tⱼ)²]。对称性给出两侧节点，权重和应为 2。\n",
             q.order);
    if (!probe(&q,lo,&ea)||!probe(&q,hi,&eb)||!build_rule(&q)||!panel(&q,lo,hi,ea,eb,&root)) goto done;
    step(log,"3. 每段取中点 c 和有向半差 r，以 r Σ wⱼ f(c+r tⱼ) 近似积分。\n"
             "   二分后比较两段总和与整段结果，差异较大时继续细分。\n");
    out=refine(&q,lo,hi,ea,eb,&root,0);
    if (!out) goto done;
    int mag=exponent(out),margin=0;
    for (int n=q.segments/2-1;n>0;n/=10) margin++;
    int near_zero=(q.peak!=QZERO && mag<=q.peak-q.digits-4);
    int scale=near_zero?q.peak:mag;
    if ((q.err_exp!=QZERO && q.err_exp+margin+1>scale-h->digits-1) ||
        (q.peak!=QZERO && q.peak-scale>q.precision-h->digits-6)) {
        quad_error(&q,"分段结果发生相消，误差估计未达到目标位数。请拆分路径或降低精度。");
        goto done;
    }
    step(log,"4. 共求值 %d 次，保留 %d 个子区间，最深二分 %d 层。\n",
         q.steps,q.segments,q.maxdepth);
    if (q.err_exp==QZERO) step(log,"   各段两次估计在工作精度下一致。\n");
    else step(log,"   各段实部或虚部改变量的绝对值之和小于 10^(%d)。\n",q.err_exp+margin+1);
    if (near_zero) step(log,"   总和接近零，仅相对于采样尺度控制绝对误差，无法确认相对有效位数。\n");
    step(log,"   数值收敛检查并非严格误差界，未采到的尖峰、奇点与分支跳变仍可能影响结果。\n");
done:
    hp_drop(root.val);hp_drop(q.half);hp_drop(delta);
    for (int j=0;j<q.order/2;j++) {hp_drop(q.x[j]);hp_drop(q.w[j]);}
    if (*h->err) {hp_drop(out);return NULL;}
    return out;
}
