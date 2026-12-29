/* Risch differential equation over Q(x).
   Never infer a negative result from a degree cap or failed arithmetic.
   Instead bound the actual poles (including infinity), then test the
   resulting linear system exactly. All certificates are valid over C(x). */
#include "risch.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define RTEXT 8192

static QF rconstant(Q c)
{
    return (QF){qpconst(c),qpconst(qi(1))};
}

static void rewind_steps(StepLog *log,StepLog old)
{
    if(log){
        *log=old;
        if(log->buf&&log->len<log->cap)log->buf[log->len]=0;
    }
}

/* A pole of a candidate y, of order k>0, produces a pole of order
   k+max(1,m) in y'+cy, except when c has a simple pole with residue k.
   Any derivative of a rational function has no simple poles. We can also
   handle one distinct simple pole, e.g. c = r/x, without factoring. */
static int denominator(QP *t,QF c,QF rhs,const char *var,StepLog *log)
{
    QP b=c.d,d=rhs.d,g=qpgcd(b,qpder(b)),h=qpgcd(d,qpder(d));
    if(g.deg<0||h.deg<0)return 0;
    QP rad=qpdiv(b,g,NULL);
    if(rad.deg<0)return 0;
    QP simple=qpdiv(rad,qpgcd(rad,g),NULL);
    if(simple.deg<0||simple.deg>1)return 0;
    *t=qpdiv(h,qpgcd(h,g),NULL);
    if(t->deg<0)return 0;
    step(log,"① 有限极点。设 c = A/B，R = P/D，分式都已约分。\n"
             "   若 y 在某点有 k 阶极点，c 在该点的极点阶数为 m（正则时 m = 0），"
             "则 y' 与 cy 中较高的极点阶数是 k + max(1,m)。"
             "只有 m = 1 才可能抵消。\n"
             "   令 G = gcd(B,B')，H = gcd(D,D')。按 D 中各根的重数扣除 max(1,m)，"
             "得到分母上界 T = H/gcd(H,G)。\n");
    if(simple.deg){
        QP a0,b0,qa=qpdiv(c.p,simple,&a0),qb=qpdiv(qpder(b),simple,&b0);
        if(qa.deg<0||qb.deg<0||a0.deg!=0||b0.deg!=0)return 0;
        Q residue=qdiv(a0.c[0],b0.c[0]);
        if(!qok(residue)||qzero(residue))return 0;
        char value[64],factor[160];
        qfmt(value,sizeof value,residue);
        if(!qpfmt(factor,sizeof factor,var,simple))return 0;
        step(log,"   一阶极点满足 %s = 0，留数 A/B' 在该点的值为 %s。"
                 "最高项抵消要求 k 等于该留数。\n",factor,value);
        if(residue.n>0&&residue.d==1){
            int k;
            if(!qsmall(residue,&k)||k>QDEG)return 0;
            QP power=qppow(simple,k);
            if(power.deg<0)return 0;
            *t=qpmul(qpdiv(*t,qpgcd(*t,power),NULL),power);
            if(t->deg<0)return 0;
            step(log,"   加入可能抵消的极点，取 T 与 (%s)^%d 的最小公倍式。\n",factor,k);
        }
    }else step(log,"   B/gcd(B,B') 整除 G，故 c 没有一阶极点。\n");
    char buf[RTEXT];
    if(!qpfmt(buf,sizeof buf,var,*t))return 0;
    step(log,"   所有有理函数解均可写为 y = Y/T，T = %s，Y 为待定多项式。\n",buf);
    return 1;
}

/* At infinity let y ~ a x^l. The dominant term has degree
   l+max(-1,deg c). Include a possible vanishing leading coefficient. */
static int numerator_degree(int *bound,QF c,QF rhs,int td,const char *var,StepLog *log)
{
    int u=c.p.deg-c.d.deg,v=rhs.p.deg-rhs.d.deg,w;
    step(log,"② 无穷远处。记有理函数的分子次数减分母次数为 δ，"
             "令 ℓ = δ(y)。已知 δ(R) = %d。\n",v);
    if(qpzero(c.p)||u < -1){
        w=v+1>0?v+1:0;
        step(log,"   c 为零或在无穷远处比 1/%s 衰减更快。ℓ ≠ 0 时 y' 主导，"
                 "ℓ - 1 = %d。另保留 ℓ = 0，故 ℓ ≤ %d。\n",var,v,w);
    }else if(u>=0){
        w=v-u;
        step(log,"   δ(c) = %d，cy 的次数严格高于 y'，故 ℓ = %d - %d = %d。\n",u,v,u,w);
    }else{
        Q lead=qdiv(c.p.c[c.p.deg],c.d.c[c.d.deg]);
        if(!qok(lead)||qzero(lead))return 0;
        w=v+1;
        char value[64];qfmt(value,sizeof value,lead);
        step(log,"   δ(c) = -1，c 的首项系数为 %s。除 ℓ + (%s) = 0 外均有 ℓ = %d。\n",value,value,w);
        if(lead.d==1){
            int j;
            if(!qsmall(lead,&j))return 0;
            if(w < -j)w=-j;
        }
    }
    *bound=w+td;
    step(log,"   deg(Y) ≤ %d + deg(T) = %d。\n",w,*bound);
    if(*bound<0){
        step(log,"   非零多项式的次数不能为负，且 R 非零排除了 Y = 0，因此不存在有理函数解。\n");
        return -1;
    }
    return *bound<=QDEG;
}

typedef Q Row[QDEG+3];
static Q at(QP p,int i)
{
    return (i<0||i>p.deg)?qi(0):p.c[i];
}

static Q entry(QP m,QP l,int i,int j)
{
    return qadd(at(l,i-j),qmul(qi(j),at(m,i+1-j)));
}

static void trace_row(StepLog *log,const Q *row,int last,int i,const char *var)
{
    if(!log||log->full)return;
    char buf[64];int started=0;
    step(log,"   行 %d（%s^%d）  ",i+1,var,i);
    for(int j=0;j<last;j++)if(!qzero(row[j])){
        qfmt(buf,sizeof buf,row[j]);
        step(log,"%s(%s) a[%d]",started?" + ":"",buf,j);
        started=1;
    }
    qfmt(buf,sizeof buf,row[last]);
    step(log,"%s = %s\n",started?"":"0",buf);
}

/* No division by an untested pivot. If an operation overflows, do not
   keep reducing the rows, even if a later row looks contradictory. */
int rde_eliminate(Row *rows,int count,int n,Q *solution,StepLog *log)
{
    if(!rows||!solution||count<1||n<1||n>QDEG+2)return 0;
    for(int i=0;i<count;i++)for(int j=0;j<=n;j++)if(!qok(rows[i][j]))return 0;
    int rank=0,pivot[QDEG+2]={0};
    char value[64],num[64],den[64];
    step(log,"④ 在有理数域逐列消元。\n");
    for(int j=0;j<n;j++){
        int r=rank;
        while(r<count&&qzero(rows[r][j]))r++;
        if(r==count){
            step(log,"   a[%d] 是自由变量。\n",j);
            continue;
        }
        if(r!=rank){
            for(int k=j;k<=n;k++){
                Q tmp=rows[r][k];rows[r][k]=rows[rank][k];rows[rank][k]=tmp;
            }
            step(log,"   交换第 %d、%d 行。\n",rank+1,r+1);
        }
        Q lead=rows[rank][j];
        pivot[rank]=j;
        qfmt(value,sizeof value,lead);
        step(log,"   a[%d] 的主元在第 %d 行，值为 %s。\n",j,rank+1,value);
        for(int i=rank+1;i<count;i++)if(!qzero(rows[i][j])){
            Q factor=qdiv(rows[i][j],lead);
            if(!qok(factor))return 0;
            qfmt(value,sizeof value,factor);
            step(log,"   行 %d ← 行 %d − (%s) × 行 %d。\n",i+1,i+1,value,rank+1);
            rows[i][j]=qi(0);
            for(int k=j+1;k<=n;k++){
                Q x=qsub(rows[i][k],qmul(factor,rows[rank][k]));
                if(!qok(x))return 0;
                rows[i][k]=x;
            }
        }
        rank++;
    }
    for(int i=rank;i<count;i++){
        for(int j=0;j<n;j++)if(!qzero(rows[i][j]))return 0;
        if(!qzero(rows[i][n])){
            qfmt(value,sizeof value,rows[i][n]);
            step(log,"   第 %d 行化为 0 = %s，矛盾。系数矩阵秩为 %d，增广矩阵秩为 %d。\n"
                     "   这些有理数行变换在复数域内仍可逆。次数和分母已覆盖全部候选，因此不存在有理函数解。\n",
                 i+1,value,rank,rank+1);
            return -1;
        }
    }
    for(int j=0;j<n;j++)solution[j]=qi(0);
    step(log,"⑤ 回代。矩阵秩为 %d，共 %d 个未知数。%s\n",rank,n,rank<n?"令所有自由变量为 0。":"");
    for(int i=rank-1;i>=0;i--){
        int j=pivot[i];Q x=rows[i][n];
        for(int k=j+1;k<n;k++){
            x=qsub(x,qmul(rows[i][k],solution[k]));
            if(!qok(x))return 0;
        }
        Q answer=qdiv(x,rows[i][j]);
        if(!qok(answer))return 0;
        solution[j]=answer;
        qfmt(value,sizeof value,answer);qfmt(num,sizeof num,x);qfmt(den,sizeof den,rows[i][j]);
        step(log,"   a[%d] = (%s)/(%s) = %s。\n",j,num,den,value);
    }
    return 1;
}

static int linear_system(QP m,QP l,QP w,int bound,QP *answer,const char *var,StepLog *log)
{
    int count=m.deg+bound;
    if(count<=l.deg+bound)count=l.deg+bound+1;
    if(count<=w.deg)count=w.deg+1;
    int n=bound+1;
    Row *rows=calloc((size_t)count,sizeof *rows);
    if(!rows)return 0;
    int status=0;
    for(int i=0;i<count;i++){
        for(int j=0;j<n;j++){
            rows[i][j]=entry(m,l,i,j);
            if(!qok(rows[i][j]))goto done;
        }
        rows[i][n]=at(w,i);
        trace_row(log,rows[i],n,i,var);
    }
    *answer=qpconst(qi(0));
    status=rde_eliminate(rows,count,n,answer->c,log);
    if(status==1){
        answer->deg=bound;
        *answer=qpfix(*answer);
        if(answer->deg<0){status=0;goto done;}
        /* Recompute each coefficient against the original, unmodified
           equation. This also covers products of degree up to 2*QDEG. */
        for(int i=0;i<count;i++){
            Q z=qi(0);
            for(int j=0;j<=answer->deg;j++)
                z=qadd(z,qmul(entry(m,l,i,j),answer->c[j]));
            if(!qeq(z,at(w,i))){status=0;break;}
        }
    }
done:
    free(rows);
    return status;
}

static int solve_checked(QF c,QF rhs,QF *result,const char *var,StepLog *log)
{
    c.p=qpfix(c.p);c.d=qpfix(c.d);
    rhs.p=qpfix(rhs.p);rhs.d=qpfix(rhs.d);
    if(!qfok(c)||!qfok(rhs))return 0;
    c=qfnorm(c.p,c.d);rhs=qfnorm(rhs.p,rhs.d);
    if(!qfok(c)||!qfok(rhs))return 0;
    char a[RTEXT],b[RTEXT],d[RTEXT];
    if(!qffmt(a,sizeof a,var,c)||!qffmt(b,sizeof b,var,rhs))return 0;
    step(log,"求解有理微分方程 y' + c y = R，其中 c = %s，R = %s。\n",a,b);
    if(qpzero(rhs.p)){
        *result=rconstant(qi(0));
        step(log,"   R = 0，直接取 y = 0，代回后残差为 0。\n");
        return 1;
    }
    QP t,y;
    if(!denominator(&t,c,rhs,var,log))return 0;
    int bound,status=numerator_degree(&bound,c,rhs,t.deg,var,log);
    if(status!=1)return status;
    QF shifted=qfsub(c,qfnorm(qpder(t),t));
    if(!qfok(shifted))return 0;
    QP l=shifted.p,m=shifted.d;
    QF right=qfmul(qfmul(rhs,(QF){t,qpconst(qi(1))}),(QF){m,qpconst(qi(1))});
    if(!qfok(right))return 0;
    if(!qpfmt(a,sizeof a,var,l)||!qpfmt(b,sizeof b,var,m)||!qffmt(d,sizeof d,var,right))return 0;
    step(log,"③ 代入 y = Y/T，乘以 T 得 Y' + (c − T'/T)Y = R T。\n"
             "   约分得 c − T'/T = L/M，L = %s，M = %s。\n"
             "   因此 M Y' + L Y = W，W = M R T = %s。\n",a,b,d);
    if(right.d.deg>0){
        step(log,"   左边是多项式，右边约分后仍有非常数分母，矛盾。因此不存在有理函数解。\n");
        return -1;
    }
    step(log,"   设 Y = Σ(j=0..%d) a[j] %s^j。比较 %s^i 的系数，"
             "a[j] 的系数是 j M[i+1-j] + L[i-j]，越界系数取 0。\n",bound,var,var);
    status=linear_system(m,l,right.p,bound,&y,var,log);
    if(status!=1)return status;
    QF sol=qfnorm(y,t);
    if(!qfok(sol))return 0;
    QF residual=qfsub(qfadd(qfder(sol),qfmul(c,sol)),rhs);
    if(!qfok(residual)||!qpzero(residual.p))return 0;
    if(!qpfmt(a,sizeof a,var,y)||!qffmt(b,sizeof b,var,sol))return 0;
    step(log,"⑥ Y = %s，约分得 y = %s。将所有系数代回原方程，"
             "M Y' + L Y − W 的各次系数均为 0，且 y' + c y − R 精确约分为 0。\n",a,b);
    *result=sol;
    return 1;
}

int rde_solve(QF coeff,QF rhs,QF *result,const char *var,StepLog *log)
{
    if(!result||!var||!*var)return 0;
    StepLog old=log?*log:(StepLog){0};
    int status=solve_checked(coeff,rhs,result,var,log);
    if(!status)rewind_steps(log,old);
    return status;
}

/* Each accepted subtree is R exp(Q). Normalize rational expressions before
   comparing phases. Exponents may add/cancel through multiplication and
   division, but sums of unrelated exponentials are deliberately declined. */
typedef struct { QF r,q; } ExTerm;
static int same_phase(ExTerm *a,ExTerm *b)
{
    return qpeq(a->q.p,b->q.p)&&qpeq(a->q.d,b->q.d);
}

static int exterm(const Node *t,int i,int var,int hasexp,ExTerm *value)
{
    const Node *u=t+i;
    ExTerm *x=value+i,*a=value+u->a,*b=value+u->b;
    if(!hasexp){
        x->r=qfparse(t,i,var);
        x->q=rconstant(qi(0));
    }else if(u->op==EXP||u->op==ECON||(u->op==POWER&&t[u->a].op==ECON)){
        x->r=rconstant(qi(1));
        x->q=u->op==ECON?rconstant(qi(1)):qfparse(t,u->op==EXP?u->a:u->b,var);
    }else switch(u->op){
    case NEG:
        *x=*a;
        x->r.p=qpscale(a->r.p,qi(-1));
        break;
    case ADD:case SUB:
        if(!same_phase(a,b)&&!qpzero(a->r.p)&&!qpzero(b->r.p))return 0;
        x->q=qpzero(a->r.p)?b->q:a->q;
        x->r=u->op==ADD?qfadd(a->r,b->r):qfsub(a->r,b->r);
        break;
    case MUL:
        x->r=qfmul(a->r,b->r);
        x->q=qfadd(a->q,b->q);
        break;
    case DIV:
        if(qpzero(b->r.p))return 0;
        x->r=qfdiv(a->r,b->r);
        x->q=qfsub(a->q,b->q);
        break;
    case POWER:{
        int n;
        if(!qsmall(qnumber(t,u->b),&n)||(n<=0&&qpzero(a->r.p)))return 0;
        if(n>=0)x->r=qfnorm(qppow(a->r.p,n),qppow(a->r.d,n));
        else x->r=qfnorm(qppow(a->r.d,-n),qppow(a->r.p,-n));
        x->q=qfmul(a->q,rconstant(qi(n)));
        break;
    }
    default:return 0;
    }
    return qfok(x->r)&&qfok(x->q);
}

static int read_term(const Expr *e,int var,ExTerm *term)
{
    const Node *t=e->nodes;
    int root=e->root;
    if(root<=0||root>=e->count||root>2*EXPRLEN||t[root].mask!=(1<<var))return 0;
    unsigned char has[2*EXPRLEN+1]={0},use[2*EXPRLEN+1]={0};
    for(int i=1;i<=root;i++){
        const Node *n=t+i;
        if(n->a<0||n->a>=i||n->b<0||n->b>=i||n->c<0||n->c>=i)return 0;
        has[i]=n->op==EXP||n->op==ECON||has[n->a]||has[n->b]||has[n->c];
    }
    if(!has[root])return 0;
    use[root]=1;
    for(int i=root;i>0;i--)if(use[i]&&has[i]){
        const Node *n=t+i;
        if(n->op==EXP||n->op==ECON||(n->op==POWER&&t[n->a].op==ECON))continue;
        if(n->op!=NEG&&n->op!=ADD&&n->op!=SUB&&n->op!=MUL&&n->op!=DIV&&n->op!=POWER)return 0;
        use[n->a]=1;
        if(n->op!=POWER)use[n->b]=1;
    }
    ExTerm *v=calloc((size_t)root+1,sizeof *v);
    if(!v)return 0;
    int ok=1;
    for(int i=1;i<=root;i++)if(use[i]&&!exterm(t,i,var,has[i],v)){ok=0;break;}
    if(ok)*term=v[root];
    free(v);
    return ok;
}

int rde_integrate(const Expr *e,int var,char *out,size_t cap,StepLog *log)
{
    if(!out||!cap)return 0;
    *out=0;
    if(!e||var<0||var>2)return 0;
    ExTerm f;
    if(!read_term(e,var,&f))return 0;
    QF c=qfder(f.q),sol;
    if(!qfok(c)||qpzero(c.p))return 0;
    char x[2]={(char)('x'+var),0},q[RTEXT],r[RTEXT],y[RTEXT];
    if(!qffmt(q,sizeof q,x,f.q)||!qffmt(r,sizeof r,x,f.r))return 0;
    StepLog old=log?*log:(StepLog){0};
    step(log,"Risch 指数型微分方程\n"
             "合并有理因子和指数，得到 R exp(Q)，R = %s，Q = %s。\n"
             "设 E = exp(Q)，则 E' = Q' E。若 F = y E，则 F' = (y' + Q' y) E。"
             "令 c = Q'，只需求 y' + c y = R 的有理函数解。\n",r,q);
    int status=rde_solve(c,f.r,&sol,x,log);
    if(status<0){
        step(log,"为什么能排除所有初等原函数\n"
                 "Q 是非常数有理函数，在有限点或无穷远处必有极点。"
                 "exp(Q) 在该处有本性奇点，故 E 在复有理函数域上超越。\n"
                 "根据 Liouville 初等积分定理，若存在初等原函数，"
                 "取有限代数扩张的迹并除以扩张次数（对数项用范数），"
                 "可将 R E 写成 U' + Σ c_j V_j'/V_j，其中 U、V_j 均是 %s 与 E 的有理函数，"
                 "c_j 为复常数。\n"
                 "在 E 的无穷远处作形式 Laurent 展开。由于 E' = Q' E，"
                 "求导保持 E 的幂次，对数导数 V_j'/V_j 不含 E 的正次幂。"
                 "比较 E 的一次项，U 的一次项系数 y 必须满足 y' + Q' y = R。\n"
                 "上面已排除复系数有理函数解，因此不存在初等原函数。此结论允许用特殊函数或收敛级数表示。\n",x);
        return -1;
    }
    if(status!=1||!qffmt(y,sizeof y,x,sol))goto unknown;
    int n;
    if(qpzero(sol.p))n=snprintf(out,cap,"0");
    else if(!strcmp(y,"1"))n=snprintf(out,cap,"exp(%s)",q);
    else if(!strcmp(y,"-1"))n=snprintf(out,cap,"-exp(%s)",q);
    else n=snprintf(out,cap,"(%s)*exp(%s)",y,q);
    if(n<0||(size_t)n>=cap)goto unknown;
    step(log,"由乘积法则，F = %s，F' = (y' + Q' y) exp(Q) = (%s) exp(%s)。"
             "与原被积函数恒等，适用于原式有定义的各连续区间。\n",out,r,q);
    return 1;
unknown:
    *out=0;
    rewind_steps(log,old);
    return 0;
}
