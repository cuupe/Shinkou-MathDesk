/* A coefficient equation in a logarithmic extension.
   If g = U'/U, rational U, its only finite poles are simple and g
   vanishes at infinity. This is all we need to bound y in y'+cg=h. */
#include "risch.h"
#include <stdlib.h>

typedef Q Row[QDEG+3];
extern int rde_eliminate(Row *rows,int count,int n,Q *solution,StepLog *log);

/* Products after clearing denominators can be much larger than an
   individual QP. Keep them as coefficient vectors only in this system. */
#define WIDE_DEG (4*QDEG)
typedef struct { Q v[WIDE_DEG+1];int deg; } Wide;

static int multiply(Wide *x,QP f)
{
    if(f.deg<0||x->deg+f.deg>WIDE_DEG)return 0;
    Wide y={0};
    y.deg=x->deg+f.deg;
    for(int i=0;i<=x->deg;i++)if(!qzero(x->v[i])){
        for(int j=0;j<=f.deg;j++)if(!qzero(f.c[j])){
            Q a=qadd(y.v[i+j],qmul(x->v[i],f.c[j]));
            if(!qok(a))return 0;
            y.v[i+j]=a;
        }
    }
    while(y.deg&&qzero(y.v[y.deg]))y.deg--;
    *x=y;
    return 1;
}

static Q term(const Wide *p,int k)
{
    return k<0||k>p->deg?qi(0):p->v[k];
}

static void row_steps(const Row row,int n,int i,const char *var,StepLog *log)
{
    if(!log||log->full)return;
    char v[64];
    int first=1;
    step(log,"   行 %d（%s^%d）  ",i+1,var,i);
    for(int j=0;j<n;j++)if(!qzero(row[j])){
        qfmt(v,sizeof v,row[j]);
        step(log,"%s(%s) a[%d]",first?"":" + ",v,j);
        first=0;
    }
    qfmt(v,sizeof v,row[n]);
    step(log,"%s = %s\n",first?"0":"",v);
}

/* D = h.d, B = g.d. The four vectors are T D B, T' D B,
   g.p D T^2 and h.p B T^2. */
static int system_solve(QF h,QF g,QP t,int bound,Q *answer,const char *var,StepLog *log)
{
    Wide a={0},b,c={0},d;
    a.v[0]=c.v[0]=qi(1);
    if(!multiply(&a,h.d)||!multiply(&a,g.d))return 0;
    b=a;
    if(!multiply(&a,t)||!multiply(&b,qpder(t)))return 0;
    if(!multiply(&c,t)||!multiply(&c,t))return 0;
    d=c;
    if(!multiply(&c,g.p)||!multiply(&c,h.d)||!multiply(&d,h.p)||!multiply(&d,g.d))return 0;
    int rows=a.deg+bound,n=bound+2;
    if(rows<=b.deg+bound)rows=b.deg+bound+1;
    if(rows<=c.deg)rows=c.deg+1;
    if(rows<=d.deg)rows=d.deg+1;
    Row *mat=calloc((size_t)rows,sizeof *mat);
    if(!mat)return 0;
    int status=0;
    for(int i=0;i<rows;i++){
        for(int j=0;j<=bound;j++){
            Q x=qsub(qmul(qi(j),term(&a,i+1-j)),term(&b,i-j));
            if(!qok(x))goto done;
            mat[i][j]=x;
        }
        mat[i][n-1]=term(&c,i);
        mat[i][n]=term(&d,i);
        row_steps(mat[i],n,i,var,log);
    }
    status=rde_eliminate(mat,rows,n,answer,log);
done:
    free(mat);
    return status;
}

static int solve_checked(QF h,QF g,QF *y,Q *c,const char *var,StepLog *log)
{
    h=qfnorm(qpfix(h.p),qpfix(h.d));
    g=qfnorm(qpfix(g.p),qpfix(g.d));
    if(!qfok(h)||!qfok(g)||qpzero(g.p)||g.p.deg>=g.d.deg)return 0;
    if(qpgcd(g.d,qpder(g.d)).deg!=0)return 0;
    QP t=qpgcd(h.d,qpder(h.d));
    if(t.deg<0)return 0;
    int w=h.p.deg-h.d.deg+1;
    if(w<0||qpzero(h.p))w=0;
    int bound=w+t.deg;
    if(bound>QDEG)return 0;
    char p[8192],r[8192],u[3072],value[64];
    if(!qffmt(p,sizeof p,var,h)||!qffmt(r,sizeof r,var,g)||!qpfmt(u,sizeof u,var,t))return 0;
    step(log,"对数项的系数方程 y' + c g = h，其中 h = %s，g = %s。\n"
             "① 写 h = P/D，g = A/B。B 与 B' 互素，g 只有一阶极点。"
             "若 y 有 k 阶极点，则 y' 必有 k+1 阶极点，c g 无法抵消。"
             "故 y 的分母整除 T = gcd(D,D') = %s。\n",p,r,u);
    step(log,"② g 是真分式，在无穷远处趋于 0。y 的多项式部分求导后等于 h 的多项式部分，"
             "故 y 的多项式部分次数至多为 %d。令 y = Y/T，得到 deg(Y) ≤ %d。\n",w,bound);
    step(log,"③ 设 Y = Σ(j=0..%d) a[j] %s^j，另记 a[%d] = c。乘以 D B T² 得\n"
             "   (T Y' − T' Y) D B + c A D T² = P B T²。\n"
             "   逐幂比较系数，Y 的第 j 列来自 (T (%s^j)' − T' %s^j) D B。\n",
             bound,var,bound+1,var,var);
    Q answer[QDEG+2];
    int status=system_solve(h,g,t,bound,answer,var,log);
    if(status!=1)return status;
    QP numer=qpconst(qi(0));
    numer.deg=bound;
    for(int i=0;i<=bound;i++)numer.c[i]=answer[i];
    QF sol=qfnorm(qpfix(numer),t);
    Q constant=answer[bound+1];
    if(!qfok(sol)||!qok(constant))return 0;
    QF times=qfnorm(qpscale(g.p,constant),g.d);
    QF check=qfsub(qfadd(qfder(sol),times),h);
    if(!qfok(check)||!qpzero(check.p))return 0;
    if(!qffmt(p,sizeof p,var,sol))return 0;
    qfmt(value,sizeof value,constant);
    step(log,"⑥ 得 y = %s，c = %s。代回原式并精确约分，y' + c g − h = 0。"
             "有理函数的导数没有一阶极点，而 g 非零且只有一阶极点，因此 c 唯一，"
             "y 可另加任意常数。\n",p,value);
    *y=sol;*c=constant;
    return 1;
}

int logcoef(QF h,QF g,QF *y,Q *c,const char *var,StepLog *log)
{
    if(!y||!c||!var||!*var)return 0;
    StepLog old=log?*log:(StepLog){0};
    int status=solve_checked(h,g,y,c,var,log);
    if(!status&&log){
        *log=old;
        if(log->buf&&log->len<log->cap)log->buf[log->len]=0;
    }
    return status;
}
