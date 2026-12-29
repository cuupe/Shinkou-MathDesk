/* One-step differential extension of Q(x) by log(U) or exp(U).
   All decisions use exact coefficients. A is a polynomial in the
   transcendental generator t with coefficients in Q(x). */
#include "risch.h"
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include <ctype.h>

#define TD 32
#define BU 6400
typedef struct {int n;QF *c;} A;
typedef struct {A a,b;} Fr;
typedef struct Block {struct Block *next;QF c[];} Block;
typedef struct {
    Block *head;
    int allocated,failed,ex,abslog,formal;
    char x[2],subst[BU+32];
    QF u,g;
    StepLog ans,*log;
} Field;
static QF K(Q k){return (QF){qpconst(k),qpconst(qi(1))};}
static QF I(int i){return K(qi(i));}
static int z(QF f){return qfok(f)&&qpzero(f.p);}
static int isconst(QF f){return qfok(f)&&!f.p.deg&&!f.d.deg;}
static int az(A p){return !p.n&&z(p.c[0]);}
static A bad(Field *s){s->failed=1;return (A){-1,NULL};}
static A allocp(Field *s,int n){
    if(s->failed||n<0||n>TD||(s->allocated+=n+1)>24576)return bad(s);
    Block *b=calloc(1,sizeof *b+(n+1)*sizeof(QF));
    if(!b)return bad(s);
    b->next=s->head;s->head=b;
    for(int i=0;i<=n;i++)b->c[i].d.c[0]=qi(1);
    return (A){n,b->c};
}
static A trim(Field *s,A a){
    if(a.n<0)return bad(s);
    for(int j=0;j<=a.n;j++)if(!qfok(a.c[j]))return bad(s);
    while(a.n&&z(a.c[a.n]))a.n--;
    return a;
}
static A mon(Field *s,int n,QF k){
    A a=allocp(s,n);if(a.n>=0)a.c[n]=k;return trim(s,a);
}
static A unit(Field *s,int n){return mon(s,n,I(1));}
static QF get(A p,int i){return i>p.n?I(0):p.c[i];}
static A sum(Field *s,A a,A b,int minus){
    if(a.n<0||b.n<0)return bad(s);
    A r=allocp(s,a.n>b.n?a.n:b.n);
    for(int j=0;j<=r.n;j++)r.c[j]=minus?qfsub(get(a,j),get(b,j)):qfadd(get(a,j),get(b,j));
    return trim(s,r);
}
static A scale(Field *s,A a,QF c){
    A r=allocp(s,a.n);
    for(int j=0;j<=r.n;j++)r.c[j]=qfmul(a.c[j],c);
    return trim(s,r);
}
static A mul(Field *s,A a,A b){
    if(a.n<0||b.n<0)return bad(s);
    if(!a.n)return scale(s,b,a.c[0]);
    if(!b.n)return scale(s,a,b.c[0]);
    A r=allocp(s,a.n+b.n);if(r.n<0)return r;
    for(int i=0;i<=a.n;i++)if(!z(a.c[i]))
        for(int j=0;j<=b.n;j++)if(!z(b.c[j]))
            r.c[i+j]=qfadd(r.c[i+j],qfmul(a.c[i],b.c[j]));
    return trim(s,r);
}
static A apow(Field *s,A a,int k){
    A r=unit(s,0);
    if(k<0||k>TD||(!k&&az(a)))return bad(s);
    while(k&&!s->failed){if(k&1)r=mul(s,r,a);k>>=1;if(k)a=mul(s,a,a);}
    return r;
}
static A quo(Field *s,A a,A b,A *rem){
    if(rem)*rem=(A){-1,NULL};
    if(a.n<0||b.n<0||az(b))return bad(s);
    A r=allocp(s,a.n),q=allocp(s,a.n<b.n?0:a.n-b.n);
    if(s->failed)return bad(s);
    memcpy(r.c,a.c,(a.n+1)*sizeof(QF));
    for(int j=a.n-b.n;j>=0;j--){
        QF v=qfdiv(r.c[j+b.n],b.c[b.n]);if(!qfok(v))return bad(s);
        q.c[j]=v;
        if(!z(v))for(int i=0;i<=b.n;i++)r.c[j+i]=qfsub(r.c[j+i],qfmul(v,b.c[i]));
    }
    r=trim(s,r);
    if(r.n<0||(!rem&&!az(r)))return bad(s);
    if(rem)*rem=r;
    return trim(s,q);
}
static A modp(Field *s,A a,A b){A r;quo(s,a,b,&r);return r;}
static A gcdp(Field *s,A a,A b){
    while(!s->failed&&!az(b)){A r=modp(s,a,b);a=b;b=r;}
    if(s->failed||a.n<0||az(a))return bad(s);
    return scale(s,a,qfdiv(I(1),a.c[a.n]));
}
static A inv(Field *s,A a,A b){
    A u=mon(s,0,I(0)),v=unit(s,0);
    a=modp(s,a,b);
    while(!s->failed&&!az(a)){
        A r,q=quo(s,b,a,&r),w=sum(s,u,mul(s,v,q),1);
        u=v;v=w;b=a;a=r;
    }
    if(s->failed||b.n||az(b))return bad(s);
    return scale(s,u,qfdiv(I(1),b.c[0]));
}
/* mode 0 is D, mode 1 partial x and mode 2 partial t. */
static A dif(Field *s,A a,int mode){
    A r=allocp(s,a.n);
    for(int i=0;i<=r.n;i++){
        if(mode!=2)r.c[i]=qfadd(r.c[i],qfder(a.c[i]));
        if(mode!=1&&i){
            int j=i-1+(!mode&&s->ex);
            QF v=qfmul(I(i),a.c[i]);
            r.c[j]=qfadd(r.c[j],mode?v:qfmul(v,s->g));
        }
    }
    return trim(s,r);
}
static int fmt(Field *s,A a,char *out,size_t cap){
    StepLog t={out,0,cap,0};char c[BU];
    if(a.n<0)return 0;
    for(int i=a.n;i>=0;i--){
        if(z(a.c[i])&&a.n)continue;
        if(!qffmt(c,sizeof c,s->x,a.c[i]))return 0;
        if(t.len)step(&t," + ");
        if(!i)step(&t,"%s",c);
        else{
            if(strcmp(c,"1"))step(&t,"(%s)*",c);
            step(&t,"t");if(i>1)step(&t,"^%d",i);
        }
    }
    return !t.full&&t.len;
}
#define FMT(a,u) fmt(s,(a),(u),sizeof(u))
#define FF(a,u) qffmt((u),sizeof(u),s->x,(a))
static int normalize(Field *s,Fr *f){
    if(s->failed||az(f->b))return 0;
    A g=gcdp(s,f->a,f->b);
    if(g.n>0){f->a=quo(s,f->a,g,NULL);f->b=quo(s,f->b,g,NULL);}
    if(s->failed||az(f->b))return 0;
    QF w=qfdiv(I(1),f->b.c[f->b.n]);
    f->a=scale(s,f->a,w);f->b=scale(s,f->b,w);
    return !s->failed;
}
static int atom(const Node *n,int i){
    return n[i].op==EXP||n[i].op==LN||(n[i].op==POWER&&n[n[i].a].op==ECON);
}
static int argument(const Node *n,int i){
    int j=n[i].op==POWER?n[i].b:n[i].a;
    return n[i].op==LN&&n[j].op==ABS?n[j].a:j;
}
/* Choose a common exponential generator, including rational multiples
   e.g. exp(3x/2), exp(-x) -> t=exp(x/2). */
static int read_extension(Field *s,const Expr *e,int var){
    const Node *n=e->nodes;int found=0;
    for(int i=1;i<=e->root;i++)if(atom(n,i)){
        QF u=qfparse(n,argument(n,i),var);
        if(!qfok(u)||isconst(u))return 0;
        int ex=n[i].op!=LN;
        if(!found){
            s->ex=ex;s->u=u;found=1;s->abslog=!ex&&n[n[i].a].op==ABS;
        }else if(ex!=s->ex)return 0;
        else if(!ex){
            if(!z(qfsub(s->u,u))||s->abslog!=(n[n[i].a].op==ABS))return 0;
        }else{
            QF k=qfdiv(u,s->u);
            if(!isconst(k)||k.p.c[0].d>TD)return 0;
            s->u=qfdiv(s->u,I((int)k.p.c[0].d));
        }
    }
    if(!found)return 0;
    s->g=qfder(s->u);if(!s->ex)s->g=qfdiv(s->g,s->u);
    return qfok(s->g)&&!z(s->g);
}
static int parse(Field *s,const Expr *e,int var,Fr *f){
    const Node *n=e->nodes;int r=e->root;
    if(!read_extension(s,e,var))return 0;
    unsigned char *use=calloc((size_t)r+1,2);
    Fr *v=calloc((size_t)r+1,sizeof *v);
    if(!use||!v){free(use);free(v);return 0;}
    unsigned char *dep=use+r+1;use[r]=1;
    for(int i=1;i<=r;i++)dep[i]=atom(n,i)||dep[n[i].a]||dep[n[i].b]||dep[n[i].c];
    for(int i=r;i>0;i--)if(use[i]&&dep[i]&&!atom(n,i))
        use[n[i].a]=use[n[i].b]=1;
    A one=unit(s,0);
    for(int i=1;i<=r&&!s->failed;i++)if(use[i]){
        int o=n[i].op,k=1;
        Fr a=v[n[i].a],b=v[n[i].b],w;
        if(!dep[i])w=(Fr){mon(s,0,qfparse(n,i,var)),one};
        else if(atom(n,i)){
            if(s->ex){
                QF c=qfdiv(qfparse(n,argument(n,i),var),s->u);
                if(!isconst(c)||!qsmall(c.p.c[0],&k)||!k){bad(s);break;}
            }
            w=(Fr){k>=0?unit(s,k):one,k<0?unit(s,-k):one};
        }else if(o==NEG)w=(Fr){scale(s,a.a,I(-1)),a.b};
        else if(o==POWER){
            if(!qsmall(qnumber(n,n[i].b),&k)){bad(s);break;}
            w=(Fr){apow(s,k<0?a.b:a.a,abs(k)),apow(s,k<0?a.a:a.b,abs(k))};
        }else if(o==MUL||o==DIV)
            w=(Fr){mul(s,a.a,o==MUL?b.a:b.b),mul(s,a.b,o==MUL?b.b:b.a)};
        else if(o==ADD||o==SUB)
            w=(Fr){sum(s,mul(s,a.a,b.b),mul(s,b.a,a.b),o==SUB),mul(s,a.b,b.b)};
        else {bad(s);break;}
        if(az(w.b)||(w.b.n>=4&&!normalize(s,&w))){bad(s);break;}
        v[i]=w;
    }
    *f=v[r];free(v);free(use);
    return !s->failed&&normalize(s,f);
}
static void plus(Field *s){if(s->ans.len)step(&s->ans," + ");}
static int term(Field *s,int k,QF c){
    if(z(c))return 1;
    char a[BU];if(!FF(c,a))return 0;
    plus(s);
    if(strcmp(a,"1"))step(&s->ans,"(%s)*",a);
    if(k==1)step(&s->ans,"t");
    else step(&s->ans,k<0?"t^(%d)":"t^%d",k);
    return !s->ans.full;
}
static int exponential(Field *s,int k,QF h){
    if(z(h))return 1;
    QF y,m=qfmul(I(k),s->g);
    char a[BU],b[BU];if(!FF(h,a)||!FF(m,b))return 0;
    step(s->log,"\n比较 t^(%d) 的系数。D(y t^k) = (y' + k g y)t^k，故 y' + (%s)y = %s。\n",k,b,a);
    int r=rde_solve(m,h,&y,s->x,s->log);
    if(r<0){
        step(s->log,"Liouville 定理要求初等积分可写成有理函数的导数加常系数对数导数之和。"
          "在 t = %s 展开，对数导数不贡献该幂次，D 又保持幂次，故此有理微分方程必有解。矛盾。\n",k>0?"∞":"0");
        return -1;
    }
    return r&&term(s,k,y);
}
static int special(Field *s,A *n,A *b){
    int m=0;while(m<b->n&&z(b->c[m]))m++;
    if(!m)return 1;
    A p=unit(s,m),v=quo(s,*b,p,NULL),c=modp(s,mul(s,*n,inv(s,v,p)),p);
    *n=quo(s,sum(s,*n,mul(s,c,v),1),p,NULL);*b=v;
    char a[RESLEN],d[RESLEN],e[RESLEN];
    if(s->failed||!FMT(v,a)||!FMT(c,d)||!FMT(*n,e))return 0;
    step(s->log,"\n分离特殊因子 t^%d。令 V = %s。求 C ≡ N/V (mod t^%d) 得 %s。\n"
       "因此 N/B = (%s)/t^%d + (%s)/(%s)。\n",m,a,m,d,d,m,e,a);
    for(int i=0;i<=c.n;i++){int r=exponential(s,i-m,c.c[i]);if(r!=1)return r;}
    return 1;
}
/* Remove one pole order at a time. w=gcd(B,B_t), S=B/w, U=gcd(w,S).
   B*D(Y/w)=S*DY-M*Y, M=S*Dw/w. */
static int hermite(Field *s,A *n,A *b){
    char a[RESLEN],d[RESLEN],e[RESLEN],f[RESLEN],h[RESLEN];
    while(b->n>1&&!s->failed&&!az(*n)){
        A w=gcdp(s,*b,dif(s,*b,2));if(w.n<=0)break;
        A v=quo(s,*b,w,NULL),u=gcdp(s,w,v);
        if(u.n<=0)return 0;
        A m=quo(s,mul(s,dif(s,w,0),v),w,NULL);
        A y=modp(s,mul(s,scale(s,*n,I(-1)),inv(s,m,u)),u);
        A num=sum(s,mul(s,dif(s,y,0),v),mul(s,m,y),1);
        *n=quo(s,sum(s,*n,num,1),u,NULL);*b=quo(s,*b,u,NULL);
        if(s->failed||!FMT(w,a)||!FMT(v,d)||!FMT(u,e)||!FMT(m,f)||!FMT(y,h))return 0;
        step(s->log,"\nHermite 降阶。w = gcd(B, ∂B/∂t) = %s，S = B/w = %s。\n"
              "U = gcd(w,S) = %s，M = S·Dw/w = %s。\n"
              "由 B·D(Y/w) = S·DY − M·Y，取 Y ≡ −N/M (mod U) = %s。\n",a,d,e,f,h);
        if(!az(y)){plus(s);step(&s->ans,"(%s)/(%s)",h,a);}
        if(!FMT(*n,a)||!FMT(*b,d)||!FMT(num,e))return 0;
        step(s->log,"验算 B·D(Y/w) = %s。扣除此导数并约去 U，剩下 (%s)/(%s)。\n",e,a,d);
    }
    return !s->failed&&!s->ans.full;
}
/* tr(H) in Q(x)[t]/(B) via the Newton sums. */
static QF trace(A h,A b){
    QF p[TD+1],r=I(0);p[0]=I(b.n);
    for(int j=0;j<=h.n;j++){
        if(j){
            p[j]=qfmul(I(-j),b.c[b.n-j]);
            for(int k=1;k<j;k++)p[j]=qfsub(p[j],qfmul(b.c[b.n-k],p[j-k]));
        }
        r=qfadd(r,qfmul(h.c[j],p[j]));
    }
    return r;
}
static int residues(Field *s,A n,A b,QF *base){
    if(!b.n||az(n))return 1;
    char a[RESLEN],d[RESLEN],e[RESLEN],f[RESLEN],c[BU];
    A db=dif(s,b,0),h=modp(s,mul(s,n,inv(s,db,b)),b);
    A check=modp(s,sum(s,mul(s,db,h),n,1),b);
    if(s->failed||!az(check)||!FMT(b,a)||!FMT(db,d)||!FMT(h,e))return 0;
    step(s->log,"\n检验单极点的留数。B = %s，DB = %s。\n"
        "在模 B 的多项式环内求 H ≡ N/(DB)，得 H = %s。检验 (H·DB − N) mod B = 0。\n"
        "若 B(α) = 0，则 α' = −B_%s(α)/B_t(α)，留数是 H(α)。\n",a,d,e,s->x);
    A u=mul(s,dif(s,h,1),dif(s,b,2)),v=mul(s,dif(s,h,2),dif(s,b,1));
    A r=modp(s,sum(s,u,v,1),b);
    if(s->failed||!FMT(r,f))return 0;
    step(s->log,"留数的导数乘 B_t 后，余式 (H_%s B_t − H_t B_%s) mod B = %s。\n",s->x,s->x,f);
    if(!az(r)){
        step(s->log,"余式非零，B 无重根，故至少一个留数非常数。"
          "按 Liouville 定理，初等原函数的导数可分为有理函数的导数及常系数对数导数。"
          "正规极点上前者有极点时至少为二阶，后者的一阶留数只能是常数。"
          "降阶后的式子只有单极点，出现非常数留数即排除初等原函数。\n");
        return -1;
    }
    step(s->log,"余式为零，各留数都是常数。对每个根 α 取 H(α)·Log(t−α)，"
        "其导数 H(α)·(Dt−α')/(t−α) 恢复对应单极点。\n");
    QF tr=trace(h,b);
    if(!isconst(tr)||!FF(tr,c))return 0;
    if(s->ex){
        *base=qfsub(*base,qfmul(s->g,tr));
        if(!qfok(*base)||!FF(*base,d))return 0;
        step(s->log,"用 Newton 和求 Σ H(α) = %s。因 Dt = g t，对数导数还产生多项式项 g Σ H(α)。"
            "从常数项扣去它后得到 %s。\n",c,d);
    }else step(s->log,"Dt 不含 t，这些对数导数在 t 无穷远处趋零，故严格还原真分式。\n");
    if(!h.n){
        if(!isconst(h.c[0]))return 0;
        plus(s);if(strcmp(e,"1"))step(&s->ans,"(%s)*",e);
        step(&s->ans,"ln(abs(%s))",a);
        step(s->log,"所有根留数相同，合并为 (%s)·ln|%s|。\n",e,a);
    }else if(b.n==2){
        QF m=qfdiv(b.c[1],I(-2)),j=h.c[1];
        QF beta=qfadd(h.c[0],qfmul(m,j)),k=qfmul(qfmul(j,j),qfsub(qfmul(m,m),b.c[0]));
        A w=sum(s,scale(s,unit(s,1),j),mon(s,0,qfmul(m,j)),1);
        if(!isconst(beta)||!isconst(k)||z(k)||!FMT(w,d)||!FF(beta,c)||!FF(k,f))return 0;
        step(s->log,"合并二次因子的根。令 w = %s，两个留数为 β ± √k，其中 β = %s，k = %s。\n",d,c,f);
        if(!z(beta)){plus(s);step(&s->ans,"(%s)*ln(abs(%s))",c,a);}
        plus(s);
        if(k.p.c[0].n>0){
            step(&s->ans,"sqrt(%s)*ln(abs(((%s)-sqrt(%s))/((%s)+sqrt(%s))))",f,d,f,d,f);
            step(s->log,"k > 0，两个对数的差合为 √k·ln|(w−√k)/(w+√k)|。\n");
        }else{
            qfmt(f,sizeof f,qneg(k.p.c[0]));
            if(qeq(k.p.c[0],qfrac(-1,4))){
                A arg=scale(s,w,I(-2));
                if(!FMT(arg,d))return 0;
                step(&s->ans,"atan(%s)",d);
            }else step(&s->ans,"(-2*sqrt(%s))*atan((%s)/sqrt(%s))",f,d,f);
            step(s->log,"k < 0，把共轭对数差写成 −2√(−k)·atan(w/√(−k))，只相差积分常数。\n");
        }
    }else{
        s->formal=1;plus(s);
        step(&s->ans,"Σ_{α : B(α)=0} H(α)·Log(t−α)  [B(t)=%s, H(t)=%s]",a,e);
        step(s->log,"保留对 B 的 %d 个相异代数根的有限和。Log 在各个无奇点的局部选择连续分支。"
            "上述整除关系逐根验证了和的导数，无须估算根。\n",b.n);
    }
    return !s->ans.full;
}
static int polynomial(Field *s,A p){
    for(int k=p.n;k>0;k--){
        QF h=p.c[k];if(z(h))continue;
        if(s->ex){
            int r=exponential(s,k,h);if(r!=1)return r;
        }else{
            char a[BU],b[BU],d[BU];QF y;Q c;
            if(!FF(h,a))return 0;
            step(s->log,"\n比较 t^%d 的系数 %s。D(y t^%d + c t^%d/%d) 的该项系数为 y' + c g。\n",
                k,a,k,k+1,k+1);
            int r=logcoef(h,s->g,&y,&c,s->x,s->log);
            if(r<0)step(s->log,"Liouville 定理中对数导数在 t = ∞ 不含正幂。"
                "有理部分的多项式次数至多比目标高一阶，否则其次高项要求 g 为有理函数的导数，"
                "与 U'/U 有非零简单留数矛盾。因此这一层系数方程无解即可排除初等原函数。\n");
            if(r!=1)return r;
            if(!term(s,k+1,K(qdiv(c,qi(k+1))))||!term(s,k,y))return 0;
            QF delta=qfmul(I(k),qfmul(y,s->g));
            p.c[k-1]=qfsub(p.c[k-1],delta);
            if(!FF(delta,b)||!FF(p.c[k-1],d))return 0;
            step(s->log,"由乘积法则，从 t^%d 的系数减去 %d·y·g = %s，剩余 %s。\n",k-1,k,b,d);
        }
    }
    if(!z(p.c[0])){
        char a[BU],b[RESLEN];
        if(!FF(p.c[0],a))return 0;
        step(s->log,"\n回到有理函数域，计算 ∫(%s) d%s。\n",a,s->x);
        int r=rat_integrate(p.c[0],s->x,b,sizeof b,s->log);if(!r)return 0;
        if(r==2)s->formal=1;
        plus(s);step(&s->ans,"(%s)",b);
    }
    return !s->ans.full;
}
static int tower_solve(Field *s,Fr f,char *out,size_t cap){
    char a[RESLEN],b[RESLEN],c[RESLEN],d[BU],u[BU];
    if(!FF(s->u,u)||!FF(s->g,d)||!FMT(f.a,a)||!FMT(f.b,b))return 0;
    snprintf(s->subst,sizeof s->subst,s->ex?"exp(%s)":s->abslog?"ln(abs(%s))":"ln(%s)",u);
    step(s->log,"建立微分域 Q(%s)(t)。U = %s，t = %s，g = %s = %s，Dt = %s。\n"
          "U 是非常数有理函数，t 对有理函数域超越，可以按 t 比较系数。\n"
          "通分、约分并把分母首项系数化为 1，得到 (%s)/(%s)。\n",
          s->x,u,s->subst,s->ex?"U'":"U'/U",d,s->ex?"g·t":"g",a,b);
    A n,p=quo(s,f.a,f.b,&n);
    if(s->failed||!FMT(p,c)||!FMT(n,a))return 0;
    step(s->log,"作关于 t 的多项式除法。商 P = %s，真分式 N/B = (%s)/(%s)。\n",c,a,b);
    int r;
    if(s->ex&&(r=special(s,&n,&f.b))!=1)return r;
    if(!hermite(s,&n,&f.b))return 0;
    if((r=residues(s,n,f.b,&p.c[0]))!=1)return r;
    if((r=polynomial(s,p))!=1)return r;
    if(!s->ans.len)step(&s->ans,"0");
    if(s->ans.full||s->failed)return 0;
    step(s->log,"\n合并各项得到 %s。\n把 t 换回 %s。\n",s->ans.buf,s->subst);
    if(s->formal){
        int len=snprintf(out,cap,"%s    (t = %s)",s->ans.buf,s->subst);
        return len>0&&(size_t)len<cap?2:0;
    }
    size_t len=0,ns=strlen(s->subst);const char *v=s->ans.buf;
    for(size_t i=0;v[i];i++){
        if(v[i]=='t'&&(!i||!isalpha((unsigned char)v[i-1]))&&!isalpha((unsigned char)v[i+1])){
            if(len+ns>=cap)return 0;
            memcpy(out+len,s->subst,ns);len+=ns;
        }else{
            if(len+1>=cap)return 0;
            out[len++]=v[i];
        }
    }
    out[len]=0;return 1;
}
int tower_integrate(const Expr *e,int var,char *out,size_t cap,StepLog *log){
    if(!out||!cap||!e||var<0||var>2)return 0;
    *out=0;
    if(expr_vars(e)&~(1<<var))return 0;
    Field s={0};Fr f;StepLog old=log?*log:(StepLog){0};
    s.log=log;s.x[0]=(char)('x'+var);s.ans.buf=calloc(RESLEN,1);s.ans.cap=RESLEN;
    if(!s.ans.buf)return 0;
    int r=parse(&s,e,var,&f)?tower_solve(&s,f,out,cap):0;
    if(s.failed)r=0;
    while(s.head){Block *b=s.head;s.head=b->next;free(b);}
    free(s.ans.buf);
    if(r!=1&&r!=2)*out=0;
    if(!r&&log){*log=old;if(log->buf&&log->len<log->cap)log->buf[log->len]=0;}
    return r;
}
