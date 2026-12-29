/* Polynomial ansatz for P exp(Q), P sin(T), P cos(T), and their products.
   A polynomial denominator D is allowed when the differentiated ansatz
   matches the original numerator after multiplication by D^2. */
#define XP_POLY 32
#define XP_PHASE 16
#define XP_DEN 12
#define XP_SZ (XP_POLY+XP_PHASE+XP_DEN+2)
typedef struct {
    int num,den,expo,angle,trig;
} XpTerms;
static int xp_collect(Sym *s,int k,int denominator,XpTerms *f)
{
    const Node *a=s->t+k;
    if (!k || s->limit) return 0;
    if (a->op==MUL || a->op==DIV)
        return xp_collect(s,a->a,denominator,f) &&
               xp_collect(s,a->b,denominator^(a->op==DIV),f);
    if (a->op==NEG) {
        f->num=neg(s,f->num);
        return f->num && xp_collect(s,a->a,denominator,f);
    }
    if (!independent(s,k)) {
        int phase=int_exp_arg(s,k);
        if (phase) {
            if (denominator) phase=neg(s,phase);
            f->expo=f->expo?add(s,f->expo,phase):phase;
            return !!f->expo;
        }
        if (!denominator && (a->op==SIN || a->op==COS)) {
            if (f->angle) return 0;
            f->angle=a->a;f->trig=a->op;
            return 1;
        }
    }
    if (denominator) return (f->den=mul(s,f->den,k))!=0;
    return (f->num=mul(s,f->num,k))!=0;
}
static int xp_poly(Sym *s,const long double *p,int d)
{
    int result=s->zero;
    for (int i=d;i>=0;i--)if(p[i]) {
        double a=(double)p[i];
        if (!isfinite(a)||!a) return 0;
        int c=int_fraction_number(s,fabs(a));
        int term=mul(s,c,power(s,s->v,num(s,i)));
        result=bi(s,a<0?SUB:ADD,result,term);
    }
    return result;
}

/* From (A sin(T) + B cos(T)) exp(Q) / D, collect terms after applying
   the product and quotient rules. U = D Q' - D', V = D T'. */
static int xp_match(Sym *s,const XpTerms *term,const double *p,int np,
                    const double *d,int nd,const double *q,int nq,
                    const double *t,int nt)
{
    long double a[XP_SZ]={0},b[XP_SZ]={0},u[XP_SZ]={0},v[XP_SZ]={0};
    long double x[XP_SZ]={0},y[XP_SZ]={0};
    long double ax[XP_SZ]={0},ay[XP_SZ]={0};
    int trig=term->trig,phase=nq>nt?nq:nt,high=nd+phase-1,degree=np-phase+1;
    int gaussian=!trig && !nd && nq==2;
    int wave=!term->expo && !nd && nt==2;
    if (phase<1 || degree<0) return 0;
    for (int j=0;j<=nd;j++) {
        if (j)u[j-1]-=(long double)j*d[j];
        for (int i=1;i<=nq;i++) u[j+i-1]+=(long double)d[j]*i*q[i];
        for (int i=1;i<=nt;i++) v[j+i-1]+=(long double)d[j]*i*t[i];
        for (int i=0;i<=np;i++) {
            long double val=(long double)p[i]*d[j];
            if (trig==COS){ y[j+i]+=val;ay[j+i]+=fabsl(val); }
            else { x[j+i]+=val;ax[j+i]+=fabsl(val); }
        }
    }
    long double scale=fmaxl(fabsl(u[high]),fabsl(v[high]));
    if (!scale || !isfinite(scale))return 0;
    long double m=u[high]/scale,r=v[high]/scale,det=m*m+r*r;
    if (!isfinite(det)||!det)return 0;
    /* Solve a triangular system, starting at the highest unmatched power.
       Round each coefficient to the precision used by symbolic constants
       before the descending substitution, so residuals include rounding. */
    for (int j=degree;j>=0;j--) {
        int pivot=j+high;
        long double X=x[pivot]/scale,Y=y[pivot]/scale;
        a[j]=(double)((m*X+r*Y)/det);
        b[j]=(double)((m*Y-r*X)/det);
        if (!isfinite(a[j])||!isfinite(b[j]))return 0;
        for (int i=0;i<=high;i++) {
            int k=i+j;
            x[k]-=u[i]*a[j]-v[i]*b[j];
            y[k]-=u[i]*b[j]+v[i]*a[j];
            ax[k]+=fabsl(u[i]*a[j])+fabsl(v[i]*b[j]);
            ay[k]+=fabsl(u[i]*b[j])+fabsl(v[i]*a[j]);
        }
        if (j)for (int i=0;i<=nd;i++) {
            int k=i+j-1;
            long double w=(long double)d[i]*j;
            x[k]-=w*a[j];y[k]-=w*b[j];
            ax[k]+=fabsl(w*a[j]);ay[k]+=fabsl(w*b[j]);
        }
    }
    for (int i=0;i<=np+nd;i++) {
        if (!isfinite(x[i])||!isfinite(y[i])||!isfinite(ax[i])||!isfinite(ay[i]))return 0;
        if ((!i && (gaussian||wave)))continue;
        if (fabsl(x[i])>2e-14L*ax[i]||fabsl(y[i])>2e-14L*ay[i])return 0;
    }
    int A=xp_poly(s,a,degree),B=xp_poly(s,b,degree);
    if(!A||!B)return 0;
    int base=A;
    if(trig)base=add(s,mul(s,A,un(s,SIN,term->angle)),mul(s,B,un(s,COS,term->angle)));
    int factor=term->expo?un(s,EXP,term->expo):s->one;
    int result=quot(s,mul(s,factor,base),term->den);
    if(!result)return 0;
    int_trace(s,"待定系数法  取 P = %s，D = %s，先处理 P/D 的多项式系数。",term->num,term->den,0);
    if(term->expo)int_trace(s,"  指数相位 Q = %s。",term->expo,0,0);
    else explanation(s,"  令 Q = 0。");
    if(!trig) {
        explanation(s,"设原函数的第一部分为 A exp(Q)/D。求导再乘以 D²，得到 D A' + (D Q' - D') A。");
        explanation(s,"从最高次幂往下比较它与 D P 的系数，逐个得到 A 的系数。");
    } else {
        int_trace(s,"  三角相位 T = %s。",term->angle,0,0);
        explanation(s,"设第一部分为 exp(Q) [A sin(T) + B cos(T)] / D，记 U = D Q' - D'，V = D T'。");
        explanation(s,"求导并乘以 D²，正弦系数为 D A' + U A - V B，余弦系数为 D B' + U B + V A。");
        explanation(s,"从最高次幂往下匹配两组系数，目标分别为 %s。",trig==SIN?"D P 和 0":"0 和 D P");
    }
    for(int j=degree;j>=0;j--) {
        if(!trig)explanation(s,"  比较 %c^%d 项，A 的 %d 次系数为 %.14g。",'x'+s->var,j+high,j,(double)a[j]);
        else explanation(s,"  比较 %c^%d 项，A、B 的 %d 次系数分别为 %.14g、%.14g。",'x'+s->var,j+high,j,(double)a[j],(double)b[j]);
    }
    int_trace(s,trig?"代回得到 A = %s，B = %s。":"代回得到 A = %s。",A,B,0);
    if (gaussian || wave) {
        long double residual[2]={x[0]/d[0]/d[0],y[0]/d[0]/d[0]};
        for (int i=0;i<(gaussian?1:2);i++)if(residual[i]) {
            double c=(double)residual[i];
            if (!isfinite(c)||!c) return 0;
            explanation(s,"还剩 (%.14g) %s，单独对它积分。",c,gaussian?"exp(Q)":i?"cos(T)":"sin(T)");
            int rest=gaussian?extra_gauss(s,term->expo):extra_wave(s,i?COS:SIN,term->angle);
            if(!rest)return 0;
            result=add(s,result,mul(s,int_fraction_number(s,c),rest));
        }
    } else explanation(s,"逐项核对后没有剩余项。");
    return result;
}

/* A lone repeated linear pole can leave an Ei term. Shift the origin
   to h, expand P(t+h)/D(t+h) as a Laurent polynomial and match powers
   of t by solving from both ends up to the coefficient of t^-1. */
static int xp_laurent(Sym *s,const XpTerms *f,const double *p,int np,
                      const double *d,int nd,const double *q)
{
    if(nd<1||!q[1])return 0;
    double h=-d[nd-1]/d[nd]/nd;
    if(!isfinite(h))return 0;
    long double test=d[nd];
    for(int i=nd;i>0;i--){
        test*=-(long double)h*i/(nd-i+1);
        if(!isfinite(test)||fabsl(test-d[i-1])>4e-15L*fabs(d[i-1]))return 0;
    }
    long double a[XP_SZ]={0},c[XP_SZ]={0};
    for(int i=np;i>=0;i--){
        for(int j=np-i;j>0;j--)a[j]=a[j-1]+h*a[j];
        a[0]=a[0]*h+p[i];
    }
    for(int i=0;i<=np;i++){
        a[i]/=d[nd];
        if(!isfinite(a[i]))return 0;
    }
    for(int i=np;i>=nd;i--)c[i]=(double)((a[i]-(i-nd+1)*c[i+1])/q[1]);
    for(int i=0;i<nd-1;i++)c[i+1]=(double)((a[i]-q[1]*c[i])/(i-nd+1));
    double residue=(double)(a[nd-1]-q[1]*c[nd-1]);
    if(!residue||!isfinite(residue))return 0;
    for(int i=0;i<=np||i<nd;i++){
        long double reconstructed=q[1]*c[i]+(i-nd+1)*c[i+1];
        if(i==nd-1)reconstructed+=residue;
        long double mag=fabsl(q[1]*c[i])+fabsl((i-nd+1)*c[i+1])+fabsl(a[i]);
        if(!isfinite(reconstructed)||!isfinite(mag)||
            fabsl(reconstructed-a[i])>2e-14L*mag)return 0;
    }
    int t=sub(s,s->v,num(s,h)),R=s->zero;
    int shift=add(s,num(s,q[0]),mul(s,num(s,q[1]),num(s,h)));
    if(!t||!shift)return 0;
    for(int i=0;i<=np||i<nd;i++)if(c[i]) {
        int u=int_fraction_number(s,(double)fabsl(c[i]));
        int term=mul(s,u,power(s,t,num(s,i-nd)));
        R=bi(s,c[i]<0?SUB:ADD,R,term);
    }
    if(!R)return 0;
    int weight=exact(s,shift,0)?s->one:un(s,EXP,shift);
    if(!weight||exact(s,weight,0))return 0;
    int ei=un(s,EIINT,mul(s,num(s,q[1]),t));
    int rest=mul(s,mul(s,int_fraction_number(s,residue),weight),ei);
    if(!rest)return 0;
    int_trace(s,"待定系数法  换元 t = %s，指数 Q = %s。",t,f->expo,0);
    explanation(s,"  分母变为 (%.15g) t^%d。展开分子后，在每个幂次比较 Q' R + R' 与原有理因子。",d[nd],nd);
    explanation(s,"  设 R 为有限个正负幂之和。t^j 的系数为 (%.15g) c_j + (j+1)c_(j+1)。",q[1]);
    for(int i=0;i<=np||i<nd;i++)if(c[i])
        explanation(s,"    c_(%d) = %.15g",i-nd,(double)c[i]);
    int_trace(s,"  由此得到 R = %s。",R,0,0);
    explanation(s,"  余下 (%.15g) exp(Q)/t。把 exp(Q) 中的常数因子提出，使用 d Ei(a t)/dt = exp(a t)/t。",residue);
    int_trace(s,"  这一项的原函数为 %s。与 R exp(Q) 相加。",rest,0,0);
    return add(s,mul(s,R,un(s,EXP,f->expo)),rest);
}
static int expoly(Sym *s,int k)
{
    XpTerms f={s->one,s->one,0,0,0};
    Sym old=*s;
    StepLog saved={0};
    if (s->log)saved=*s->log;
    double p[XP_POLY+1],d[XP_DEN+1],q[XP_PHASE+1]={0},t[XP_PHASE+1]={0};
    int res=0;
    if(xp_collect(s,k,0,&f) && (f.expo||f.angle)) {
        int np=coefficients(s->t,f.num,s->var,p,XP_POLY,NULL);
        int nd=coefficients(s->t,f.den,s->var,d,XP_DEN,NULL);
        int nq=f.expo?coefficients(s->t,f.expo,s->var,q,XP_PHASE,NULL):0;
        int nt=f.angle?coefficients(s->t,f.angle,s->var,t,XP_PHASE,NULL):0;
        if(np>=0&&nd>=0&&nq>=0&&nt>=0&&d[nd]&&(np||nd)){
            res=xp_match(s,&f,p,np,d,nd,q,nq,t,nt);
            if(!res&&!s->limit&&nd>0&&nq==1&&!f.trig)
                res=xp_laurent(s,&f,p,np,d,nd,q);
        }
    }
    if(res&&!s->limit)return res;
    *s=old;
    if(s->log){
        *s->log=saved;
        if(saved.buf&&saved.len<saved.cap)saved.buf[saved.len]=0;
    }
    return 0;
}
#undef XP_POLY
#undef XP_PHASE
#undef XP_DEN
#undef XP_SZ
