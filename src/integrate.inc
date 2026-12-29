/* Rule-based real antiderivatives. Every returned expression denotes a
 * primitive on each regular interval. The caller appends the constant once.
 * A failed pattern must not contribute misleading text to the explanation. */
static void int_trace(Sym *s,const char *fmt,int i,int j,int k)
{
    char a[1100]="",b[1100]="",c[1100]="";
    if (!s->log || s->log->full) return;
    if (i) describe(s,i,a,sizeof a);
    if (j) describe(s,j,b,sizeof b);
    if (k) describe(s,k,c,sizeof c);
    explanation(s,fmt,a,b,c);
}
static void int_swap(Sym *s,int u,int m,int res)
{
    if (!s->log || s->log->full || !u || !m || !res) return;
    if (s->t[u].op!=X+s->var) {
        char arg[300],coef[300];
        describe(s,u,arg,sizeof arg); describe(s,m,coef,sizeof coef);
        Sym local=*s;
        local.log=NULL;
        int du=diff(&local,u);
        char d[300];
        if (du && !local.limit) {
            describe(&local,du,d,sizeof d);
            explanation(s,"换元  令 u = %s，du = (%s) d%c。",arg,d,'x'+s->var);
        } else explanation(s,"换元  令 u = %s。",arg);
        explanation(s,"将余下因子与 d%c 合并为 (%s) du。",'x'+s->var,coef);
    }
}
/* Extract scalar factors without cancelling any variable-dependent sums. */
static int factor(Sym *s,int k,int *rest)
{
    const Node *n=s->t+k;
    int c;
    if (independent(s,k)) { *rest=s->one; return k; }
    if (n->op==NEG) return neg(s,factor(s,n->a,rest));
    if (n->op==MUL) {
        if (independent(s,n->a)) {
            c=factor(s,n->b,rest); return mul(s,n->a,c);
        }
        if (independent(s,n->b)) {
            c=factor(s,n->a,rest); return mul(s,n->b,c);
        }
    }
    if (n->op==DIV && independent(s,n->b)) {
        c=factor(s,n->a,rest); return quot(s,c,n->b);
    }
    *rest=k;
    return s->one;
}
/* Return the constant multiplier m such that f = m * d(g)/dx. */
static int scale(Sym *s,int f,int g)
{
    int dg=diff(s,g),r1,r2,c1,c2;
    if (!dg || exact(s,dg,0)) return 0;
    if (same(s,f,dg)) return s->one;
    c1=factor(s,f,&r1); c2=factor(s,dg,&r2);
    if (same(s,r1,r2)) return quot(s,c1,c2);
    /* A derivative and a prefactor may differ by expansion or ordering.
       Only accept an exact coefficient identity in the working precision. */
    {
        double p[25],q[25];
        int d=coefficients(s->t,f,s->var,p,24,NULL);
        if (d>=0 && coefficients(s->t,dg,s->var,q,24,NULL)==d && q[d]) {
            int i;
            double t=p[d]/q[d];
            if (!isfinite(t) || !t) return 0;
            for (i=0;i<=d;++i) if (p[i]!=t*q[i]) return 0;
            return quot(s,num(s,p[d]),num(s,q[d]));
        }
    }
    return 0;
}
static int monomial(Sym *s,int u,int b)
{
    int m;
    if (!independent(s,b)) return 0;
    if (exact(s,b,-1)) return lnabs(s,u);
    m=add(s,b,s->one);
    return quot(s,power(s,u,m),m);
}
static int inv_basic(Sym *s,int k,int *arg)
{
    const Node *n=s->t+k;
    int u=n->a;
    *arg=u;
    switch(n->op) {
    case SIN: return lnabs(s,un(s,TAN,quot(s,u,s->two)));
    case COS: return lnabs(s,add(s,quot(s,s->one,k),un(s,TAN,u)));
    case TAN: return lnabs(s,un(s,SIN,u));
    case COT: return neg(s,lnabs(s,un(s,COS,u)));
    case EXP: return neg(s,un(s,EXP,neg(s,u)));
    default: return 0;
    }
}
/* Primitive with respect to the argument u, before applying substitution. */
static int primitive(Sym *s,int k,int *arg)
{
    const Node *n=s->t+k;
    int u=n->a,b=n->b,op=n->op,res;
    *arg=u;
    switch(op) {
    case POWER:
        if (exact(s,b,-1)) {
            res=inv_basic(s,u,arg);
            if (res) return res;
            *arg=u;
        }
        if (exact(s,b,2) && (s->t[u].op==SIN || s->t[u].op==COS)) {
            *arg=s->t[u].a;
            res=quot(s,un(s,SIN,mul(s,s->two,*arg)),num(s,4));
            return bi(s,s->t[u].op==SIN ? SUB : ADD,quot(s,*arg,s->two),res);
        }
        if (independent(s,u) && !independent(s,b)) {
            *arg=b;
            if (exact(s,u,1)) return b;
            return quot(s,k,un(s,LN,u));
        }
        return monomial(s,u,b);
    case SIN: return neg(s,un(s,COS,u));
    case COS: return un(s,SIN,u);
    case TAN: return neg(s,lnabs(s,un(s,COS,u)));
    case COT: return lnabs(s,un(s,SIN,u));
    case ASIN: case ACOS:
        return bi(s,op==ASIN?ADD:SUB,mul(s,u,k),un(s,SQRT,sub(s,s->one,sq(s,u))));
    case ATAN: return sub(s,mul(s,u,k),quot(s,un(s,LN,add(s,s->one,sq(s,u))),s->two));
    case SINH: return un(s,COSH,u);
    case COSH: return un(s,SINH,u);
    case TANH: return un(s,LN,un(s,COSH,u));
    case EXP: return k;
    case LN:
        if (s->t[u].op==ABS) *arg=s->t[u].a;
        return sub(s,mul(s,*arg,k),*arg);
    case LOG10: case LOG2:
        return sub(s,mul(s,u,k),quot(s,u,un(s,LN,num(s,op==LOG10?10:2))));
    case SQRT: return quot(s,mul(s,mul(s,s->two,u),k),num(s,3));
    case CBRT: return quot(s,mul(s,mul(s,num(s,3),u),k),num(s,4));
    case ABS: return quot(s,mul(s,u,k),s->two);
    case RAD: case DEG: return quot(s,mul(s,u,k),s->two);
    case ERF: case ERFC:
        return bi(s,op==ERF ? ADD:SUB,mul(s,u,k),
                  quot(s,un(s,EXP,neg(s,sq(s,u))),un(s,SQRT,s->pi)));
    case SINEINT: return add(s,mul(s,u,k),un(s,COS,u));
    case EIINT: return sub(s,mul(s,u,k),un(s,EXP,u));
    case CIINT: return sub(s,mul(s,u,k),un(s,SIN,u));
    case ERFI: return sub(s,mul(s,u,k),quot(s,un(s,EXP,sq(s,u)),un(s,SQRT,s->pi)));
    case FRESNEL_S: case FRESNEL_C: {
        int phase=quot(s,mul(s,s->pi,sq(s,u)),s->two);
        return bi(s,op==FRESNEL_S?ADD:SUB,mul(s,u,k),
            quot(s,un(s,op==FRESNEL_S?COS:SIN,phase),s->pi));
    }
    case DILOG: {
        int arg1=sub(s,s->one,u);
        return sub(s,sub(s,mul(s,u,k),mul(s,arg1,un(s,LN,arg1))),u);
    }
    case ATANINT:
        return add(s,mul(s,u,sub(s,k,un(s,ATAN,u))),
                   quot(s,un(s,LN,add(s,s->one,sq(s,u))),s->two));
    default: return 0;
    }
}
static int substitution(Sym *s,int factor_k,int k)
{
    int u=0,res=primitive(s,k,&u),m;
    if (!res || !u) return 0;
    m=scale(s,factor_k,u);
    if (m && s->log) {
        int_swap(s,u,m,res);
        if (s->t[k].op==LN || s->t[k].op==LOG10 || s->t[k].op==LOG2)
            explanation(s,"对数的分部积分  取对数项为第一因子，第二因子为 1，使用 ∫a db = ab - ∫b da。");
        else if (s->t[k].op==POWER && exact(s,s->t[k].b,2) &&
                (s->t[s->t[k].a].op==SIN || s->t[s->t[k].a].op==COS))
            explanation(s,"降幂  用 %s 改写平方项，再逐项积分。",
                        s->t[s->t[k].a].op==SIN?"sin²u = (1-cos(2u))/2":"cos²u = (1+cos(2u))/2");
        else if (s->t[k].op==POWER && !independent(s,s->t[k].a))
            explanation(s,"幂函数  n ≠ -1 时 ∫u^n du = u^(n+1)/(n+1)，n = -1 时为 ln|u|。");
        if (s->t[k].op==POWER && s->t[s->t[k].b].mask && independent(s,s->t[k].b))
            int_trace(s,"参数条件  假设指数 %s ≠ -1。若指数恰为 -1，则改用 ln|u| 并乘相同换元系数。",s->t[k].b,0,0);
        int_trace(s,"基本原函数  对 %s 按内层变量积分，得到 %s，再乘换元系数 %s。",k,res,m);
    }
    return mul(s,m,res);
}
static int poly_sum(Sym *s,const double *c,int d,int integrate_terms);
static int int_fraction_number(Sym *s,double a);
static int int_root(Sym *s,double x)
{
    if (x<0 || !isfinite(x)) return 0;
    double w=sqrt(x);
    return (w==floor(w) && w*w==x)?num(s,w):un(s,SQRT,int_fraction_number(s,x));
}
/* Divide P by Q, then split the residual over a quadratic into a multiple
 * of Q'/Q and a constant over Q. Coefficients here must all be numeric. */
static int rational(Sym *s,int a,int b)
{
    double c[3],p[25]={0},q[25]={0};
    int d=coefficients(s->t,b,s->var,c,2,NULL),res=s->zero,r;
    if (d<1) return 0;
    int_trace(s,"有理式  分子 P = %s，分母 Q = %s。",a,b,0);
    if (independent(s,a)) r=a;
    else {
        int n=coefficients(s->t,a,s->var,p,24,NULL),i,j;
        if (n<0) return 0;
        for (i=n-d;i>=0;--i) {
            q[i]=p[i+d]/c[d];
            for (j=0;j<d;++j) p[i+j]-=q[i]*c[j];
        }
        if (n>=d) {
            res=poly_sum(s,q,n-d,1);
            if (s->log) {
                char quotient[256],remainder[256];
                int old_count=s->count;
                /* The logged intermediate polynomials consume no permanent nodes. */
                if (s->count+240<WORK_NODES) {
                    describe(s,poly_sum(s,q,n-d,0),quotient,sizeof quotient);
                    describe(s,poly_sum(s,p,d-1,0),remainder,sizeof remainder);
                    s->count=old_count;
                    explanation(s,"长除法  P/Q = (%s) + (%s)/Q。先对多项式商逐项积分。",quotient,remainder);
                }
            }
        }
        if (d==2 && p[1]!=0) {
            double factor=.5*p[1]/c[2];
            res=add(s,res,mul(s,int_fraction_number(s,factor),lnabs(s,b)));
            p[0]-=factor*c[1];
            explanation(s,"拆项  余式 = (%.12g) Q' + (%.12g)，第一项除以 Q 后积分为 (%.12g) ln|Q|。",factor,p[0],factor);
        }
        r=int_fraction_number(s,p[0]);
    }
    if (!r || !res) return 0;
    if (exact(s,r,0)) return res;
    if (d==1) {
        explanation(s,"一次分母  Q' = %.12g，∫1/Q d%c = ln|Q| / (%.12g)。",c[1],'x'+s->var,c[1]);
        return add(s,res,mul(s,quot(s,r,num(s,c[1])),lnabs(s,b)));
    }
    if (c[0]==0 && c[1]!=0) {
        int t=add(s,mul(s,num(s,c[2]),s->v),num(s,c[1]));
        int logs=sub(s,lnabs(s,s->v),lnabs(s,t));
        explanation(s,"部分分式  1/[t(at+b)] = (1/t − a/(at+b))/b，b = %.12g。分别取对数。",c[1]);
        return add(s,res,mul(s,quot(s,r,num(s,c[1])),logs));
    }
    {
        double delta=4*c[2]*c[0]-c[1]*c[1];
        int root=int_root(s,fabs(delta)),term;
        int lin=add(s,mul(s,num(s,2*c[2]),s->v),num(s,c[1]));
        if (!isfinite(delta) || !lin) return 0;
        if (delta>0) term=mul(s,quot(s,s->two,root),un(s,ATAN,quot(s,lin,root)));
        else if (delta<0) term=quot(s,lnabs(s,quot(s,sub(s,lin,root),add(s,lin,root))),root);
        else term=quot(s,num(s,-2),lin);
        explanation(s,"配方  Q = a t² + b t + c，4aQ = (2at+b)² + D，D = 4ac - b² = %.12g。",delta);
        int_trace(s,delta>0?"反正切型  1/Q 的原函数是 %s，再乘余下系数 %s。":
                    delta<0?"对数型  1/Q 的原函数是 %s，再乘余下系数 %s。":
                            "重根型  1/Q 的原函数是 %s，再乘余下系数 %s。",term,r,0);
        return add(s,res,mul(s,r,term));
    }
}
static int reciprocal(Sym *s,int a,int b)
{
    const Node *den=s->t+b;
    int m=scale(s,a,b),u=den->a,v=den->b,res,arg=0;
    if (m) {
        int_trace(s,"对数换元  令 u = %s，分子 %s 乘积分微元恰为 (%s) du。",b,a,m);
        explanation(s,"应用 ∫du/u = ln|u|，代回 u 并保留系数。");
        return mul(s,m,lnabs(s,b));
    }
    res=inv_basic(s,b,&arg);
    if (res && (m=scale(s,a,arg))!=0) {
        int_swap(s,arg,m,res);
        int_trace(s,"倒数公式  对 1/(%s) 按内层变量积分得到 %s。",b,res,0);
        return mul(s,m,res);
    }
    if (den->op==POWER && independent(s,v)) {
        if (exact(s,v,2) && (s->t[u].op==COS||s->t[u].op==SIN)) {
            int arg=s->t[u].a;
            m=scale(s,a,arg);
            res=s->t[u].op==COS ? un(s,TAN,arg):neg(s,un(s,COT,arg));
            if (m) {
                int_swap(s,arg,m,res);
                int_trace(s,"平方倒数  对 1/(%s) 按内层变量积分得到 %s。",b,res,0);
                return mul(s,m,res);
            }
        }
        m=scale(s,a,u);
        if (m) {
            int_swap(s,u,m,b);
            int_trace(s,"负幂换元  分母为 u^(%s)，将它改写成 u^(-(%s)) 后用幂函数公式。",v,v,0);
            if (s->t[v].mask)
                int_trace(s,"参数条件  假设分母指数 %s ≠ 1。若指数恰为 1，则改用 ln|u| 并乘相同换元系数。",v,0,0);
            return mul(s,m,monomial(s,u,neg(s,v)));
        }
    }
    if (den->op==SQRT) {
        const Node *inside=s->t+u;
        m=scale(s,a,u);
        if (m) {
            int_swap(s,u,m,b);
            explanation(s,"根式换元  ∫u^(-1/2) du = 2 sqrt(u)。");
            return mul(s,m,mul(s,s->two,b));
        }
        if (inside->op==SUB && exact(s,inside->a,1) &&
            s->t[inside->b].op==POWER && exact(s,s->t[inside->b].b,2)) {
            int arg=s->t[inside->b].a;
            m=scale(s,a,arg);
            if (m) {
                int_swap(s,arg,m,b);
                explanation(s,"反正弦型  ∫du/sqrt(1-u²) = asin(u)。");
                return mul(s,m,un(s,ASIN,arg));
            }
        }
    }
    return rational(s,a,b);
}
static int poly_sum(Sym *s,const double *c,int d,int integrate_terms)
{
    int sum=s->zero,i;
    for (i=d;i>=0;i--) if (c[i]!=0) {
        int j=i+integrate_terms;
        int v=mul(s,int_fraction_number(s,fabs(c[i])),power(s,s->v,num(s,j)));
        if (integrate_terms) v=quot(s,v,num(s,j));
        sum=bi(s,c[i]<0 ? SUB:ADD,sum,v);
    }
    return sum;
}
/* Integration by parts, terminating at the degree of the polynomial. */
static int parts(Sym *s,int poly,int fn)
{
    const Node *n=s->t+fn;
    int d,i,j,m,total=s->zero,op=n->op,u=n->a;
    double c[13];
    if (op==POWER && s->t[u].op==ECON) { op=EXP; u=n->b; }
    if (op==LN || op==LOG10 || op==LOG2) {
        int rest,base=s->one;
        if (s->t[u].op==ABS) u=s->t[u].a;
        if (!factor(s,u,&rest) || !same(s,rest,s->v)) return 0;
        d=coefficients(s->t,poly,s->var,c,12,NULL);
        if (d<1) return 0;
        if (op!=LN) base=un(s,LN,num(s,op==LOG2?2:10));
        int_trace(s,"分部积分  取 u = %s，dv 为 (%s) 乘积分微元。把多项式按幂展开。",fn,poly,0);
        explanation(s,"每一项用 ∫u dv = uv - ∫v du，对数求导后分母消去一个变量因子。");
        for (i=d;i>=0;--i) if (c[i]!=0) {
            int j1=num(s,i+1);
            int p=quot(s,mul(s,num(s,c[i]),power(s,s->v,j1)),j1);
            total=add(s,total,mul(s,p,sub(s,fn,quot(s,s->one,mul(s,base,j1)))));
        }
        return total;
    }
    if (op!=SIN && op!=COS && op!=EXP) return 0;
    m=scale(s,s->one,u);
    if (!m) return 0;
    d=coefficients(s->t,poly,s->var,c,12,NULL);
    if (d<1) return 0;
    int_trace(s,"分部积分  取 P = %s，V 的导数为 %s。应用 ∫P dV = PV - ∫V dP。",poly,fn,0);
    for (i=0;i<=d;i++) {
        int p=i ? poly_sum(s,c,d-i,0):poly;
        int term;
        if (op==SIN) { op=COS; m=neg(s,m); }
        else if (op==COS) op=SIN;
        int vv=mul(s,m,un(s,op,u));
        term=mul(s,p,vv);
        if (s->log) {
            char pp[230],vtext[230];
            describe(s,p,pp,sizeof pp);describe(s,vv,vtext,sizeof vtext);
            explanation(s,"  第 %d 轮  多项式为 %s，连续积分得到 %s，%s两者乘积。",i+1,pp,vtext,i%2?"减去":"加上");
        }
        total=bi(s,i%2 ? SUB:ADD,total,term);
        for (j=0;j<d-i;j++) c[j]=(j+1)*c[j+1];
        if (i<d) m=mul(s,m,scale(s,s->one,u));
    }
    return total;
}
static int extra_anti(Sym *s,int k);
static int unit_primitive(Sym *s,int a,int b);
static int advanced_anti(Sym *s,int k);
static int anti(Sym *s,int k)
{
    const Node *n=s->t+k;
    int a=n->a,b=n->b,res=0,l,r;
    size_t before=s->log?s->log->len:0;
    int wasfull=s->log?s->log->full:0,basecount=s->count;
    if (independent(s,k)) {
        res=mul(s,k,s->v);
        int_trace(s,"常数项  %s 与积分变量 %s 无关，积分得到 %s。",k,s->v,res);
        return res;
    }
    if (n->op==X+s->var) {
        res=quot(s,sq(s,s->v),s->two);
        int_trace(s,"幂函数  %s 的指数从 1 升为 2，再除以 2，得到 %s。",k,res,0);
        return res;
    }
    switch (n->op) {
    case NEG:
        explanation(s,"线性性质  先提取负号。");
        res=neg(s,anti(s,a));
        break;
    case ADD: case SUB:
        int_trace(s,n->op==ADD?"逐项积分  把 %s 拆成 %s 与 %s，分别积分后相加。":
                  "逐项积分  把 %s 拆成 %s 与 %s，分别积分后相减。",k,a,b);
        l=anti(s,a);r=anti(s,b);
        res=bi(s,n->op,l,r);
        break;
    case MUL:
        if (independent(s,a)||independent(s,b)) {
            int i=independent(s,a)?a:b,j=i==a?b:a;
            int_trace(s,"提取常因子  将 %s 放到积分号外，对 %s 积分。",i,j,0);
            res=mul(s,i,anti(s,j));
            break;
        }
        res=substitution(s,a,b);
        if (!res) res=substitution(s,b,a);
        if (!res) res=parts(s,a,b);
        if (!res) res=parts(s,b,a);
        break;
    case DIV:
        if (independent(s,b)) {
            int_trace(s,"常数分母  先对 %s 积分，再除以 %s。",a,b,0);
            res=quot(s,anti(s,a),b);
        } else { res=unit_primitive(s,a,b); if(!res)res=reciprocal(s,a,b); }
        break;
    default: res=substitution(s,s->one,k); break;
    }
    if (!res && !s->limit) {
        double c[65];
        int d;
        if (s->log && s->log->buf && before<s->log->cap) {
            s->log->len=before;s->log->buf[before]=0;s->log->full=wasfull;
        }
        s->count=basecount;
        d=coefficients(s->t,k,s->var,c,64,NULL);
        if (d>=0) {
            explanation(s,"展开得到 %d 次多项式。将每项 c t^n 换成 c t^(n+1)/(n+1)。",d);
            res=poly_sum(s,c,d,1);
        } else res=advanced_anti(s,k);
    }
    if (!res && !s->limit) {
        if (s->log && s->log->buf && before<s->log->cap) {
            s->log->len=before;s->log->buf[before]=0;s->log->full=wasfull;
        }
        s->count=basecount;
        res=extra_anti(s,k);
    }
    if (res) int_trace(s,"合并  ∫(%s) d%s = %s  （暂省积分常数）",k,s->v,res);
    return res;
}


/* Composition with a nonconstant affine function. A symbolic derivative
   can depend on other variables and is assumed nonzero when used below. */
static int int_slope(Sym *s,int k)
{
    int a=diff(s,k);
    return a && independent(s,a) && !exact(s,a,0) ? a:0;
}
static int int_exp_arg(Sym *s,int id)
{
    const Node *f=s->t+id;
    if (f->op==EXP) return f->a;
    if (f->op==POWER && s->t[f->a].op==ECON) return f->b;
    return 0;
}
/* Complete the square and reduce a quadratic exponential to erf. */
static int int_gauss(Sym *s,int k)
{
    double p[3];
    int q=int_exp_arg(s,k),r,u,m,center,shift;
    if (!q || coefficients(s->t,q,s->var,p,2,NULL)!=2 || p[2]>=0) return 0;
    r=p[2]==-1?s->one:un(s,SQRT,num(s,-p[2]));
    center=quot(s,num(s,p[1]),num(s,2*p[2]));
    shift=sub(s,num(s,p[0]),mul(s,num(s,p[2]),sq(s,center)));
    u=mul(s,r,add(s,s->v,center));
    m=quot(s,mul(s,exact(s,shift,0)?s->one:un(s,EXP,shift),un(s,SQRT,s->pi)),
           mul(s,s->two,r));
    if (!u || !m || !shift || !r || !center || exact(s,m,0) || exact(s,r,0)) return 0;
    int_trace(s,"配方  指数 %s = (%s) - (%s)^2。",q,shift,u);
    int_trace(s,"令 u = %s，du = (%s) d%s。把与 u 无关的指数因子提出。",u,r,s->v);
    explanation(s,"误差函数  erf(u) = 2/sqrt(pi) ∫[0,u] exp(-t²) dt，故 ∫exp(-u²) du = sqrt(pi) erf(u)/2。");
    return mul(s,m,un(s,ERF,u));
}
/* A pair of linear equations is preferable to attempting cyclic integration
   by parts repeatedly. */
static int int_exp_trig(Sym *s,int e,int t)
{
    int a=int_exp_arg(s,e),b=s->t[t].a,op=s->t[t].op;
    if (!a || (op!=SIN && op!=COS)) return 0;
    int m=int_slope(s,a),n=int_slope(s,b);
    if (!m || !n) return 0;
    int d=add(s,sq(s,m),sq(s,n));
    int other=un(s,op==SIN?COS:SIN,b);
    int h=bi(s,op==SIN?SUB:ADD,mul(s,m,t),mul(s,n,other));
    if (!d || !h) return 0;
    int_trace(s,"两次分部积分  令 A = %s，B = %s，A、B 均为积分变量的一次函数。",a,b,0);
    int_trace(s,"记 m = A' = %s，n = B' = %s，I = ∫exp(A) sin(B) d%s。",m,n,s->v);
    explanation(s,"记 J 为对应的余弦积分。取 exp(A) 为待积分项，分别对 sin(B)、cos(B) 求导。");
    explanation(s,"得到 mI + nJ = exp(A) sin(B) 及 -nI + mJ = exp(A) cos(B)。");
    explanation(s,op==SIN?"消去 J 得 (m²+n²)I = exp(A)[m sin(B) - n cos(B)]。":
                          "消去 I 得 (m²+n²)J = exp(A)[m cos(B) + n sin(B)]。");
    return quot(s,mul(s,e,h),d);
}
static int int_nonnegative_power(Sym *s,int k,int maxn,int *base)
{
    const Node *p=s->t+k;
    if (p->op!=POWER) { *base=k; return 1; }
    double n=s->t[p->b].val;
    if (s->t[p->b].mask || n<1 || n>maxn || n!=floor(n)) return 0;
    *base=p->a;
    return (int)n;
}
static int int_trig_power(Sym *s,int a,int b)
{
    int base=0,base2=0,n=int_nonnegative_power(s,a,32,&base),d=0;
    int op=s->t[base].op,u=s->t[base].a,m,j;
    if (!n || (op!=SIN && op!=COS)) return 0;
    if (b) {
        d=int_nonnegative_power(s,b,32,&base2);
        if (!d || n+d>32 || !(s->t[base2].op==COS || s->t[base2].op==SIN) ||
           !same(s,u,s->t[base2].a)) return 0;
    }
    int sine=(op==SIN?n:0)+(s->t[base2].op==SIN?d:0);
    int cosine=n+d-sine;
    m=int_slope(s,u);
    if (!m || n+d<2) return 0;
    int sn=un(s,SIN,u),cs=un(s,COS,u),z;
    int_trace(s,"三角降幂  令 u = %s，du = (%s) d%s。",u,m,s->v);
    explanation(s,"记 I(p,q) = ∫sin(u)^p cos(u)^q du，目标为 I(%d,%d) 除以换元斜率。",sine,cosine);
    if (sine%2) {
        z=neg(s,quot(s,power(s,cs,num(s,cosine+1)),num(s,cosine+1)));
        int_trace(s,"起始项  用 d cos(u) = -sin(u) du，I(1,q) = %s。",z,0,0);
    } else {
        z=cosine%2?sn:u;
        int_trace(s,"起始项  先计算纯余弦幂，递推起点为 %s。",z,0,0);
        for (j=2+(cosine%2);j<=cosine;j+=2) {
            int n1=num(s,j-1);
            z=quot(s,add(s,mul(s,sn,power(s,cs,n1)),mul(s,n1,z)),num(s,j));
            explanation(s,"  I(0,%d) = [sin(u) cos(u)^%d + %d I(0,%d)]/%d。",j,j-1,j-1,j-2,j);
        }
    }
    if (sine>=2)
        explanation(s,"对乘积 sin(u)^(p-1) cos(u)^(q+1) 求导，用 sin²u+cos²u=1 消去余弦平方。");
    for (j=2+sine%2;j<=sine;j+=2) {
        int n1=num(s,j-1);
        z=quot(s,sub(s,mul(s,n1,z),mul(s,power(s,sn,n1),power(s,cs,num(s,cosine+1)))),num(s,j+cosine));
        explanation(s,"  I(%d,%d) = [%d I(%d,%d) - sin(u)^%d cos(u)^%d]/%d。",
                    j,cosine,j-1,j-2,cosine,j-1,cosine+1,j+cosine);
    }
    return quot(s,z,m);
}
static int int_log_power(Sym *s,int k)
{
    int base=0,n=int_nonnegative_power(s,k,24,&base),u=s->t[base].a;
    if (n<2 || s->t[base].op!=LN) return 0;
    if (s->t[u].op==ABS) u=s->t[u].a;
    int a=int_slope(s,u);
    if (!a) return 0;
    int r=u;
    int_trace(s,"令 u = %s，du = (%s) d%s。",u,a,s->v);
    explanation(s,"分部积分  记 L = %s，I(n) = ∫L^n du，取第一因子为 L^n，第二因子为 1。",
                s->t[s->t[base].a].op==ABS?"ln|u|":"ln(u)");
    explanation(s,"因 dL/du = 1/u，得到 I(n) = u L^n - n I(n-1)，从 I(0)=u 开始。");
    for (int j=1;j<=n;j++) {
        r=sub(s,mul(s,u,power(s,base,num(s,j))),mul(s,num(s,j),r));
        explanation(s,"  I(%d) = u L^%d - %d I(%d)。",j,j,j-1);
    }
    return quot(s,r,a);
}
/* sqrt(Q) and 1/sqrt(Q), including shifted circles and hyperbolas.
   Q = a t² + b t + c, v=2at+b, 4aQ=v²+D. */
static int int_radical(Sym *s,int k,int inverse)
{
    double p[3],D;
    int q=s->t[k].a;
    if (s->t[k].op!=SQRT || coefficients(s->t,q,s->var,p,2,NULL)!=2) return 0;
    double a=p[2],b=p[1],c=p[0];
    D=4*a*c-b*b;
    if (!isfinite(D) || D==0 || (a<0 && D>0)) return 0;
    int v=add(s,mul(s,num(s,2*a),s->v),num(s,b));
    int r=un(s,SQRT,num(s,fabs(a))),z;
    if (a<0)
        z=neg(s,quot(s,un(s,ASIN,quot(s,v,un(s,SQRT,num(s,-D)))),r));
    else
        z=quot(s,lnabs(s,add(s,v,mul(s,mul(s,s->two,r),k))),r);
    if (!z || !v) return 0;
    explanation(s,"根式配方  记 Q = a t² + b t + c，a = %.12g，令 v = 2at+b，则 4aQ = v² + (%.12g)。",a,D);
    int_trace(s,a<0?"圆弧型  利用反正弦公式，J = ∫dt/sqrt(Q) = %s。":
                     "双曲线型  利用对数公式，J = ∫dt/sqrt(Q) = %s。",z,0,0);
    if (inverse) return z;
    explanation(s,"分部积分  由 d(v sqrt(Q))/dt = 4a sqrt(Q) - (4ac-b²)/(2 sqrt(Q))，");
    explanation(s,"可得 ∫sqrt(Q) dt = v sqrt(Q)/(4a) + (4ac-b²) J/(8a)。");
    return add(s,quot(s,mul(s,v,k),num(s,4*a)),mul(s,quot(s,num(s,D),num(s,8*a)),z));
}

static int int_product_to_sum(Sym *s,int a,int b)
{
    int oa=s->t[a].op,ob=s->t[b].op;
    if ((oa!=SIN&&oa!=COS) || (ob!=SIN&&ob!=COS)) return 0;
    int x=s->t[a].a,y=s->t[b].a;
    if (oa==COS && ob==SIN) { int tmp=x; x=y;y=tmp; }
    int m=int_slope(s,x),n=int_slope(s,y);
    if (!m || !n) return 0;
    int primitive1=0,primitive2=0;
    for (int i=0;i<2;i++) {
        int sign=i?SUB:ADD;
        int slope=bi(s,sign,m,n),arg=bi(s,sign,x,y);
        int t=0;
        if (!slope || !arg) return 0;
        if (exact(s,slope,0)) t=mul(s,un(s,oa==ob?COS:SIN,arg),s->v);
        else t=quot(s,oa==ob?un(s,SIN,arg):neg(s,un(s,COS,arg)),slope);
        if (i) primitive2=t; else primitive1=t;
    }
    if (!primitive1 || !primitive2) return 0;
    int_trace(s,"积化和差  令 A = %s，B = %s。",x,y,0);
    explanation(s,"%s",oa!=ob?"2 sin(A) cos(B) = sin(A+B) + sin(A-B)。":
                      oa==SIN?"2 sin(A) sin(B) = cos(A-B) - cos(A+B)。":
                              "2 cos(A) cos(B) = cos(A+B) + cos(A-B)。");
    int_trace(s,"和角项的原函数为 %s，差角项的原函数为 %s。按上式合并，再除以 2。",primitive1,primitive2,0);
    int r=oa==SIN && ob==SIN?sub(s,primitive2,primitive1):add(s,primitive1,primitive2);
    return quot(s,r,s->two);
}
static int int_log_ratio(Sym *s,int a,int b)
{
    int h=0,n=int_nonnegative_power(s,a,80,&h);
    if (n && s->t[h].op==LN) {
        int u=s->t[h].a;
        if (s->t[u].op==ABS) u=s->t[u].a;
        int du=int_slope(s,u);
        if (!du || !same(s,u,b)) return 0;
        int_trace(s,"令 t = %s，则 dt = (%s)/(%s) 乘积分微元。",h,du,b);
        explanation(s,"把 ∫t^%d dt 换为 t^%d/%d，再除以换元斜率。",n,n+1,n+1);
        return quot(s,power(s,h,num(s,n+1)),mul(s,num(s,n+1),du));
    }
    if (s->t[b].op==MUL) {
        int u=s->t[b].a,h2=s->t[b].b;
        if (s->t[u].op==LN) { int tmp=u;u=h2;h2=tmp; }
        if (s->t[h2].op!=LN) return 0;
        int arg=s->t[h2].a;
        if (s->t[arg].op==ABS) arg=s->t[arg].a;
        if (!same(s,arg,u)) return 0;
        int m=scale(s,a,u);
        if (!m) return 0;
        int_trace(s,"令 t = %s，则剩余微元化成 (%s) dt/t，原函数取 (%s) ln|t|。",h2,m,m);
        return mul(s,m,lnabs(s,h2));
    }
    return 0;
}
/* Products can be associated either way in the input. Preserve factor
   order, removing one desired factor without re-parsing the expression. */
static int int_extract(Sym *s,int k,int op,int *rest)
{
    const Node *f=s->t+k;
    if (op<0 ? independent(s,k) : f->op==op) { *rest=s->one;return k; }
    if (f->op!=MUL) return 0;
    int h=0,t=int_extract(s,f->a,op,&h);
    if (t) { *rest=mul(s,h,f->b); return t; }
    t=int_extract(s,f->b,op,&h);
    if (t) *rest=mul(s,f->a,h);
    return t;
}
static int int_sine_ratio(Sym *s,int a,int b)
{
    int p=0,sine=int_extract(s,a,SIN,&p);
    if (!sine || !p) return 0;
    int u=s->t[sine].a,f1=0,f2=0,m=0;
    if (same(s,u,b)) m=scale(s,p,u);
    if (!m && independent(s,p)) {
        int c1=factor(s,u,&f1),c2=factor(s,b,&f2);
        int powerid=s->one;
        if (s->t[f1].op==POWER && independent(s,s->t[f1].b)) {
            powerid=s->t[f1].b;f1=s->t[f1].a;
        }
        if (!c1 || exact(s,c1,0) || !c2 || !same(s,f1,f2)) return 0;
        int slope=int_slope(s,f1);
        if (!slope || exact(s,powerid,0)) return 0;
        m=quot(s,p,mul(s,powerid,mul(s,slope,c2)));
    }
    if (!m) return 0;
    int_trace(s,"正弦积分  令 u = %s，原积分化为 (%s) ∫sin(u)/u du。",u,m,0);
    explanation(s,"定义 Si(u) = ∫[0,u] sin(t)/t dt，在 t = 0 处取连续延拓值 1。");
    return mul(s,m,un(s,SINEINT,u));
}
/* Recognise f'(x)/(A + B f(x)^2) after a direct u substitution. */
static int int_atan_form(Sym *s,int a,int b)
{
    const Node *q=s->t+b;
    if (q->op!=ADD && q->op!=SUB) return 0;
    int A=q->a,B=s->one,k=q->b;
    if (independent(s,k)) { k=q->a; A=q->op==SUB?neg(s,q->b):q->b; }
    else if (q->op==SUB) B=neg(s,B);
    if (!A || s->t[A].mask || exact(s,A,0)) return 0;
    int rest=0;
    B=mul(s,B,factor(s,k,&rest));
    if (!B || !rest || s->t[B].mask || exact(s,B,0)) return 0;
    int u=0;
    if (s->t[rest].op==POWER && !s->t[s->t[rest].b].mask) {
        double exponent=s->t[s->t[rest].b].val;
        /* Only take an even power apart, keeping the real domain intact. */
        if (fmod(exponent,2)!=0 || !exponent) return 0;
        u=power(s,s->t[rest].a,num(s,exponent*.5));
    } else {
        int g=int_exp_arg(s,rest);
        if (g) {
            int h,coef=factor(s,g,&h);
            if (!coef || !h) return 0;
            u=un(s,EXP,mul(s,quot(s,coef,s->two),h));
        }
    }
    if (!u) return 0;
    int m=scale(s,a,u);
    if (!m) return 0;
    double ratio=s->t[B].val/s->t[A].val;
    if (!isfinite(ratio) || !ratio) return 0;
    int r=num(s,sqrt(fabs(ratio))),v=mul(s,u,r),z;
    if (ratio>0) z=un(s,ATAN,v);
    else z=quot(s,lnabs(s,quot(s,add(s,s->one,v),sub(s,s->one,v))),s->two);
    if (!z || !r) return 0;
    int_trace(s,"复合换元  令 u = %s，则分母为 (%s) + (%s) u²。",u,A,B);
    int_trace(s,"分子乘以积分微元即 (%s) du。再取 v = (%s) u。",m,r,0);
    explanation(s,"%s",ratio>0?"使用 ∫dv/(1+v²) = atan(v)。":
                               "使用 ∫dv/(1-v²) = ln|(1+v)/(1-v)|/2。");
    return mul(s,quot(s,m,mul(s,A,r)),z);
}


/* Partial fractions over explicitly factored linear and quadratic
 * polynomials. When the denominator is expanded, first peel off small
 * integer roots and certain even quartics. Validate the reconstructed
 * coefficients before accepting any floating-point decomposition. */
#define INT_RAT_DEG 12
typedef struct {
    int degree, multiplicity;
    double c[3]; /* monic, ascending */
} IntFactor;
typedef struct {
    IntFactor f[INT_RAT_DEG];
    int n;
} IntFactors;
static int int_push_factor(IntFactors *fs,int d,double b,double c)
{
    if (!isfinite(b) || !isfinite(c)) return 0;
    for (int i=0;i<fs->n;i++) if (fs->f[i].degree==d && fs->f[i].c[1]==b && fs->f[i].c[0]==c) {
        fs->f[i].multiplicity++;
        return 1;
    }
    if (fs->n==INT_RAT_DEG) return 0;
    IntFactor *f=&fs->f[fs->n++];
    f->degree=d;f->multiplicity=1;
    f->c[0]=c; f->c[1]=b; f->c[2]=d==2;
    return 1;
}
static int int_split_poly(IntFactors *fs,double *p,int d)
{
    if (d<1 || !isfinite(p[d]) || !p[d]) return 0;
    for (int i=0;i<d;i++) p[i]/=p[d];
    p[d]=1;
    while (d>=2) {
        int found=0;
        for (int n=-64;n<=64;n++) {
            double q[INT_RAT_DEG+1]={0};
            q[d-1]=1;
            for (int i=d-2;i>=0;i--) q[i]=p[i+1]+n*q[i+1];
            if (p[0]+n*q[0]==0) {
                if (!int_push_factor(fs,1,1,-n)) return 0;
                d--;
                memcpy(p,q,(size_t)(d+1)*sizeof(double));
                found=1; break;
            }
        }
        if (!found) break;
    }
    if (d==4 && p[1]==0 && p[3]==0 && p[0]>0) {
        double v=sqrt(p[0]),u=2*v-p[2];
        if (u>=0)
            return int_push_factor(fs,2,sqrt(u),v) && int_push_factor(fs,2,-sqrt(u),v);
    }
    return d<=2 && int_push_factor(fs,d,p[1],p[0]);
}
static int int_collect_factors(Sym *s,IntFactors *fs,int k)
{
    const Node *n=s->t+k;
    if (independent(s,k)) return !n->mask && n->val!=0;
    if (n->op==NEG) return int_collect_factors(s,fs,n->a);
    if (n->op==MUL) return int_collect_factors(s,fs,n->a) && int_collect_factors(s,fs,n->b);
    if (n->op==POWER) {
        int u=0,m=int_nonnegative_power(s,k,INT_RAT_DEG,&u);
        if (!m) return 0;
        for (int i=0;i<m;i++) if (!int_collect_factors(s,fs,u)) return 0;
        return 1;
    }
    double c[INT_RAT_DEG+1];
    int d=coefficients(s->t,k,s->var,c,INT_RAT_DEG,NULL);
    return int_split_poly(fs,c,d);
}
/* Multiply all factors except 'j' copies of the i-th one. */
static int int_complement(const IntFactors *fs,int i,int j,long double *p)
{
    int d=0;
    p[0]=1;
    for (int h=0;h<fs->n;h++) {
        const IntFactor *f=fs->f+h;
        for (int r=0;r<f->multiplicity-(h==i?j:0);r++) {
            if (d+f->degree>INT_RAT_DEG) return -1;
            for (int k=d;k>=0;k--) {
                long double v=p[k]; p[k]=0;
                for (int l=0;l<=f->degree;l++) p[k+l]+=v*f->c[l];
            }
            d+=f->degree;
        }
    }
    return d;
}
static int int_match_coeff(Sym *s,const IntFactors *fs,int degree,const double *p,double *out)
{
    long double a[INT_RAT_DEG][INT_RAT_DEG+1]={{0}};
    long double original[INT_RAT_DEG][INT_RAT_DEG+1];
    int col=0;
    for (int i=0;i<fs->n;i++) {
        const IntFactor *f=&fs->f[i];
        for (int j=1;j<=f->multiplicity;j++) {
            long double v[INT_RAT_DEG+1]={0};
            int n=int_complement(fs,i,j,v);
            if (n<0 || n+f->degree>degree || col+f->degree>degree) return 0;
            for (int k=0;k<f->degree;k++) {
                for (int l=0;l<=n;l++) a[l+k][col]=v[l];
                col++;
            }
        }
    }
    if (col!=degree) return 0;
    for (int i=0;i<degree;i++) a[i][degree]=p[i];
    memcpy(original,a,sizeof original);
    for (int i=0;i<degree;i++) {
        int best=i;
        for (int r=i+1;r<degree;r++) if (fabsl(a[r][i])>fabsl(a[best][i])) best=r;
        long double pivot=a[best][i];
        if (fabsl(pivot)<1e-15L || !isfinite(pivot)) return 0;
        for (int c=i;c<=degree;c++) {
            long double t=a[i][c];a[i][c]=a[best][c];a[best][c]=t;
            a[i][c]/=pivot;
        }
        for (int r=0;r<degree;r++) if (r!=i) {
            long double v=a[r][i];
            for (int c=i;c<=degree;c++) a[r][c]-=v*a[i][c];
        }
    }
    for (int i=0;i<degree;i++) {
        out[i]=(double)a[i][degree];
        if (!isfinite(out[i])) return 0;
    }
    double mag=0;
    for (int i=0;i<degree;i++) if (fabs(p[i])>mag) mag=fabs(p[i]);
    for (int i=0;i<degree;i++) {
        long double value=0;
        for (int j=0;j<degree;j++) value+=out[j]*original[i][j];
        if (!isfinite(value) || fabsl(value-p[i])>2e-12L*mag) return 0;
    }
    if (s->log && degree<=6) {
        explanation(s,"按因子的顺序排列分子系数，每个分子先记常数项，再记一次项。");
        explanation(s,"按常数项到最高次项排列等式。增广矩阵每一行的末列是等号右边。");
        for (int i=0;i<degree;i++) {
            step(s->log,"  [");
            for (int j=0;j<degree;j++) step(s->log," % .8g",(double)original[i][j]);
            step(s->log,"  |  %.8g ]\n",p[i]);
        }
        step(s->log,"选主元并消元，得到系数 (");
        for (int i=0;i<degree;i++) step(s->log,"%s%.10g",i?", ":"",out[i]?out[i]:0);
        step(s->log,")。\n");
    }
    return 1;
}
static int int_fraction_number(Sym *s,double a)
{
    if (a && a!=floor(a) && fabs(a)<100000) {
        for (int i=2;i<=100;i++) {
            double n=round(a*i);
            if (n/i==a) return quot(s,num(s,n),num(s,i));
        }
    }
    return num(s,a);
}
static int int_quad_primitive(Sym *s,int q,const IntFactor *f,int j)
{
    double b=f->c[1],D=4*f->c[0]-b*b;
    int v=add(s,mul(s,s->two,s->v),num(s,b)),z;
    if (!v || !isfinite(D)) return 0;
    if (D==0)
        return quot(s,v,mul(s,num(s,2*(1-2*j)),power(s,q,num(s,j))));
    int w=int_root(s,fabs(D));
    if (D>0) z=quot(s,mul(s,s->two,un(s,ATAN,quot(s,v,w))),w);
    else z=quot(s,lnabs(s,quot(s,sub(s,v,w),add(s,v,w))),w);
    if (j>1) explanation(s,"  令 J(k) 为 1/Q^k 的原函数，D = 4c-b² = %.12g，v = Q'。",D);
    for (int i=2;i<=j;i++) {
        z=quot(s,add(s,quot(s,v,power(s,q,num(s,i-1))),mul(s,num(s,4*i-6),z)),num(s,(i-1)*D));
        explanation(s,"  J(%d) = [v/Q^%d + %d J(%d)] / (%d D)。",i,i-1,4*i-6,i-1,i-1);
    }
    return z;
}
static int int_fractions(Sym *s,int a,int b)
{
    double denominator[INT_RAT_DEG+1],p[25],whole[25]={0},coef[INT_RAT_DEG];
    long double rebuilt[INT_RAT_DEG+1]={0};
    int d=coefficients(s->t,b,s->var,denominator,INT_RAT_DEG,NULL);
    if (d<3) return 0;
    if (d==4 && denominator[0]==1 && denominator[1]==0 && denominator[2]==0 &&
        denominator[3]==0 && denominator[4]==1 && independent(s,a)) {
        /* Keep sqrt(2) exact instead of converting this common integral
           to the general floating-point factorisation. */
        int r=un(s,SQRT,s->two),t=mul(s,r,s->v);
        int plus=add(s,add(s,sq(s,s->v),t),s->one);
        int minus=add(s,sub(s,sq(s,s->v),t),s->one);
        int L=lnabs(s,quot(s,plus,minus));
        int A=add(s,un(s,ATAN,add(s,t,s->one)),un(s,ATAN,sub(s,t,s->one)));
        explanation(s,"部分分式  令 t 为积分变量，r = sqrt(2)，Q± = t² ± rt + 1。");
        explanation(s,"用平方差得 Q+ Q- = t⁴+1，从而 1/(t⁴+1) = (rt+2)/(4Q+) + (2-rt)/(4Q-)。");
        explanation(s,"分子分别写成 r Q+' / 8 + 1/4 和 -r Q-' / 8 + 1/4，前一部分积分为 r ln|Q+/Q-| / 8。");
        explanation(s,"再将 Q± 配成 [(rt±1)²+1]/2，得到 r[atan(rt+1)+atan(rt-1)]/4。");
        return mul(s,a,quot(s,mul(s,r,add(s,L,mul(s,s->two,A))),num(s,8)));
    }
    int n=coefficients(s->t,a,s->var,p,24,NULL);
    if (n<0) return 0;
    IntFactors fs;
    memset(&fs,0,sizeof fs);
    if (!int_collect_factors(s,&fs,b)) {
        double copy[INT_RAT_DEG+1];
        memcpy(copy,denominator,sizeof copy);
        memset(&fs,0,sizeof fs);
        if (!int_split_poly(&fs,copy,d)) return 0;
    }
    if (int_complement(&fs,-1,0,rebuilt)!=d) return 0;
    for (int i=0;i<=d;i++) {
        double c=denominator[i]/denominator[d];
        if (!isfinite(c) || !isfinite(rebuilt[i]) || fabsl(rebuilt[i]-c)>2e-13L*(1+fabs(c))) return 0;
    }
    for (int i=n-d;i>=0;i--) {
        whole[i]=p[i+d]/denominator[d];
        for (int j=0;j<d;j++) p[i+j]-=whole[i]*denominator[j];
    }
    for (int i=0;i<d;i++) p[i]/=denominator[d];
    int z=n>=d?poly_sum(s,whole,n-d,1):s->zero,at=0;
    if (n>=d) int_trace(s,"先做多项式长除，商的原函数为 %s。",z,0,0);
    explanation(s,"部分分式  将分母化为首一因子之积，给每个一次因子配常数分子，二次因子配一次分子。");
    explanation(s,"通分并比较同次幂系数，解含 %d 个未知量的线性方程组。",d);
    if (!int_match_coeff(s,&fs,d,p,coef)) return 0;
    explanation(s,"下列各项相加即为真分式。系数按浮点精度计算并经回代核对。");
    for (int i=0;i<fs.n;i++) {
        const IntFactor *f=&fs.f[i];
        int base=poly_sum(s,f->c,f->degree,0);
        if (!base) return 0;
        for (int j=1;j<=f->multiplicity;j++) {
            double c0=coef[at++],c1=f->degree==2?coef[at++]:0;
            if (c0==0 && c1==0) continue;
            int dividend=add(s,int_fraction_number(s,c0),mul(s,int_fraction_number(s,c1),s->v));
            int divisor=power(s,base,num(s,j));
            if (!dividend || !divisor) return 0;
            int_trace(s,"  分式  (%s)/(%s)",dividend,divisor,0);
            int h=j==1?lnabs(s,base):quot(s,num(s,-1),mul(s,num(s,j-1),power(s,base,num(s,j-1))));
            int term;
            if (f->degree==1) term=mul(s,dividend,h);
            else {
                double g=c1?c1*.5:0,t=c0-g*f->c[1];
                explanation(s,"  对此项的二次因子 Q，分子 = (%.12g) Q' + (%.12g)。",g,t);
                term=mul(s,int_fraction_number(s,g),h);
                if (t) term=add(s,term,mul(s,int_fraction_number(s,t),int_quad_primitive(s,base,f,j)));
            }
            if (!term) return 0;
            int_trace(s,"  对应原函数  %s",term,0,0);
            z=add(s,z,term);
        }
    }
    return z;
}
#undef INT_RAT_DEG


/* Integration by parts for P(t) ln|Q(t)|, including the case P=1.
   The residual V Q'/Q is a rational function. */
static int int_log_poly(Sym *s,int p,int k)
{
    if (s->t[k].op!=LN) return 0;
    int q=s->t[k].a;
    if (s->t[q].op==ABS) q=s->t[q].a;
    double P[13],Q[3];
    int d=coefficients(s->t,p,s->var,P,12,NULL);
    if (d<0 || coefficients(s->t,q,s->var,Q,2,NULL)<1) return 0;
    int v=poly_sum(s,P,d,1),dq=diff(s,q);
    if (!v || !dq) return 0;
    int_trace(s,"分部积分  取 U = %s，dV = (%s) 乘积分微元，于是 V = %s。",k,p,v);
    int_trace(s,"由 dU/d%s = (%s)/(%s)，将 ∫U dV 改写为 UV - ∫V dU。",s->v,dq,q);
    int numerator=mul(s,v,dq);
    if (!numerator) return 0;
    int residual=rational(s,numerator,q);
    if (!residual) return 0;
    int_trace(s,"余下的有理式积分为 %s，从乘积 UV 中减去该项。",residual,0,0);
    return sub(s,mul(s,k,v),residual);
}
static int int_tan_power(Sym *s,int k)
{
    int h=0,n=int_nonnegative_power(s,k,32,&h),op=s->t[h].op;
    if (n<2 || (op!=TAN && op!=COT)) return 0;
    int u=s->t[h].a,m=int_slope(s,u);
    if (!m) return 0;
    int z=u;
    if (n%2) z=op==TAN?neg(s,lnabs(s,un(s,COS,u))):lnabs(s,un(s,SIN,u));
    int_trace(s,"三角降幂  令 u = %s，du = (%s) d%s。",u,m,s->v);
    explanation(s,op==TAN?"设 T = tan(u)，T' = 1+T²。记 I(n) = ∫T^n du。":
                          "设 T = cot(u)，T' = -1-T²。记 I(n) = ∫T^n du。");
    int_trace(s,"起始项为 %s。提取 T^(n-2)，再把 T² 换成含 T' 的表达式。",z,0,0);
    for (int j=2+n%2;j<=n;j+=2) {
        int id=num(s,j-1),term=quot(s,power(s,h,id),id);
        z=sub(s,op==TAN?term:neg(s,term),z);
        explanation(s,"  I(%d) = %sT^%d/%d - I(%d)。",j,op==TAN?"":"-",j-1,j-1,j-2);
    }
    return quot(s,z,m);
}
/* Recognize C² ± u² when C can contain symbolic parameters. For the
   radical, |C| rather than C is required even for a negative parameter. */
static int int_parameter_square(Sym *s,int a,int b,int inverse)
{
    int radical=s->t[b].op==SQRT,q=radical?s->t[b].a:b;
    const Node *den=s->t+q;
    if (den->op!=ADD && den->op!=SUB) return 0;
    int A=den->a,B=den->b;
    if (den->op==ADD && independent(s,B)) { int tmp=A;A=B;B=tmp; }
    if (!independent(s,A) || !s->t[A].mask || s->t[A].op!=POWER ||
        !exact(s,s->t[A].b,2) || s->t[B].op!=POWER || !exact(s,s->t[B].b,2)) return 0;
    int C=un(s,ABS,s->t[A].a),u=s->t[B].a,m=scale(s,a,u);
    if (!C || !m) return 0;
    int t=quot(s,u,C),v;
    if (!t || (radical && den->op==ADD && !inverse)) return 0;
    int_trace(s,"令 R = %s，u = %s，分子与积分微元合并为 (%s) du。以下假设 R > 0。",C,u,m);
    if (radical) {
        if (den->op==SUB) {
            explanation(s,"圆弧换元  取 t = u/R，利用 d asin(t)/dt = 1/sqrt(1-t²)。");
            v=un(s,ASIN,t);
            if (!inverse) {
                explanation(s,"分部积分  对 u sqrt(R²-u²) 求导，再整理为 [u sqrt(R²-u²)+R² asin(t)]/2。");
                v=quot(s,add(s,mul(s,u,b),mul(s,A,v)),s->two);
            }
        } else {
            explanation(s,"双曲线型  检查 ln|u + sqrt(R²+u²)| 的导数为 1/sqrt(R²+u²)。");
            v=lnabs(s,add(s,u,b));
        }
    } else {
        explanation(s,"将 u 除以 R 得到 t。拆出 1/R，剩下的分母为 1%s t²。",den->op==ADD?"+":"-");
        v=den->op==ADD ? un(s,ATAN,t):quot(s,lnabs(s,quot(s,add(s,s->one,t),sub(s,s->one,t))),s->two);
        v=quot(s,v,C);
        int_trace(s,"基本原函数  关于 u 积分得到 %s。",v,0,0);
    }
    return mul(s,m,v);
}
static int advanced_anti(Sym *s,int k)
{
    const Node *f=s->t+k;
    int r=0,a=f->a,b=f->b;
    if (f->op==MUL) {
        r=int_exp_trig(s,a,b);
        if (!r) r=int_exp_trig(s,b,a);
        if (!r) r=int_trig_power(s,a,b);
        if (!r) r=int_product_to_sum(s,a,b);
        if (!r) r=int_log_poly(s,a,b);
        if (!r) r=int_log_poly(s,b,a);
        if (!r && !independent(s,a) && !independent(s,b)) {
            int h=0,c=int_extract(s,k,-1,&h);
            if (c && h) {
                int_trace(s,"整理乘积  提出与积分变量无关的 %s，余下 %s。",c,h,0);
                r=mul(s,c,anti(s,h));
            }
        }
    } else if (f->op==DIV) {
        r=int_log_ratio(s,a,b);
        if (!r) r=int_sine_ratio(s,a,b);
        if (!r) r=int_atan_form(s,a,b);
        if (!r) r=int_parameter_square(s,a,b,1);
        if (!r && independent(s,a) && s->t[b].op==SQRT)
            r=mul(s,a,int_radical(s,b,1));
        if (!r) r=int_fractions(s,a,b);
    } else if (f->op==POWER) {
        r=int_trig_power(s,k,0);
        if (!r) r=int_log_power(s,k);
        if (!r) r=int_tan_power(s,k);
        if (!r && exact(s,b,-1)) r=int_fractions(s,s->one,a);
    } else if (f->op==SQRT) {
        r=int_radical(s,k,0);
        if (!r) r=int_parameter_square(s,s->one,k,0);
    } else if (f->op==LN) r=int_log_poly(s,s->one,k);
    if (!r) r=int_gauss(s,k);
    return r;
}
