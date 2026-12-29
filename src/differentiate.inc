/* Differentiation shares subtrees with the input. Cache each node once per
 * application of D, especially useful when the previous derivative was a DAG.
 * Tracing is opt-in: the integrator also calls diff while matching rules. */
static int d_visit(Sym *s,int k,int *cache);
static int d_apply(Sym *s,int k,int *cache)
{
    const Node *n=s->t+k;
    int a=n->a,b=n->b,u,v,outer;
    if (independent(s,k)) return s->zero;
    if (n->op==X+s->var) return s->one;
    u=d_visit(s,a,cache);
    if (!u) return 0;
    v=b ? d_visit(s,b,cache):s->zero;
    if (!v) return 0;
    switch(n->op) {
    case NEG: return neg(s,u);
    case ADD: return add(s,u,v);
    case SUB: return sub(s,u,v);
    case MUL: return add(s,mul(s,u,b),mul(s,a,v));
    case DIV:
        if (independent(s,b)) return quot(s,u,b);
        if (independent(s,a) && s->t[b].op==POWER && independent(s,s->t[b].b)) {
            int arg=s->t[b].a,p=s->t[b].b;
            return neg(s,quot(s,mul(s,a,mul(s,p,d_visit(s,arg,cache))),
                              power(s,arg,add(s,p,s->one))));
        }
        return quot(s,sub(s,mul(s,u,b),mul(s,a,v)),sq(s,b));
    case POWER:
        if (independent(s,b)) {
            if (exact(s,b,0)) return s->zero;
            return mul(s,mul(s,b,power(s,a,sub(s,b,s->one))),u);
        }
        if (independent(s,a)) return mul(s,mul(s,k,un(s,LN,a)),v);
        return mul(s,k,add(s,mul(s,v,un(s,LN,a)),quot(s,mul(s,b,u),a)));
    case SIN: outer=un(s,COS,a); break;
    case COS: outer=neg(s,un(s,SIN,a)); break;
    case TAN: outer=quot(s,s->one,sq(s,un(s,COS,a))); break;
    case COT: outer=neg(s,quot(s,s->one,sq(s,un(s,SIN,a)))); break;
    case ASIN: case ACOS:
        outer=quot(s,s->one,un(s,SQRT,sub(s,s->one,sq(s,a))));
        if (n->op==ACOS) outer=neg(s,outer);
        break;
    case ATAN: outer=quot(s,s->one,add(s,s->one,sq(s,a))); break;
    case SINH: outer=un(s,COSH,a); break;
    case COSH: outer=un(s,SINH,a); break;
    case TANH: outer=quot(s,s->one,sq(s,un(s,COSH,a))); break;
    case EXP: outer=k; break;
    case LN:
        if (s->t[a].op==ABS) return quot(s,d_visit(s,s->t[a].a,cache),s->t[a].a);
        return quot(s,u,a);
    case LOG10: case LOG2:
        return quot(s,u,mul(s,a,un(s,LN,num(s,n->op==LOG10?10:2))));
    case SQRT: return quot(s,u,mul(s,s->two,k));
    case CBRT: return quot(s,u,mul(s,num(s,3),sq(s,k)));
    case ERF: case ERFC:
        outer=quot(s,mul(s,s->two,un(s,EXP,neg(s,sq(s,a)))),un(s,SQRT,s->pi));
        if (n->op==ERFC) outer=neg(s,outer);
        break;
    case DILOG: outer=neg(s,quot(s,un(s,LN,sub(s,s->one,a)),a)); break;
    case ATANINT: outer=quot(s,un(s,ATAN,a),a); break;
    case CLAUSEN: outer=neg(s,lnabs(s,mul(s,s->two,un(s,SIN,quot(s,a,s->two))))); break;
    case SINEINT: outer=quot(s,un(s,SIN,a),a); break;
    case EIINT: outer=quot(s,un(s,EXP,a),a); break;
    case CIINT: outer=quot(s,un(s,COS,a),a); break;
    case ERFI: outer=quot(s,mul(s,s->two,un(s,EXP,sq(s,a))),un(s,SQRT,s->pi)); break;
    case FRESNEL_S: case FRESNEL_C:
        outer=un(s,n->op==FRESNEL_S?SIN:COS,quot(s,mul(s,s->pi,sq(s,a)),s->two));break;
    case ABS: outer=quot(s,a,k); break;
    case DEG: outer=quot(s,num(s,180),s->pi); break;
    case RAD: outer=quot(s,s->pi,num(s,180)); break;
    case HYPOT: return quot(s,add(s,mul(s,a,u),mul(s,b,v)),k);
    case ATAN2: return quot(s,sub(s,mul(s,b,u),mul(s,a,v)),add(s,sq(s,a),sq(s,b)));
    case PROB_OP:
        if (!strcmp(n->name,"phi"))
            outer=quot(s,un(s,EXP,neg(s,quot(s,sq(s,a),s->two))),
                       un(s,SQRT,mul(s,s->two,s->pi)));
        else return 0;
        break;
    default: return 0;
    }
    return mul(s,outer,u);
}


static const char *d_rule(Sym *s,int k)
{
    const Node *n=s->t+k;
    if (independent(s,k)) return "其余变量与常数保持不变，导数为 0";
    switch (n->op) {
    case X: case Y: case Z: return "自变量的导数为 1";
    case NEG: return "保留负号";
    case ADD: return "和法则 (u+v)' = u' + v'";
    case SUB: return "差法则 (u-v)' = u' - v'";
    case MUL:
        if (independent(s,n->a)||independent(s,n->b)) return "常数倍法则 (cu)' = c u'";
        return "乘积法则 (uv)' = u'v + uv'";
    case DIV:
        if (independent(s,n->b)) return "分母为常量，(u/c)' = u'/c";
        return "商法则 (u/v)' = (u'v - uv')/v^2，要求 v ≠ 0";
    case POWER:
        if (independent(s,n->b)) return "幂法则与链式法则 (u^p)' = p u^(p-1) u'";
        if (independent(s,n->a)) return "指数法则 (a^v)' = a^v ln(a) v'，要求 a > 0";
        return "对数求导 (u^v)' = u^v (v' ln(u) + v u'/u)，要求 u > 0";
    case SIN: return "链式法则 sin(u)' = cos(u) u'";
    case COS: return "链式法则 cos(u)' = -sin(u) u'";
    case TAN: return "链式法则 tan(u)' = u'/cos(u)^2";
    case COT: return "链式法则 cot(u)' = -u'/sin(u)^2";
    case ASIN: return "链式法则 asin(u)' = u'/sqrt(1-u^2)";
    case ACOS: return "链式法则 acos(u)' = -u'/sqrt(1-u^2)";
    case ATAN: return "链式法则 atan(u)' = u'/(1+u^2)";
    case EXP: return "链式法则 exp(u)' = exp(u) u'";
    case LN: return "链式法则 ln(u)' = u'/u，要求 u > 0";
    case LOG2: case LOG10: return "换底与链式法则 log_b(u)' = u'/(u ln(b))";
    case SQRT: return "链式法则 sqrt(u)' = u'/(2 sqrt(u))，要求 u > 0";
    case CBRT: return "链式法则 cbrt(u)' = u'/(3 cbrt(u)^2)，要求 u ≠ 0";
    case SINH: return "链式法则 sinh(u)' = cosh(u) u'";
    case COSH: return "链式法则 cosh(u)' = sinh(u) u'";
    case TANH: return "链式法则 tanh(u)' = u'/cosh(u)^2";
    case ABS: return "分段求导 |u|' = u u'/|u|，要求 u ≠ 0";
    case ATAN2: return "atan2(u,v)' = (v u' - u v')/(u^2+v^2)，避开分支切线";
    case HYPOT: return "hypot(u,v)' = (u u' + v v')/hypot(u,v)";
    case ERF: return "链式法则 erf(u)' = 2 exp(-u^2) u'/sqrt(pi)";
    case ERFC: return "链式法则 erfc(u)' = -2 exp(-u^2) u'/sqrt(pi)";
    case DILOG: return "链式法则 Li₂(u)' = -ln(1-u) u'/u，u=0 时取连续极限";
    case ATANINT: return "链式法则 Ti₂(u)' = atan(u) u'/u，u=0 时取连续极限";
    case CLAUSEN: return "对数正弦积分 Cl₂(u)' = -ln|2 sin(u/2)| u'";
    case SINEINT: return "微积分基本定理 Si(u)' = sin(u) u'/u，u = 0 时取连续延拓 u'";
    case EIINT: return "链式法则 Ei(u)' = exp(u) u'/u，要求 u ≠ 0";
    case CIINT: return "链式法则 Ci(u)' = cos(u) u'/u，要求 u > 0";
    case ERFI: return "链式法则 erfi(u)' = 2 exp(u^2) u'/sqrt(pi)";
    case FRESNEL_S: return "微积分基本定理 S(u)' = sin(pi u^2/2) u'";
    case FRESNEL_C: return "微积分基本定理 C(u)' = cos(pi u^2/2) u'";
    case PROB_OP: return "标准正态分布函数的导数为密度，再乘以内层导数";
    default: return "链式法则 f(u)' = f'(u) u'";
    }
}

static void d_trace_node(Sym *s,int k,int result,int *cache)
{
    const Node *n=s->t+k;
    char f[320],g[480],u[192],v[192],du[192],dv[192];
    describe(s,k,f,sizeof f);
    describe(s,result,g,sizeof g);
    explanation(s,"  %s",d_rule(s,k));
    if (!independent(s,k) && n->a && cache[n->a]) {
        describe(s,n->a,u,sizeof u);
        describe(s,cache[n->a],du,sizeof du);
        if (n->b && cache[n->b]) {
            describe(s,n->b,v,sizeof v);
            describe(s,cache[n->b],dv,sizeof dv);
            explanation(s,"    u = %s，u' = %s    v = %s，v' = %s",u,du,v,dv);
        } else if (n->op!=NEG) {
            explanation(s,"    内层 u = %s，u' = %s",u,du);
        }
    }
    explanation(s,"    D_%c[%s] = %s",'x'+s->var,f,g);
}

static int d_visit(Sym *s,int k,int *cache)
{
    int result;
    if (!k || s->limit) return 0;
    if (cache && cache[k]) return cache[k];
    result=d_apply(s,k,cache);
    if (cache) {
        cache[k]=result;
        if (result && s->tracing && s->log && !s->log->full)
            d_trace_node(s,k,result,cache);
    }
    return result;
}
static int diff(Sym *s,int k)
{
    int *cache,result;
    /* Integral matching only traverses original trees. */
    if (!s->tracing) return d_visit(s,k,NULL);
    cache=calloc((size_t)s->count,sizeof *cache);
    if (!cache) {s->limit=1;return 0;}
    result=d_visit(s,k,cache);
    free(cache);
    return result;
}

/* A formal constant holds an exact expression that cannot fit in a double.
 * Bit 3 prevents premature numeric folding. It cannot alias x, y, or z. */
enum { D_FORMAL=8 };
static int d_formal(Sym *s,int op,int a,int b)
{
    int k;
    if (!a || (op==POWER && !b)) return 0;
    k=object(s,NUM,0,0,0);
    if (k) {
        Node *n=s->t+k;
        n->op=(unsigned char)op; n->a=a;n->b=b;n->nargs=b?2:1;n->mask=D_FORMAL;
        n->depth=(unsigned short)(1+(s->t[a].depth>s->t[b].depth?s->t[a].depth:s->t[b].depth));
        if (n->depth>=2*TREE_DEPTH) {s->limit=1;return 0;}
    }
    return k;
}
static int d_fact(Sym *s,double n)
{
    if (n<=1) return s->one;
    if (n<=170) return un(s,FACT,num(s,n));
    return d_formal(s,FACT,num(s,n),0);
}
static int d_scale_power(Sym *s,int slope,unsigned n)
{
    if (!slope) return 0;
    if (!n || exact(s,slope,1)) return s->one;
    if (exact(s,slope,-1)) return n%2?neg(s,s->one):s->one;
    if (exact(s,slope,0)) return s->zero;
    if (!s->t[slope].mask) {
        double v=pow(s->t[slope].val,n);
        if (!isfinite(v)||!v) return d_formal(s,POWER,slope,num(s,n));
    }
    return power(s,slope,num(s,n));
}
static int d_slope(Sym *s,int u)
{
    int trace=s->tracing,d;
    StepLog *saved=s->log;
    s->log=NULL;s->tracing=1;
    d=diff(s,u);
    s->tracing=trace;s->log=saved;
    return d && independent(s,d)?d:0;
}
static int d_fast(Sym *s,int k,unsigned n);
static void d_record(Sym *s,int k,unsigned n,int r,const char *rule)
{
    char f[300],g[500];
    if (!s->log || s->log->full) return;
    describe(s,k,f,sizeof f);describe(s,r,g,sizeof g);
    explanation(s,"  %s",rule);
    explanation(s,"    D_%c^%u[%s] = %s",'x'+s->var,n,f,g);
}
static int d_affine(Sym *s,int k,int op,int u,int p,unsigned n)
{
    int a=d_slope(s,u),scale,result=0,t=k;
    const char *rule="";
    if (!a) return 0;
    scale=d_scale_power(s,a,n);
    if (!scale) return 0;
    if (op==SIN || op==COS) {
        unsigned phase=(n+(op==COS))%4;
        t=un(s,phase%2?COS:SIN,u);
        if (phase>=2) t=neg(s,t);
        result=mul(s,scale,t);
        rule="三角函数每四阶循环一次，按 n 除以 4 的余数取相位，乘以内层斜率的 n 次方。";
    } else if (op==SINH || op==COSH) {
        t=un(s,((n%2)^(op==COSH))?COSH:SINH,u);
        result=mul(s,scale,t);
        rule="双曲正弦与双曲余弦交替求导，每阶乘以内层斜率。";
    } else if (op==EXP) {
        result=mul(s,scale,t);
        rule="指数函数 exp(u) 求导后保留原函数，每阶乘以常量 u'。";
    } else if (op==LN||op==LOG2||op==LOG10) {
        int c=d_fact(s,n-1);
        if (n%2==0) c=neg(s,c);
        result=quot(s,mul(s,c,scale),power(s,u,num(s,n)));
        if (op!=LN) result=quot(s,result,un(s,LN,num(s,op==LOG2?2:10)));
        rule="对数的 n 阶导为 (-1)^(n-1) (n-1)! (u')^n/u^n。其他底数还需除以底数的自然对数。";
    } else if (op==POWER) {
        double exponent=s->t[p].val;
        if (!s->t[p].mask && floor(exponent)==exponent && fabs(exponent)<9e15) {
            int c=s->one;
            if (exponent>=0 && exponent<n) {
                result=s->zero;
                rule="多项式的求导阶数大于次数，结果为 0。";
            } else {
                if (n<=16) {
                    for (unsigned j=0;j<n;j++)c=mul(s,c,num(s,exponent-j));
                } else if (exponent>=0) c=quot(s,d_fact(s,exponent),d_fact(s,exponent-n));
                else {
                    c=quot(s,d_fact(s,-exponent+n-1),d_fact(s,-exponent-1));
                    if(n%2)c=neg(s,c);
                }
                result=mul(s,mul(s,c,scale),power(s,u,num(s,exponent-n)));
            }
        } else if (!s->t[p].mask && exponent==.5 && n>170) {
            int numerator=d_fact(s,2.0*n-2),denominator=d_fact(s,n-1);
            int two_pow=d_formal(s,POWER,s->two,num(s,2.0*n-1));
            int c=quot(s,numerator,mul(s,denominator,two_pow));
            if (!(n%2)) c=neg(s,c);
            result=mul(s,mul(s,c,scale),power(s,u,num(s,.5-n)));
            rule="平方根用幂法则。下降系数为 (-1)^(n-1) (2n-2)! / (2^(2n-1) (n-1)!)。";
        } else if ((!s->t[p].mask&&n<=170)||n<=32) {
            int c=s->one;
            for (unsigned j=0;j<n;j++)c=mul(s,c,sub(s,p,num(s,j)));
            result=mul(s,mul(s,c,scale),power(s,u,sub(s,p,num(s,n))));
        }
        if (!*rule)rule="连续使用幂法则，系数依次乘 p、p-1、…、p-n+1，幂次降为 p-n，再乘 (u')^n。";
    }
    if (result) {
        if (s->log&&!s->log->full) {
            char arg[192],slope[192];
            describe(s,u,arg,sizeof arg);describe(s,a,slope,sizeof slope);
            explanation(s,"  令 u = %s，D_%c[u] = %s，与 %c 无关，n = %u。",arg,'x'+s->var,slope,'x'+s->var,n);
            if (op==SIN||op==COS)explanation(s,"    %u 除以 4 的余数为 %u。",n,n%4);
        }
        d_record(s,k,n,result,rule);
    }
    return result;
}

/* When a polynomial multiplies exp(g) or sin(g), carrying only its
 * polynomial coefficients prevents exponential growth of product rules.
 * For a trigonometric pair store A sin(g) + B cos(g). */
#define D_DEG 120
static int d_poly_node(Sym *s,const double *p,int d)
{
    int value=s->zero;
    for (int i=d;i>=0;i--) if (p[i]) {
        int piece=mul(s,num(s,fabs(p[i])),power(s,s->v,num(s,i)));
        value=bi(s,p[i]<0?SUB:ADD,value,piece);
    }
    return value;
}
static int d_series(Sym *s,int k,int mult,int fn,unsigned n)
{
    double a[D_DEG+1]={0},b[D_DEG+1]={0},g[D_DEG+1];
    int op=s->t[fn].op,u=s->t[fn].a,p,d,r;
    if (op==POWER && s->t[u].op==ECON) { op=EXP; u=s->t[fn].b; }
    if (op!=EXP && op!=SIN && op!=COS) return 0;
    if (n>512) return 0;
    d=coefficients(s->t,u,s->var,g,D_DEG,NULL);
    if (d<1) return 0;
    p=coefficients(s->t,mult,s->var,op==COS?b:a,D_DEG,NULL);
    if (p<0 || p+n*(d-1)>D_DEG) return 0;
    explanation(s,"  设 g 为内层多项式。第 j 阶导数写为 %s。",op==EXP?"A_j exp(g)":"A_j sin(g) + B_j cos(g)");
    explanation(s,"  %s",op==EXP?"由乘积和链式法则得 A_(j+1) = A_j' + g' A_j。":
                "由乘积和链式法则得 A_(j+1) = A_j' - g' B_j，B_(j+1) = B_j' + g' A_j。");
    for (unsigned order=0;order<n;order++) {
        double aa[D_DEG+1]={0},bb[D_DEG+1]={0};
        for (int i=0;i<=p;i++) {
            if (i) { aa[i-1]+=i*a[i]; bb[i-1]+=i*b[i]; }
            for (int j=1;j<=d;j++) if (g[j]!=0) {
                aa[i+j-1]+=j*g[j]*(op==EXP?a[i]:-b[i]);
                bb[i+j-1]+=j*g[j]*(op==EXP?0:a[i]);
            }
        }
        p+=d-1;
        int nonzero=0;
        for (int i=0;i<=p;i++) {
            if (!isfinite(aa[i]) || !isfinite(bb[i])) return 0;
            if (aa[i]!=0 || bb[i]!=0) nonzero=1;
            a[i]=aa[i];b[i]=bb[i];
        }
        if (!nonzero) return 0;
        if (s->log&&!s->log->full && (order<3 || order==n-1)) {
            char A[220],B[220];
            Sym scratch=*s;
            describe(&scratch,d_poly_node(&scratch,a,p),A,sizeof A);
            if (op==EXP) explanation(s,"    A_%u = %s",order+1,A);
            else {
                describe(&scratch,d_poly_node(&scratch,b,p),B,sizeof B);
                explanation(s,"    A_%u = %s，B_%u = %s",order+1,A,order+1,B);
            }
        } else if (order==3 && n>4) explanation(s,"    中间各阶继续按同一递推式计算。");
    }
    if (op==EXP) r=mul(s,d_poly_node(s,a,p),fn);
    else r=add(s,mul(s,d_poly_node(s,a,p),un(s,SIN,u)),
               mul(s,d_poly_node(s,b,p),un(s,COS,u)));
    if (r) d_record(s,k,n,r,"将最后一阶的系数代回。");
    return r;
}
static int d_pair(Sym *s,int k,int ex,int trig,unsigned n)
{
    int op=s->t[trig].op,exop=s->t[ex].op;
    int u=s->t[ex].a,v=s->t[trig].a;
    if (op!=SIN && op!=COS) return 0;
    if (exop==POWER && s->t[u].op==ECON) u=s->t[ex].b;
    else if (exop!=EXP) return 0;
    int ca=d_slope(s,u),cb=d_slope(s,v);
    if (!ca||!cb||s->t[ca].mask||s->t[cb].mask) return 0;
    double a=s->t[ca].val,b=s->t[cb].val,A=op==SIN,B=op==COS;
    explanation(s,"  写成 exp(u) (A sin(v) + B cos(v))，u' = %.14g，v' = %.14g。",a,b);
    explanation(s,"  由乘积法则得到递推系数 (u'A - v'B, v'A + u'B)。初始 A = %g，B = %g。",A,B);
    if (n<=256) {
        for (unsigned j=0;j<n;j++) {
            double p=a*A-b*B,q=b*A+a*B;
            A=p;B=q;
            if (j<3||j==n-1) explanation(s,"    第 %u 阶 A = %.14g，B = %.14g",j+1,A,B);
        }
    } else {
        explanation(s,"  用复系数 (u' + i v')^n (A + i B) 的快速幂计算同一递推。");
        for (unsigned k0=n;k0;k0>>=1) {
            if (k0&1) {
                double p=a*A-b*B,q=b*A+a*B;
                A=p;B=q;
            }
            if (k0>1) {double p=a*a-b*b,q=2*a*b;a=p;b=q;}
        }
    }
    if (!isfinite(A)||!isfinite(B)||(!A&&!B)) return 0;
    int pair=add(s,mul(s,num(s,A),un(s,SIN,v)),mul(s,num(s,B),un(s,COS,v)));
    int r=mul(s,ex,pair);
    if (r) d_record(s,k,n,r,"将两项的系数代回原来的指数和三角函数。");
    return r;
}
static int d_leibniz(Sym *s,int k,int poly,int f,unsigned n)
{
    double p[13],comb=1;
    int degree=coefficients(s->t,poly,s->var,p,12,NULL);
    if (degree<1 || degree>12) return 0;
    int sum=s->zero;
    explanation(s,"  用莱布尼茨公式，(P f) 的 n 阶导为各项 C(n,j) P^(j) f^(n-j) 之和。");
    explanation(s,"  多项式 P 的次数为 %d，高于此阶的导数为 0。",degree);
    for (unsigned j=0;j<=n && j<=(unsigned)degree;j++) {
        int part=d_fast(s,f,n-j);
        if (!part) return 0;
        int c=d_poly_node(s,p,degree-(int)j);
        int term=mul(s,num(s,comb),mul(s,c,part));
        sum=add(s,sum,term);
        if (!sum) return 0;
        if (s->log&&!s->log->full) {
            char str[280];describe(s,term,str,sizeof str);
            explanation(s,"    j = %u，C(%u,%u) = %.15g，本项 = %s",j,n,j,comb,str);
        }
        for (int i=0;i<degree-(int)j;i++) p[i]=(i+1)*p[i+1];
        comb*=((double)n-j)/(j+1);
    }
    d_record(s,k,n,sum,"合并各项。");
    return sum;
}
/* Rational and algebraic functions remain compact in the basis
 * P_j Q^(p-j). Differentiate the coefficients one order at a time. */
static int d_rational_power(Sym *s,int k,unsigned n)
{
    const Node *node=s->t+k;
    int q=node->a,base=s->one,first=0,op=node->op;
    double p=-1;
    if (n>D_DEG) return 0;
    if (op==DIV) {q=node->b; base=node->a;}
    else if (op==POWER && !s->t[node->b].mask) {
        p=s->t[node->b].val;
        if (p>=0 && floor(p)==p) return 0;
    } else if (op==SQRT) p=.5;
    else if (op==LN || op==ATAN) {
        if (op==LN && s->t[q].op==ABS)q=s->t[q].a;
        StepLog *saved=s->log;s->log=NULL;
        base=diff(s,q);s->log=saved;
        if (op==ATAN) q=add(s,s->one,sq(s,q));
        first=1;
    } else return 0;
    if (!q || !base) return 0;
    double a[D_DEG+1]={0},b[D_DEG+1]={0};
    int d=coefficients(s->t,q,s->var,b,D_DEG,NULL);
    int m=coefficients(s->t,base,s->var,a,D_DEG,NULL);
    if (d<1 || m<0 || m+(n-first)*(d-1)>D_DEG) return 0;
    if (s->log&&!s->log->full) {
        char Q[220],P[220];
        describe(s,q,Q,sizeof Q);describe(s,base,P,sizeof P);
        if (first) explanation(s,"  先用链式法则求一阶导数 (%s)/(%s)。",P,Q);
        explanation(s,"  取 P_0 = %s，Q = %s，p = %.14g。对 P_0 Q^p 再求 %u 次导数。",P,Q,p,n-first);
        explanation(s,"  将第 j 次求导的结果写成 P_j Q^(p-j)。由乘积法则得 P_(j+1) = Q P_j' + (p-j) Q' P_j。");
    }
    for (unsigned z=0;z<n-first;z++) {
        double c[D_DEG+1]={0};
        for (int i=0;i<=m;i++)if(a[i])
            for (int j=0;j<=d;j++)if(b[j]&&(i+j))
                c[i+j-1]+=(i+(p-z)*j)*a[i]*b[j];
        m+=d-1;
        for (int i=0;i<=m;i++) {
            if (!isfinite(c[i]))return 0;
            a[i]=c[i];
        }
        if (s->log&&!s->log->full&&(z<3||z==n-first-1)) {
            Sym scratch=*s;
            char text[220];describe(&scratch,d_poly_node(&scratch,a,m),text,sizeof text);
            explanation(s,"    P_%u = %s",z+1,text);
        }
    }
    int result=mul(s,d_poly_node(s,a,m),power(s,q,num(s,p-(n-first))));
    if (result)d_record(s,k,n,result,"代回最后的多项式及幂次。");
    return result;
}
static int d_product_trig(Sym *s,int k,int a,int b,unsigned n)
{
    int A=s->t[a].op,B=s->t[b].op;
    if ((A!=SIN&&A!=COS)||(B!=SIN&&B!=COS))return 0;
    int u=s->t[a].a,v=s->t[b].a;
    if(A==COS&&B==SIN){int temp=u;u=v;v=temp;}
    int op=A==B?COS:SIN;
    int plus=un(s,op,add(s,u,v)),minus=un(s,op,sub(s,u,v));
    int terms=A==SIN&&B==SIN?sub(s,minus,plus):add(s,minus,plus);
    if (!terms)return 0;
    d_record(s,k,0,quot(s,terms,s->two),"用积化和差公式把乘积改写为和差。");
    int r=quot(s,d_fast(s,terms,n),s->two);
    if(r)d_record(s,k,n,r,"分别求导并合并，保留系数 1/2。");
    return r;
}
static int d_fast(Sym *s,int k,unsigned n)
{
    const Node *node=s->t+k;
    int a=node->a,b=node->b,op=node->op,r=0;
    if (s->limit || !k) return 0;
    if (++s->visits>50000) {s->limit=1;return 0;}
    if (!n) return k;
    if (independent(s,k)) {
        d_record(s,k,n,s->zero,"当前变量未出现，任意正阶导数均为 0。");
        return s->zero;
    }
    if (n==1) return diff(s,k);
    if (op==X+s->var) {
        d_record(s,k,n,s->zero,"一次函数在二阶及以上的导数均为 0。");
        return s->zero;
    }
    if (op==NEG||op==ADD||op==SUB) {
        int left=d_fast(s,a,n);
        if (left) r=op==NEG?neg(s,left):bi(s,op,left,d_fast(s,b,n));
        if (r) d_record(s,k,n,r,"用线性法则将各项的同阶导数合并。");
        return r;
    }
    if (op==MUL||op==DIV) {
        if (independent(s,b)) r=bi(s,op,d_fast(s,a,n),b);
        else if (op==MUL && independent(s,a)) r=mul(s,a,d_fast(s,b,n));
        if (r) {d_record(s,k,n,r,"将与当前变量无关的因子提出。");return r;}
        if (op==DIV && independent(s,a)) {
            int u=b,expn=num(s,-1);
            if (s->t[b].op==POWER && independent(s,s->t[b].b)) {
                u=s->t[b].a;expn=neg(s,s->t[b].b);
            }
            int inv=object(s,POWER,u,expn,0);
            if (!inv||!expn) return 0;
            r=mul(s,a,d_affine(s,inv,POWER,u,expn,n));
            if (r) d_record(s,k,n,r,"将分母改写为负幂，再乘回常数分子。");
        } else if (op==MUL) {
            r=d_product_trig(s,k,a,b,n);
            if (!r) r=d_pair(s,k,a,b,n);
            if (!r) r=d_pair(s,k,b,a,n);
            if (!r) r=d_series(s,k,a,b,n);
            if (!r) r=d_series(s,k,b,a,n);
            if (!r) r=d_leibniz(s,k,a,b,n);
            if (!r) r=d_leibniz(s,k,b,a,n);
        }
        if (r) return r;
    } else if (op==POWER && exact(s,b,2) && (s->t[a].op==SIN || s->t[a].op==COS)) {
        r=d_product_trig(s,k,a,a,n);
        if (r) return r;
    } else if (op==SQRT) {
        r=d_affine(s,k,POWER,a,num(s,.5),n);
        if (r)return r;
    } else if (op==POWER && independent(s,a)) {
        if (s->t[a].op==ECON) r=d_affine(s,k,EXP,b,0,n);
        else {
            int slope=d_slope(s,b);
            if (slope) {
                int c=mul(s,slope,un(s,LN,a));
                r=mul(s,k,d_scale_power(s,c,n));
                if (r) d_record(s,k,n,r,"固定底数 a > 0，且指数 u 为一次式。每阶乘以 u' ln(a)。");
            }
        }
        if (r) return r;
    } else if (op==SIN||op==COS||op==EXP||op==SINH||op==COSH||
               op==LN||op==LOG2||op==LOG10||(op==POWER&&independent(s,b))) {
        if (op==LN && s->t[a].op==ABS) a=s->t[a].a;
        r=d_affine(s,k,op,a,b,n);
        if (r) return r;
        r=d_series(s,k,s->one,k,n);
        if (r) return r;
    }
    r=d_rational_power(s,k,n);
    if (r)return r;
    if (op==MUL||op==POWER||op==DIV) {
        double p[D_DEG+1];
        int deg=coefficients(s->t,k,s->var,p,D_DEG,NULL);
        if (deg<0) return 0;
        if (n>(unsigned)deg) r=s->zero;
        else {
            for (unsigned j=0;j<n;j++) {
                for (int i=0;i<deg;i++) p[i]=(i+1)*p[i+1];
                deg--;
            }
            r=d_poly_node(s,p,deg);
        }
        if (r)d_record(s,k,n,r,"先展开多项式。每次求导将系数乘以原幂次，再把幂次减一。");
    }
    return r;
}

/* A failed fast path leaves no speculative steps or arena allocations.
 * Explicit repeated differentiation is bounded by visited nodes and work,
 * never by the order parameter for functions with a closed form. */
static int d_block(Sym *s,int k,unsigned n,unsigned start)
{
    if (n>=4) {
        Sym saved=*s;
        StepLog savedlog={0};
        if (s->log) savedlog=*s->log;
        explanation(s,"\n第 %u 至 %u 步  对 %c 连续求导 %u 次。",start+1,start+n,'x'+s->var,n);
        int r=d_fast(s,k,n);
        if (r&&!s->limit) return r;
        *s=saved;
        if (s->log) {
            *s->log=savedlog;
            if (savedlog.buf&&savedlog.len<savedlog.cap) savedlog.buf[savedlog.len]=0;
        }
    }
    for (unsigned j=0;j<n;j++) {
        if (j>=512) {s->limit=1;return 0;}
        explanation(s,"\n第 %u 步  对 %c 求导。",start+j+1,'x'+s->var);
        k=diff(s,k);
        if (!k||s->limit) return 0;
        if (s->log&&!s->log->full) {
            char text[720];describe(s,k,text,sizeof text);
            explanation(s,"  第 %u 阶结果 = %s",start+j+1,text);
        }
        if (independent(s,k) && j+1<n) {
            explanation(s,"  结果中不再含 %c。从第 %u 阶起，本组后续导数都为 0。",'x'+s->var,start+j+2);
            return s->zero;
        }
    }
    return k;
}
static int d_run(const Expr *e,int var,unsigned n,const char *axes,
                 char *out,size_t cap,char *err,StepLog *log)
{
    Sym s;
    int k;
    if (out&&cap)out[0]=0;
    if (!out||cap<2||!n) {strcpy(err,"请输入正整数阶数并提供输出空间。");return 0;}
    if (!sym_init(&s,e,var,log,err))return 0;
    s.tracing=1;
    k=e->root;
    if (log) {
        char formula[EXPRLEN+8];describe(&s,k,formula,sizeof formula);
        explanation(&s,"原函数 f = %s",formula);
        if (axes) explanation(&s,"按 %s 从左至右依次求偏导。每一步把其余变量视为常数。",axes);
        else explanation(&s,"对 %c 求 %u 阶导数。其余变量均视为常数。",'x'+var,n);
    }
    if (!axes) k=d_block(&s,k,n,0);
    else for (unsigned i=0;i<n;) {
        unsigned end=i+1;
        while (end<n && axes[end]==axes[i])end++;
        s.var=axes[i]-'x';s.bit=1<<s.var;
        s.v=object(&s,X+s.var,0,0,0);
        k=d_block(&s,k,end-i,i);
        if (!k||s.limit)break;
        if (exact(&s,k,0)&&end<n) {
            explanation(&s,"  当前结果是常数 0，剩余各次偏导也为 0。");
            break;
        }
        i=end;
    }
    if (k&&!s.limit) {
        s.visits=0;s.dst=out;s.len=0;s.cap=cap;
        print_node(&s,k,0);
    }
    if (s.limit) strcpy(err,"中间式或结果超过符号计算容量。请先化简或分项求导。");
    else if (!k) strcpy(err,"该表达式暂不支持此阶符号求导，或中间系数超出范围。请检查定义域及阶数。");
    else {
        explanation(&s,"\n最终结果 = %s",out);
        if (s.t[k].mask&D_FORMAL) explanation(&s,"系数过大或过小，保留阶乘或乘方的符号形式，无法直接作图或用双精度求值。");
        explanation(&s,"结论仅在原式具有相应阶导数、各步运算均有定义的区域成立。");
    }
    free(s.t);
    if (*err) {out[0]=0;return 0;}
    return 1;
}
int expr_nth(const Expr *e,int var,unsigned order,char *out,size_t cap,char *err,StepLog *log)
{
    return d_run(e,var,order,NULL,out,cap,err,log);
}
int expr_mixed(const Expr *e,const char *axes,char *out,size_t cap,char *err,StepLog *log)
{
    unsigned n=0;
    if (out&&cap)out[0]=0;
    if (axes)while (axes[n]) {
        if (axes[n]<'x'||axes[n]>'z'||n>=EXPRLEN-1) {
            strcpy(err,"混合偏导顺序只能包含小写 x、y、z，且长度不能超过输入框上限。");return 0;
        }
        ++n;
    }
    if (!n) {strcpy(err,"请输入偏导变量顺序，例如 xxy。");return 0;}
    return d_run(e,axes[0]-'x',n,axes,out,cap,err,log);
}
