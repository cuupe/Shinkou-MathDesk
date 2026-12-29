/* Real logarithm/arctangent primitive of a*x^m/(b+c*x^n). Pair
 * conjugate poles of 1 +/- t^n without a numerical polynomial solver. */
static int binom_angle(Sym *s,int p,int n)
{
    int a=p,b=n;
    while (b) { int u=a%b;a=b;b=u; }
    return quot(s,mul(s,num(s,p/a),s->pi),num(s,n/a));
}
/* Return the magnitude and store the sign separately. Exact vanishing
   cases come from the integer angle, never from a tolerance on sin(pi). */
static int binom_component(Sym *s,int p,int n,int op,int *sign)
{
    p%=2*n;
    *sign=1;
    if (p>n) {p=2*n-p;if (op==SIN)*sign=-1;}
    if (2*p>n) {p=n-p;if (op==COS)*sign=-1;}
    if (p==0) return op==COS?s->one:s->zero;
    if (2*p==n) return op==SIN?s->one:s->zero;
    if ((op==COS && 3*p==n)||(op==SIN && 6*p==n)) return num(s,0.5);
    return un(s,op,binom_angle(s,p,n));
}

static int binom_primitive(Sym *s,int k)
{
    const Node *node=s->t+k;
    if (node->op!=DIV) return 0;
    double p[19],q[19];
    int n=coefficients(s->t,node->b,s->var,q,18,NULL);
    if (n<3 || !q[0] || !q[n]) return 0;
    int m=coefficients(s->t,node->a,s->var,p,18,NULL);
    if (m<0 || m>=n || !p[m]) return 0;
    for (int i=0;i<m;i++) if (p[i]) return 0;
    for (int i=1;i<n;i++) if (q[i]) return 0;
    Sym original=*s;
    int plus=(q[0]>0)==(q[n]>0);
    int terms[19]={0},signs[19]={0};
    int d=num(s,n),a=int_fraction_number(s,p[m]),b=int_fraction_number(s,q[0]);
    int scale_id=s->one;
    if (fabs(q[0])!=fabs(q[n])) {
        double ratio=fabs(q[n]/q[0]);
        if (!isfinite(ratio)||!ratio) goto fail;
        double exact_root=round(pow(ratio,1.0/n));
        if (exact_root>0 && pow(exact_root,n)==ratio) scale_id=num(s,exact_root);
        else {
            int h=quot(s,int_fraction_number(s,fabs(q[n])),int_fraction_number(s,fabs(q[0])));
            scale_id=power(s,h,quot(s,s->one,d));
        }
    }
    int t=mul(s,scale_id,s->v);
    int m1=power(s,scale_id,num(s,m+1));
    int factor0=quot(s,a,mul(s,b,m1));
    if (!t || !m1 || !factor0 || exact(s,m1,0) || exact(s,factor0,0)) goto fail;
    int total=s->zero;
    for (int j=plus;j<=n;j+=2) {
        if (!j || j==n) {
            /* The residue at a real root r is -r^(m+1)/n. */
            int sign=(j==n && !(m%2))?1:-1;
            int term=lnabs(s,bi(s,j==0?SUB:ADD,t,s->one));
            total=bi(s,sign<0?SUB:ADD,total,term);
            terms[j]=term;signs[j]=sign;
        } else {
            int sc,ss,sC,sS;
            int c=binom_component(s,j,n,COS,&sc);
            int h=binom_component(s,j,n,SIN,&ss);
            int C=binom_component(s,(m+1)*j,n,COS,&sC);
            int S=binom_component(s,(m+1)*j,n,SIN,&sS);
            if (!c || !h || !C || !S || ss<0) goto fail;
            int op=sc>0?SUB:ADD;
            int Q=add(s,bi(s,op,sq(s,t),mul(s,mul(s,s->two,c),t)),s->one);
            int L=mul(s,C,un(s,LN,Q));
            int T=mul(s,mul(s,s->two,S),un(s,ATAN,quot(s,bi(s,op,t,c),h)));
            if (!L || !T) goto fail;
            total=bi(s,sC>0?SUB:ADD,total,L);
            total=bi(s,sS>0?ADD:SUB,total,T);
            terms[j]=bi(s,sS>0?ADD:SUB,sC>0?neg(s,L):L,T);
            if (!terms[j]) goto fail;
        }
        if (!total || s->limit) goto fail;
    }
    int result=mul(s,quot(s,factor0,d),total);
    if (!result || s->limit || exact(s,result,0)) goto fail;
    /* Preserve room for the caller's integration constant. */
    char rendered[995];
    Sym preview=*s;
    preview.dst=rendered;preview.len=0;preview.cap=sizeof rendered;preview.visits=0;
    print_node(&preview,result,0);
    if (preview.limit) goto fail;
    int_trace(s,"二项式分母  令 t = %s，dt = (%s) d%s。",t,scale_id,s->v);
    int_trace(s,"换元后提出系数 %s。",factor0,0,0);
    explanation(s,"剩余真分式为 t^%d / (1 %c t^%d)。分母的根 r 满足 r^%d = %d。",
                m,plus?'+':'-',n,n,plus?-1:1);
    explanation(s,"在单根 r 处，部分分式 1/(t-r) 的系数为 r^%d / Q'(r) = -r^%d/%d。",
                m,m+1,n);
    explanation(s,"提取共同因子 1/%d。对实根使用 ln|t-r|。将非实根按共轭对合并为实二次分式。",n);
    explanation(s,"记 θ 为上半平面根的辐角，c = cos θ，h = sin θ，A = cos(%dθ)，B = sin(%dθ)。",m+1,m+1);
    explanation(s,"合并后分子是 -2A(t-c)+2Bh，分母是 (t-c)²+h²。两项分别积分为");
    explanation(s,"-A ln((t-c)²+h²) 与 2B atan((t-c)/h)。以下各项已换回原变量。");
    for (int j=plus;j<=n;j+=2) {
        char text[300];
        describe(s,terms[j],text,sizeof text);
        if (j==0 || j==n) explanation(s,"  实根 %d  %s%s",j?-1:1,signs[j]<0?"-":"",text);
        else explanation(s,"  θ = %d pi/%d  %s",j,n,text);
    }
    explanation(s,"各项相加，乘回 1/%d 和换元系数。只在原分母不为零的各区间内使用。",n);
    return result;
fail:
    *s=original;
    return 0;
}
