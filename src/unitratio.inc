/* Exact conjugate-pair construction for a unit binomial. Keep radicals
   symbolic, including the golden-ratio cosines, through differentiation. */
static int twice_angle(Sym *s,int j,int n,int sine)
{
    int k=2*j<=n?j:n-j,sign=!sine&&2*j>n;
    int u;
    if(2*k==n)u=sine?s->two:s->zero;
    else if(3*k==n)u=sine?un(s,SQRT,num(s,3)):s->one;
    else if(6*k==n)u=sine?s->one:un(s,SQRT,num(s,3));
    else if(4*k==n)u=un(s,SQRT,s->two);
    else if(5*k==n||5*k==2*n){
        int g=un(s,SQRT,num(s,5));
        if(sine)u=un(s,SQRT,quot(s,bi(s,5*k==n?SUB:ADD,num(s,5),g),s->two));
        else u=quot(s,bi(s,5*k==n?ADD:SUB,g,s->one),s->two);
    }else u=mul(s,s->two,un(s,sine?SIN:COS,binom_angle(s,k,n)));
    return sign?neg(s,u):u;
}
/* General cubic remainder over x^4+1. Solve the four equations in the
   quadratic factors simultaneously; exact cancellation removes all logs
   for the symmetric numerator 1+x^2. */
static int quartic_remainder(Sym *s,const double *p,int d)
{
    int co[4];for(int j=0;j<4;j++)co[j]=j<=d?int_fraction_number(s,p[j]):s->zero;
    int r=un(s,SQRT,s->two),v=s->v;
    int a=quot(s,sub(s,co[2],co[0]),r),b=quot(s,sub(s,co[1],co[3]),r);
    int sum=s->zero;
    char x=(char)('x'+s->var);
    explanation(s,"1. 因式分解。设 r = sqrt(2)，由平方差公式");
    explanation(s,"   1+%c^4 = (%c²+1)²−2%c² = Q₋ Q₊，其中 Q₋ = %c²−r%c+1，Q₊ = %c²+r%c+1。",x,x,x,x,x,x,x);
    explanation(s,"2. 部分分式。设 P/(1+%c^4) = (A%c+B)/Q₋ + (C%c+D)/Q₊。",x,x,x);
    explanation(s,"   通分后分子为 (A+C)%c³ + [B+D+r(A−C)]%c² + [A+C+r(B−D)]%c + B+D。",x,x,x);
    explanation(s,"   比较系数得 A+C = %.15g，B+D = %.15g，r(A−C) = %.15g，r(B−D) = %.15g。",
        d==3?p[3]:0,p[0],(d>=2?p[2]:0)-p[0],(d>=1?p[1]:0)-(d==3?p[3]:0));
    if(exact(s,a,0)&&exact(s,b,0)&&exact(s,co[3],0)&&exact(s,co[0],1)){
        explanation(s,"   因此 A=C=0，B=D=1/2。分式恰为 (1/Q₋+1/Q₊)/2。");
        explanation(s,"   核对分子  (Q₋+Q₊)/2 = 1+%c²，所以不需要对数项。",x);
    }
    explanation(s,"3. 配方。Q₋ = [(r%c−1)²+1]/2，Q₊ = [(r%c+1)²+1]/2。",x,x);
    explanation(s,"   每项的分子先分离出 Q 的导数的倍数。再令 u = r%c ∓ 1，du = r d%c，",x,x);
    explanation(s,"   ∫d%c/Q = (2/r) ∫du/(1+u²) = r atan(u)。",x);
    for(int k=0;k<2;k++){
        int A=quot(s,bi(s,k?SUB:ADD,co[3],a),s->two),B=quot(s,bi(s,k?SUB:ADD,co[0],b),s->two);
        int Q=add(s,bi(s,k?ADD:SUB,sq(s,v),mul(s,r,v)),s->one);
        int arg=bi(s,k?ADD:SUB,mul(s,r,v),s->one);
        int c=quot(s,A,s->two),t=bi(s,k?SUB:ADD,mul(s,r,B),A);
        int term=add(s,mul(s,c,un(s,LN,Q)),mul(s,t,un(s,ATAN,arg)));
        if(!term)return 0;
        int_trace(s,k?"   C = %s，D = %s。这一项的原函数是 %s。":"   A = %s，B = %s。这一项的原函数是 %s。",A,B,term);
        sum=add(s,sum,term);
    }
    explanation(s,"4. 合并两项。两个二次因子始终为正，两个 atan 项可在整个实轴上连续使用。");
    if(exact(s,a,0)&&exact(s,b,0)&&exact(s,co[3],0)&&exact(s,co[0],1)){
        int u=mul(s,r,v);
        sum=quot(s,add(s,un(s,ATAN,sub(s,u,s->one)),un(s,ATAN,add(s,u,s->one))),r);
        explanation(s,"   验算。系数 r/2 = 1/r。求导时两项分别得到 1/(2Q₋) 和 1/(2Q₊)，通分即为原式。");
    }
    return sum;
}
static int unit_build(Sym *s,int numerator,int denominator)
{
    double q[19],p[65];
    int n=coefficients(s->t,denominator,s->var,q,18,NULL);
    if(n<1||q[0]!=1||q[n]!=1)return 0;
    for(int k=1;k<n;k++)if(q[k]!=0)return 0;
    int d=coefficients(s->t,numerator,s->var,p,64,NULL);
    if(d<0)return 0;
    int v=s->v;char x=(char)('x'+s->var);
    if(n==4&&d>0&&d<4&&(d!=1||p[0]!=0))return quartic_remainder(s,p,d);
    if(d>0||p[0]!=1)return 0;
    if(n==1){
        int u=add(s,v,s->one);
        explanation(s,"1. 定义域。分母在 %c=−1 为零。分别考虑 −1 两侧的开区间。",x);
        explanation(s,"2. 对数换元。令 u = 1+%c，则 du = d%c，积分变为 ∫du/u。",x,x);
        explanation(s,"3. 由 (ln|u|)' = 1/u 得 ln|u|，代回 u = 1+%c。",x);
        explanation(s,"4. 验算。在每个区间上链式求导，得到 1/(1+%c)，两段的积分常数可以不同。",x);
        return lnabs(s,u);
    }
    if(n==2){
        explanation(s,"1. 分母始终为正。作三角换元 %c = tan(u)，取 −pi/2 < u < pi/2。",x);
        explanation(s,"2. d%c = (1+tan²(u)) du，分母 1+%c² = 1+tan²(u)。",x,x);
        explanation(s,"3. 约去公因子，∫d%c/(1+%c²) = ∫du = u。代回 u = atan(%c)。",x,x,x);
        explanation(s,"4. 验算。atan(%c) 的导数为 1/(1+%c²)，在整个实轴成立。",x,x);
        return un(s,ATAN,v);
    }
    explanation(s,"1. 因式分解。令 D(%c)=1+%c^%d。D 的根 r 满足 r^%d=−1，故辐角为 j*pi/%d，j 为奇数。",x,x,n,n,n);
    explanation(s,"   将共轭根 exp(±iθ) 合并。记 a=2cos(θ)，b=2sin(θ)>0，有 a²+b²=4。");
    explanation(s,"   Q = (%c−r)(%c−共轭r) = %c²−a%c+1 = [(2%c−a)²+b²]/4。",x,x,x,x,x);
    int first=n%2?add(s,v,s->one):s->one,prod=first;
    int A[9],B[9],Q[9];
    for(int i=0;i<n/2;i++){
        A[i]=twice_angle(s,2*i+1,n,0);B[i]=twice_angle(s,2*i+1,n,1);
        Q[i]=add(s,sub(s,sq(s,v),mul(s,A[i],v)),s->one);
        prod=mul(s,prod,Q[i]);if(!prod||!B[i])return 0;
        explanation(s,"   第 %d 对根，θ = %d*pi/%d。",i+1,2*i+1,n);
        int_trace(s,"   a = %s，b = %s，Q = %s。",A[i],B[i],Q[i]);
    }
    if(n%2)explanation(s,"   另有单实根 −1，对应一次因子 %c+1。",x);
    int_trace(s,"   所以 D = %s。",prod,0,0);
    explanation(s,"2. 部分分式。每个单根对应 1/(%c−r) 的系数是 1/D'(r) = 1/(%d r^%d) = −r/%d。",x,n,n-1,n);
    explanation(s,"   提出 1/%d 后，共轭两项通分，分子为 −(r+共轭r)%c + 2r·共轭r = 2−a%c。",n,x,x);
    int total=s->zero,split=s->zero;
    if(n%2){
        total=lnabs(s,first);split=quot(s,s->one,first);
        explanation(s,"   r = −1 贡献 1/(%c+1)，积分为 ln|%c+1|。",x,x);
    }
    for(int i=0;i<n/2;i++)split=add(s,split,quot(s,sub(s,s->two,mul(s,A[i],v)),Q[i]));
    int_trace(s,"   整个分式 = (%s)/%s。",split,num(s,n),0);
    explanation(s,"3. 逐项积分。Q' = 2%c−a，把 2−a%c 写为 −(a/2) Q' + b²/2。",x,x);
    explanation(s,"   第一项给出 −(a/2) ln(Q)。第二项令 u=(2%c−a)/b，d%c=b du/2，得到 b∫du/(1+u²)=b atan(u)。",x,x);
    for(int i=0;i<n/2;i++){
        int a=A[i],b=B[i],arg=quot(s,sub(s,mul(s,s->two,v),a),b);
        if(exact(s,a,0))arg=v;
        if(4*(2*i+1)==n||4*(n-2*i-1)==n)
            arg=bi(s,s->t[a].val>0?SUB:ADD,mul(s,b,v),s->one);
        int angle=mul(s,b,un(s,ATAN,arg)),logterm=quot(s,mul(s,a,un(s,LN,Q[i])),s->two);
        int term=sub(s,angle,logterm);if(!term)return 0;
        if(s->log){
            char nu[256],de[256],ft[512];
            describe(s,sub(s,s->two,mul(s,a,v)),nu,sizeof nu);
            describe(s,Q[i],de,sizeof de);describe(s,term,ft,sizeof ft);
            explanation(s,"   ∫ (%s)/(%s) d%c = %s。",nu,de,x,ft);
        }
        total=add(s,total,term);
    }
    explanation(s,"4. 合并。将各项相加，再除以 %d。%s",n,n%2?"原式在 −1 处无定义，两侧积分常数独立。":"原式在整个实轴连续。");
    explanation(s,"   验算。每个二次项的导数为 [−a(2%c−a)+b²]/(2Q) = (2−a%c)/Q。按第 2 步通分即得原式。",x,x);
    return quot(s,total,num(s,n));
}
static int unit_primitive(Sym *s,int a,int b)
{
    Sym orig=*s; StepLog prev={0};if(s->log)prev=*s->log;
    int r=unit_build(s,a,b);
    if(r&&!s->limit){
        char formula[1000];Sym copy=*s;copy.cap=sizeof formula;copy.dst=formula;copy.len=copy.visits=0;
        print_node(&copy,r,0);
        if(!copy.limit)return r;
    }
    *s=orig;
    if(s->log){*s->log=prev;if(prev.buf&&prev.len<prev.cap)prev.buf[prev.len]=0;}
    return 0;
}

/* A general polynomial numerator over 1 +/- x^n. Combine coefficients
   sharing the same reference angle before creating radical expressions.
   At r^n=+/-1, the simple-pole coefficient is -r*P(r)/n. */
static int moment(Sym *s,const double *p,int n,int j,int sine)
{
    double c[10]={0};
    for(int m=0;m<n;m++)if(p[m]){
        int k=(m+1)*j%(2*n),sign=1;
        if(k>n){k=2*n-k;if(sine)sign=-1;}
        if(2*k>n){k=n-k;if(!sine)sign=-sign;}
        c[k]+=sign*p[m];
    }
    int r=s->zero;
    for(int k=0;k<=n/2;k++)if(c[k]){
        int val=k?twice_angle(s,k,n,sine):(sine?s->zero:s->two);
        r=add(s,r,mul(s,int_fraction_number(s,c[k]),val));
    }
    return r;
}
static int unit_general(Sym *s,int k)
{
    const Node *f=&s->t[k];
    double p[65]={0},q[19]={0},div[65]={0};
    int n=coefficients(s->t,f->b,s->var,q,18,NULL);
    if(n<3||q[0]!=1||fabs(q[n])!=1)return 0;
    for(int i=1;i<n;i++)if(q[i])return 0;
    int d=coefficients(s->t,f->a,s->var,p,64,NULL);
    if(d<=0)return 0;
    for(int i=d+1;i<n;i++)p[i]=0;
    for(int i=d;i>=n;i--){
        div[i-n]=p[i]/q[n];
        p[i-n]-=div[i-n];
        if(!isfinite(p[i-n]))return 0;
    }
    Sym saved=*s;StepLog prev={0};if(s->log)prev=*s->log;
    int poly=poly_sum(s,div,d-n,1),z=s->zero,v=s->v;
    if(d>=n)int_trace(s,"长除法。多项式商为 %s，逐项积分得 %s。",poly_sum(s,div,d-n,0),poly,0);
    int_trace(s,"剩余真分式为 R/D，R = %s，D = %s。",poly_sum(s,p,n-1,0),f->b,0);
    explanation(s,"部分分式。在单根 r 处，1/(t−r) 的系数为 R(r)/D'(r) = −r R(r)/%d。t 代表积分变量。",n);
    explanation(s,"把 1/%d 提到外面。非实根 r 取上半平面的一支，记 a+bi=2r，U+Vi=2rR(r)。",n);
    explanation(s,"共轭两项合并得 [−U(t−a/2)+Vb/2]/Q，Q = t²−at+1。");
    explanation(s,"用 Q'=2t−a 和 4Q=(2t−a)²+b²，原函数为 −U ln(Q)/2 + V atan((2t−a)/b)。");
    for(int j=q[n]>0;j<=n;j+=2){
        int u=moment(s,p,n,j,0),item=0;
        if(!j||j==n){
            int arg=bi(s,j?ADD:SUB,v,s->one);
            item=neg(s,quot(s,mul(s,u,lnabs(s,arg)),s->two));
            int_trace(s,"实根 %s 对应的原函数为 %s。",num(s,j?-1:1),item,0);
        }else{
            int a=twice_angle(s,j,n,0),b=twice_angle(s,j,n,1);
            int w=moment(s,p,n,j,1);
            int den=add(s,sub(s,sq(s,v),mul(s,a,v)),s->one);
            int arg=quot(s,sub(s,mul(s,s->two,v),a),b);
            item=sub(s,mul(s,w,un(s,ATAN,arg)),quot(s,mul(s,u,un(s,LN,den)),s->two));
            explanation(s,"辐角 %d*pi/%d。",j,n);
            int_trace(s,"   Q = %s，U = %s，V = %s。",den,u,w);
            int_trace(s,"   得 %s。",item,0,0);
        }
        z=add(s,z,item);
        if(!z||s->limit)break;
    }
    int r=add(s,poly,quot(s,z,num(s,n)));
    if(r&&!s->limit){
        Sym tmp=*s;char buf[1000];
        tmp.visits=0;tmp.dst=buf;tmp.cap=sizeof buf;tmp.len=0;print_node(&tmp,r,0);
        if(!tmp.limit){
            explanation(s,"把各根的贡献相加后除以 %d，再加回已积分的多项式商。",n);
            return r;
        }
    }
    *s=saved;
    if(s->log){*s->log=prev;if(prev.buf&&prev.len<prev.cap)prev.buf[prev.len]=0;}
    return 0;
}
