/* A structural certificate of degree and leading sign. Reject possible
   cancellations instead of inferring an exact degree from rounded samples. */
typedef struct { int deg,sign; } LgPoly;
static LgPoly lg_poly(const Node *t,int n,int var)
{
    const Node *p=t+n;
    const LgPoly bad={-1,0},one={0,1},zero={0,0};
    if(p->op==X+var)return (LgPoly){1,1};
    if(p->op==NUM)return (LgPoly){0,(p->val>0)-(p->val<0)};
    if(p->op==PICON||p->op==ECON||p->op==TAU)return one;
    if(!p->a)return bad;
    LgPoly a=lg_poly(t,p->a,var);
    if(a.deg<0)return bad;
    if(p->op==NEG){a.sign=-a.sign;return a;}
    if(p->op==EXP&&a.deg==0)return one;
    if(p->op==SQRT&&a.deg==0&&a.sign>=0)return a;
    if(p->op==POWER&&t[p->b].op==NUM&&t[p->b].val==2&&a.deg<=1)
        return (LgPoly){2*a.deg,a.sign*a.sign};
    if(!p->b)return bad;
    LgPoly b=lg_poly(t,p->b,var);
    if(b.deg<0)return bad;
    switch(p->op){
    case ADD:case SUB:
        if(p->op==SUB)b.sign=-b.sign;
        if(a.deg>b.deg||!b.sign)return a;
        if(b.deg>a.deg||!a.sign)return b;
        return a.sign==b.sign?a:bad;
    case DIV:
        if(b.deg||!b.sign)return bad;
        a.sign*=b.sign;
        return a;
    case MUL:
        if(!a.sign||!b.sign)return zero;
        if(a.deg+b.deg>2)return bad;
        return (LgPoly){a.deg+b.deg,a.sign*b.sign};
    default:return bad;
    }
}

int logistic_primitive(const Expr *f,int var,char *out,size_t cap,char *err,StepLog *log)
{
    if(!out||!cap)return 0;
    *out=0;
    if(!f||var<0||var>2||expr_vars(f)!=(1<<var))return 0;
    const Node *t=f->nodes,*p=t+f->root;
    int neg=0;
    while(p->op==NEG){neg=!neg;p=t+p->a;}
    if(p->op!=DIV||t[p->a].mask||t[p->b].op!=ADD)return 0;
    int k=p->a,a=t[p->b].a,m=t[p->b].b,b=0,q;
    if(t[a].mask){int swap=a;a=m;m=swap;}
    if(t[a].mask||lg_poly(t,a,var).sign!=1)return 0;
    if(t[m].op==MUL){
        b=t[m].a;m=t[m].b;
        if(t[b].mask){int swap=b;b=m;m=swap;}
        if(t[b].mask||lg_poly(t,b,var).sign!=1)return 0;
    }
    if(t[m].op==EXP)q=t[m].a;
    else if(t[m].op==POWER&&t[t[m].a].op==ECON)q=t[m].b;
    else return 0;
    LgPoly cert=lg_poly(t,q,var);
    if(cert.deg!=2||cert.sign!=1)return 0;
    char text[4][RESLEN],x=(char)('x'+var);
    const int arg[]={k,a,b,q};
    for(int i=0;i<4;i++){
        if(!arg[i]){strcpy(text[i],"1");continue;}
        Sym s={0};
        s.t=f->nodes;s.dst=text[i];s.cap=sizeof text[i];
        print_node(&s,arg[i],0);
        if(s.limit)return 0;
    }
    int plain=!neg&&t[k].op==NUM&&t[k].val==1&&t[a].op==NUM&&t[a].val==1
        &&(!b||(t[b].op==NUM&&t[b].val==1))&&t[t[q].a].op==X+var&&
        ((t[q].op==POWER&&t[t[q].b].op==NUM&&t[t[q].b].val==2)||
         (t[q].op==MUL&&t[t[q].b].op==X+var));
    StepLog body={out,0,cap,0};
    step(&body,"精确误差函数级数，适用于所有实数 %c。\n",x);
    if(plain){
        step(&body,"u = %c，ρ = 1/2，K = sqrt(pi)/4。\n",x);
    }else{
        step(&body,"k = %s%s%s，a = %s，b = %s，Q(%c) = %s。\n",
            neg?"-(":"",text[0],neg?")":"",text[1],text[2],x,text[3]);
        step(&body,"A = [Q(1)+Q(-1)]/2 - Q(0)，B = [Q(1)-Q(-1)]/2。\n"
            "α = sqrt(A)，h = B/(2A)，d = Q(0) - B²/(4A)，u = α(%c+h)。\n"
            "L = b exp(d)，ρ = a/(a+L)，K = k sqrt(pi)/[2α(a+L)]。\n",x);
    }
    step(&body,"E_j(u) = erf(sqrt(j+1) u)/sqrt(j+1)。\n"
        "F(%c) = C + K Σ(n=0..∞) ρ^n Σ(j=0..n) (-1)^j comb(n,j) E_j(u)\n"
        "其中 comb(n,j) = n!/[j!(n-j)!]，先算每个 n 的有限内和。\n"
        "前三项展开，记 E_0 = erf(u)，E_1 = erf(sqrt(2) u)/sqrt(2)，E_2 = erf(sqrt(3) u)/sqrt(3)。\n",x);
    if(plain)step(&body,"C + sqrt(pi)/4 [E_0 + (E_0 - E_1)/2 + (E_0 - 2E_1 + E_2)/4 + ...]\n");
    else step(&body,"C + K [E_0 + ρ(E_0 - E_1) + ρ²(E_0 - 2E_1 + E_2) + ...]\n");
    step(&body,"在任意有界区间上一致收敛。保留 n = 0 到 N 后，余项满足\n");
    if(plain)step(&body,"|R_N(%c)| ≤ |%c|/2^(N+1)。\n",x,x);
    else step(&body,"|R_N(%c)| ≤ |%c+h| |k| ρ^(N+1)/[b exp(d)]。\n",x,x);
    if(body.full){*out=0;return 0;}
    step(log,"1. 将 k/[a+b exp(Q)] 的指数配方。Q(%c) = %s，"
        "二次项系数 A > 0。取 α = sqrt(A)，令 h 等于一次项系数除以 2A。\n"
        "   u = α(%c+h)，d = Q(-h)，则 Q = d+u²，d%c = du/α。\n",x,text[3],x,x);
    if(plain)step(log,"   此处 k = a = b = α = 1，h = d = 0。\n");
    step(log,"2. 设 L = b exp(d) > 0，ρ = a/(a+L)。分子分母同乘 exp(-u²) 得\n"
        "   k exp(-u²)/[(a+L)(1-r)]，其中 r = ρ[1-exp(-u²)]。\n"
        "3. 由于 0 ≤ r ≤ ρ < 1，几何级数 1/(1-r) = Σ(n=0..∞) r^n 一致收敛。"
        "从 -h 到 %c 逐项积分，对应 u 从 0 到 α(%c+h)。\n",x,x);
    step(log,"4. 对固定的 n 用二项式定理展开\n"
        "   exp(-u²)[1-exp(-u²)]^n = Σ(j=0..n) (-1)^j comb(n,j) exp(-(j+1)u²)。\n"
        "5. 令 s = sqrt(j+1) u，利用 erf(s) = 2/sqrt(pi) ∫(0..s) exp(-t²) dt，"
        "单个高斯项的积分为 sqrt(pi) E_j(u)/2。乘上 k ρ^n/[α(a+L)]，合并并加 C。\n"
        "6. 对 E_j 求导得 2 exp(-(j+1)u²)/sqrt(pi)，再乘 du/d%c = α，"
        "逆用二项式定理与几何级数即可复原被积函数。\n",x);
    step(log,"7. 被积式从 n = N+1 起的尾和绝对值至多为 |k| ρ^(N+1)/[(a+L)(1-ρ)]。"
        "因 (a+L)(1-ρ) = L，若区间内 |%c+h| ≤ M，积分余项统一不超过 M |k| ρ^(N+1)/L。"
        "ρ 接近 1 时收敛较慢，大 n 的内和存在数值相消。\n",x);
    if(err)*err=0;
    return 1;
}
