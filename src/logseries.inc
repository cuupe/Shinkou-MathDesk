/* On x>0, exp(P(x)*ln(x)) has a uniformly convergent exponential
   expansion on every compact interval. Keep the exact polynomial P,
   so cancellations never have to be inferred from rounded coefficients. */
static int ls_degree(const Node *tree,int k,int v)
{
    const Node *u=&tree[k];
    if(!u->mask)return 0;
    if(u->op==X+v)return 1;
    int a,b;
    switch(u->op){
    case NEG:return ls_degree(tree,u->a,v);
    case DIV:return tree[u->b].mask?-1:ls_degree(tree,u->a,v);
    case POWER:
        a=ls_degree(tree,u->a,v);
        if(a<0||tree[u->b].op!=NUM)return -1;
        if(tree[u->b].val<1||tree[u->b].val>1024||tree[u->b].val!=floor(tree[u->b].val))return -1;
        b=(int)tree[u->b].val;
        return a*b<=1024?a*b:-1;
    case MUL: case ADD: case SUB:
        a=ls_degree(tree,u->a,v);b=ls_degree(tree,u->b,v);
        if(a<0||b<0)return -1;
        return u->op==MUL?(a+b<=1024?a+b:-1):(a>b?a:b);
    default:return -1;
    }
}
int log_primitive(const Expr *f,int v,char *out,size_t cap,char *err,StepLog *log)
{
    if(!f||v<0||v>2||!out||!cap)return 0;
    const Node *t=f->nodes,*n=&t[f->root];
    int h=0;
    if(n->op==POWER&&t[n->a].op==X+v)h=n->b;
    else if(n->op==EXP&&t[n->a].op==MUL){
        int a=t[n->a].a,b=t[n->a].b;
        if(t[a].op==LN&&t[t[a].a].op==X+v)h=b;
        if(t[b].op==LN&&t[t[b].a].op==X+v)h=a;
    }
    if(!h)return 0;
    int d=ls_degree(t,h,v);
    if(d<1)return 0;
    char exponent[RESLEN],x=(char)('x'+v);
    Sym s={0};
    s.t=f->nodes;s.dst=exponent;s.cap=sizeof exponent;
    print_node(&s,h,0);
    if(s.limit)return 0;
    StepLog body={out,0,cap,0};
    *out=0;
    step(&body,"精确对数级数，适用于 %c > 0。令 t = %c，L = ln(t)。\n",x,x);
    if(t[h].op==X+v){
        step(&body,"F(t) = C + Σ(n=0..∞) t^(n+1) Σ(j=0..n) (-1)^j L^(n-j) / [(n-j)! (n+1)^(j+1)]\n");
        step(&body,"前三项展开\nC + t + t^2 (L/2 - 1/4) + t^3 (L^2/6 - L/9 + 1/27) + ...\n");
    }else{
        step(&body,"P(t) = %s，其中 %c = t。设 d = %d 为次数上界。\n",exponent,x,d);
        step(&body,"F(t) = C + Σ(n=0..∞) Σ(m=0..dn) a[n,m] t^(m+1) B[m,n](L) / n!\n");
        step(&body,"令 p[j] 为 P(t) 中 t^j 的系数，a[0,0] = 1，越界系数为 0。\n");
        step(&body,"a[n,m] = Σ(j=0..d) p[j] a[n-1,m-j]，n ≥ 1。\n");
        step(&body,"B[m,0] = 1/(m+1)，B[m,n] = (L^n - n B[m,n-1])/(m+1)，n ≥ 1。\n");
    }
    if(body.full){*out=0;return 0;}
    step(log,"1. 令 t = %c > 0。写成 exp(P(t) ln(t))，其中 P(t) = %s。\n",x,exponent);
    step(log,"2. 指数展开的第 n 项是 P(t)^n ln(t)^n/n!。每个正实数闭区间 [a,b] 上，"
             "|P(t) ln(t)| 有界，可按指数级数的一致收敛性逐项积分。\n");
    step(log,"3. 由多项式乘法得到 a[n,m]，即 P(t)^n 中 t^m 的系数。");
    if(t[h].op==X+v)step(log,"这里 P(t)=t，因此只有 m=n 的系数为 1，其余均为 0。");
    step(log,"\n4. 设 I[m,n] = ∫ t^m ln(t)^n dt，取 U = ln(t)^n，dV = t^m dt。\n"
             "   I[m,0] = t^(m+1)/(m+1)。分部积分得到\n"
             "   I[m,n] = (t^(m+1) ln(t)^n - n I[m,n-1])/(m+1)。\n");
    step(log,"5. 对于 n = 1，I[m,1] = t^(m+1) (ln(t)/(m+1) - 1/(m+1)^2)。"
             "一般地，抽出 t^(m+1) 后得到 B[m,n]。\n");
    step(log,"6. B[m,n] 对 L 求导后加上 (m+1) B[m,n] 得 L^n。"
             "故各项求导回到指数展开，求和得到原被积式，最后加 C。\n");
    err[0]=0;return 1;
}
