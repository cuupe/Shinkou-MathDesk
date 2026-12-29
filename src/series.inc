/* Last-resort primitive of a provably entire function. The exact answer is
   the infinite series defined by the coefficient recurrences below. The
   finite floating-point prefix is only for illustration, never the answer.
   Power gates are lowered to products by binary exponentiation. */
#define SER_ROWS 192
#define SER_ORDER 512
#define SER_SHOW 10
typedef struct {
    int op,u,v,source,degree;
    long double a[SER_ORDER+1],b[SER_ORDER+1];
} SeriesRow;
typedef struct {
    const Expr *f;
    int variable,count,stride,mono;
    SeriesRow rows[SER_ROWS+1];
} SeriesTable;

static int series_node(SeriesTable *t,int op,int u,int v,int source)
{
    if (t->count>=SER_ROWS) return 0;
    SeriesRow *r=t->rows+(++t->count);
    r->op=op;r->u=u;r->v=v;r->source=source;
    int a=t->rows[u].degree,b=t->rows[v].degree;
    r->degree=-1;
    if (op==NUM) r->degree=0;
    else if (op==X) r->degree=1;
    else if (op==NEG || op==DIV) r->degree=a;
    else if (a>=0 && b>=0) {
        if (op==MUL) r->degree=a>SER_ORDER||b>SER_ORDER?SER_ORDER+1:a+b;
        if (op==ADD || op==SUB) r->degree=a>b?a:b;
    }
    return t->count;
}
static int series_function(int op)
{
    return op==EXP || op==SIN || op==COS || op==SINH || op==COSH;
}
static const char *series_name(int op)
{
    return op==SIN?"sin":op==COS?"cos":op==SINH?"sinh":op==COSH?"cosh":"exp";
}
static int series_build(SeriesTable *t,int k)
{
    const Node *n=t->f->nodes+k;
    if (!n->mask) return series_node(t,NUM,0,0,k);
    if (k==t->mono || n->op==X+t->variable) return series_node(t,X,0,0,k);
    if (n->op==POWER && t->f->nodes[n->a].op==ECON) {
        int arg=series_build(t,n->b);
        return arg?series_node(t,EXP,arg,0,k):0;
    }
    if (!n->a) return 0;
    int u=series_build(t,n->a);
    if (!u) return 0;
    if (n->op==NEG || series_function(n->op)) return series_node(t,n->op,u,0,k);
    if (n->op==POWER) {
        const Node *e=t->f->nodes+n->b;
        if (e->op!=NUM || e->val<0 || e->val>1000000 || e->val!=floor(e->val)) return 0;
        int power_n=(int)e->val,acc=0;
        if (!power_n) return series_node(t,NUM,0,0,0);
        while (power_n) {
            if (power_n&1) {
                acc=acc?series_node(t,MUL,acc,u,0):u;
                if (!acc) return 0;
            }
            power_n>>=1;
            if (power_n && !(u=series_node(t,MUL,u,u,0))) return 0;
        }
        return acc;
    }
    if (n->op!=ADD && n->op!=SUB && n->op!=MUL && n->op!=DIV) return 0;
    if (n->op==DIV && (t->f->nodes[n->b].mask || t->f->nodes[n->b].val==0)) return 0;
    int v=series_build(t,n->b);
    return v?series_node(t,n->op,u,v,k):0;
}

/* Each nonlinear recurrence at index n uses only previous outputs and
   its input through index n. Its auxiliary series is the sine/cosine mate. */
static int series_column(SeriesTable *t,int n)
{
    for (int i=1;i<=t->count;i++) {
        SeriesRow *r=t->rows+i;
        if (r->degree>=0 && n>r->degree) continue;
        const long double *x=t->rows[r->u].a,*y=t->rows[r->v].a;
        long double a=0,b=0;
        switch (r->op) {
        case NUM: a=r->source?t->f->nodes[r->source].val:1;break;
        case X: a=n==1;break;
        case ADD: a=x[n]+y[n];break;
        case SUB: a=x[n]-y[n];break;
        case NEG: a=-x[n];break;
        case DIV: a=x[n]/y[0];break;
        case MUL:
            for (int k=0;k<=n;k++) a+=x[k]*y[n-k];
            break;
        case EXP:
            if (!n) a=expl(x[0]);
            else {
                for (int k=1;k<=n;k++) a+=k*x[k]*r->a[n-k];
                a/=n;
            }
            break;
        default:
            if (!n) {
                if (r->op==SIN) {a=sinl(x[0]);b=cosl(x[0]);}
                if (r->op==COS) {a=cosl(x[0]);b=sinl(x[0]);}
                if (r->op==SINH) {a=sinhl(x[0]);b=coshl(x[0]);}
                if (r->op==COSH) {a=coshl(x[0]);b=sinhl(x[0]);}
            } else {
                for (int k=1;k<=n;k++) {
                    a+=k*x[k]*r->b[n-k];
                    b+=k*x[k]*r->a[n-k];
                }
                a/=r->op==COS?-n:n;
                b/=r->op==SIN?-n:n;
            }
        }
        if (!isfinite(a) || !isfinite(b)) return 0;
        r->a[n]=a;r->b[n]=b;
    }
    return 1;
}
static void series_definitions(const SeriesTable *t,StepLog *body)
{
    if (!body) return;
    step(body,"系数的精确定义（下标 n 从 0 开始）\n");
    step(body,"A1[n] 表示第 1 个子式中 t^n 的系数，其他序列同理。\n");
    for (int i=1;i<=t->count && !body->full;i++) {
        const SeriesRow *r=t->rows+i;
        int u=r->u,v=r->v;
        switch (r->op) {
        case NUM:{
            char constant[5*EXPRLEN];
            if (!r->source) strcpy(constant,"1");
            else {
                Sym tmp={0};
                tmp.t=t->f->nodes;tmp.dst=constant;tmp.cap=sizeof constant;
                print_node(&tmp,r->source,0);
                if (tmp.limit) { body->full=1;return; }
            }
            step(body,"A%d[0] = %s，其余为 0。\n",i,constant);break;
        }
        case X:step(body,"A%d[1] = 1，其余为 0。\n",i);break;
        case NEG:step(body,"A%d[n] = -A%d[n]。\n",i,u);break;
        case ADD:case SUB:
            step(body,"A%d[n] = A%d[n] %c A%d[n]。\n",i,u,r->op==ADD?'+':'-',v);break;
        case MUL:
            step(body,"A%d[n] = Σ(k=0..n) A%d[k] A%d[n-k]。\n",i,u,v);break;
        case DIV:step(body,"A%d[n] = A%d[n] / A%d[0]。\n",i,u,v);break;
        case EXP:
            step(body,"A%d[0] = exp(A%d[0])。\n",i,u);
            step(body,"n≥1 时，A%d[n] = Σ(k=1..n) k A%d[k] A%d[n-k] / n。\n",i,u,i);
            break;
        default:{
            int mate=r->op==SIN?COS:r->op==COS?SIN:r->op==SINH?COSH:SINH;
            step(body,"A%d[0] = %s(A%d[0])，B%d[0] = %s(A%d[0])。\n",
                 i,series_name(r->op),u,i,series_name(mate),u);
            step(body,"n≥1 时，A%d[n] = %sΣ(k=1..n) k A%d[k] B%d[n-k] / n。\n",
                 i,r->op==COS?"-":"",u,i);
            step(body,"n≥1 时，B%d[n] = %sΣ(k=1..n) k A%d[k] A%d[n-k] / n。\n",
                 i,r->op==SIN?"-":"",u,i);
        }
        }
    }
}
int entire_primitive(const Expr *f,int var,char *out,size_t cap,char *err,StepLog *log)
{
    if (cap && out) out[0]=0;
    if (!out || !cap || !f || var<0 || var>2 || (expr_vars(f)&~(1<<var))) {
        strcpy(err,"此幂级数规则只适用于单变量函数。");return 0;
    }
    SeriesTable *t=calloc(1,sizeof *t);
    if (!t) {strcpy(err,"级数工作区内存不足。");return 0;}
    t->f=f;t->variable=var;t->stride=1;
    const Node *root=f->nodes+f->root;
    int op=root->op,h=root->a;
    if (op==POWER && f->nodes[h].op==ECON) {op=EXP;h=root->b;}
    if (series_function(op) && h) {
        const Node *arg=f->nodes+h;
        if (arg->op==X+var) t->mono=h;
        if (arg->op==POWER && f->nodes[arg->a].op==X+var) {
            const Node *e=f->nodes+arg->b;
            if (e->op==NUM && e->val>=1 && e->val<=1000000 && floor(e->val)==e->val) {
                t->stride=(int)e->val;t->mono=h;
            }
        }
    }
    int id=series_build(t,f->root),ok=0;
    if (!id) {
        strcpy(err,"未能确认整函数条件，或幂级数递推式过于复杂。");goto done;
    }
    const SeriesRow *last=t->rows+id;
    int index[SER_SHOW],count=0,deg=last->degree,m=t->stride;
    char x=(char)('x'+var);
    for (int n=0;n<=SER_ORDER && count<SER_SHOW && (deg<0 || n<=deg);n++) {
        if (!series_column(t,n)) {strcpy(err,"计算幂级数预览时发生溢出。");goto done;}
        if (last->a[n]!=0) index[count++]=n;
    }
    if (count<8 && (deg<0 || deg>SER_ORDER)) {
        strcpy(err,"当前级数过于稀疏或存在抵消，无法可靠生成足够的预览项。");goto done;
    }
    StepLog body={out,0,cap,0};
    step(&body,"原函数的精确幂级数（在所有实数点收敛）\n");
    char mult[24]="",variable[24];
    if (m!=1) snprintf(mult,sizeof mult,"%d",m);
    if (m==1) snprintf(variable,sizeof variable,"%c",x);
    else snprintf(variable,sizeof variable,"%c^%d",x,m);
    if (t->mono) {
        int odd=op==SIN || op==SINH;
        const char *factorial=op==EXP?"k!":odd?"(2k+1)!":"(2k)!";
        const char *sign=op==SIN || op==COS?"(-1)^k ":"";
        char exponent[48];
        if (op==EXP) snprintf(exponent,sizeof exponent,"%sk+1",mult);
        else snprintf(exponent,sizeof exponent,"%dk+%d",2*m,odd?m+1:1);
        step(&body,"F(%c) = C + Σ(k=0..∞) %s%c^(%s) / [%s (%s)]\n",x,sign,x,exponent,factorial,exponent);
        step(&body,"前四个非常数项\nC");
        for (int k=0;k<4;k++) {
            int j=op==EXP?k:2*k+odd;
            int power_j=m*j+1;
            unsigned long long denominator=power_j;
            for (int h=2;h<=j;h++) denominator*=h;
            step(&body," %c %c",*sign && k%2?'-':'+',x);
            if (power_j!=1) step(&body,"^%d",power_j);
            if (denominator!=1) step(&body,"/%llu",denominator);
        }
        step(&body,"  ...\n\n等价的递推表示\n");
    }
    step(&body,"F(%c) = C + Σ(n=0..∞) A%d[n] %c^(%sn+1) / (%sn+1)\n",x,id,x,mult,mult);
    step(&body,"\n取 t = %s，f(%c) = Σ(n=0..∞) A%d[n] t^n。\n",variable,x,id);
    series_definitions(t,&body);
    step(&body,"\n前 %d 个非零项的数值预览（仅显示有限项，系数已舍入）\n",count);
    step(&body,"C");
    for (int i=0;i<count;i++) {
        int n=index[i],p=m*n+1;
        long double c=last->a[n]/p;
        if (!isfinite((double)c) || (double)c==0) {
            strcpy(err,"幂级数的预览系数超出显示范围。");goto done;
        }
        step(&body,"%s%s %.12g %c",i && !(i%3)?"\n":" ",c<0?"-":"+",(double)fabsl(c),x);
        if (p!=1) step(&body,"^%d",p);
    }
    step(&body,deg>=0 && (!count || index[count-1]>=deg)?"\n":"  ...\n");
    if (body.full) {strcpy(err,"幂级数定义过长，无法完整显示。");goto done;}
    step(log,"1. 收敛性。常数和多项式都是整函数。有限次加减乘、非负整数次幂、除以非零常数，"
             "以及与 exp、sin、cos、sinh、cosh 复合均保持整性。\n");
    step(log,"2. 以 0 为中心展开，令 t = %s。乘积系数由卷积得到，整数幂通过重复乘法计算。\n",variable);
    if (t->mono) {
        const char *rule=op==EXP?"t^k / k!":op==SIN?"(-1)^k t^(2k+1) / (2k+1)!":
                        op==COS?"(-1)^k t^(2k) / (2k)!":op==SINH?"t^(2k+1) / (2k+1)!":"t^(2k) / (2k)!";
        step(log,"   直接使用 %s(t) 的麦克劳林级数，通项为 %s，k = 0,1,2,...。\n",series_name(op),rule);
    }
    step(log,"3. 对复合函数用链式法则。由 (exp U)' = U' exp U 或正弦与余弦的成对求导式，"
             "比较 t^(n-1) 的系数，得到下列递推。双曲函数的两条导数公式均取正号。\n");
    series_definitions(t,log);
    step(log,"4. 整函数的泰勒级数在每个有界闭区间上一致收敛，可以逐项积分。\n");
    for (int i=0;i<count && i<4;i++) {
        int n=index[i],p=m*n;
        step(log,"   n=%d，A%d[%d] ≈ %.12g，%c^%d 的原函数取 %c^%d/%d。\n",n,id,n,(double)last->a[n],x,p,x,p+1,p+1);
    }
    step(log,"5. 每项的指数增加 1 并除以新指数。反向逐项求导可恢复原级数，最后加任意常数 C。"
             "预览项不提供截断误差保证。\n");
    *err=0;ok=1;
done:
    if (!ok) *out=0;
    free(t);return ok;
}
#undef SER_ROWS
#undef SER_ORDER
#undef SER_SHOW
