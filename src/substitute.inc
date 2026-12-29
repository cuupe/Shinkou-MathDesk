/* Recursive pullback through generators of nested elementary extensions.
   The search is deliberately one-sided. Its failure is never a proof.
   Every returned formula is independently differentiated after substitution. */
typedef struct {
    const Expr *f;
    Expr view;
    unsigned char *dep;
    StepLog g,h;
} Parts;
static int identical(const Node *n,int i,int j){
    if(i==j)return 1;
    if(!i||!j||n[i].op!=n[j].op||n[i].depth!=n[j].depth||strcmp(n[i].name,n[j].name))return 0;
    return identical(n,n[i].a,n[j].a)&&identical(n,n[i].b,n[j].b)&&identical(n,n[i].c,n[j].c);
}
/* Separate factors involving only u from the multiplier in the old variable. */
static int split_factor(Parts *p,int i,int exponent){
    const Node *n=p->f->nodes+i;int k;
    if(exponent>64||exponent< -64||!exponent)return 0;
    if(p->dep[i]==3){
        if(n->op==MUL||n->op==DIV)return split_factor(p,n->a,exponent)&&
            split_factor(p,n->b,n->op==DIV?-exponent:exponent);
        if(n->op==POWER&&qsmall(qnumber(p->f->nodes,n->b),&k))return split_factor(p,n->a,k*exponent);
        if(n->op==NEG){
            if(exponent%2)step(&p->g,"*(-1)");
            return split_factor(p,n->a,exponent);
        }
        return 0;
    }
    int original=p->dep[i]==2;
    StepLog *dst=original?&p->h:&p->g;
    char part[EXPRLEN*3];
    if(!expr_text(original?p->f:&p->view,i,part,sizeof part))return 0;
    step(dst,"*(%s)",part);
    if(exponent!=1)step(dst,"^(%d)",exponent);
    return !dst->full;
}
static int parts(const Expr *f,int var,int id,char *g,char *h){
    Parts p={0};p.f=f;p.view=*f;
    p.view.nodes=malloc(f->count*sizeof(Node));p.dep=calloc(f->count,1);
    int ok=0;
    if(!p.view.nodes||!p.dep)goto done;
    memcpy(p.view.nodes,f->nodes,f->count*sizeof(Node));
    for(int i=1;i<=f->root;i++){
        const Node *n=f->nodes+i;
        if(identical(f->nodes,i,id)){
            p.view.nodes[i]=(Node){.op=(unsigned char)(X+var)};
            p.dep[i]=1;
        }else p.dep[i]=n->op==X+var?2:(p.dep[n->a]|p.dep[n->b]|p.dep[n->c]);
    }
    p.g=(StepLog){g,0,EXPRLEN,0};p.h=(StepLog){h,0,EXPRLEN,0};
    step(&p.g,"1");step(&p.h,"1");
    ok=split_factor(&p,f->root,1)&&!p.g.full&&!p.h.full;
done:
    free(p.dep);free(p.view.nodes);return ok;
}
static int plug(const char *formula,char x,const char *v,char *out,size_t cap){
    size_t u=strlen(v),j=0;
    for(int i=0;formula[i];i++){
        if(formula[i]==x&&(!i||!isalpha((unsigned char)formula[i-1]))&&!isalpha((unsigned char)formula[i+1])){
            if(j+u+2>=cap)return 0;
            out[j++]='(';memcpy(out+j,v,u);j+=u;out[j++]=')';
        }else{
            if(j+1>=cap)return 0;
            out[j++]=formula[i];
        }
    }
    out[j]=0;return 1;
}
static int correct(const Expr *f,int var,const char *str){
    char err[ERRLEN];Expr *F=expr_symbolic(str,err);
    int ok=elementary(F)&&exact_check(f,F,var,NULL)==1;expr_free(F);return ok;
}
static int search_nested(const Expr *f,int var,char *result,int depth,int *budget,StepLog *log);
static int subsolve(const Expr *f,int var,char *result,int depth,int *budget,StepLog *log){
    if(*budget<=0)return 0;
    --*budget;
    char err[ERRLEN];int proof;
    int r=reductions(f,var,1,result,err,log,&proof);
    if(r==1)return 1;
    if(r!=0)return 0;
    if(by_rules(f,var,1,result,err,log))return 1;
    return search_nested(f,var,result,depth+1,budget,log);
}
static int chain(const Expr *f,int var,int id,char *result,int depth,int *budget,StepLog *log){
    char u[EXPRLEN],h[EXPRLEN],g[EXPRLEN],err[ERRLEN],sub[RESLEN],der[RESLEN],input[3*EXPRLEN],coef[64];
    const Node *n=f->nodes+id;
    if(!expr_text(f,id,u,sizeof u)||!parts(f,var,id,g,h))return 0;
    char x=(char)('x'+var);
    int exp=n->op==EXP,sqrtop=n->op==SQRT;
    Expr U=*f;U.root=exp||sqrtop?n->a:id;
    U.count=U.root+1;
    Expr *mult=expr_symbolic(h,err);
    if(!mult)return 0;
    QF a=qfparse(mult->nodes,mult->root,var),v=qfparse(f->nodes,U.root,var);
    QF dv=qfder(v);
    if(!qfok(dv)&&expr_diff(&U,var,der,sizeof der,err)){
        Expr *D=expr_symbolic(der,err);
        if(D)dv=qfparse(D->nodes,D->root,var);
        expr_free(D);
    }
    Q k=qi(1);QF ratio=qfdiv(a,dv);
    if(qfok(ratio)&&!ratio.p.deg&&!ratio.d.deg)k=ratio.p.c[0];
    else if(exact_check(mult,&U,var,NULL)!=1){expr_free(mult);return 0;}
    expr_free(mult);
    if(!qok(k)||qzero(k))return 0;
    qfmt(coef,sizeof coef,k);
    if(sqrtop)snprintf(input,sizeof input,"(%s)*(%s)*2*%c",coef,g,x);
    else if(exp)snprintf(input,sizeof input,"(%s)*(%s)/%c",coef,g,x);
    else snprintf(input,sizeof input,"(%s)*(%s)",coef,g);
    Expr *q=expr_symbolic(input,err);if(!q)return 0;
    step(log,"\n作代换 u = %s。拆出乘子 h = %s。\n",u,h);
    if(expr_diff(&(Expr){.nodes=f->nodes,.root=id,.count=id+1},var,der,sizeof der,err))step(log,"由链式法则 du/d%c = %s。\n",x,der);
    step(log,"由 h d%c = (%s)%s du 写出新积分。下一层临时用 %c 表示 u。\n∫(%s) d%c\n",
        x,coef,exp?"/u":sqrtop?"·2u":"",x,input,x);
    int ok=subsolve(q,var,sub,depth,budget,log);expr_free(q);
    if(!ok||!plug(sub,x,u,result,RESLEN)||!correct(f,var,result))return 0;
    step(log,"下层原函数为 %s。回代 u = %s，得 %s。\n",sub,u,result);
    return 1;
}
static int search_nested(const Expr *f,int var,char *result,int depth,int *budget,StepLog *log){
    if(depth>4||*budget<=0||f->root>220||expr_vars(f)!=(1<<var)||!elementary(f))return 0;
    StepLog old=*log;
    const Node *n=f->nodes,*root=n+f->root;
    if(root->op==ADD||root->op==SUB){
        Expr a=*f,b=*f;
        a.root=root->a;b.root=root->b;a.count=a.root+1;b.count=b.root+1;
        char l[RESLEN],r[RESLEN],la[EXPRLEN*2],lb[EXPRLEN*2];
        if(expr_text(&a,a.root,la,sizeof la)&&expr_text(&b,b.root,lb,sizeof lb)){
            step(log,"按积分线性法则分成两项，先积分 %s。\n",la);
            if(subsolve(&a,var,l,depth,budget,log)){
                step(log,"第一项得到 %s。再积分 %s。\n",l,lb);
                if(subsolve(&b,var,r,depth,budget,log)){
                    int j=snprintf(result,RESLEN,"(%s)%c(%s)",l,root->op==ADD?'+':'-',r);
                    if(j>0&&j<RESLEN&&correct(f,var,result)){
                        step(log,"第二项得到 %s。按原符号合并两项。\n",r);return 1;
                    }
                }
            }
        }
        reset(log,old);
    }
    int trials=0;
    for(int pass=0;pass<2;pass++)for(int i=f->root-1;i>0&&*budget>0;i--){
        int op=n[i].op;
        if(!n[i].mask||!n[i].a||n[i].c||n[i].depth<1)continue;
        if((op>=SIN)!=(!pass))continue;
        if(++trials>24)return 0;
        if(chain(f,var,i,result,depth,budget,log))return 1;
        reset(log,old);
    }
    *result=0;return 0;
}

/* Unlike heuristic pullbacks, this change of variable has a known
   elementary inverse. Rebuild the AST directly to retain exact tokens.
   A proof of non-integrability in the new coordinate transfers back. */
static int invertible(const Expr *f,int var,char *out,StepLog *log){
    if(expr_vars(f)!=(1<<var)||f->count>2*EXPRLEN-4||!elementary(f))return 0;
    const Node *n=f->nodes;
    int i;
    for(i=1;i<f->root;i++)if((n[i].op==EXP||n[i].op==LN)&&n[i].mask)break;
    if(i==f->root)return 0;
    QF affine=qfparse(n,n[i].a,var);
    if(!qfok(affine)||affine.d.deg||affine.p.deg!=1)return 0;
    int ex=n[i].op==EXP;
    Q a=affine.p.c[1],b=affine.p.c[0],k=qdiv(qi(1),a);
    if(!qok(k))return 0;
    Expr v=*f;
    v.nodes=calloc(f->count+3,sizeof(Node));
    if(!v.nodes)return 0;
    int r=0;StepLog old=*log;
    memcpy(v.nodes,n,f->count*sizeof(Node));
    int outside[2*EXPRLEN]={0};
    Node u={.op=(unsigned char)(X+var),.mask=(unsigned char)(1<<var)};
    for(int j=1;j<=f->root;j++){
        if(identical(n,i,j))v.nodes[j]=u;
        else outside[j]=(n[j].op==X+var)||outside[n[j].a]||outside[n[j].b]||outside[n[j].c];
    }
    if(outside[f->root])goto done;
    int q=v.count++;
    v.nodes[q]=u;
    if(!ex){
        v.nodes[v.count++]=(Node){.op=EXP,.a=q,.nargs=1,.depth=1,.mask=u.mask};
        q++;
    }
    v.root=v.count++;
    v.nodes[v.root]=(Node){.op=ex?DIV:MUL,.a=f->root,.b=q,.nargs=2,.mask=u.mask,
                          .depth=(unsigned short)(n[f->root].depth+1)};
    char x[2]={(char)('x'+var),0},coef[64],bias[64],phase[256],name[272],formula[RESLEN],lower[RESLEN];
    if(!qpfmt(phase,sizeof phase,x,affine.p)||!expr_text(&v,v.root,formula,sizeof formula))goto done;
    qfmt(coef,sizeof coef,k);qfmt(bias,sizeof bias,b);
    snprintf(name,sizeof name,ex?"exp(%s)":"ln(%s)",phase);
    step(log,"可逆代换 u = %s。反解 %s = (%s − (%s))·(%s)。\n"
         "由微分关系 d%s = (%s)·%s du。暂把 u 记作 %s，提出常数 %s 后，下层被积式为 %s。\n",
         name,x,ex?"ln(u)":"exp(u)",bias,coef,x,coef,ex?"1/u":"exp(u)",x,coef,formula);
    r=rde_integrate(&v,var,lower,sizeof lower,log);
    if(!r)r=tower_integrate(&v,var,lower,sizeof lower,log);
    if(r<0){
        step(log,"若原积分初等，把反函数代入并除以非零常数 %s，即得下层的初等原函数，"
           "与已证结论矛盾。因此原积分也无初等原函数。\n",coef);
    }else if(r==1&&plug(lower,*x,name,formula,sizeof formula)){
        int len=qeq(k,qi(1))?snprintf(out,RESLEN,"%s",formula):snprintf(out,RESLEN,"(%s)*(%s)",coef,formula);
        if(len<=0||len>=RESLEN||!correct(f,var,out))r=0;
        else step(log,"回代 u 并乘回 %s，得到 %s。\n",coef,out);
    }else r=0;
done:
    if(!r)reset(log,old);
    if(r!=1)*out=0;
    free(v.nodes);return r;
}

/* IBP with a polynomial multiplier. Accept a reduction (including a
   negative decision) only after independently proving (V*u)'=f+h. */
static int lower_by_parts(const Expr *f,int var,char *out,StepLog *log){
    if(expr_vars(f)!=(1<<var)||!elementary(f))return 0;
    const Node *n=f->nodes;
    int id=f->root,other=0;
    if(n[id].op==MUL){
        int l=n[id].a,r=n[id].b;
        if(n[l].op==LN||n[l].op==ATAN||n[l].op==ACOS||n[l].op==ASIN){id=l;other=r;}
        else{id=r;other=l;}
    }
    int o=n[id].op;
    if(o!=LN&&o!=ATAN&&o!=ACOS&&o!=ASIN)return 0;
    QP p=qpconst(qi(1));
    if(other){
        QF v=qfparse(n,other,var);
        if(!qfok(v)||v.d.deg||v.p.deg>=QDEG)return 0;
        p=v.p;
    }
    QP a=qpconst(qi(0));a.deg=p.deg+1;
    for(int i=0;i<=p.deg;i++)a.c[i+1]=qdiv(p.c[i],qi(i+1));
    if(!qpeq(qpder(a),p))return 0;
    char x[2]={(char)('x'+var),0},V[3072],u[EXPRLEN*3],du[RESLEN],err[ERRLEN];
    char B[RESLEN],rem[RESLEN],lower[RESLEN];
    Expr U=*f;U.root=id;U.count=id+1;
    if(!qpfmt(V,sizeof V,x,a)||!expr_text(f,id,u,sizeof u)||
       !expr_diff(&U,var,du,sizeof du,err))return 0;
    int j=snprintf(rem,sizeof rem,"(%s)*(%s)",V,du);
    if(j<=0||j>=EXPRLEN)return 0;
    snprintf(B,sizeof B,"(%s)*(%s)",V,u);
    Expr *g=expr_symbolic(rem,err);
    if(!g)return 0;
    int ok;
    /* Use a sum tree built directly from f and g, without reprinting f. */
    int offset=f->count-1;
    Expr sum={0};sum.root=offset+g->count;sum.count=sum.root+1;
    sum.nodes=calloc(sum.count,sizeof(Node));
    if(!sum.nodes){expr_free(g);return 0;}
    memcpy(sum.nodes,n,f->count*sizeof(Node));
    for(int i=1;i<g->count;i++){
        Node v=g->nodes[i];
        if(v.a)v.a+=offset;
        if(v.b)v.b+=offset;
        if(v.c)v.c+=offset;
        sum.nodes[offset+i]=v;
    }
    sum.nodes[sum.root]=(Node){.op=ADD,.a=f->root,.b=offset+g->root,.nargs=2,.mask=(unsigned char)(1<<var)};
    ok=correct(&sum,var,B);free(sum.nodes);
    if(!ok){expr_free(g);return 0;}
    StepLog old=*log;
    step(log,"分部积分。取 u = %s，V = %s，由链式法则 u' = %s。\n"
         "已验算 D(V·u) = f + h，其中 h = %s。只需再对 h 积分。\n",u,V,du,rem);
    int proof=0;
    int r=reductions(g,var,1,lower,err,log,&proof);
    expr_free(g);
    if(r<0)step(log,"h 无初等原函数。若 F 是 f 的初等原函数，则 V·u − F 是 h 的初等原函数，矛盾。\n");
    else if(r==1){
        int size=snprintf(out,RESLEN,"%s-(%s)",B,lower);
        if(size<=0||size>=RESLEN||!correct(f,var,out))r=0;
        else step(log,"从 V·u 减去刚得到的原函数，得 %s。\n",out);
    }else r=0;
    if(!r)reset(log,old);
    if(r!=1)*out=0;
    return r;
}
