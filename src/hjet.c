/* Mixed derivatives by truncated Taylor arithmetic over mpdecimal complex
   scalars. A coefficient stores (partial^alpha f)(p) / alpha!.
   The quotient ring kills u^(nx+1), v^(ny+1), w^(nz+1), so unrelated
   higher powers never enter the target coefficient. No floating stencil. */
#include "htree.h"
#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CELL_LIMIT 8192
#define SCAN_LIMIT 24000000
typedef struct {
    H *c;               /* NULL inside the array represents exact zero */
    int *nz,nnz;        /* compact sorted support for convolution */
} Jet;
typedef struct {int i,j,k,d;} Index;
typedef struct {
    HP *h;
    StepLog *log;
    Index *idx;
    int n[3],stride[3],count,total,mask;
    int ops,scans,detail;
    H *number;
} Work;

static int live(Work *w){return !w->h->err[0];}
static void fail(Work *w,const char *msg)
{
    if(live(w))snprintf(w->h->err,ERRLEN,"%s",msg);
}
static int charge(Work *w,int n)
{
    if(!live(w))return 0;
    if((w->ops-=n)<0)fail(w,"泰勒展开达到计算预算，请降低阶数或精度，或拆分函数。");
    return live(w);
}
static int scan(Work *w,int n)
{
    if((w->scans-=n)<0)fail(w,"混合偏导的卷积过大，请降低阶数或拆分函数。");
    return live(w);
}
static Jet *allocjet(Work *w)
{
    if(!live(w) || !scan(w,w->count))return NULL;
    Jet *s=calloc(1,sizeof *s);
    if(s){
        s->c=calloc((size_t)w->count,sizeof *s->c);
        s->nz=malloc((size_t)w->count*sizeof *s->nz);
        if(s->c&&s->nz)return s;
        free(s->c);free(s->nz);free(s);
    }
    fail(w,"泰勒展开内存不足。");return NULL;
}
/* Storage is bounded by the number of live subexpressions, not tree size. */
static void release(Work *w,Jet *s)
{
    if(!s)return;
    for(int i=0;i<w->count;i++)hp_drop(s->c[i]);
    free(s->c);free(s->nz);free(s);
}
static H nz(H x)
{
    if(x && hp_zero(x)){hp_drop(x);return NULL;}
    return x;
}
static Jet *finish(Work *w,Jet *s)
{
    if(!s)return NULL;
    if(!live(w)){release(w,s);return NULL;}
    s->nnz=0;
    for(int i=0;i<w->count;i++){
        s->c[i]=nz(s->c[i]);
        if(s->c[i])s->nz[s->nnz++]=i;
    }
    return s;
}
static H num(Work *w,int n)
{
    if(!w->number[n])w->number[n]=hp_int(w->h,n);
    return w->number[n];
}
static H val(Work *w,const Jet *s,int k)
{
    return s->c[k]?s->c[k]:num(w,0);
}
static Jet *constant(Work *w,H owned)
{
    Jet *s=allocjet(w);
    if(!s){hp_drop(owned);return NULL;}
    s->c[0]=owned;
    return finish(w,s);
}
static Jet *copyjet(Work *w,const Jet *a)
{
    if(!a||!charge(w,a->nnz))return NULL;
    Jet *r=allocjet(w);
    if(r)for(int j=0;j<a->nnz;j++){
        int i=a->nz[j];r->c[i]=hp_copy(w->h,a->c[i]);
    }
    return finish(w,r);
}
/* Consume term and accumulate it into dst. The input series remain owned
   by their caller even if a decimal operation fails partway through. */
static void accumulate(Work *w,H *dst,H term,int minus)
{
    if(!term)return;
    if(!*dst&&!minus){*dst=term;return;}
    H result=minus?hp_sub(w->h,*dst?*dst:num(w,0),term):hp_add(w->h,*dst,term);
    hp_drop(*dst);hp_drop(term);*dst=nz(result);
}
static Jet *sum(Work *w,const Jet *a,const Jet *b,int minus)
{
    if(!b||!charge(w,b->nnz))return NULL;
    Jet *r=a?copyjet(w,a):allocjet(w);
    if(r)for(int j=0;j<b->nnz && live(w);j++){
        int i=b->nz[j];accumulate(w,r->c+i,hp_copy(w->h,b->c[i]),minus);
    }
    return finish(w,r);
}
static Jet *mul(Work *w,const Jet *a,const Jet *b)
{
    if(!a||!b)return NULL;
    Jet *r=allocjet(w);
    if(!r)return NULL;
    for(int j=0;j<a->nnz && scan(w,b->nnz);j++){
        int p=a->nz[j];Index u=w->idx[p];
        for(int k=0;k<b->nnz;k++){
            int q=b->nz[k];Index v=w->idx[q];
            if(p+q>=w->count)break;
            if(u.i+v.i>w->n[0]||u.j+v.j>w->n[1]||u.k+v.k>w->n[2])continue;
            if(!charge(w,2))break;
            accumulate(w,r->c+p+q,hp_mul(w->h,a->c[p],b->c[q]),0);
        }
    }
    return finish(w,r);
}
static int subset(Index b,Index a)
{
    return b.i<=a.i&&b.j<=a.j&&b.k<=a.k;
}
/* Compute the nonconstant convolution sum sum_{0<beta<=alpha}
   A[beta] B[alpha-beta]. B may be the result under construction. */
static void conv(Work *w,int i,H *slot,const Jet *a,const Jet *b,int minus)
{
    Index alpha=w->idx[i];
    if(!scan(w,a->nnz))return;
    for(int k=0;k<a->nnz;k++){
        int j=a->nz[k];
        if(j>i)break;
        if(j==0||!b->c[i-j]||!subset(w->idx[j],alpha))continue;
        if(!charge(w,2))break;
        accumulate(w,slot,hp_mul(w->h,a->c[j],b->c[i-j]),minus);
    }
}
static void divide_cell(Work *w,H *cell,H den)
{
    if(!*cell||!charge(w,1))return;
    H fresh=hp_div(w->h,*cell,den);hp_drop(*cell);*cell=nz(fresh);
}
static Jet *quotient(Work *w,const Jet *a,const Jet *b)
{
    if(!a||!b)return NULL;
    if(!b->c[0]){fail(w,"求导点处分母为零，商没有正则泰勒展开。");return NULL;}
    Jet *r=copyjet(w,a);
    if(!r)return NULL;
    for(int i=0;i<w->count && live(w);i++){
        conv(w,i,r->c+i,b,r,1);
        divide_cell(w,r->c+i,b->c[0]);
    }
    return finish(w,r);
}
/* Euler operator E = u*d/du + v*d/dv + w*d/dw is diagonal in this basis. */
static Jet *euler(Work *w,const Jet *a)
{
    if(!a||!charge(w,a->nnz))return NULL;
    Jet *r=allocjet(w);
    if(!r)return NULL;
    for(int j=0;j<a->nnz && live(w);j++){
        int i=a->nz[j];
        if(i)r->c[i]=hp_mul(w->h,a->c[i],num(w,w->idx[i].d));
    }
    return finish(w,r);
}
static int on_cut(H value)
{
    return hp_real(value)&&(hp_zero(value)||mpd_isnegative(value->r));
}
/* Exponential and circular/hyperbolic pairs use E exp(A)=exp(A) E(A),
   E sin(A)=cos(A) E(A), E cos(A)=-sin(A) E(A). */
static Jet *exponential(Work *w,const Jet *a)
{
    if(!a)return NULL;
    Jet *g=euler(w,a),*r=allocjet(w);
    if(r){
        r->c[0]=hp_fn(w->h,"exp",val(w,a,0));
        for(int i=1;i<w->count && live(w);i++){
            conv(w,i,r->c+i,g,r,0);
            divide_cell(w,r->c+i,num(w,w->idx[i].d));
        }
    }
    release(w,g);
    return finish(w,r);
}
static Jet *circular(Work *w,const Jet *a,const char *name)
{
    int hyp=strchr(name,'h')!=NULL;
    Jet *g=euler(w,a),*s=allocjet(w),*c=allocjet(w),*r=NULL;
    if(s && c){
        H v=val(w,a,0);
        s->c[0]=nz(hp_fn(w->h,hyp?"sinh":"sin",v));
        c->c[0]=nz(hp_fn(w->h,hyp?"cosh":"cos",v));
        if(name[0]=='t'){
            /* Also respect the high-precision engine's pole detection. */
            H t=hp_fn(w->h,name,v);hp_drop(t);
        }
        for(int i=1;i<w->count && live(w);i++){
            conv(w,i,s->c+i,g,c,0);
            conv(w,i,c->c+i,g,s,!hyp);
            divide_cell(w,s->c+i,num(w,w->idx[i].d));
            divide_cell(w,c->c+i,num(w,w->idx[i].d));
        }
    }
    release(w,g);
    s=finish(w,s);c=finish(w,c);
    if(name[0]=='s'){r=s;s=NULL;}
    else if(name[0]=='c'){r=c;c=NULL;}
    else r=quotient(w,s,c);
    release(w,c);release(w,s);return r;
}
/* Integral exponents at a zero of the base cannot use a logarithm.
   Convolve by repeated squaring. Every nonzero term has degree >= 1. */
static Jet *natural(Work *w,const Jet *a,unsigned exponent)
{
    Jet *r=constant(w,hp_int(w->h,1)),*b=copyjet(w,a);
    while(exponent && live(w)){
        if(exponent&1){
            Jet *next=mul(w,r,b);release(w,r);r=next;
        }
        exponent>>=1;
        if(exponent){
            Jet *next=mul(w,b,b);release(w,b);b=next;
        }
    }
    release(w,b);return r;
}
/* For a fixed exponent p, A E(A^p)=p A^p E(A). At positive degree d
   the coefficient weight of A[beta] C[alpha-beta] is (p+1)|beta|-d.
   In contrast to log/exp, this recurrence also applies to negative
   real bases and integral p. */
static Jet *fixed_power(Work *w,const Jet *a,H p)
{
    if(!a||!p||!live(w))return NULL;
    HP *h=w->h;
    H v=val(w,a,0);
    int integer=hp_real(p)&&mpd_isinteger(p->r);
    if(!integer && on_cut(v)){fail(w,"非整数幂的底数在零点或主值分支切线上，不能作复解析展开。");return NULL;}
    if(integer&&!mpd_isnegative(p->r)){
        uint32_t status=0;
        int32_t n=mpd_qget_i32(p->r,&status);
        if(hp_zero(v)){
            if(hp_zero(p)){fail(w,"求导点处出现 0^0。");return NULL;}
            if(status||n>w->total)return constant(w,hp_int(h,0));
            return natural(w,a,(unsigned)n);
        }
        if(!status && n<=4)return natural(w,a,(unsigned)n);
    }
    if(hp_zero(v)){fail(w,"求导点处的负指数幂无定义。");return NULL;}
    Jet *r=allocjet(w);if(!r)return NULL;
    r->c[0]=hp_pow(h,v,p);
    for(int i=1;i<w->count && live(w) && scan(w,a->nnz);i++){
        Index alpha=w->idx[i];H d=num(w,alpha.d);
        for(int k=0;k<a->nnz;k++){
            int j=a->nz[k];if(j>i)break;
            if(!j || !r->c[i-j] || !subset(w->idx[j],alpha))continue;
            if(!charge(w,5))break;
            /* p*|beta| - (|alpha|-|beta|) preserves tiny p when
               alpha=beta. Forming p+1 first could round p away. */
            int db=w->idx[j].d;
            H t=hp_mul(h,p,num(w,db)),q=hp_sub(h,t,num(w,alpha.d-db));
            H x=hp_mul(h,q,a->c[j]),y=hp_mul(h,x,r->c[i-j]);
            hp_drop(t);hp_drop(q);hp_drop(x);
            accumulate(w,r->c+i,y,0);
        }
        if(r->c[i]){
            H den=hp_mul(h,v,d);divide_cell(w,r->c+i,den);hp_drop(den);
        }
    }
    return finish(w,r);
}
static Jet *square_root(Work *w,const Jet *a)
{
    H half=hp_str(w->h,"0.5","0");
    Jet *r=fixed_power(w,a,half);hp_drop(half);return r;
}
/* For logarithms and inverse trig functions form E(F)=E(A)/g(A),
   then divide by total degree and fill the branch-specific value F(0). */
static Jet *primitive(Work *w,const Jet *a,const char *name)
{
    if(!a||!live(w))return NULL;
    HP *h=w->h;H v=val(w,a,0);
    Jet *d=NULL,*den=NULL,*r=NULL;
    if(!strcmp(name,"ln")||!strcmp(name,"log10")){
        if(on_cut(v)){fail(w,"对数的真数在零点或主值分支切线上。");return NULL;}
        den=copyjet(w,a);
        if(!strcmp(name,"log10")){
            H ten=hp_int(h,10);
            Jet *l=constant(w,hp_fn(h,"ln",ten));hp_drop(ten);
            Jet *b=mul(w,den,l);release(w,l);release(w,den);den=b;
        }
    }else{
        int atan=!strcmp(name,"atan");
        Jet *one=constant(w,hp_int(h,1)),*sq=mul(w,a,a);
        Jet *q=sum(w,one,sq,!atan);
        release(w,one);release(w,sq);
        if(q && on_cut(val(w,q,0)))fail(w,"反三角函数的求导点位于奇点或主值分支切线上。");
        if(atan)den=q;
        else{den=square_root(w,q);release(w,q);}
    }
    d=euler(w,a);r=quotient(w,d,den);release(w,d);release(w,den);
    if(!r)return NULL;
    hp_drop(r->c[0]);r->c[0]=hp_fn(h,name,v);
    for(int i=1;i<w->count&&live(w);i++)if(r->c[i]){
        divide_cell(w,r->c+i,num(w,w->idx[i].d));
        if(!strcmp(name,"acos")){
            H old=r->c[i];r->c[i]=hp_neg(h,old);hp_drop(old);
        }
    }
    return finish(w,r);
}
static Jet *unary(Work *w,const Jet *a,const char *name)
{
#define FN(k) (!strcmp(name,k))
    if(FN("exp"))return exponential(w,a);
    if(FN("sin")||FN("cos")||FN("tan")||FN("sinh")||FN("cosh")||FN("tanh"))
        return circular(w,a,name);
    if(FN("sqrt"))return square_root(w,a);
    if(FN("ln")||FN("log10")||FN("atan")||FN("asin")||FN("acos"))
        return primitive(w,a,name);
    fail(w,"abs、arg、conj、re 和 im 对复变量一般不解析。请改用实数微分或改写公式。");
    return NULL;
#undef FN
}
/* Scalar branches that are independent of every requested variable are
   still evaluated, so a singular input cannot silently turn into zero. */
static Jet *compute(Work *w,const HNode *n,const Jet *a,const Jet *b,H pt[3],int fixed)
{
    HP *h=w->h;
    if(n->op=='n')return constant(w,hp_copy(h,n->c));
    if(n->op>='x'&&n->op<='z'){
        int v=n->op-'x';
        Jet *r=constant(w,pt&&pt[v]?hp_copy(h,pt[v]):hp_int(h,0));
        if(r && w->n[v])r->c[w->stride[v]]=hp_int(h,1);
        return finish(w,r);
    }
    if(!a){fail(w,"泰勒表达式节点不完整。");return NULL;}
    if(!(n->mask&w->mask)){
        H x=val(w,a,0),y=b?val(w,b,0):NULL,z=NULL;
        switch(n->op){
        case '+':z=hp_add(h,x,y);break;
        case '-':z=hp_sub(h,x,y);break;
        case '*':z=hp_mul(h,x,y);break;
        case '/':z=hp_div(h,x,y);break;
        case '^':z=hp_pow(h,x,y);break;
        case '~':z=hp_neg(h,x);break;
        case 'f':z=hp_fn(h,n->name,x);break;
        }
        return constant(w,z);
    }
    switch(n->op){
    case '+':case '-':return sum(w,a,b,n->op=='-');
    case '*':return mul(w,a,b);
    case '/':return quotient(w,a,b);
    case '~':return sum(w,NULL,a,1);
    case 'f':return unary(w,a,n->name);
    case '^':{
        if(fixed)return fixed_power(w,a,val(w,b,0));
        Jet *l=primitive(w,a,"ln"),*q=mul(w,b,l),*r=exponential(w,q);
        release(w,l);release(w,q);return r;
    }
    }
    fail(w,"这个运算暂不支持泰勒展开。");return NULL;
}
static const char *method(const HNode *n)
{
    if(n->op=='+')return "同次系数相加";
    if(n->op=='-')return "同次系数相减";
    if(n->op=='~')return "逐项取负";
    if(n->op=='*')return "乘法卷积  C[α] = Σ A[β] B[α−β]，0 ≤ β ≤ α";
    if(n->op=='/')return "由 B·C = A 递推商的系数，先扣除分母非常数项的贡献，再除以 B[0]";
    if(n->op=='^')return "幂运算，定指数可用 A·E(A^p) = p·A^p·E(A)，变指数用 exp(B·ln A)";
    if(!strcmp(n->name,"exp"))return "E(exp A) = exp(A)·E(A)";
    if(!strcmp(n->name,"sin")||!strcmp(n->name,"cos")||!strcmp(n->name,"tan"))
        return "E(sin A) = cos(A)·E(A)，E(cos A) = −sin(A)·E(A)，tan 取两者之商";
    if(!strcmp(n->name,"sinh")||!strcmp(n->name,"cosh")||!strcmp(n->name,"tanh"))
        return "sinh 和 cosh 的导数互换并乘 E(A)，tanh 取两者之商";
    if(!strcmp(n->name,"ln"))return "E(ln A) = E(A)/A";
    if(!strcmp(n->name,"log10"))return "E(log10 A) = E(A)/(A·ln 10)";
    if(!strcmp(n->name,"sqrt"))return "令 p = 1/2，按 A·E(A^p) = p·A^p·E(A) 递推";
    if(!strcmp(n->name,"atan"))return "E(atan A) = E(A)/(1+A^2)";
    return "反正弦取 E(A)/sqrt(1−A^2)，反余弦取其相反数";
}
static void display(Work *w,H value,char buf[512])
{
    /* Formatting a log must never change arithmetic or its error state.
       hp_fmt borrows the context and does not modify the cached pi. */
    HP display_context=*w->h;
    int n=w->h->digits<24?w->h->digits:24;
    buf[0]=0;
    if(live(w)&&!hp_fmt(&display_context,value,n,buf,144)){
        display_context.err[0]=0;
        if(!hp_fmt(&display_context,value,n,buf,512))strcpy(buf,"（数值较长）");
    }
}
static void describe_node(Work *w,const HNode *node,const Jet *q,int last)
{
    if(!w->log||!q||!(node->mask&w->mask)||node->a<0)return;
    if(++w->detail>14&&!last){
        if(w->detail==15)step(w->log,"  中间子式较多，省略后续子式，保留最终提取步骤。\n");
        return;
    }
    char text[512],op[2]={node->op,0};
    step(w->log,"  %d. %s  %s\n",w->detail,node->op=='f'?node->name:op,method(node));
    display(w,val(w,q,0),text);
    step(w->log,"     C[0,0,0] = %s\n",text);
    int shown=0;
    for(int k=0;k<q->nnz && shown<2;k++){
        int i=q->nz[k];if(!i||i==w->count-1)continue;
        Index u=w->idx[i];display(w,q->c[i],text);
        step(w->log,"     C[%d,%d,%d] = %s\n",u.i,u.j,u.k,text);++shown;
    }
    display(w,val(w,q,w->count-1),text);
    step(w->log,"     C[%d,%d,%d] = %s\n",w->n[0],w->n[1],w->n[2],text);
}
/* Iterate postorder rather than recursively walking long left-associated
   sums. Every parser node has one owner. Mark the live subtree explicitly. */
static int mark(const HTree *t,int top,unsigned char *used)
{
    used[top]=1;
    for(int i=top;i>=0;i--)if(used[i]){
        const HNode *n=t->t+i;
        if(n->op=='n'||(n->op>='x'&&n->op<='z'))continue;
        if(n->a<0||n->a>=i||n->b>=i)return 0;
        used[n->a]=1;
        if(n->b>=0)used[n->b]=1;
    }
    return 1;
}
static Jet *evaluate(Work *w,const HTree *t,int top,H pt[3],unsigned char *used)
{
    Jet **v=calloc((size_t)t->count,sizeof *v);
    if(!v){fail(w,"内存不足。");return NULL;}
    for(int i=0;i<=top && live(w);i++)if(used[i]){
        const HNode *n=t->t+i;
        int leaf=n->op=='n'||(n->op>='x'&&n->op<='z');
        Jet *a=leaf?NULL:v[n->a],*b=leaf||n->b<0?NULL:v[n->b];
        int fixed=!b||!(t->t[n->b].mask&w->mask);
        v[i]=compute(w,n,a,b,pt,fixed);
        if(a){release(w,a);v[n->a]=NULL;}
        if(b){release(w,b);v[n->b]=NULL;}
        if(!v[i]){fail(w,"泰勒展开失败。");break;}
        describe_node(w,n,v[i],i==top);
    }
    Jet *r=v[top];v[top]=NULL;
    for(int i=0;i<=top;i++)release(w,v[i]);
    free(v);return r;
}
/* A linear inner expression allows an order-independent evaluation of the
   exponential/trigonometric cycles. Test structure, not apparent zero
   coefficients at the point, to avoid mistaking x^3 at zero for a line. */
static int affine(const HTree *t,int top,int mask,const unsigned char *used)
{
    for(int i=0;i<=top;i++)if(used[i] && (t->t[i].mask&mask)){
        const HNode *n=t->t+i;
        if(n->op>='x'&&n->op<='z')continue;
        if(n->op=='+'||n->op=='-'||n->op=='~')continue;
        if(n->op=='*'&&(!(t->t[n->a].mask&mask)||!(t->t[n->b].mask&mask)))continue;
        if(n->op=='/'&&!(t->t[n->b].mask&mask))continue;
        return 0;
    }
    return 1;
}
static int shortcut(const HTree *t,int mask,const unsigned char *used,int *p)
{
    const HNode *n=&t->t[t->count-1];
    if(n->op=='^'){
        const HNode *b=&t->t[n->b];
        if(b->op!='n'||!hp_real(b->c)||!mpd_isinteger(b->c->r)||
           mpd_isnegative(b->c->r))return 0;
        uint32_t status=0;*p=mpd_qget_i32(b->c->r,&status);if(status)return 0;
    }else if(n->op!='f'||(strcmp(n->name,"sin")&&strcmp(n->name,"cos")&&
               strcmp(n->name,"sinh")&&strcmp(n->name,"cosh")&&strcmp(n->name,"exp")))return 0;
    return affine(t,n->a,mask,used);
}
static H multiply(Work *w,H a,H b)
{
    H r=hp_mul(w->h,a,b);
    hp_drop(a);hp_drop(b);return r;
}
static H direct(Work *w,const HNode *n,const Jet *arg,const int order[3],int degree)
{
    HP *h=w->h;
    int d=order[0]+order[1]+order[2];
    H v=val(w,arg,0),r=NULL;
    char text[512];
    display(w,v,text);
    if(w->log)step(w->log,"内层 A 为仿射函数，当前点 A = %s。\n"
        "由链式法则，所求偏导为外函数的 %d 阶导数乘各方向斜率的相应幂。\n",text,d);
    if(n->op=='^'){
        if(!degree&&hp_zero(v)){fail(w,"求导点处出现 0^0。");return NULL;}
        if(d>degree){
            if(w->log)step(w->log,"总阶数超过多项式次数 %d，导数为 0。\n",degree);
            return hp_int(h,0);
        }
        if(d>25000||!charge(w,d)){fail(w,"降幂系数超出本次计算预算。");return NULL;}
        if(w->log)step(w->log,"降幂系数为 %d!/(%d!)，剩余幂为 A^%d。\n",degree,degree-d,degree-d);
        if(degree==d)r=hp_int(h,1);
        else{
            H p=hp_int(h,degree-d);
            r=hp_pow(h,v,p);hp_drop(p);
        }
        for(int k=0;k<d&&live(w);k++)r=multiply(w,r,hp_int(h,degree-k));
    }else{
        int hyper=strchr(n->name,'h')!=NULL;
        if(!strcmp(n->name,"exp")){
            if(w->log)step(w->log,"exp 的各阶导数均为 exp。\n");
            r=hp_fn(h,"exp",v);
        }else{
            int phase=(d%4+(n->name[0]=='c'))%4;
            const char *f=hyper?(phase%2?"cosh":"sinh"):(phase%2?"cos":"sin");
            int minus=!hyper && phase>=2;
            if(w->log)step(w->log,"%s 的导数每 %d 阶循环，本阶取 %s%s(A)。\n",
                           n->name,hyper?2:4,minus?"-":"",f);
            r=hp_fn(h,f,v);
            if(minus){H old=r;r=hp_neg(h,old);hp_drop(old);}
        }
    }
    for(int k=0;k<3&&live(w);k++)if(order[k]){
        H slope=val(w,arg,w->stride[k]),p=hp_int(h,order[k]);
        if(w->log){
            display(w,slope,text);
            step(w->log,"沿 %c 的斜率为 %s，乘以 (%s)^%d。\n",'x'+k,text,text,order[k]);
        }
        H factor=hp_pow(h,slope,p);hp_drop(p);r=multiply(w,r,factor);
    }
    return r;
}
static int prepare(Work *w,const int order[3],int fast)
{
    int cells=1;
    for(int j=0;j<3;j++){
        w->stride[j]=cells;
        w->n[j]=fast?!!order[j]:order[j];
        if(w->n[j]>=CELL_LIMIT/cells){
            fail(w,"一般泰勒展开最多容纳 8192 个系数，仿射复合的指数、正余弦和幂可用高阶捷径。");
            return 0;
        }
        cells*=w->n[j]+1;
        w->total+=w->n[j];
    }
    if(cells>5000000/(w->h->digits+w->h->guard)){
        fail(w,"精度与系数数量的乘积过大，请降低其中一项。");return 0;
    }
    w->count=cells;
    w->idx=calloc((size_t)cells,sizeof *w->idx);
    w->number=calloc((size_t)w->total+1,sizeof *w->number);
    if(!w->idx||!w->number){fail(w,"泰勒展开内存不足。");return 0;}
    int k=0;
    for(int z=0;z<=w->n[2];z++)for(int y=0;y<=w->n[1];y++)for(int x=0;x<=w->n[0];x++)
        w->idx[k++]=(Index){x,y,z,x+y+z};
    return num(w,0)&&num(w,1);
}

H ht_diff(HP *h,const HTree *t,H pt[3],const int orders[3],StepLog *log)
{
    if(!h||h->err[0])return NULL;
    Work w={0};w.h=h;w.log=log;w.scans=SCAN_LIMIT;
    w.ops=180000000/(h->digits+h->guard+80);
    if(!t||!t->t||t->count<1||!orders){fail(&w,"高精度求导参数无效。");return NULL;}
    int total=0,top=t->count-1,degree=0;
    for(int i=0;i<3;i++){
        if(orders[i]<0||orders[i]>INT_MAX-total){
            fail(&w,"各方向阶数应为非负整数，总阶数不能超出整数范围。");return NULL;
        }
        total+=orders[i];if(orders[i])w.mask|=1<<i;
    }
    if(!total){
        if(log)step(log,"各方向求导阶数均为零，直接计算原函数在给定点的值。\n");
        return ht_eval(h,t,pt);
    }
    if(log)step(log,"高精度解析求导  ·  x、y、z 的阶数为 (%d, %d, %d)\n"
         "使用 %d 位十进制有效数字，另加 %d 位保护数字。中间步骤最多显示 24 位。\n",
         orders[0],orders[1],orders[2],h->digits,h->guard);
    unsigned char *used=calloc((size_t)t->count,1);
    if(!used){fail(&w,"内存不足。");return NULL;}
    H result=NULL;Jet *root=NULL;
    if(!mark(t,top,used)){fail(&w,"表达式树不完整。");goto done;}
    int linear=total>=8 && affine(t,top,w.mask,used);
    int fast=linear||(total>=8 && shortcut(t,w.mask,used,&degree));
    if(!prepare(&w,orders,fast))goto done;
    char text[512];
    if(log){
        for(int k=0;k<3;k++){
            display(&w,pt&&pt[k]?pt[k]:num(&w,0),text);
            step(log,"  %c = %s%s\n",'x'+k,text,orders[k]?"（展开）":"（固定）");
        }
        if(fast&&!linear)
            step(log,"内层函数对所选变量为仿射式，先用一阶增量求出它的各方向斜率。\n");
        else if(!fast)
            step(log,"设 u、v、w 为各坐标增量。保留 %d 个系数位置，\n"
                 "C[a,b,c] 表示 u^a v^b w^c 的系数。E 将每项乘以总次数 a+b+c。\n"
                 "从变量展开式和常数出发，由内向外递推。\n",w.count);
    }
    root=evaluate(&w,t,fast&&!linear?t->t[top].a:top,pt,used);
    if(!root)goto done;
    if(linear){
        if(log)step(log,"该函数对所选变量至多一次，二阶及以上导数均为零。\n");
        result=hp_int(h,0);
    }else if(fast){
        result=direct(&w,t->t+top,root,orders,degree);
    }else{
        result=hp_copy(h,val(&w,root,w.count-1));
        if(log){
            display(&w,result,text);
            step(log,"提取系数 C[%d,%d,%d] = %s。\n"
                 "还原导数时乘以 %d! × %d! × %d!。\n",orders[0],orders[1],orders[2],
                 text,orders[0],orders[1],orders[2]);
        }
        for(int j=0;j<3&&live(&w)&&!hp_zero(result);j++)
            for(int n=2;n<=orders[j]&&charge(&w,1);n++)
                result=multiply(&w,result,hp_copy(h,num(&w,n)));
    }
    if(log&&result&&live(&w)){
        display(&w,result,text);
        step(log,"所得偏导约为 %s。\n",text);
    }
done:
    if(w.number)for(int i=0;i<=w.total;i++)hp_drop(w.number[i]);
    release(&w,root);free(w.number);free(w.idx);free(used);
    if(!live(&w)){hp_drop(result);return NULL;}
    return result;
}
