/* Iterated polynomial integration. The two or three integration variables
   are eliminated in descending order, so a sorted exponent key also groups
   equal powers of the innermost variable. A zero polynomial owns no terms. */
#include "hwork.h"
#include <stdint.h>

#define HM_MAX_DEG 4095
#define HM_MAX_TERMS 2048
typedef struct {uint64_t key;H c;int loss;} Term;
typedef struct {Term *v;int n,cap;} Poly3;
typedef struct {HP *h;long budget;} MPJob;

static uint64_t basis(int var) {return UINT64_C(1)<<(16*var);}
static int power_of(uint64_t key,int var) {return (int)((key>>(16*var))&65535);}
static void dispose(Poly3 *p)
{
    for(int j=0;j<p->n;j++)hp_drop(p->v[j].c);
    free(p->v);p->v=NULL;p->n=p->cap=0;
}
static int magnitude(H a)
{
    int r=mpd_iszero(a->r)?-1000000:(int)mpd_adjexp(a->r);
    int i=mpd_iszero(a->i)?-1000000:(int)mpd_adjexp(a->i);
    return r>i?r:i;
}
/* Consume c even on error. Ordered terms support binary search and grouping.
   Each sum and product is evaluated with guard digits, including powers. */
static int larger(int a,int b){return a>b?a:b;}
static void collect(MPJob *job,Poly3 *p,uint64_t key,H c,int loss)
{
    HP *h=job->h;
    if(!c||*h->err||hp_zero(c)){hp_drop(c);return;}
    if(--job->budget<0) {
        herror(h,"多项式积分运算量超限，请拆项或降低精度。");hp_drop(c);return;
    }
    for(int k=0;k<3;k++)if(power_of(key,k)>HM_MAX_DEG){
        herror(h,"展开后每个变量的次数不能超过 4095。");hp_drop(c);return;
    }
    int a=0,b=p->n;
    while(a<b){
        int j=a+(b-a)/2;
        if(p->v[j].key<key)a=j+1;
        else b=j;
    }
    if(a<p->n&&p->v[a].key==key){
        H old=p->v[a].c,s=hp_add(h,old,c);
        /* A transient near cancellation need not compromise the final
           result. Carry its scale forward until the final scalar sum. */
        if(s&&!hp_zero(s)){
            int scale=larger(magnitude(old)+p->v[a].loss,magnitude(c)+loss);
            p->v[a].loss=larger(0,scale-magnitude(s));
        }
        hp_drop(c);
        if(!s)return;
        hp_drop(old);
        if(hp_zero(s)){
            hp_drop(s);--p->n;
            memmove(p->v+a,p->v+a+1,(size_t)(p->n-a)*sizeof *p->v);
        }else p->v[a].c=s;
        return;
    }
    if(p->n==p->cap){
        if(p->n>=HM_MAX_TERMS){
            herror(h,"多项式展开超过 2048 个非零项。");hp_drop(c);return;
        }
        int cap=p->cap?p->cap*2:4;
        Term *mem=realloc(p->v,(size_t)cap*sizeof *mem);
        if(!mem){herror(h,"多项式内存不足。");hp_drop(c);return;}
        p->cap=cap;p->v=mem;
    }
    memmove(p->v+a+1,p->v+a,(size_t)(p->n-a)*sizeof *p->v);
    p->v[a].key=key;p->v[a].c=c;p->v[a].loss=loss;p->n++;
}
static void accumulate(MPJob *job,Poly3 *out,const Poly3 *in,int negate)
{
    HP *h=job->h;
    for(int i=0;i<in->n&&!*h->err;i++){
        Term t=in->v[i];
        collect(job,out,t.key,negate?hp_neg(h,t.c):hp_copy(h,t.c),t.loss);
    }
}
static void scaled_product(MPJob *job,Poly3 *out,const Poly3 *in,uint64_t key,H c,int loss,H divisor)
{
    for(int i=0;i<in->n&&!*job->h->err;i++){
        H value=hp_mul(job->h,c,in->v[i].c);
        if(divisor)ht_set(&value,hp_div(job->h,value,divisor));
        collect(job,out,key+in->v[i].key,value,larger(loss,in->v[i].loss));
    }
}
static Poly3 product(MPJob *job,const Poly3 *a,const Poly3 *b)
{
    Poly3 out={0};
    for(int i=0;i<a->n&&!*job->h->err;i++)
        scaled_product(job,&out,b,a->v[i].key,a->v[i].c,a->v[i].loss,NULL);
    return out;
}
static Poly3 poly_power(MPJob *job,const Poly3 *p,int exponent)
{
    Poly3 out={0},base={0};
    if(exponent==1){accumulate(job,&out,p,0);return out;}
    collect(job,&out,0,hp_int(job->h,1),0);
    if(exponent)accumulate(job,&base,p,0);
    while(exponent&&!*job->h->err){
        if(exponent&1){
            Poly3 tmp=product(job,&out,&base);
            dispose(&out);out=tmp;
        }
        exponent>>=1;
        if(exponent){
            Poly3 tmp=product(job,&base,&base);
            dispose(&base);base=tmp;
        }
    }
    dispose(&base);return out;
}
/* HTrees are postorder without shared nodes. Consume each child as soon
   as its parent has been built. Constant subexpressions are already folded. */
static Poly3 expand_poly(MPJob *job,const HTree *t,int variables)
{
    HP *h=job->h;Poly3 result={0};
    if(!t||t->count<1||!t->t){herror(h,"被积式或积分限不能为空。");return result;}
    if(t->t[t->count-1].mask>>variables){
        herror(h,variables==0?"最外层 x 的上下限必须是常量。":
                 variables==1?"y 的上下限只能使用 x。":"二重积分的被积式或 z 的上下限只能使用 x、y。");
        return result;
    }
    Poly3 *p=calloc((size_t)t->count,sizeof *p);
    if(!p){herror(h,"多项式工作区内存不足。");return result;}
    for(int j=0;j<t->count&&!*h->err;j++){
        const HNode *n=t->t+j;
        Poly3 *out=p+j,*a=n->a<0?NULL:p+n->a,*b=n->b<0?NULL:p+n->b;
        switch(n->op){
        case 'n':collect(job,out,0,hp_copy(h,n->c),0);break;
        case 'x':case 'y':case 'z':collect(job,out,basis(n->op-'x'),hp_int(h,1),0);break;
        case '~':accumulate(job,out,a,1);break;
        case '+':case '-':
            *out=*a;a->v=NULL;a->n=a->cap=0;
            accumulate(job,out,b,n->op=='-');break;
        case '*':*out=product(job,a,b);break;
        case '/':
            if(!b->n)herror(h,"积分多项式的分母不能是零。");
            else if(b->n!=1||b->v[0].key)herror(h,"多项式积分只支持常数分母。");
            else for(int k=0;k<a->n&&!*h->err;k++)
                collect(job,out,a->v[k].key,hp_div(h,a->v[k].c,b->v[0].c),larger(a->v[k].loss,b->v[0].loss));
            break;
        case '^':{
            uint32_t status=0;int exponent=-1;
            if(!b->n)exponent=0;
            else if(b->n==1&&!b->v[0].key&&hp_real(b->v[0].c)&&mpd_isinteger(b->v[0].c->r))
                exponent=mpd_qget_i32(b->v[0].c->r,&status);
            if(status||exponent<0||exponent>HM_MAX_DEG)
                herror(h,"高精度多重积分只支持 0 至 4095 的常数整数幂。");
            else *out=poly_power(job,a,exponent);
            break;
        }
        default:herror(h,"高精度多重积分要求被积式和各积分限为多项式，可使用复常数。");
        }
        if(a)dispose(a);
        if(b)dispose(b);
    }
    result=p[t->count-1];
    for(int i=0;i<t->count-1;i++)dispose(p+i);
    free(p);return result;
}
static void show_poly(HP *h,const Poly3 *p,StepLog *log)
{
    if(!log||log->full)return;
    if(!p->n){step(log,"0");return;}
    for(int j=0;j<p->n&&j<6;j++){
        step(log,j?" + (":"(");
        hp_print(h,log,p->v[j].c,nshow(h));
        step(log,")");
        for(int k=0;k<3;k++){
            int m=power_of(p->v[j].key,k);
            if(m)step(log,"·%c",'x'+k);
            if(m>1)step(log,"^%d",m);
        }
    }
    if(p->n>6)step(log," + …（另有 %d 项）",p->n-6);
}
/* Group the coefficient polynomial A_m in the outer variables. The bound
   powers need to be computed only once for the entire group. */
static Poly3 integrate_layer(MPJob *job,const Poly3 *p,int var,const Poly3 *lo,
                             const Poly3 *hi,StepLog *log)
{
    HP *h=job->h;
    Poly3 out={0};
    int groups=0;
    step(log,"   下限 L ≈ ");show_poly(h,lo,log);
    step(log,"，上限 U ≈ ");show_poly(h,hi,log);step(log,"。\n");
    for(int i=0;i<p->n&&!*h->err;){
        int m=power_of(p->v[i].key,var),n=m+1;
        Poly3 factor=poly_power(job,hi,n),low=poly_power(job,lo,n);
        accumulate(job,&factor,&low,1);dispose(&low);
        H d=hp_int(h,n);
        if(groups++<5&&!*h->err){
            step(log,"   %c^%d 的积分因子为 (U^%d − L^%d)/%d ≈ (",'x'+var,m,n,n,n);
            show_poly(h,&factor,log);step(log,")/%d。\n",n);
        }
        while(i<p->n&&power_of(p->v[i].key,var)==m&&!*h->err){
            uint64_t outer=p->v[i].key-basis(var)*m;
            scaled_product(job,&out,&factor,outer,p->v[i].c,p->v[i].loss,d);
            ++i;
        }
        hp_drop(d);dispose(&factor);
    }
    if(!*h->err){
        if(groups>5)step(log,"   其余 %d 组按同样公式处理。\n",groups-5);
        step(log,"   乘回各组的外层系数并合并同类项，得到 ≈ ");
        show_poly(h,&out,log);step(log,"。\n");
    }
    return out;
}
void hmultiple(HP *h,const HTree *tree,int dim,const char **v,StepLog *o,StepLog *log)
{
    if(!h||*h->err)return;
    if(!v||!o||(dim!=2&&dim!=3)){herror(h,"请指定二重或三重积分及相应的上下限。");return;}
    MPJob job={h,2000L+30000000L/(h->digits<100?100:h->digits)};
    Poly3 bounds[6]={{0}},p=expand_poly(&job,tree,dim);
    for(int i=0;i<2*dim&&!*h->err;i++){
        HTree *t=ht_parse(h,v[1+i]);
        if(t)bounds[i]=expand_poly(&job,t,i/2);
        ht_free(t);
    }
    if(!*h->err){
        step(log,"1. 展开为 %d 个非零单项式，按 %s 的次序逐层积分。\n",
             p.n,dim==2?"y → x":"z → y → x");
        step(log,"   各层按有向上下限计算，复数端点之间取直线段。中间式只展示部分有效位。\n"
                 "   被积式 ≈ ");show_poly(h,&p,log);step(log,"。\n");
    }
    for(int k=dim-1;k>=0&&!*h->err;k--){
        step(log,"%d. 对 %c 积分，按 %c 的幂次分组。\n",dim+1-k,'x'+k,'x'+k);
        Poly3 next=integrate_layer(&job,&p,k,&bounds[2*k],&bounds[2*k+1],log);
        dispose(&p);p=next;
    }
    if(!*h->err){
        if(p.n>1||(p.n&&p.v[0].key))herror(h,"消元后仍有自由变量。");
        else if(p.n&&p.v[0].loss>h->ctx.prec-h->digits-6)
            herror(h,"多项式系数相消超过保护位，请先化简或平移积分区域。");
        else if(p.n)hp_print(h,o,p.v[0].c,h->digits);
        else step(o,"0");
        step(log,"逐项积分没有网格离散误差。系数使用 %d 位十进制运算，仍可能有舍入误差。\n",(int)h->ctx.prec);
    }
    for(int i=0;i<6;i++)dispose(bounds+i);
    dispose(&p);
}
