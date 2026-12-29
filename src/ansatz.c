/* Bounded constructive search over factors actually present in the input.
   The finder's coefficient solve is a sufficient test only. Every printed
   answer must independently pass exact_check after round-trip parsing. */
#include "risch.h"
#include <stdio.h>
#include <string.h>

int md_fit_prefactor(const Expr *orig,const Expr *basis,int var,QP *result,
                     int *pole,int *budget,StepLog *log);

enum { MAX_ATOMS=8, MAX_SEARCH=96, PART=192 };
typedef struct {
    const Expr *f;
    int var,count,primary,tried,budget;
    char atom[MAX_ATOMS][PART];
    int kind[MAX_ATOMS];
    char *out;
    size_t size;
    StepLog *log;
} Search;
static int append_atom(Search *s,const char *a,int op)
{
    if(s->count>=MAX_ATOMS||!a[0]||strlen(a)>=PART)return 0;
    for(int j=0;j<s->count;j++)if(!strcmp(a,s->atom[j]))return 0;
    s->kind[s->count]=op;
    strcpy(s->atom[s->count++],a);
    return 1;
}
static void collect_atoms(Search *s)
{
    const Expr *e=s->f;
    int mask=1<<s->var;
    /* Keep the original factors ahead of derivative partners and auxiliary
       denominator factors. Preserve input order among factors of one type. */
    for(int pass=0;pass<2;pass++)for(int j=1;j<=e->root&&s->count<MAX_ATOMS;j++){
        const Node *n=e->nodes+j;
        if(!(n->mask&mask)||n->c)continue;
        int op=n->op;
        if((pass==0)!=(op==EXP))continue;
        if(op==POWER){
            int k;
            if(qsmall(qnumber(e->nodes,n->b),&k))continue;
        }else if(op!=EXP&&op!=SQRT&&op!=CBRT&&op!=LN&&op!=SIN&&op!=COS&&op!=TAN&&
                 op!=COT&&op!=SINH&&op!=COSH&&op!=TANH&&op!=ATAN&&op!=ASIN&&op!=ACOS)continue;
        char a[PART],b[PART];
        if(!expr_text(e,j,a,sizeof a))continue;
        if(op==POWER){
            int nbytes=snprintf(b,sizeof b,"(%s)",a);
            if(nbytes<0||(size_t)nbytes>=sizeof b)continue;
            append_atom(s,b,op);
        }else append_atom(s,a,op);
    }
    s->primary=s->count;
    if(expr_vars(e)&16)append_atom(s,"i",ICON);
    for(int j=0;j<s->primary&&s->count<MAX_ATOMS;j++){
        int op=s->kind[j];
        if(op==SIN||op==COS||op==SINH||op==COSH){
            char other[PART];
            strcpy(other,s->atom[j]);
            memcpy(other,(op==SIN||op==SINH)?"cos":"sin",3);
            append_atom(s,other,op==SIN?COS:op==COS?SIN:op==SINH?COSH:SINH);
        }
    }
    for(int j=e->root;j&&s->count<MAX_ATOMS;j--){
        const Node *n=e->nodes+j;
        if(n->op!=DIV)continue;
        int k=n->b;
        if(e->nodes[k].op==POWER)k=e->nodes[k].a;
        const Node *d=e->nodes+k;
        if(!(d->mask&mask)||(d->op!=ADD&&d->op!=SUB))continue;
        char a[PART],b[PART];
        if(expr_text(e,k,a,sizeof a)){
            int nbytes=snprintf(b,sizeof b,"(%s)",a);
            if(nbytes>0&&(size_t)nbytes<sizeof b)append_atom(s,b,d->op);
        }
    }
}
static int running(const Search *s)
{
    return s->tried<MAX_SEARCH&&s->budget>0;
}
static int fit(Search *s,const char *base)
{
    if(!running(s))return 0;
    ++s->tried;
    char err[ERRLEN],trace[65536],poly[512],formula[EXPRLEN];
    trace[0]=0;
    StepLog log={trace,0,sizeof trace,0};
    Expr *b=expr_symbolic(base,err);
    if(!b)return 0;
    QP p;int power;
    int ok=md_fit_prefactor(s->f,b,s->var,&p,&power,&s->budget,s->log?&log:NULL);
    expr_free(b);
    if(!ok)return 0;
    char x[2]={(char)('x'+s->var),0},den[12]={0};
    if(!qpfmt(poly,sizeof poly,x,p))return 0;
    if(power)snprintf(den,sizeof den,"/%s%s",x,power==1?"":"^2");
    int n;
    if(!strcmp(poly,"1"))n=snprintf(formula,sizeof formula,"%s%s",base,den);
    else if(!strcmp(poly,"-1"))n=snprintf(formula,sizeof formula,"-%s%s",base,den);
    else n=snprintf(formula,sizeof formula,"(%s)*%s%s",poly,base,den);
    if(n<0||(size_t)n>=sizeof formula||(size_t)n>=s->size)return 0;
    Expr *F=expr_symbolic(formula,err);
    if(!F)return 0;
    ok=exact_check(s->f,F,s->var,NULL)==1;
    expr_free(F);
    if(!ok)return 0;
    strcpy(s->out,formula);
    step(s->log,"\n构造原函数  从被积式中选取因子，组合成乘积、商或幂。\n"
         "1. 第 %d 次选择 B = %s，设 F = P*B，P = Σ c[k]*%s^k，-2 ≤ k ≤ 4。\n"
         "2. 由乘积法则，F' = P'*B + P*B'。每个 c[k] 对应的系数是 "
         "k*%s^(k-1)*B + %s^k*B'。令 F' = f，再求各有理系数。\n"
         "%s3. 得 P = (%s)%s，故 F = %s。\n"
         "   已重新解析完整原函数，逐层求导并精确通分，F'-f 的分子恒为零。"
         "结果限于各因子和求导公式均有定义的共同分支。\n",
         s->tried,base,x,x,x,trace,poly,den,formula);
    return 1;
}
int ansatz_integrate(const Expr *e,int var,char *out,size_t cap,StepLog *log)
{
    if(!out||!cap)return 0;
    out[0]=0;
    if(!e||!e->nodes||e->root<=0||e->root>=e->count||e->count>96||var<0||var>2||
       !(expr_vars(e)&(1<<var))||e->nodes[e->root].depth>36||cap<2)return 0;
    Search s={0};
    s.f=e;s.var=var;s.budget=200000;s.out=out;s.size=cap;s.log=log;
    collect_atoms(&s);
    if(!s.primary)return 0;
    char base[4*PART];
    for(int i=0;i<s.count&&running(&s);i++)if(fit(&s,s.atom[i]))return 1;
    for(int i=0;i<s.count&&running(&s);i++)for(int j=i+1;j<s.count&&running(&s);j++){
        snprintf(base,sizeof base,"%s*%s",s.atom[i],s.atom[j]);
        if(fit(&s,base))return 1;
    }
    for(int i=0;i<s.count&&running(&s);i++){
        snprintf(base,sizeof base,"1/%s",s.atom[i]);
        if(fit(&s,base))return 1;
        for(int j=0;j<s.count&&running(&s);j++)if(j!=i){
            snprintf(base,sizeof base,"%s/%s",s.atom[i],s.atom[j]);
            if(fit(&s,base))return 1;
        }
    }
    for(int i=0;i<s.count&&running(&s);i++)for(int k=2;k<=3&&running(&s);k++){
        snprintf(base,sizeof base,"%s^%d",s.atom[i],k);
        if(fit(&s,base))return 1;
        snprintf(base,sizeof base,"1/%s^%d",s.atom[i],k);
        if(fit(&s,base))return 1;
    }
    for(int i=0;i<s.count&&running(&s);i++)for(int j=i;j<s.count&&running(&s);j++){
        for(int k=0;k<s.count&&running(&s);k++){
            if(k>=j&&i!=k){
                snprintf(base,sizeof base,"%s*%s*%s",s.atom[i],s.atom[j],s.atom[k]);
                if(fit(&s,base))return 1;
            }
            if(k!=i&&k!=j){
                snprintf(base,sizeof base,"%s*%s/%s",s.atom[i],s.atom[j],s.atom[k]);
                if(fit(&s,base))return 1;
            }
        }
    }
    return 0;
}
