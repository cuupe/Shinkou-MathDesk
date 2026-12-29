/* Precision is a per-request choice. Point values, limits, equation residuals
   and matrix cells all pass through the same complex decimal interpreter. */
#include "hwork.h"
#include <ctype.h>
#include <limits.h>

int precision_mode(int m)
{
    switch(m){
    case JET:case NEWTON:case LINEINT:return 2;
    case EVAL:case DVAL:case GRAD:case MIXED:case IMPLICIT:case VECTOR:
    case MULTI:case M_CPLX:case MATRIX:case INT1:case INT2:case INT3:return 1;
    default:return 0;
    }
}
static int has_i(const char *s)
{
    if(!s)return 0;
    for(size_t j=0;s[j];j++)if(tolower((unsigned char)s[j])=='i'&&
        (!j||!isalpha((unsigned char)s[j-1]))&&(!isalpha((unsigned char)s[j+1])||strchr("xyz",s[j+1])))return 1;
    return 0;
}
static HTree *equation_tree(HP *h,const char *q,int *equation)
{
    const char *e=strchr(q,'=');
    if(!e)e=strstr(q,"＝");
    if(!e)return ht_parse(h,q);
    *equation=1;
    const char *rhs=e+(*e=='='?1:3);
    if(e==q||!*rhs||strlen(q)>59990){herror(h,"请输入一条完整方程。");return NULL;}
    char *s=malloc(strlen(q)+8);
    if(!s){herror(h,"内存不足。");return NULL;}
    sprintf(s,"(%.*s)-(%s)",(int)(e-q),q,rhs);
    HTree *t=ht_parse(h,s);free(s);return t;
}
static H root(HP *h,const HTree *t,int var,H p[3],StepLog *log,StepLog *o)
{
    int orders[3]={0};orders[var]=1;
    H y=NULL,dx=NULL,d=NULL,res=NULL;
    step(log,"固定未选的坐标为 0。在每一步求 f 和 f′，令 %c ← %c − f/f′。同时检查残差和步长。\n",'x'+var,'x'+var);
    for(int i=0;i<=160&&!*h->err;i++){
        ht_set(&y,ht_eval(h,t,p));
        if(!y)break;
        step(log,"%3d   %c = ",i,'x'+var);hp_print(h,log,p[var],nshow(h));
        step(log,"    f = ");hp_print(h,log,y,12);step(log,"\n");
        if(hp_zero(y)||(dx&&ht_small(y,h->digits+3)&&ht_small(dx,h->digits+3))){
            res=hp_copy(h,p[var]);
            step(o,"%c ≈ ",'x'+var);hp_print(h,o,res,h->digits);
            step(o,"\n内部残差 = ");hp_print(h,o,y,10);
            step(o,"\n迭代次数 = %d",i);break;
        }
        ht_set(&d,ht_diff(h,t,p,orders,NULL));
        if(!d)break;
        if(hp_zero(d)){herror(h,"当前点导数为零，请改用另一个起点。");break;}
        ht_set(&dx,hp_div(h,y,d));
        ht_set(&p[var],hp_sub(h,p[var],dx));
    }
    if(!res)herror(h,"迭代未在次数上限内收敛，请尝试其他初值。");
    hp_drop(dx);hp_drop(y);hp_drop(d);return res;
}
static int positive(const char *s)
{
    if(!s||!*s||strlen(s)>10||s[strspn(s,"0123456789")])return -1;
    unsigned long v=strtoul(s,NULL,10);return v>INT_MAX?-1:(int)v;
}
static void run_prec(HP *h,const Request *r,StepLog *o,StepLog *log)
{
    int m=r->mode,op=r->op,eq=0;
    const char *v[NARGS];
    for(int i=0;i<NARGS;i++)v[i]=r->a[i]?r->a[i]:"";
    step(log,"目标 %d 位有效数字，内部使用 %d 位保护数字。十进制实部和虚部分开计算。\n",h->digits,h->guard);
    if(m==MATRIX){hmatrix(h,op,v,o,log);return;}
    H p[3]={0},res=NULL,lo=NULL,hi=NULL;
    HTree *t=m==IMPLICIT||m==NEWTON||m==EVAL?equation_tree(h,v[0],&eq):ht_parse(h,v[0]);
    if(!t)return;
    step(log,"%s    %s\n",modes[m].title,v[0]);
    int mask=t->t[t->count-1].mask;
    int start=m==JET||m==MIXED?2:m==VECTOR||m==LINEINT?3:1;
    for(int i=0;i<3;i++){
        const char *val=m==M_CPLX?(i==2?v[1]:"0"):m==NEWTON?(i==op?v[1]:"0"):
            m>=INT1&&m<=INT3?"0":v[start+i];
        if(m==LINEINT&&i==op)val="0";
        p[i]=ht_const(h,*val?val:"0");if(!p[i])goto done;
    }
    if(m==M_CPLX&&(mask&3)){herror(h,"复数工具的变量为 z。多变量公式请使用科学计算。");goto done;}
    if(m==NEWTON){
        if(!(mask&(1<<op))){herror(h,"方程需要包含选定变量。");goto done;}
        res=root(h,t,op,p,log,o);goto done;
    }
    if(m==MULTI||m==VECTOR||m==IMPLICIT||m==GRAD){
        hfields(h,m,op,v,t,p,o,log);goto done;
    }
    if(m==INT2||m==INT3){
        hmultiple(h,t,m==INT2?2:3,v,o,log);goto done;
    }
    if(m==INT1||m==LINEINT){
        if(m==INT1&&(mask&~1)){herror(h,"含参数请用直线段积分并指定其余坐标。");goto done;}
        lo=ht_const(h,v[1]);hi=ht_const(h,v[2]);if(!lo||!hi)goto done;
        res=ht_integrate(h,t,p,m==INT1?0:op,lo,hi,log);
        if(m==INT1)step(log,"精密模式按目标位数控制求积，普通模式的容差输入不参与计算。\n");
    }else if(m==DVAL||m==MIXED||m==JET){
        int orders[3]={0};
        if(m==JET){
            orders[op]=positive(v[1]);
            if(orders[op]<=0){herror(h,"求值阶数请输入 1 到 2147483647。");goto done;}
        }else{
            const char *seq=m==MIXED?v[1]:modes[m].ops[op];
            if(!*seq||strlen(seq)>8192||seq[strspn(seq,"xyz")]){herror(h,"请输入小写 x、y、z 组成的偏导顺序。");goto done;}
            while(*seq)orders[*seq++-'x']++;
        }
        res=ht_diff(h,t,p,orders,log);
    }else{
        if(eq)step(o,"左式减右式 = ");
        res=ht_eval(h,t,p);
        step(log,"直接代入 x、y、z。复对数、平方根与非整数幂取主值。\n");
        if(eq)step(log,"只比较当前点，差值接近 0 不能证明两个表达式恒等。\n");
    }
    if(res){
        hp_print(h,o,res,h->digits);
        if(m==M_CPLX){
            H mod=hp_fn(h,"abs",res);step(o,"\n模 = ");hp_print(h,o,mod,h->digits);hp_drop(mod);
            if(!hp_zero(res)){
                H arg=hp_fn(h,"arg",res);step(o,"\n主辐角 = ");hp_print(h,o,arg,h->digits);
                step(o," rad");hp_drop(arg);
            }
        }
    }else herror(h,"未能算出结果。");
done:
    ht_free(t);for(int i=0;i<3;i++)hp_drop(p[i]);
    hp_drop(res);hp_drop(lo);hp_drop(hi);
}
/* Reserve additional precision for literals of widely differing scales,
   e.g. (1e100 + 1) - 1e100. This does not guarantee conditioning. */
static int get_guard(const Request *r,int digits)
{
    int extra=0;
    for(int i=0;i<NARGS;i++){
        const char *s=r->a[i];if(!s)continue;
        while(*s){
            if(!isdigit((unsigned char)*s)){s++;continue;}
            int k=0;
            while(isdigit((unsigned char)*s)){k++;s++;}
            if(*s=='.'){s++;while(isdigit((unsigned char)*s)){k++;s++;}}
            if(*s=='e'||*s=='E'){
                s++;if(*s=='-'||*s=='+')s++;
                int ex=0;
                while(isdigit((unsigned char)*s)){if(ex<11000)ex=10*ex+*s-'0';s++;}
                k+=ex;
            }
            if(k>extra)extra=k;
        }
    }
    if(extra<16)extra=0;
    if(extra>11000-digits-32)extra=11000-digits-32;
    return 32+extra;
}
int calculate_digits(const Request *r,Answer *ans,int validate,int digits)
{
    int m=r->mode,kind=precision_mode(m);
    if(m<0||m>=MODES||r->op<0||r->op>=10||(r->op&&!modes[m].ops[r->op])){
        strcpy(ans->err,"无效的计算模式。");return 0;
    }
    if(!digits&&kind==1&&m!=M_CPLX)for(int i=0;i<NARGS;i++)if(has_i(r->a[i])){digits=50;break;}
    if(!digits&&(kind==2||(m==MATRIX&&r->op==9)))digits=50;
    if(!digits)return calculate(r,ans,validate);
    if(!kind){strcpy(ans->err,"该工具不接受精度设置。高阶导数值用 jet，复数求根用 newton。");return 0;}
    if(!r->a[0]||!*r->a[0]){strcpy(ans->err,"请输入公式或数据。");return 0;}
    if(digits<1||digits>10000){strcpy(ans->err,"有效数字应在 1 到 10000 之间。");return 0;}
    if(validate)return 1;
    HP h;StepLog o={ans->out,0,OUTSIZE,0},log={ans->steps,0,STEPSIZE,0};
    if(!hp_init(&h,digits,get_guard(r,digits))){strcpy(ans->err,h.err);return 0;}
    run_prec(&h,r,&o,&log);
    if(o.full)herror(&h,"结果超过输出区容量，请缩小规模或降低位数。");
    if(!o.len)herror(&h,"无法取得结果。");
    if(*h.err){strcpy(ans->err,h.err);ans->out[0]=0;}
    hp_end(&h);
    return !ans->err[0];
}

int complex_check(const char *formula,const char *primitive,int var,StepLog *log,char *err)
{
    HP h;hp_init(&h,32,32);
    HTree *f=ht_parse(&h,formula),*F=ht_parse(&h,primitive);
    const char *s[]={"0.37","-0.625","1.25","-1.35","0.76","2.125","-2.875","0.11","3.61"};
    int order[3]={0};order[var]=1;
    int good=0,bad=0;
    step(log,"\n复数反向检查。按给定变量对候选原函数求一阶泰勒系数，同时计算原被积式。\n");
    if(f&&F)for(int k=0;k<9;k++){
        h.err[0]=0;
        H pt[3];
        for(int j=0;j<3;j++)pt[j]=hp_str(&h,s[(k+j*3)%9],"0");
        H a=ht_eval(&h,f,pt),b=ht_diff(&h,F,pt,order,NULL);
        H delta=hp_sub(&h,a,b);
        H norm=hp_fn(&h,"abs",a);
        if(norm&&!hp_zero(norm)&&mpd_adjexp(norm->r)>=0)ht_set(&delta,hp_div(&h,delta,norm));
        if(!h.err[0]&&delta){
            if(good<3){
                step(log,"  %c = %s，f = ",'x'+var,s[(k+var*3)%9]);hp_print(&h,log,a,12);
                step(log,"，F′ = ");hp_print(&h,log,b,12);step(log,"\n");
            }
            if(!ht_small(delta,10))bad++;
            good++;
        }
        for(int j=0;j<3;j++)hp_drop(pt[j]);
        hp_drop(a);hp_drop(b);hp_drop(delta);hp_drop(norm);
    }
    if(!good)step(log,"当前表达式或定义域不适合自动抽查。\n");
    else step(log,"完成 %d 个有效点的比较。抽查不能证明恒等，结论只适用于连续且可导的分支。\n",good);
    ht_free(f);ht_free(F);hp_end(&h);
    if(bad)strcpy(err,"复数原函数的导数与原式有明显偏差，已停止输出。");
    return !bad;
}
