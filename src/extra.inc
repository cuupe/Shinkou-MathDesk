/* Special functions and recursive changes of variable. These methods
   construct actual primitive trees, never a deferred integral node. */
static int extra_gauss(Sym *s,int phase)
{
    double c[3];
    if(coefficients(s->t,phase,s->var,c,2,NULL)!=2)return 0;
    double a=c[2];
    int pivot=quot(s,num(s,c[1]),num(s,2*a));
    int center=add(s,s->v,pivot);
    int d=sub(s,num(s,c[0]),mul(s,num(s,a),sq(s,pivot)));
    int scale0=fabs(a)==1?s->one:un(s,SQRT,num(s,fabs(a)));
    int u=mul(s,scale0,center);
    int weight=quot(s,un(s,SQRT,s->pi),mul(s,s->two,scale0));
    if(!pivot||!center||!scale0||exact(s,scale0,0)||!u||!weight||!d)return 0;
    if(!exact(s,d,0))weight=mul(s,un(s,EXP,d),weight);
    if(!weight||exact(s,weight,0))return 0;
    int_trace(s,a>0?"配方  %s = (%s)^2 + (%s)。":"配方  %s = -(%s)^2 + (%s)。",phase,u,d);
    int_trace(s,"令 t = %s，dt = (%s) d%s。",u,scale0,s->v);
    explanation(s,a>0?"用 erfi'(t) = 2 exp(t²)/sqrt(pi) 还原原函数。":
                 "用 erf'(t) = 2 exp(-t²)/sqrt(pi) 还原原函数。");
    return mul(s,weight,un(s,a>0?ERFI:ERF,u));
}
static int extra_wave(Sym *s,int op,int phase)
{
    double c[3];
    if((op!=SIN&&op!=COS)||coefficients(s->t,phase,s->var,c,2,NULL)!=2)return 0;
    double a=c[2];
    int h=quot(s,num(s,c[1]),num(s,2*a));
    int d=sub(s,num(s,c[0]),mul(s,num(s,a),sq(s,h)));
    int m=un(s,SQRT,quot(s,num(s,2*fabs(a)),s->pi));
    int t=mul(s,m,add(s,s->v,h));
    if(!m||!t||!d)return 0;
    int sn=un(s,FRESNEL_S,t),cs=un(s,FRESNEL_C,t);
    if(a<0)sn=neg(s,sn);
    int sine=exact(s,d,0)?s->zero:un(s,SIN,d);
    int cosine=exact(s,d,0)?s->one:un(s,COS,d);
    int_trace(s,"将二次相位 %s 配方。令 t = %s，微分比例为 %s。",phase,t,m);
    explanation(s,"相位化为 %s pi t²/2 加常数项，使用和角公式分解。",a>0?"正":"负");
    explanation(s,"Fresnel 定义给出 S'(t) = sin(pi t²/2)，C'(t) = cos(pi t²/2)，再除以换元斜率。");
    int z=op==SIN?add(s,mul(s,cosine,sn),mul(s,sine,cs)):
                  sub(s,mul(s,cosine,cs),mul(s,sine,sn));
    return quot(s,z,m);
}
static int extra_ratio(Sym *s,int a,int b)
{
    const Node *n=s->t+a;
    if(independent(s,a)&&s->t[b].op==LN){
        int m=int_slope(s,s->t[b].a);
        if(m){
            int_trace(s,"对数积分  令 u = %s，原积分化为常数倍的 ∫ exp(u)/u du。斜率为 %s。",b,m,0);
            return quot(s,mul(s,a,un(s,EIINT,b)),m);
        }
    }
    int arg=int_exp_arg(s,a),op=arg?EIINT:CIINT;
    if(!arg&&n->op==COS)arg=n->a;
    if(!arg)return 0;
    int mult=0;
    if(same(s,b,arg))mult=scale(s,s->one,arg);
    if(!mult){
        int rest=0,t=factor(s,arg,&rest),ex=s->one;
        if(s->t[rest].op==POWER&&independent(s,s->t[rest].b)){
            ex=s->t[rest].b;rest=s->t[rest].a;
        }
        int base=0,co=factor(s,b,&base);
        if(!t||exact(s,t,0)||!same(s,base,rest))return 0;
        int m=int_slope(s,base);
        if(!m||!co||!ex||exact(s,ex,0))return 0;
        mult=quot(s,s->one,mul(s,mul(s,ex,m),co));
    }
    if(!mult)return 0;
    int_trace(s,"令 u = %s，d%s 除以原分母后变为 (%s) du/u。",arg,s->v,mult);
    explanation(s,op==EIINT?"Ei'(u) = exp(u)/u，u ≠ 0。":"在 u ≠ 0 的区间上，d Ci(|u|)/du = cos(u)/u。");
    return mul(s,mult,un(s,op,op==EIINT?arg:un(s,ABS,arg)));
}
static int extra_compose(Sym *s,int k,int old,int value,int *memo,int count)
{
    if(!k||s->limit||k>=count)return 0;
    if(independent(s,k))return k;
    if(memo[k])return memo[k];
    if(same(s,k,old))return value;
    const Node *n=s->t+k;
    if(!n->a||n->op==PROB_OP||n->c)return 0;
    int a=extra_compose(s,n->a,old,value,memo,count);
    if(!a)return 0;
    int b=n->b?extra_compose(s,n->b,old,value,memo,count):0;
    if(n->op==LN && s->t[a].op==ABS && s->t[s->t[a].a].op==EXP)
        return memo[k]=s->t[s->t[a].a].a;
    return memo[k]=n->b?bi(s,n->op,a,b):un(s,n->op,a);
}
static int change_var(Sym *s,int k,int old,int value)
{
    int count=s->count,*memo=calloc((size_t)count,sizeof *memo);
    if(!memo)return 0;
    int z=extra_compose(s,k,old,value,memo,count);
    free(memo);return z;
}
typedef struct {int p,q;} Ratio;
/* Rationalize f(exp(at+b)), or use t = tan((at+b)/2) for f(sin,cos).
   The recursive pair (p,q) is a polynomial fraction in the new variable. */
static Ratio rational_in_t(Sym *s,int k,int phase,int trig,int *visits)
{
    Ratio bad={0,0};
    if(!k||s->limit||++*visits>250)return bad;
    const Node *n=s->t+k;
    int v=s->v,unit=s->one;
    if(independent(s,k))return (Ratio){k,unit};
    if(trig&&(n->op==SIN||n->op==COS||n->op==TAN)&&same(s,n->a,phase)){
        int r=sq(s,v),twice=mul(s,s->two,v);
        return (Ratio){n->op==COS?sub(s,unit,r):twice,n->op==TAN?sub(s,unit,r):add(s,unit,r)};
    }
    if(!trig&&int_exp_arg(s,k)){
        int u=int_exp_arg(s,k);
        if(same(s,u,phase))return (Ratio){v,unit};
        double a[2],b[2];
        if(coefficients(s->t,phase,s->var,a,1,NULL)!=1 ||
           coefficients(s->t,u,s->var,b,1,NULL)!=1)return bad;
        double t=b[1]/a[1];
        if(!t||fabs(t)>12||t!=floor(t)||t*a[1]!=b[1]||t*a[0]!=b[0])return bad;
        int h=power(s,v,num(s,fabs(t)));
        return t>0?(Ratio){h,unit}:(Ratio){unit,h};
    }
    if(!n->a||(!(n->op>=ADD&&n->op<=DIV)&&n->op!=NEG&&n->op!=POWER))return bad;
    Ratio l=rational_in_t(s,n->a,phase,trig,visits);
    if(!l.p||!l.q)return bad;
    if(n->op==NEG)return (Ratio){neg(s,l.p),l.q};
    if(n->op==POWER){
        if(s->t[n->b].mask)return bad;
        double b=s->t[n->b].val;
        if(fabs(b)>12||b!=floor(b))return bad;
        int x=power(s,l.p,num(s,fabs(b))),y=power(s,l.q,num(s,fabs(b)));
        return b>=0?(Ratio){x,y}:(Ratio){y,x};
    }
    Ratio r=rational_in_t(s,n->b,phase,trig,visits);
    if(!r.p||!r.q)return bad;
    if(n->op==ADD||n->op==SUB){
        if(same(s,l.q,r.q))return (Ratio){bi(s,n->op,l.p,r.p),l.q};
        return (Ratio){bi(s,n->op,mul(s,l.p,r.q),mul(s,r.p,l.q)),mul(s,l.q,r.q)};
    }
    if(n->op==DIV){int tmp=r.p;r.p=r.q;r.q=tmp;}
    if(same(s,l.p,r.q)){l.p=r.q=unit;}
    if(same(s,r.p,l.q)){r.p=l.q=unit;}
    return (Ratio){mul(s,l.p,r.p),mul(s,l.q,r.q)};
}
static int integrate_in_t(Sym *s,int mapped,int g,int factor0)
{
    if(!mapped||!g||!factor0||s->limit||independent(s,g))return 0;
    int_trace(s,"新变量 t = %s。以下暂用 %s 代表 t，换元后被积式为 %s。",g,s->v,mapped);
    s->subdepth++;
    int h=anti(s,mapped);
    s->subdepth--;
    if(!h||s->limit)return 0;
    int z=mul(s,factor0,change_var(s,h,s->v,g));
    if(z)int_trace(s,"将 %s 中的临时变量换回 %s，并乘回系数 %s。",h,g,factor0);
    return z;
}
static int extra_rational(Sym *s,int k,int phase,int trig)
{
    int slope=int_slope(s,phase);
    if(!slope)return 0;
    int visits=0;
    Ratio f=rational_in_t(s,k,phase,trig,&visits);
    if(!f.p||!f.q)return 0;
    int t=trig?un(s,TAN,quot(s,phase,s->two)):un(s,EXP,phase);
    int den=trig?add(s,s->one,sq(s,s->v)):s->v;
    int factor0=quot(s,trig?s->two:s->one,slope);
    if(!t||!factor0||!den)return 0;
    if(same(s,f.p,den))f.p=s->one;
    else f.q=mul(s,f.q,den);
    int mapped=quot(s,f.p,f.q);
    if(!mapped)return 0;
    if(trig)explanation(s,"正切半角换元。令 t = tan(u/2)，sin(u)=2t/(1+t²)，cos(u)=(1-t²)/(1+t²)，du=2dt/(1+t²)。结果在换元连续的区间内使用。");
    else explanation(s,"指数有理化。令 t = exp(u)，以 du = dt/t 把表达式化为有理式。");
    return integrate_in_t(s,mapped,t,factor0);
}
static void ex_rollback(Sym *s,Sym saved,StepLog old)
{
    int budget=s->attempts;
    *s=saved;s->attempts=budget;
    if(s->log){
        *s->log=old;
        if(old.buf&&old.len<old.cap)old.buf[old.len]=0;
    }
}
/* Try cancelling a measured derivative factor in a product or quotient
   before recursively integrating the residual in the temporary variable. */
static int remove_diff(Sym *s,int k,int g,int den,int *scale0)
{
    if(!k||s->limit)return 0;
    const Node *n=s->t+k;
    int r=scale(s,den?quot(s,s->one,k):k,g);
    if(r){*scale0=r;return s->one;}
    if(n->op!=MUL&&n->op!=DIV)return 0;
    int l=remove_diff(s,n->a,g,den,scale0);
    if(l)return bi(s,n->op,l,n->b);
    int h=remove_diff(s,n->b,g,den^(n->op==DIV),scale0);
    if(h)return bi(s,n->op,n->a,h);
    return 0;
}
static int deep_sub(Sym *s,int k,int node,int depth)
{
    if(depth>10||s->attempts>=80||!node||independent(s,node))return 0;
    const Node *n=s->t+node;
    if(n->op==X+s->var)return 0;
    StepLog old={0};if(s->log)old=*s->log;
    Sym saved=*s;
    s->attempts++;
    int r=0;
    if(s->subdepth<2){
        if(n->op==SIN||n->op==COS||n->op==TAN)r=extra_rational(s,k,n->a,1);
        else if(int_exp_arg(s,node))r=extra_rational(s,k,int_exp_arg(s,node),0);
        if(r&&!s->limit)return r;
        ex_rollback(s,saved,old);
    }
    if(node!=k && !int_slope(s,node)){
        int m=0,rest=remove_diff(s,k,node,0,&m);
        if(rest&&m&&!s->limit){
            int mapped=change_var(s,rest,node,s->v);
            if(mapped&&!s->limit){
                int_trace(s,"匹配微分因子  从 %s 中提出 (%s) d(%s)。",k,m,node);
                r=integrate_in_t(s,mapped,node,m);
                if(r&&!s->limit)return r;
            }
        }
    }
    ex_rollback(s,saved,old);
    if((r=deep_sub(s,k,n->a,depth+1)))return r;
    return n->b?deep_sub(s,k,n->b,depth+1):0;
}
#include "expoly.inc"
#include "logs.inc"
#include "binomial.inc"
#include "unitratio.inc"
static int extra_anti(Sym *s,int k)
{
    const Node *n=s->t+k;
    int r=0;
    if(n->op==DIV)r=extra_ratio(s,n->a,n->b);
    if(!r&&(n->op==SIN||n->op==COS))r=extra_wave(s,n->op,n->a);
    if(!r&&int_exp_arg(s,k))r=extra_gauss(s,int_exp_arg(s,k));
    if(!r)r=log_special(s,k);
    if(!r)r=expoly(s,k);
    if(!r&&n->op==DIV)r=binom_primitive(s,k);
    if(!r&&n->op==DIV)r=unit_general(s,k);
    if(!r&&s->subdepth<2&&s->attempts<80 && s->t[k].depth<=32)
        r=deep_sub(s,k,k,0);
    return r;
}
