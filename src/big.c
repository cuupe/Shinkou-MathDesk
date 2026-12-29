/* Decimal expressions never pass through strtod or binary floating point. */
#include "calc.h"
#include "../vendor/mpdec/mpdecimal.h"
#include <ctype.h>
#include <string.h>
#include <stdio.h>
#define BIG_MAX 50000
#define DEC_MAX 10000
#define DEC_LIMIT 60000
typedef struct {
    const char *s;
    int at,depth,tokens,prec,fac_work;
    mpd_context_t ctx;
    uint32_t flags;
    char *err;
} Decimal;
static void bad(Decimal *d,const char *reason)
{
    if(!*d->err)snprintf(d->err,ERRLEN,"第 %d 个字符，%s",d->at+1,reason);
}
static int look(Decimal *d)
{
    while(isspace((unsigned char)d->s[d->at]))d->at++;
    return (unsigned char)d->s[d->at];
}
static int check(Decimal *d,const mpd_t *x)
{
    if(*d->err)return 0;
    if(!x||(d->flags&MPD_Malloc_error))bad(d,"内存不足。");
    else if(d->flags&MPD_Division_by_zero)bad(d,"除数为零。");
    else if(d->flags&(MPD_Overflow|MPD_Underflow|MPD_Subnormal))bad(d,"数值超出当前范围。");
    else if((d->flags&MPD_Errors)||!mpd_isfinite(x))bad(d,"输入无效或超出函数定义域。");
    else if(!d->prec && (!mpd_isinteger(x)||(d->flags&MPD_Inexact)))
        bad(d,"整数模式不允许小数或舍入，请指定正的有效位数。");
    else if(!d->prec&&!mpd_iszero(x)&&mpd_adjexp(x)>=BIG_MAX)
        bad(d,"整数超出 50000 位。");
    return !*d->err;
}
static void constant_pi(Decimal *d,mpd_t *x)
{
    /* Gauss-Legendre iteration with guard digits. */
    mpd_t *a=mpd_qnew(),*b=mpd_qnew(),*t=mpd_qnew(),*y=mpd_qnew(),*z=mpd_qnew();
    uint32_t *f=&d->flags;
    mpd_context_t *c=&d->ctx;
    if(!a||!b||!t||!y||!z){bad(d,"内存不足。");goto done;}
    mpd_qset_i32(a,1,c,f);mpd_qset_string(b,"0.5",c,f);mpd_qsqrt(b,b,c,f);
    mpd_qset_string(t,"0.25",c,f);
    for(int k=1;k<2*c->prec;k*=2){
        mpd_qadd(y,a,b,c,f);mpd_qdiv_i32(y,y,2,c,f);
        mpd_qsub(z,a,y,c,f);mpd_qmul(z,z,z,c,f);mpd_qmul_i32(z,z,k,c,f);
        mpd_qsub(t,t,z,c,f);
        mpd_qmul(b,b,a,c,f);mpd_qsqrt(b,b,c,f);
        mpd_t *swap=y;y=a;a=swap;
    }
    mpd_qadd(x,a,b,c,f);mpd_qmul(x,x,x,c,f);
    mpd_qmul_i32(t,t,4,c,f);mpd_qdiv(x,x,t,c,f);
done:
    if(a)mpd_del(a);
    if(b)mpd_del(b);
    if(t)mpd_del(t);
    if(y)mpd_del(y);
    if(z)mpd_del(z);
}
static mpd_t *parse_decimal(Decimal *d,int min);
static mpd_t *primary(Decimal *d)
{
    int ch=look(d),start=d->at;
    mpd_t *x;
    mpd_context_t *c=&d->ctx;
    uint32_t *f=&d->flags;
    if(ch=='+'||ch=='-'){
        ++d->at;x=parse_decimal(d,3);
        if(x&&ch=='-')mpd_qminus(x,x,c,f);
        return x;
    }
    if(ch=='('||isalpha(ch)){
        char name[12]={0};
        int n=0;
        while(isalpha(ch)||isdigit(ch)){
            if(n>=10){bad(d,"未知函数。");return NULL;}
            name[n++]=(char)tolower(ch);ch=(unsigned char)d->s[++d->at];
        }
        if(!strcmp(name,"pi")||!strcmp(name,"e")){
            if(!d->prec){bad(d,"常数 pi 和 e 需要小数精度。");return NULL;}
            x=mpd_qnew();
            if(!x){bad(d,"内存不足。");return NULL;}
            if(name[0]=='p')constant_pi(d,x);
            else {mpd_qset_i32(x,1,c,f);mpd_qexp(x,x,c,f);}
            return x;
        }
        if(look(d)!='('){bad(d,"函数名之后应有左括号。");return NULL;}
        ++d->at;x=parse_decimal(d,1);
        if(!x)return NULL;
        if(look(d)!=')'){bad(d,"缺少右括号。");return x;}
        ++d->at;
        if(!n)return x;
        if(!strcmp(name,"abs"))mpd_qabs(x,x,c,f);
        else if(!strcmp(name,"sqrt"))mpd_qsqrt(x,x,c,f);
        else if(!d->prec)bad(d,"该函数需要小数精度。");
        else if(!strcmp(name,"exp"))mpd_qexp(x,x,c,f);
        else if(!strcmp(name,"ln")||!strcmp(name,"log"))mpd_qln(x,x,c,f);
        else if(!strcmp(name,"log10"))mpd_qlog10(x,x,c,f);
        else bad(d,"大数模式不支持该函数。");
        return x;
    }
    if(!isdigit(ch)&&ch!='.'){bad(d,"需要数字或括号。");return NULL;}
    const char *s=d->s;
    while(isdigit((unsigned char)s[d->at]))++d->at;
    if(s[d->at]=='.'){
        ++d->at;
        while(isdigit((unsigned char)s[d->at]))++d->at;
    }
    if(s[d->at]=='e'||s[d->at]=='E'){
        ++d->at;
        if(s[d->at]=='+'||s[d->at]=='-')++d->at;
        while(isdigit((unsigned char)s[d->at]))++d->at;
    }
    size_t length=(size_t)(d->at-start);
    char *token=malloc(length+1);
    if(!token){bad(d,"内存不足。");return NULL;}
    memcpy(token,s+start,length);token[length]=0;
    x=mpd_qnew();
    if(x)mpd_qset_string(x,token,c,f);
    else bad(d,"内存不足。");
    free(token);
    return x;
}
static mpd_t *parse_decimal(Decimal *d,int min)
{
    if(d->depth>=96||++d->tokens>2048){bad(d,"公式过于复杂。");return NULL;}
    ++d->depth;
    mpd_t *x=primary(d);
    mpd_context_t *c=&d->ctx;
    uint32_t *f=&d->flags;
    while(check(d,x)){
        int ch=look(d);
        if(ch=='!'){
            ++d->at;
            uint32_t n=mpd_qget_u32(x,f);
            if((*f&MPD_Errors)||n>10000||!mpd_isinteger(x)||d->fac_work+(int)n>20000){
                bad(d,"阶乘要求 0 到 10000 的整数，累计工作量不超过 20000。");break;
            }
            d->fac_work+=(int)n;
            mpd_qset_u32(x,1,c,f);
            for(uint32_t k=2;k<=n;k++)mpd_qmul_u32(x,x,k,c,f);
            continue;
        }
        int pr=ch=='^'?4:(ch=='*'||ch=='/'||ch=='%')?2:(ch=='+'||ch=='-')?1:0;
        if(pr<min)break;
        ++d->at;
        if(ch=='/'&&d->s[d->at]=='/'){ch='q';++d->at;}
        mpd_t *y=parse_decimal(d,pr+(ch!='^'));
        if(!y)break;
        if(ch=='+')mpd_qadd(x,x,y,c,f);
        if(ch=='-')mpd_qsub(x,x,y,c,f);
        if(ch=='*')mpd_qmul(x,x,y,c,f);
        if(ch=='/')mpd_qdiv(x,x,y,c,f);
        if(ch=='q')mpd_qdivint(x,x,y,c,f);
        if(ch=='%')mpd_qrem(x,x,y,c,f);
        if(ch=='^'){
            if(mpd_iszero(x)&&mpd_iszero(y))bad(d,"0^0 未定义。");
            else if(mpd_adjexp(y)>7&&!mpd_iszero(y))bad(d,"指数绝对值必须小于 10^8。");
            else mpd_qpow(x,x,y,c,f);
        }
        mpd_del(y);
    }
    --d->depth;
    if(*d->err){if(x)mpd_del(x);return NULL;}
    return x;
}
int big_calc(const char *expr,int precision,char *out,size_t cap,char *err)
{
    Decimal d={0};
    err[0]=0;
    if(!expr||strlen(expr)>DEC_LIMIT||precision<0||precision>DEC_MAX){
        strcpy(err,"大数公式最多 60000 字符，有效位数为 0 到 10000。");return 0;
    }
    d.prec=precision;d.s=expr;d.err=err;
    mpd_maxcontext(&d.ctx);
    d.ctx.traps=0;d.ctx.round=MPD_ROUND_HALF_EVEN;
    d.ctx.prec=precision?precision+16:BIG_MAX;
    d.ctx.emax=precision?100000:BIG_MAX-1;
    d.ctx.emin=-d.ctx.emax;
    mpd_t *v=parse_decimal(&d,1);
    if(!v)return 0;
    if(look(&d))bad(&d,"多余字符或缺少运算符，请用 * 表示乘法。");
    if(precision)d.ctx.prec=precision;
    mpd_qreduce(v,v,&d.ctx,&d.flags);
    if(!check(&d,v)){mpd_del(v);return 0;}
    if(mpd_iszero(v))mpd_qset_i32(v,0,&d.ctx,&d.flags);
    char *text=(!precision||(mpd_adjexp(v)<DEC_MAX&&mpd_adjexp(v)>=-24))?
        mpd_qformat(v,"f",&d.ctx,&d.flags):mpd_to_sci(v,1);
    if(!text)bad(&d,"格式化失败。");
    else if(strlen(text)>=cap)bad(&d,"结果过长。");
    else strcpy(out,text);
    if(text)mpd_free(text);
    mpd_del(v);
    return !*err;
}
