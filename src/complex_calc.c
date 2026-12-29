/* Scalar complex expressions. Branch convention on the negative real axis:
   log(-r) = log(r) + pi*i and sqrt(-r) = sqrt(r)*i, including after negation.
   Long-double intermediates reduce cancellation before the double output. */
#include "calc.h"
#include <complex.h>
#include <float.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define CX_PI 3.141592653589793238462643383279502884L
typedef long double complex Cx;
typedef struct {
    char src[EXPRLEN];
    int at, depth, binding;
    Cx z;
    char *err;
} CParser;

static Cx problem(CParser *p,int pos,const char *why)
{
    if(!p->err[0])
        snprintf(p->err,ERRLEN,"%s第 %d 个字符，%s",
                 p->binding?"z 的取值中，":"",pos+1,why);
    return 0;
}

static int digits(int ch){return ch>='0' && ch<='9';}
static int letter(int ch){return ch>='a' && ch<='z';}
static int peek(CParser *p)
{
    while(p->src[p->at] && strchr(" \r\n\t",p->src[p->at]))p->at++;
    return p->src[p->at];
}
static int normalize(CParser *p,const char *s)
{
    int k=0;
    while(*s){
        unsigned c=(unsigned char)*s++;
        if(k==EXPRLEN-1){problem(p,k,"复数表达式过长。");return 0;}
        if(c>=128){
            if(c==0xcf && (unsigned char)*s==0x80){++s;c='@';}
            else if(c==0xc3 && (unsigned char)*s==0x97){++s;c='*';}
            else if(c==0xc3 && (unsigned char)*s==0xb7){++s;c='/';}
            else if(c==0xe2 && !strncmp(s,"\x88\x92",2)){s+=2;c='-';}
            else if(c==0xef && (unsigned char)s[0]==0xbc &&
                    (unsigned char)s[1]>=0x81 && (unsigned char)s[1]<=0xbe){
                c=(unsigned char)s[1]-0x60;s+=2;
                if(c=='@'){problem(p,k,"未知符号。");return 0;}
            }else if(c==0xef && (unsigned char)s[0]==0xbd &&
                     (unsigned char)s[1]>=0x81 && (unsigned char)s[1]<=0x9a){
                c=(unsigned char)s[1]-0x20;s+=2;
            }else{problem(p,k,"复数表达式包含不支持的符号。");return 0;}
        }else if(c=='@'){problem(p,k,"未知符号。");return 0;}
        if(c>='A'&&c<='Z')c+='a'-'A';
        p->src[k++]=(char)c;
    }
    p->src[k]=0;
    return 1;
}
static Cx checked(CParser *p,int pos,Cx z)
{
    if(!isfinite(creall(z))||!isfinite(cimagl(z))||
       fabsl(creall(z))>DBL_MAX||fabsl(cimagl(z))>DBL_MAX)
        return problem(p,pos,"函数无定义或结果超过双精度范围。");
    if(cimagl(z)==0)return (Cx)creall(z);
    if(creall(z)==0)return 0.0L+I*cimagl(z);
    return z;
}

/* Exact multiples of pi/2 are common input. Do not round nearby values
   onto a branch cut, or erase genuine small real/imaginary components. */
static Cx unit(long double x)
{
    long double n=roundl(x/(CX_PI/2));
    if(fabsl(n)<16777216 && x==n*(CX_PI/2)){
        switch(((int)n%4+4)%4){
            case 0:return 1;
            case 1:return I;
            case 2:return -1;
            default:return -I;
        }
    }
    return cosl(x)+I*sinl(x);
}
static Cx exponent(Cx x)
{
    return expl(creall(x))*unit(cimagl(x));
}
static Cx raise_to(CParser *p,int pos,Cx a,Cx b)
{
    long double n=creall(b);
    if(a==0){
        if(cimagl(b)!=0||n<=0)return problem(p,pos,"零的幂要求指数为正实数。");
        return 0;
    }
    if(cimagl(b)==0){
        if(n==.5L)return csqrtl(a);
        if(n==floorl(n)&&fabsl(n)<=4294967295.L){
            unsigned k=(unsigned)fabsl(n);
            Cx product=1;
            if(n<0)a=1.L/a;
            while(k){
                if(k&1)product*=a;
                k>>=1;
                if(k)a*=a;
            }
            return product;
        }
    }
    return exponent(b*clogl(a));
}
static Cx apply(CParser *p,int pos,const char *fn,Cx v,Cx b)
{
#define IS(x) (!strcmp(fn,x))
    long double x=creall(v),y=cimagl(v);
    if(IS("re") || IS("real"))return x;
    if(IS("im") || IS("imag"))return y;
    if(IS("conj"))return conjl(v);
    if(IS("abs") || IS("mod"))return hypotl(x,y);
    if(IS("arg")){
        if(v==0)return problem(p,pos,"零没有确定的辐角。");
        return atan2l(y,x);
    }
    if(IS("polar")){
        if(y || x<0 || cimagl(b))return problem(p,pos,"polar(r,theta) 需要非负实数模和实数角度（弧度）。");
        return x*unit(creall(b));
    }
    if(IS("pow"))return raise_to(p,pos,v,b);
    if(IS("sqrt"))return csqrtl(v);
    if(IS("exp"))return exponent(v);
    if(IS("ln") || IS("log") || IS("log10") || IS("log2")){
        if(v==0)return problem(p,pos,"零的对数无定义。");
        Cx l=clogl(v);
        return IS("log10")?l/logl(10):IS("log2")?l/logl(2):l;
    }
    if(IS("sin"))return y?csinl(v):cimagl(unit(x));
    if(IS("cos"))return y?ccosl(v):creall(unit(x));
    if(IS("tan")){
        if(!y && !creall(unit(x)))return problem(p,pos,"正切函数在这里无定义。");
        return y?ctanl(v):cimagl(unit(x))/creall(unit(x));
    }
    if(IS("sinh"))return x?csinhl(v):I*cimagl(unit(y));
    if(IS("cosh"))return x?ccoshl(v):creall(unit(y));
    if(IS("tanh")){
        if(!x && !creall(unit(y)))return problem(p,pos,"双曲正切在这里无定义。");
        return x?ctanhl(v):I*cimagl(unit(y))/creall(unit(y));
    }
    if(IS("asin"))return casinl(v);
    if(IS("acos"))return cacosl(v);
    if(IS("atan")){
        if(!x && fabsl(y)==1)return problem(p,pos,"复反正切在 ±i 处无定义。");
        return catanl(v);
    }
    if(IS("asinh"))return casinhl(v);
    if(IS("acosh"))return cacoshl(v);
    if(IS("atanh")){
        if(!y && fabsl(x)==1)return problem(p,pos,"反双曲正切在 ±1 处无定义。");
        return catanhl(v);
    }
    if(IS("rad"))return v*(CX_PI/180);
    if(IS("deg"))return v*(180/CX_PI);
    return problem(p,pos,"未知的复数函数。");
#undef IS
}

static Cx parse_sum(CParser *p);
static Cx parse_unary(CParser *p);
static Cx number(CParser *p)
{
    int pos=p->at, at=pos;
    char *s=p->src,*end;
    while(digits(s[at]))++at;
    if(s[at]=='.'){++at;while(digits(s[at]))++at;}
    if(s[at]=='e'){
        int k=at+1;
        if(s[k]=='-'||s[k]=='+')++k;
        if(digits(s[k])){at=k;while(digits(s[at]))++at;}
    }
    char save=s[at];s[at]=0;
    long double x=strtold(s+pos,&end);
    s[at]=save;
    if(end!=s+at || !isfinite(x) || x>DBL_MAX)
        return problem(p,pos,"数字格式错误或超过范围。");
    if((double)x==0){
        for(int i=pos;i<at && s[i]!='e';++i)
            if(s[i]>='1' && s[i]<='9')return problem(p,pos,"数字小于可表示的范围。");
    }
    p->at=at;return x;
}
static Cx primary(CParser *p)
{
    int ch=peek(p),pos=p->at;
    if(digits(ch)||ch=='.')return number(p);
    if(ch=='@'){++p->at;return CX_PI;}
    if(ch=='('){
        ++p->at;
        Cx v=parse_sum(p);
        if(peek(p)!=')')return problem(p,p->at,"缺少右括号。");
        ++p->at;return v;
    }
    if(letter(ch)){
        int end=pos;
        char name[32];
        while(letter(p->src[end])||digits(p->src[end]))++end;
        if(end-pos>=(int)sizeof name)return problem(p,pos,"标识符过长。");
        memcpy(name,p->src+pos,(size_t)(end-pos));name[end-pos]=0;
        p->at=end;
        if(!strcmp(name,"i"))return I;
        if(!strcmp(name,"e"))return expl(1);
        if(!strcmp(name,"pi"))return CX_PI;
        if(!strcmp(name,"tau"))return 2*CX_PI;
        if(!strcmp(name,"z")){
            if(p->binding)return problem(p,pos,"z 的取值不能包含 z。");
            return p->z;
        }
        if(peek(p)!='(')return problem(p,pos,"未知变量或函数缺少左括号。");
        ++p->at;
        Cx v=parse_sum(p),b=0;
        if(!strcmp(name,"pow")||!strcmp(name,"polar")){
            if(peek(p)!=',')return problem(p,p->at,"这里需要逗号和第二个参数。");
            ++p->at;b=parse_sum(p);
        }
        if(peek(p)!=')')return problem(p,p->at,"参数数量错误或缺少右括号。");
        ++p->at;
        if(p->err[0])return 0;
        return apply(p,pos,name,v,b);
    }
    return problem(p,pos,"需要数字、i、z、括号或复数函数。");
}
static Cx parse_unary(CParser *p)
{
    int ch=peek(p),pos=p->at;
    Cx v;
    if(p->err[0])return 0;
    if(++p->depth>96)return problem(p,pos,"公式嵌套过深，请拆分后计算。");
    if(ch=='+' || ch=='-'){
        ++p->at;v=parse_unary(p);
        if(ch=='-')v=-v;
    }else{
        v=checked(p,pos,primary(p));
        if(!p->err[0] && peek(p)=='^'){
            int here=p->at++;
            Cx b=parse_unary(p);
            if(!p->err[0])v=raise_to(p,here,v,b);
        }
    }
    --p->depth;
    return checked(p,pos,v);
}
static Cx product(CParser *p)
{
    Cx a=parse_unary(p);
    while(!p->err[0]){
        int ch=peek(p),pos=p->at;
        if(ch=='*'||ch=='/')++p->at;
        else if(!letter(ch)&&ch!='('&&ch!='@')break;
        Cx b=parse_unary(p);
        if(ch=='/' && b==0)return problem(p,pos,"除数为零。");
        a=checked(p,pos,ch=='/'?a/b:a*b);
    }
    return a;
}
static Cx parse_sum(CParser *p)
{
    Cx a=product(p);
    while(!p->err[0]){
        int ch=peek(p),pos=p->at;
        if(ch!='+'&&ch!='-')break;
        ++p->at;
        Cx b=product(p);
        a=checked(p,pos,ch=='+'?a+b:a-b);
    }
    return a;
}
static int calculate(CParser *p,const char *src,Cx *out)
{
    p->depth=p->at=0;
    if(!normalize(p,src))return 0;
    *out=parse_sum(p);
    if(peek(p))problem(p,p->at,"多余的字符或缺少运算符。");
    return !p->err[0];
}

int complex_calc(const char *formula,const char *ztext,char *out,size_t cap,char *err)
{
    CParser p={0};
    Cx value;
    if(!err)return 0;
    p.err=err;err[0]=0;
    if(!out||!cap||!formula){snprintf(err,ERRLEN,"复数计算参数无效。");return 0;}
    out[0]=0;
    p.binding=1;
    if(ztext && *ztext && !calculate(&p,ztext,&p.z))return 0;
    p.binding=0;
    if(!calculate(&p,formula,&value))return 0;
    double a=(double)creall(value),b=(double)cimagl(value);
    long double mag=hypotl(creall(value),cimagl(value));
    if(!isfinite(mag)||mag>DBL_MAX||(a==0 && creall(value)!=0)||(b==0 && cimagl(value)!=0)){
        snprintf(err,ERRLEN,"复数结果或模超出双精度范围。");return 0;
    }
    if(a==0)a=0;
    if(b==0)b=0;
    char angle[160];
    if(value==0)strcpy(angle,"辐角无定义");
    else{
        long double arg=atan2l(cimagl(value),creall(value));
        snprintf(angle,sizeof angle,"主辐角 = %.15g rad  (%.15g°)",(double)arg,(double)(180*arg/CX_PI));
    }
    int n=snprintf(out,cap,"%.15g %c %.15gi\n模 = %.15g\n%s",a,b<0?'-':'+',fabs(b),(double)mag,angle);
    if(n<0||(size_t)n>=cap){out[0]=0;snprintf(err,ERRLEN,"输出缓冲区不足。");return 0;}
    return 1;
}
