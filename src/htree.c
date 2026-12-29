/* Independent numerical front-end. Decimal tokens go straight to mpdecimal.
   Constant folding collapses subtrees to a single owned scalar. */
#include "htree.h"
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define MAXTOK 8192
#define MAXDIG 60000
typedef struct { HP *h; HTree *tree; char *s; int j,depth,cap,fac; } Reader;
static int bad(Reader *p,const char *s)
{
    if (!p->h->err[0])snprintf(p->h->err,ERRLEN,"第 %d 个字符，%s",p->j+1,s);
    return -1;
}
static int skip(Reader *p)
{
    while(isspace((unsigned char)p->s[p->j]))++p->j;
    return (unsigned char)p->s[p->j];
}
static int plain(char *dst,const char *s)
{
    while(*s){
        unsigned v=(unsigned char)*s++;
        if(v==0xc2&&((unsigned char)*s==0xb9||(unsigned char)*s==0xb2||(unsigned char)*s==0xb3)){
            *dst++='^';unsigned k=(unsigned char)*s++;v=k==0xb9?'1':'0'+k-0xb0;
        }else if(v==0xe2&&(unsigned char)s[0]==0x81&&((unsigned char)s[1]==0xb0||((unsigned char)s[1]>=0xb4&&(unsigned char)s[1]<=0xb9))){
            *dst++='^';v='0'+(unsigned char)s[1]-0xb0;s+=2;
        }else if(v==0xcf && (unsigned char)*s==0x80){ ++s;v='@'; }
        else if(v==0xc3&&(*s=='\x97'||*s=='\xb7'))v=*s++=='\x97'?'*':'/';
        else if(v==0xe2 && !strncmp(s,"\x88\x92",2)){v='-';s+=2;}
        else if(v==0xef && ((unsigned char)s[0]==0xbc || (unsigned char)s[0]==0xbd) && s[1]){
            int u=(s[0]&63)*64+(s[1]&63)-0xee0;
            if((s[1]&192)!=128||u<33||u>126||u==64)return 0;
            s+=2;v=u;
        }else if(v>127||v=='@')return 0;
        *dst++=(char)tolower((int)v);
    }
    *dst=0;return 1;
}
static H apply(HP *h,const HNode *n,H u,H v)
{
    switch(n->op){
    case '+':return hp_add(h,u,v);
    case '-':return hp_sub(h,u,v);
    case '*':return hp_mul(h,u,v);
    case '/':return hp_div(h,u,v);
    case '^':return hp_pow(h,u,v);
    case '~':return hp_neg(h,u);
    case 'f':return hp_fn(h,n->name,u);
    }
    strcpy(h->err,"无效的表达式节点。");return NULL;
}
static int push(Reader *p,int op,int a,int b,H value,const char *name)
{
    HTree *t=p->tree;
    if(p->h->err[0]){hp_drop(value);return -1;}
    HNode n={0};n.op=(char)op;n.a=a;n.b=b;n.c=value;
    if(name)snprintf(n.name,sizeof n.name,"%s",name);
    if(a>=0){
        n.mask=t->t[a].mask|(b<0?0:t->t[b].mask);
        if(!n.mask){
            n.c=apply(p->h,&n,t->t[a].c,b<0?NULL:t->t[b].c);
            if(!n.c)return bad(p,"常量无法求值。");
            while(t->count>a)hp_drop(t->t[--t->count].c);
            n.op='n';n.a=n.b=-1;
        }
    }else if(op=='n'){
        if(!value)return bad(p,"无法读取常量。");
    }else n.mask=1<<(op-'x');
    if(t->count>=p->cap){hp_drop(n.c);return bad(p,"表达式过长，请分项计算。");}
    t->t[t->count]=n;return t->count++;
}
static int read_expr(Reader *p,int min);
static int atom(Reader *p)
{
    int c=skip(p),start=p->j;char *s=p->s;HP *h=p->h;
    if(c=='+'||c=='-'){
        ++p->j;int a=read_expr(p,3);
        return a<0||c=='+'?a:push(p,'~',a,-1,NULL,NULL);
    }
    if(isdigit(c)||c=='.'){
        int d=0;
        while(isdigit((unsigned char)s[p->j])){p->j++;d++;}
        if(s[p->j]=='.'){
            p->j++;
            while(isdigit((unsigned char)s[p->j])){p->j++;d++;}
        }
        if(!d)return bad(p,"数字格式错误。");
        if(s[p->j]=='e'){
            int j=p->j+1;
            if(s[j]=='+'||s[j]=='-')j++;
            if(isdigit((unsigned char)s[j])){while(isdigit((unsigned char)s[j]))j++;p->j=j;}
        }
        char hold=s[p->j];s[p->j]=0;
        H x=hp_str(h,s+start,"0");s[p->j]=hold;
        return push(p,'n',-1,-1,x,NULL);
    }
    if(c>='x'&&c<='z'){++p->j;return push(p,c,-1,-1,NULL,NULL);}
    if(c=='@'){p->j++;return push(p,'n',-1,-1,hp_pi(h),NULL);}
    if(isalpha(c)||c=='('){
        char name[12]={0};
        if(c=='i'&&strncmp(s+p->j,"im",2)!=0){
            ++p->j;return push(p,'n',-1,-1,hp_str(h,"0","1"),NULL);
        }
        if(c!='('){
            while(isalnum((unsigned char)s[p->j]))++p->j;
            if((size_t)(p->j-start)>=sizeof name)return bad(p,"函数名太长。");
            memcpy(name,s+start,p->j-start);
            if(!strcmp(name,"pi"))return push(p,'n',-1,-1,hp_pi(h),NULL);
            if(!strcmp(name,"tau")||!strcmp(name,"e")){
                int tau=!strcmp(name,"tau");
                H a=tau?hp_pi(h):hp_int(h,1);
                H v=tau?hp_add(h,a,a):hp_fn(h,"exp",a);
                hp_drop(a);return push(p,'n',-1,-1,v,NULL);
            }
            if(!strcmp(name,"log"))strcpy(name,"ln");
            if(!strcmp(name,"real"))strcpy(name,"re");
            if(!strcmp(name,"imag"))strcpy(name,"im");
            static const char *const names[]={"sin","cos","tan","sinh","cosh","tanh","exp",
                "ln","sqrt","abs","arg","conj","re","im","atan","asin","acos","log10","pow",NULL};
            int j=0;while(names[j]&&strcmp(name,names[j]))j++;
            if(!names[j]||skip(p)!='(')return bad(p,"精密计算中未知函数，或缺少左括号。");
        }
        ++p->j;int a=read_expr(p,1),b=-1;if(a<0)return -1;
        if(!strcmp(name,"pow")){
            if(skip(p)!=',')return bad(p,"pow 需要两个参数。");
            ++p->j;b=read_expr(p,1);if(b<0)return -1;
        }
        if(skip(p)!=')')return bad(p,"缺少右括号或参数个数不符。");
        ++p->j;
        return c=='('?a:push(p,b>=0?'^':'f',a,b,NULL,name);
    }
    return bad(p,"需要数字、变量、函数或左括号。");
}
static int read_expr(Reader *p,int min)
{
    if(++p->depth>100)return bad(p,"表达式嵌套过深。");
    int a=atom(p);
    while(a>=0){
        int c=skip(p);
        if(c=='!'){
            H z=p->tree->t[a].c;uint32_t flags=0;
            if(!z||!hp_real(z)||!mpd_isinteger(z->r))return bad(p,"精密阶乘需要常量非负整数。");
            int32_t m=mpd_qget_i32(z->r,&flags);
            if(flags||m<0||m>10000||p->fac+m>20000)return bad(p,"阶乘超出计算范围。");
            p->fac+=m;mpd_qset_i32(z->r,1,&p->h->ctx,&flags);
            for(int k=2;k<=m;k++)mpd_qmul_i32(z->r,z->r,k,&p->h->ctx,&flags);
            if(flags&MPD_Errors)return bad(p,"阶乘计算失败。");
            ++p->j;continue;
        }
        int implicit=(c=='('||c=='@'||isalpha(c));
        if(implicit)c='*';
        int rank=c=='+'||c=='-'?1:c=='*'||c=='/'?2:c=='^'?4:0;
        if(rank<min)break;
        if(!implicit)++p->j;
        int b=read_expr(p,rank+(c!='^'));
        if(b<0){a=-1;break;}
        a=push(p,c,a,b,NULL,NULL);
    }
    --p->depth;return a;
}
HTree *ht_parse(HP *h,const char *formula)
{
    if(!h||*h->err)return NULL;
    if(!formula||!*formula||strlen(formula)>MAXDIG){strcpy(h->err,"精密公式需要 1 至 60000 字节。");return NULL;}
    size_t n=strlen(formula);int cap=n>MAXTOK/2?MAXTOK:(int)n*2+1;
    HTree *t=calloc(1,sizeof *t);
    char *s=malloc(n+1);
    if(!t||!s||!(t->t=calloc((size_t)cap,sizeof(HNode)))){strcpy(h->err,"内存不足。");goto fail;}
    if(!plain(s,formula)){strcpy(h->err,"无法识别公式中的字符。");goto fail;}
    Reader p={h,t,s,0,0,cap,0};
    if(read_expr(&p,1)<0)goto fail;
    if(skip(&p)){bad(&p,"多余符号或缺少运算符。");goto fail;}
    free(s);return t;
fail:
    ht_free(t);free(s);return NULL;
}
void ht_free(HTree *t)
{
    if(t){for(int j=0;j<t->count;j++)hp_drop(t->t[j].c);free(t->t);free(t);}
}
H ht_const(HP *h,const char *s)
{
    HTree *t=ht_parse(h,s);if(!t)return NULL;
    H n=t->t[0].c;
    if(t->count!=1||!n){strcpy(h->err,"这里需要常量表达式。");n=NULL;}
    else t->t[0].c=NULL;
    ht_free(t);return n;
}
H ht_eval(HP *h,const HTree *t,H pt[3])
{
    if(!t||!t->count||*h->err)return NULL;
    if(t->count==1 && t->t[0].op=='n')return hp_copy(h,t->t[0].c);
    H local[64]={0},*v=t->count<=64?local:calloc(t->count,sizeof *v);
    if(!v){strcpy(h->err,"内存不足。");return NULL;}
    for(int j=0;j<t->count;j++){
        const HNode *n=&t->t[j];
        if(n->op=='n')v[j]=hp_copy(h,n->c);
        else if(n->a<0){
            H x=pt?pt[n->op-'x']:NULL;
            v[j]=x?hp_copy(h,x):hp_int(h,0);
        }else{
            v[j]=apply(h,n,v[n->a],n->b<0?NULL:v[n->b]);
            hp_drop(v[n->a]);v[n->a]=NULL;
            if(n->b>=0){hp_drop(v[n->b]);v[n->b]=NULL;}
        }
        if(!v[j]){for(int k=0;k<j;k++)hp_drop(v[k]);break;}
    }
    H ans=v[t->count-1];if(v!=local)free(v);return ans;
}
