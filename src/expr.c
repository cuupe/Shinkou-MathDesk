/*
 * Math expressions. Input trees are immutable. The evaluator uses a contiguous
 * postfix program with constant subtrees folded once, no allocation per point.
 * Separate bounded arenas hold symbolic work, so one Expr can be shared.
 */
#include "calc.h"
#include <math.h>
#include <stdio.h>
#include <stdarg.h>
#include <stdlib.h>
#include <string.h>

#define PI 3.141592653589793238462643383279502884
#define PARSE_DEPTH 96
#define TREE_DEPTH 128
#define WORK_NODES 8192
#include "ast.h"
typedef struct { const char *name; int op, nargs; } Fn;
static const Fn funcs[] = {
    {"sin",SIN,1},{"cos",COS,1},{"tan",TAN,1},{"cot",COT,1},
    {"asin",ASIN,1},{"acos",ACOS,1},{"atan",ATAN,1},
    {"sinh",SINH,1},{"cosh",COSH,1},{"tanh",TANH,1},
    {"sqrt",SQRT,1},{"cbrt",CBRT,1},{"exp",EXP,1},{"ln",LN,1},
    {"log",LN,1},{"log10",LOG10,1},{"log2",LOG2,1},{"abs",ABS,1},
    {"sign",SIGN,1},{"floor",FLOOR,1},{"ceil",CEIL,1},{"round",ROUND,1},
    {"deg",DEG,1},{"rad",RAD,1},{"min",MINIMUM,2},{"max",MAXIMUM,2},
    {"atan2",ATAN2,2},{"hypot",HYPOT,2},{"pow",POWER,2},{"erf",ERF,1},{"erfc",ERFC,1},{"si",SINEINT,1},
    {"ei",EIINT,1},{"ci",CIINT,1},{"erfi",ERFI,1},{"fresnels",FRESNEL_S,1},
    {"fresnelc",FRESNEL_C,1},{"li2",DILOG,1},{"ti2",ATANINT,1},{"cl2",CLAUSEN,1},{NULL,0,0}
};
/* Si is odd and entire. Use composite Gauss-Legendre on short panels
   until the least term of the asymptotic tail is below double precision. */
static double sine_integral(double x)
{
    static const double node[6]={.12523340851146891547,.36783149899818019375,
        .58731795428661744730,.76990267419430468704,.90411725637047485668,.98156063424671925069};
    static const double weight[6]={.249147045813402785,.233492536538354809,
        .203167426723065922,.160078328543346226,.106939325995318431,.047175336386511827};
    double a=fabs(x),y;
    if(a<1e-8)return x;
    if(a<48){
        int panels=(int)(a/3)+1;
        double h=a/(2*panels);
        long double sum=0;
        for(int i=0;i<panels;i++){
            double m=(2*i+1)*h;
            for(int j=0;j<6;j++){
                double l=m-h*node[j],r=m+h*node[j];
                sum+=weight[j]*(sin(l)/l+sin(r)/r);
            }
        }
        y=(double)(h*sum);
    }else{
        double t=1/a,z=t*t,p=1,q=1,f=1,g=1;
        for(int i=2;i<=42;i+=2){
            p*=-((i-1)*i)*z;q*=-(i*(i+1))*z;
            f+=p;g+=q;
            if(fabs(q)<1e-18)break;
        }
        y=PI/2-cos(a)*t*f-sin(a)*z*g;
    }
    return x<0?-y:y;
}

static double mathop(int op,double a,double b,double c,const char *name)
{
    switch(op) {
    case ADD: return a+b;
    case SUB: return a-b;
    case MUL: return a*b;
    case DIV: return b==0 ? NAN : a/b;
    case MOD: return b==0 ? NAN : fmod(a,b);
    case POWER:
        if (b==2) return a*a;
        if (b==3) return a*a*a;
        if (a==0 && b<=0) return NAN;
        if (a<0 && b!=floor(b)) return NAN;
        return pow(a,b);
    case NEG: return -a;
    case FACT: {
        int i;
        double f=1;
        if (a<0 || a>170 || a!=floor(a)) return NAN;
        for (i=2;i<=(int)a;i++) f*=i;
        return f;
    }
    case SIN: return sin(a);
    case COS: return cos(a);
    case TAN: return fabs(cos(a))<1e-15 ? NAN : tan(a);
    case COT: return (a==0 || (fabs(a)>1 && fabs(sin(a))<1e-15)) ? NAN : cos(a)/sin(a);
    case ASIN: return fabs(a)>1 ? NAN : asin(a);
    case ACOS: return fabs(a)>1 ? NAN : acos(a);
    case ATAN: return atan(a);
    case SINH: return sinh(a);
    case COSH: return cosh(a);
    case TANH: return tanh(a);
    case SQRT: return a<0 ? NAN : sqrt(a);
    case CBRT: return cbrt(a);
    case EXP: return exp(a);
    case LN: return a<=0 ? NAN : log(a);
    case LOG10: return a<=0 ? NAN : log10(a);
    case LOG2: return a<=0 ? NAN : log(a)/0.69314718055994530942;
    case ABS: return fabs(a);
    case SIGN: return (a>0)-(a<0);
    case FLOOR: return floor(a);
    case CEIL: return ceil(a);
    case ROUND: return round(a);
    case DEG: return a*(180/PI);
    case RAD: return a*(PI/180);
    case MINIMUM: return a<b ? a:b;
    case MAXIMUM: return a>b ? a:b;
    case ATAN2: return a==0 && b==0 ? NAN : atan2(a,b);
    case HYPOT: return hypot(a,b);
    case DILOG: return md_li2(a);
    case ATANINT: return md_ti2(a);
    case CLAUSEN: return md_cl2(a);
    case EIINT: return md_ei(a);
    case CIINT: return md_ci(a);
    case ERFI: return md_erfi(a);
    case FRESNEL_S: return md_fresnel_s(a);
    case FRESNEL_C: return md_fresnel_c(a);
    case ERF: return erf(a);
    case ERFC: return erfc(a);
    case SINEINT: return sine_integral(a);
    case PROB_OP: return prob_eval(name,a,b,c);
    default: return NAN;
    }
}

void expr_free(Expr *e)
{
    if (e) { free(e->nodes); free(e->code); free(e); }
}
int expr_vars(const Expr *e) { return e ? e->nodes[e->root].mask:0; }

static void emit(Expr *e,int idx)
{
    const Node *n=e->nodes+idx;
    const Node *l=e->nodes+n->a,*r=e->nodes+n->b;
    double k=n->val;
    int op=n->mask ? n->op : NUM;
    Instr *ins;
    /* Specialize common powers and constant operands. Keep division as a
     * division to avoid an extra rounding step from a precomputed reciprocal. */
    if (op==POWER && !r->mask && (r->val==2 || r->val==3)) {
        emit(e,n->a); op=r->val==2 ? SQUARE:CUBE;
    } else if (op==MUL && r->op>=X && r->op<=Z &&
              (l->op==r->op || (l->op==NEG && e->nodes[l->a].op==r->op))) {
        emit(e,n->b); op=l->op==NEG ? NEG_SQUARE:SQUARE;
    } else if (op>=ADD && op<=DIV && (!l->mask || !r->mask)) {
        emit(e,l->mask ? n->a:n->b);
        k=l->mask ? r->val:l->val;
        if (op==ADD) op=ADD_K;
        else if (op==MUL) op=MUL_K;
        else if (op==SUB) op=l->mask ? SUB_K:K_SUB;
        else op=l->mask ? DIV_K:K_DIV;
    } else if (n->mask) {
        if (n->nargs>0) emit(e,n->a);
        if (n->nargs>1) emit(e,n->b);
        if (n->nargs>2) emit(e,n->c);
    }
    ins=e->code+e->ncode++;
    ins->idx=idx;
    ins->op=op;
    ins->val=k;
}

double expr_eval(const Expr *e,double x,double y,double z)
{
    /* At each tree level up to two siblings may occupy the stack. */
    double stack[2*TREE_DEPTH+1];
    int top=0,i;
    if (!e||(expr_vars(e)&16)) return NAN;
    for (i=0;i<e->ncode;i++) {
        const Instr *p=e->code+i;
        double a,b;
        switch (p->op) {
        case NUM: a=p->val; break;
        case X: a=x; break;
        case Y: a=y; break;
        case Z: a=z; break;
        case ADD: b=stack[--top]; a=stack[--top]+b; break;
        case SUB: b=stack[--top]; a=stack[--top]-b; break;
        case MUL: b=stack[--top]; a=stack[--top]*b; break;
        case DIV: b=stack[--top]; if (!b) return NAN; a=stack[--top]/b; break;
        case NEG: a=-stack[--top]; break;
        case SQUARE: b=stack[--top]; a=b*b; break;
        case NEG_SQUARE: b=stack[--top]; a=-b*b; break;
        case CUBE: b=stack[--top]; a=b*b*b; break;
        case ADD_K: a=stack[--top]+p->val; break;
        case SUB_K: a=stack[--top]-p->val; break;
        case MUL_K: a=stack[--top]*p->val; break;
        case DIV_K: a=stack[--top]/p->val; break;
        case K_SUB: a=p->val-stack[--top]; break;
        case K_DIV: b=stack[--top]; if (!b) return NAN; a=p->val/b; break;
        case SIN: a=sin(stack[--top]); break;
        case COS: a=cos(stack[--top]); break;
        case EXP: a=exp(stack[--top]); break;
        case SQRT: b=stack[--top]; if (b<0) return NAN; a=sqrt(b); break;
        case LN: b=stack[--top]; if (b<=0) return NAN; a=log(b); break;
        case ABS: a=fabs(stack[--top]); break;
        default: {
            const Node *n=e->nodes+p->idx;
            double c=n->nargs>2 ? stack[--top]:0;
            b=n->nargs>1 ? stack[--top]:0;
            a=mathop(p->op,stack[--top],b,c,n->name);
            break;
        }
        }
        if (!isfinite(a)) return NAN;
        stack[top++]=a;
    }
    return stack[0];
}

typedef struct {
    char s[EXPRLEN];
    int at,depth,allow_i;
    char *err;
    Expr *e;
} Parser;

static int problem(Parser *p,int pos,const char *message)
{
    if (!*p->err)
        snprintf(p->err,ERRLEN,"第 %d 个字符：%s",pos+1,message);
    return 0;
}
static int digit(int c) { return c>='0' && c<='9'; }
static int letter(int c) { return c>='a' && c<='z'; }
static int peek(Parser *p)
{
    while (strchr(" \r\n\t",p->s[p->at]) && p->s[p->at]) ++p->at;
    return p->s[p->at];
}
static int normalize(Parser *p,const char *src)
{
    int i=0;
    while (*src) {
        int c=(unsigned char)*src++;
        if (i>=EXPRLEN-1) return problem(p,i,"公式过长");
        if (c>='A' && c<='Z') c+='a'-'A';
        if (c>=128) {
            if((c==0xc2&&((unsigned char)*src==0xb9||(unsigned char)*src==0xb2||(unsigned char)*src==0xb3))||
               (c==0xe2&&(unsigned char)src[0]==0x81&&((unsigned char)src[1]==0xb0||((unsigned char)src[1]>=0xb4&&(unsigned char)src[1]<=0xb9)))){
                if(i>=EXPRLEN-2)return problem(p,i,"公式过长");
                p->s[i++]='^';
                if(c==0xc2){int z=(unsigned char)*src++;c=z==0xb9?'1':'0'+z-0xb0;}
                else{c='0'+(unsigned char)src[1]-0xb0;src+=2;}
            }
            else if (c==0xcf && (unsigned char)*src==0x80) { ++src; c='@'; }
            else if (c==0xc3 && (unsigned char)*src==0x97) { ++src; c='*'; }
            else if (c==0xc3 && (unsigned char)*src==0xb7) { ++src; c='/'; }
            else if (c==0xe2 && !strncmp(src,"\x88\x92",2)) { src+=2; c='-'; }
            else if (c==0xef && (unsigned char)*src==0xbd &&
                     (unsigned char)src[1]>=0x81 && (unsigned char)src[1]<=0x9a) {
                c=(unsigned char)src[1]-0x20; src+=2;
            }
            else if (c==0xef && (unsigned char)*src==0xbc &&
                     (unsigned char)src[1]>=0x81 && (unsigned char)src[1]<=0xbe) {
                c=(unsigned char)src[1]-0x60; src+=2;
                if (c>='A' && c<='Z') c+='a'-'A';
                if (c=='@') return problem(p,i,"未知符号");
            } else return problem(p,i,"不支持此符号，请检查函数名或运算符");
        } else if (c=='@') return problem(p,i,"未知符号");
        p->s[i++]=(char)c;
    }
    p->s[i]=0;
    return 1;
}
/* Index zero is a sentinel for a missing argument or a parse failure. */
static int append(Parser *p,int pos,int op,int a,int b,int c,double v,const char *name)
{
    Expr *e=p->e;
    Node *t=e->nodes,*n;
    int depth;
    if (*p->err) return 0;
    if (e->count>=2*EXPRLEN) return problem(p,pos,"公式过长");
    n=t+e->count;
    n->op=(unsigned char)op;
    n->a=a; n->b=b; n->c=c;
    n->nargs=c?3:b?2:a?1:0;
    n->mask=op==ICON?16:(op>=X && op<=Z) ? 1<<(op-X) : (t[a].mask|t[b].mask|t[c].mask);
    if((n->mask&16)&&(op==ABS||op==SIGN||op==PROB_OP||op==FLOOR||op==CEIL||op==ROUND||
        op==ATAN2||op==HYPOT||op==MINIMUM||op==MAXIMUM||op==MOD||op==CBRT))
        return problem(p,pos,"该非解析运算不支持复数符号推导");
    if (name) strcpy(n->name,name);
    depth=t[a].depth;
    if (t[b].depth>depth) depth=t[b].depth;
    if (t[c].depth>depth) depth=t[c].depth;
    if (depth>=TREE_DEPTH) return problem(p,pos,"公式嵌套过深，请拆分后计算");
    n->depth=(unsigned short)(depth+1);
    if ((op==DIV || op==MOD) && !t[b].mask && t[b].val==0)
        return problem(p,pos,"除数不能为零");
    if (!n->mask && a) {
        v=mathop(op,t[a].val,t[b].val,t[c].val,n->name);
        if (v==0 && (op==EXP || (op==POWER && t[a].val!=0) ||
            ((op==MUL || op==DIV) && t[a].val!=0 && t[b].val!=0)))
            return problem(p,pos,"常量下溢，请改用高精度模式或调整表达式");
        if (!isfinite(v)) {
            if (op==DIV || op==MOD) return problem(p,pos,"除数不能为零，或结果溢出");
            if (op==FACT) return problem(p,pos,"阶乘仅接受 0 至 170 的整数");
            if (op==PROB_OP) return problem(p,pos,"概率函数的参数超出有效范围");
            return problem(p,pos,"常量表达式超出实数定义域或结果溢出");
        }
    }
    n->val=v;
    return e->count++;
}
static int parse_sum(Parser *p);
static int parse_unary(Parser *p);
static int atom(Parser *p)
{
    int ch=peek(p),pos=p->at;
    if (ch=='(') {
        int a;
        ++p->at; a=parse_sum(p);
        if (peek(p)!=')') return problem(p,p->at,"缺少右括号 )");
        ++p->at; return a;
    }
    if (digit(ch) || ch=='.') {
        int j=pos;
        double v;
        char saved,*end;
        while (digit(p->s[j])) ++j;
        if (p->s[j]=='.') {
            ++j;
            while (digit(p->s[j])) ++j;
        }
        if (p->s[j]=='e') {
            int k=j+1;
            if (p->s[k]=='+' || p->s[k]=='-') ++k;
            if (digit(p->s[k])) { j=k; while (digit(p->s[j])) ++j; }
        }
        saved=p->s[j]; p->s[j]=0;
        v=strtod(p->s+pos,&end);
        p->s[j]=saved;
        if (!isfinite(v) || end!=p->s+j) return problem(p,pos,"数字格式错误或数值过大");
        if (v==0) {
            int k;
            for (k=pos;k<j && p->s[k]!='e';k++)
                if (p->s[k]>='1' && p->s[k]<='9')
                    return problem(p,pos,"数字过小，超出浮点表示范围");
        }
        p->at=j;
        int leaf=append(p,pos,NUM,0,0,0,v,NULL);
        if(leaf){
            Node *num=p->e->nodes+leaf;
            if((size_t)(j-pos)>=sizeof num->name)strcpy(num->name,"?");
            else{memcpy(num->name,p->s+pos,(size_t)(j-pos));num->name[j-pos]=0;}
        }
        return leaf;
    }
    if (ch=='@') { ++p->at; return append(p,pos,PICON,0,0,0,PI,NULL); }
    if (letter(ch)) {
        char name[32];
        int j=pos,a,b=0,c=0,op=PROB_OP,nargs;
        const Fn *fn;
        while (letter(p->s[j]) || digit(p->s[j])) ++j;
        if(ch=='i'&&p->allow_i&&(j==pos+1||strchr("xyz",p->s[pos+1]))){
            ++p->at;return append(p,pos,ICON,0,0,0,0,NULL);
        }
        if (ch=='x'||ch=='y'||ch=='z') {
            ++p->at;
            return append(p,pos,X+ch-'x',0,0,0,0,NULL);
        }
        if (j-pos>=(int)sizeof name) return problem(p,pos,"函数名过长");
        memcpy(name,p->s+pos,(size_t)(j-pos)); name[j-pos]=0;
        p->at=j;
        if (!strcmp(name,"pi")) return append(p,pos,PICON,0,0,0,PI,NULL);
        if (!strcmp(name,"e")) return append(p,pos,ECON,0,0,0,exp(1),NULL);
        if (!strcmp(name,"tau")) return append(p,pos,TAU,0,0,0,2*PI,NULL);
        for (fn=funcs;fn->name && strcmp(name,fn->name);++fn) {}
        if (fn->name) { op=fn->op; nargs=fn->nargs; }
        else {
            nargs=prob_arity(name);
            if (nargs<1 || nargs>3) return problem(p,pos,"未知函数或变量，请检查拼写");
        }
        if (peek(p)!='(') return problem(p,p->at,"函数名后需要左括号 (");
        ++p->at; a=parse_sum(p);
        if (nargs>1) {
            if (peek(p)!=',') return problem(p,p->at,"缺少逗号或第二个参数");
            ++p->at; b=parse_sum(p);
        }
        if (nargs>2) {
            if (peek(p)!=',') return problem(p,p->at,"缺少逗号或第三个参数");
            ++p->at; c=parse_sum(p);
        }
        if (peek(p)!=')') return problem(p,p->at,"参数过多或缺少右括号 )");
        ++p->at;
        return append(p,pos,op,a,b,c,0,op==PROB_OP ? name:NULL);
    }
    return problem(p,pos,ch ? "此处需要数字、变量或函数":"公式不完整，缺少操作数");
}
/* Unary signs bind less strongly than powers. Powers associate to the right. */
static int parse_unary(Parser *p)
{
    int ch=peek(p),pos=p->at,a;
    if (*p->err) return 0;
    if (++p->depth>PARSE_DEPTH) return problem(p,pos,"公式嵌套过深");
    if (ch=='-' || ch=='+') {
        ++p->at; a=parse_unary(p);
        if (ch=='-') a=append(p,pos,NEG,a,0,0,0,NULL);
    } else {
        a=atom(p);
        while (a && peek(p)=='!') {
            pos=p->at++; a=append(p,pos,FACT,a,0,0,0,NULL);
        }
        if (a && peek(p)=='^') {
            int b;
            pos=p->at++; b=parse_unary(p);
            a=append(p,pos,POWER,a,b,0,0,NULL);
        }
    }
    --p->depth;
    return a;
}
static int parse_product(Parser *p)
{
    int a=parse_unary(p);
    while (a) {
        int ch=peek(p),pos=p->at,b,op=MUL;
        if (ch=='*'||ch=='/'||ch=='%') {
            op=ch=='/'?DIV:ch=='%'?MOD:MUL;
            p->at++;
        } else if (!(letter(ch)||ch=='('||ch=='@')) break;
        b=parse_unary(p);
        a=append(p,pos,op,a,b,0,0,NULL);
    }
    return a;
}
static int parse_sum(Parser *p)
{
    int a=parse_product(p);
    while (a) {
        int ch=peek(p),pos=p->at,b;
        if (ch!='+' && ch!='-') break;
        ++p->at; b=parse_product(p);
        a=append(p,pos,ch=='+'?ADD:SUB,a,b,0,0,NULL);
    }
    return a;
}
static Expr *parse_mode(const char *s,char *err,int allow_i)
{
    Parser p;
    Expr *e;
    size_t n;
    err[0]=0;
    p.at=p.depth=0; p.err=err;p.allow_i=allow_i;
    if (!s || !*s) { problem(&p,0,"请输入公式"); return NULL; }
    if (!normalize(&p,s)) return NULL;
    n=strlen(p.s);
    p.e=e=(Expr *)calloc(1,sizeof *e);
    if (!e || !(e->nodes=(Node *)calloc(2*n+2,sizeof(Node)))) goto nomem;
    e->count=1;
    e->root=parse_sum(&p);
    if (e->root && peek(&p)!=0)
        problem(&p,p.at,p.s[p.at]==')' ? "多余的右括号 )":"未知符号或缺少运算符");
    if (*err || !e->root) { expr_free(e); return NULL; }
    e->code=(Instr *)malloc((size_t)e->count*sizeof(Instr));
    if (!e->code) goto nomem;
    emit(e,e->root);
    return e;
nomem:
    expr_free(e); strcpy(err,"内存不足"); return NULL;
}

Expr *expr_parse(const char *s,char *err){return parse_mode(s,err,0);}
Expr *expr_symbolic(const char *s,char *err){return parse_mode(s,err,1);}

/* Only used on an owned univariate tree after all symbolic work is done. */
int expr_as_x(Expr *e,int var)
{
    if(!e||var<0||var>2||(expr_vars(e)&~(1<<var)))return 0;
    if(!var)return 1;
    for(int j=1;j<e->count;j++){
        Node *a=&e->nodes[j];
        if(a->op==X+var)a->op=X;
        if(a->mask)a->mask=1;
    }
    e->ncode=0;emit(e,e->root);
    return 1;
}

/* Polynomial conversion in R[x]. Restrict the degree of intermediate
 * expressions too, and re-use one scratch area along the current path. */
typedef struct {
    const Node *t;
    int var,limit;
    const char *fail;
} Poly;
static int trim(double *a,int d)
{
    while (d>0 && a[d]==0) --d;
    return d;
}
static int pmul(Poly *p,double *a,int da,const double *b,int db,double *tmp)
{
    int i,j;
    if ((!da && !a[0]) || (!db && !b[0])) { a[0]=0; return 0; }
    if (da>p->limit-db) { p->fail="多项式次数超过限制，请降低中间式的次数"; return -1; }
    for (i=0;i<=da+db;i++) tmp[i]=0;
    for (i=0;i<=da;i++) if (a[i]!=0)
        for (j=0;j<=db;j++) tmp[i+j]+=a[i]*b[j];
    memcpy(a,tmp,(size_t)(da+db+1)*sizeof *a);
    return trim(a,da+db);
}
static int expand(Poly *p,int idx,double *a,double *scratch)
{
    const Node *n=p->t+idx;
    int i,d,db,ex;
    double *b=scratch,*tmp=b+p->limit+1;
    if (!n->mask) { a[0]=n->val; return 0; }
    if (n->op==X+p->var) {
        if (!p->limit) { p->fail="多项式次数超过限制"; return -1; }
        a[0]=0; a[1]=1; return 1;
    }
    if (n->op!=NEG && n->op!=ADD && n->op!=SUB && n->op!=MUL &&
        n->op!=DIV && n->op!=POWER) return -1;
    d=expand(p,n->a,a,tmp);
    if (d<0) return -1;
    if (n->op==NEG) {
        for (i=0;i<=d;i++) a[i]=-a[i];
        return d;
    }
    if (n->op==POWER) {
        double v=p->t[n->b].val;
        if (p->t[n->b].mask || v<0 || floor(v)!=v) return -1;
        if (d==0) { a[0]=mathop(POWER,a[0],v,0,NULL); d=0; }
        else {
            if (v>p->limit/d) { p->fail="多项式次数超过限制"; return -1; }
            ex=(int)v; db=d;
            memcpy(b,a,(size_t)(d+1)*sizeof *a);
            a[0]=1; d=0;
            while (ex) {
                if (ex&1) d=pmul(p,a,d,b,db,tmp);
                ex>>=1;
                if (ex) db=pmul(p,b,db,b,db,tmp);
                if (db<0 || d<0) return -1;
            }
        }
    } else {
        db=expand(p,n->b,b,tmp);
        if (db<0) return -1;
        switch(n->op) {
        case ADD: case SUB:
            for (i=d+1;i<=db;i++) a[i]=0;
            for (i=0;i<=db;i++) a[i]+=(n->op==ADD ? b[i] : -b[i]);
            if (d<db) d=db;
            break;
        case MUL:
            d=pmul(p,a,d,b,db,tmp);
            if (d<0) return -1;
            break;
        case DIV:
            if (db || !b[0]) return -1;
            for (i=0;i<=d;i++) a[i]/=b[0];
            break;
        default: return -1;
        }
    }
    for (i=0;i<=d;i++) if (!isfinite(a[i])) { p->fail="多项式系数溢出"; return -1; }
    return trim(a,d);
}
static int coefficients(const Node *t,int idx,int var,double *coef,int limit,char *err)
{
    Poly p={t,var,limit,"请使用单变量多项式，仅允许非负整数幂及非零常数除数"};
    double *work=(double *)malloc((size_t)(t[idx].depth+2)*(limit+1)*sizeof(double));
    int d;
    if (!work) { if (err) strcpy(err,"内存不足"); return -1; }
    d=expand(&p,idx,coef,work);
    free(work);
    if (d<0 && err) strcpy(err,p.fail);
    if (d>=0) memset(coef+d+1,0,(size_t)(limit-d)*sizeof *coef);
    return d;
}
int expr_poly(const Expr *e,double *coef,int maxdeg,int *deg,char *err)
{
    err[0]=0;
    if (!e || !coef || !deg || maxdeg<0 || maxdeg>4096) {
        strcpy(err,"多项式参数无效"); return 0;
    }
    *deg=coefficients(e->nodes,e->root,0,coef,maxdeg,err);
    return *deg>=0;
}

/* Symbolic arithmetic. Subtrees from the input are referenced by index.
 * A zero index means a rule did not apply, never a mathematical zero. */
typedef struct {
    StepLog *log;
    int tracing,subdepth,attempts;
    Node *t;
    int count,var,bit,v,zero,one,two,pi,limit;
    int visits;
    char *dst;
    size_t len,cap;
} Sym;
static int object(Sym *s,int op,int a,int b,double value)
{
    Node *n;
    int depth=s->t[a].depth;
    if (s->t[b].depth>depth) depth=s->t[b].depth;
    if (s->count>=WORK_NODES || depth>=2*TREE_DEPTH) { s->limit=1; return 0; }
    n=s->t+s->count;
    n->op=(unsigned char)op; n->a=a; n->b=b;
    n->nargs=b?2:a?1:0;
    n->mask=(op>=X && op<=Z) ? 1<<(op-X) : (s->t[a].mask|s->t[b].mask);
    n->depth=(unsigned short)(depth+1);
    if (a && !n->mask) value=mathop(op,s->t[a].val,s->t[b].val,0,NULL);
    if (!isfinite(value)) return 0;
    if (a && !n->mask && !value && (op==EXP || (op==POWER && s->t[a].val!=0) ||
        ((op==MUL || op==DIV) && s->t[a].val!=0 && s->t[b].val!=0))) return 0;
    n->val=value;
    return s->count++;
}
static int num(Sym *s,double n)
{
    if (n==0) return s->zero;
    if (n==1) return s->one;
    if (n==2) return s->two;
    return object(s,NUM,0,0,n);
}
static int independent(Sym *s,int k) { return !(s->t[k].mask&s->bit); }
static int exact(Sym *s,int k,double v) { return k && !s->t[k].mask && s->t[k].val==v; }
static int same(Sym *s,int a,int b)
{
    const Node *x,*y;
    if (a==b) return 1;
    if (!a || !b || ++s->visits>100000) return 0;
    x=s->t+a; y=s->t+b;
    if (!x->mask && !y->mask) return x->val==y->val;
    return x->op==y->op && x->mask==y->mask && x->depth==y->depth &&
        (x->op!=PROB_OP || !strcmp(x->name,y->name)) &&
        same(s,x->a,y->a) && same(s,x->b,y->b) && same(s,x->c,y->c);
}
static int un(Sym *s,int op,int a)
{
    if (!a) return 0;
    if (op==NEG) {
        if (s->t[a].op==NUM) return num(s,-s->t[a].val);
        if (s->t[a].op==NEG) return s->t[a].a;
    }
    if (op==LN && s->t[a].op==ECON) return s->one;
    if (op==LN && exact(s,a,1)) return s->zero;
    return object(s,op,a,0,0);
}
static int bi(Sym *s,int op,int a,int b)
{
    const Node *l,*r;
    if (!a || !b) return 0;
    l=s->t+a; r=s->t+b;
    if(op==MUL&&l->op==ICON&&r->op==ICON)return num(s,-1);
    if(op==DIV&&r->op==ICON)return l->op==ICON?s->one:un(s,NEG,bi(s,MUL,b,a));
    if(op==POWER&&l->op==ICON&&!r->mask&&r->val==floor(r->val)){
        int index=((int)fmod(r->val,4)+4)%4;
        return index==0?s->one:index==1?a:index==2?num(s,-1):un(s,NEG,a);
    }
    if (l->op==NEG && s->t[l->a].op==NUM) {
        a=num(s,l->val); if (!a) return 0; l=s->t+a;
    }
    if (r->op==NEG && s->t[r->a].op==NUM) {
        b=num(s,r->val); if (!b) return 0; r=s->t+b;
    }
    if (l->op==NUM && r->op==NUM && op!=POWER) {
        double v=mathop(op,l->val,r->val,0,NULL);
        if (op!=DIV || floor(v)==v) return num(s,v);
    }
    if ((op==ADD || op==SUB) && r->op==NUM && r->val<0)
        return bi(s,op==ADD?SUB:ADD,a,num(s,-r->val));
    if (op==MUL || op==DIV) {
        if (l->op==NEG) return un(s,NEG,bi(s,op,l->a,b));
        if (r->op==NEG) return un(s,NEG,bi(s,op,a,r->a));
        if (l->op==NUM && l->val<0) return un(s,NEG,bi(s,op,num(s,-l->val),b));
        if (r->op==NUM && r->val<0) return un(s,NEG,bi(s,op,a,num(s,-r->val)));
    }
    switch(op) {
    case ADD:
        if (exact(s,a,0)) return b;
        if (exact(s,b,0)) return a;
        if (r->op==NEG) return bi(s,SUB,a,r->a);
        if (same(s,a,b)) return bi(s,MUL,s->two,a);
        break;
    case SUB:
        if (exact(s,b,0)) return a;
        if (exact(s,a,0)) return un(s,NEG,b);
        if (same(s,a,b)) return s->zero;
        if (r->op==NEG) return bi(s,ADD,a,r->a);
        break;
    case MUL:
        if (exact(s,a,0)||exact(s,b,0)) return s->zero;
        if (exact(s,a,1)) return b;
        if (exact(s,b,1)) return a;
        if (exact(s,a,-1)) return un(s,NEG,b);
        if (exact(s,b,-1)) return un(s,NEG,a);
        if (l->mask && !r->mask) return bi(s,MUL,b,a);
        if (l->op==DIV) return bi(s,DIV,bi(s,MUL,l->a,b),l->b);
        if (r->op==DIV) return bi(s,DIV,bi(s,MUL,a,r->a),r->b);
        if (l->op==NUM && r->op==MUL && s->t[r->a].op==NUM)
            return bi(s,MUL,num(s,l->val*s->t[r->a].val),r->b);
        if (same(s,a,b)) return bi(s,POWER,a,s->two);
        break;
    case DIV:
        if (exact(s,b,0)) return 0;
        if (exact(s,a,0)) return s->zero;
        if (exact(s,b,1)) return a;
        if (exact(s,b,-1)) return un(s,NEG,a);
        if (same(s,a,b)) return s->one;
        if (l->op==DIV) return bi(s,DIV,l->a,bi(s,MUL,l->b,b));
        if (r->op==DIV) return bi(s,DIV,bi(s,MUL,a,r->b),r->a);
        if (l->op==MUL && same(s,l->a,b)) return l->b;
        if (l->op==MUL && same(s,l->b,b)) return l->a;
        if (l->op==MUL && s->t[l->a].op==NUM && r->op==NUM) {
            double ratio=s->t[l->a].val/r->val;
            if (isfinite(ratio) && ratio==floor(ratio))
                return bi(s,MUL,num(s,ratio),l->b);
        }
        break;
    case POWER:
        if (exact(s,b,0)) return s->one;
        if (exact(s,b,1)) return a;
        if (r->op==NUM && r->val<0)
            return bi(s,DIV,s->one,bi(s,POWER,a,num(s,-r->val)));
        break;
    }
    return object(s,op,a,b,0);
}
static int add(Sym *s,int a,int b) { return bi(s,ADD,a,b); }
static int sub(Sym *s,int a,int b) { return bi(s,SUB,a,b); }
static int mul(Sym *s,int a,int b) { return bi(s,MUL,a,b); }
static int quot(Sym *s,int a,int b) { return bi(s,DIV,a,b); }
static int power(Sym *s,int a,int b) { return bi(s,POWER,a,b); }
static int sq(Sym *s,int a) { return power(s,a,s->two); }
static int neg(Sym *s,int a) { return un(s,NEG,a); }
static int lnabs(Sym *s,int a) { return un(s,LN,(s->t[a].mask&16)?a:un(s,ABS,a)); }

static void print_node(Sym *s,int idx,int context);
static void describe(Sym *s,int idx,char *buf,size_t cap);
static void explanation(Sym *s,const char *fmt,...);
static int sym_init(Sym *s,const Expr *e,int var,StepLog *log,char *err)
{
    memset(s,0,sizeof *s);
    err[0]=0;
    if (!e || var<0 || var>2 || e->count>WORK_NODES-6) {
        strcpy(err,"符号计算参数无效或输入过长");return 0;
    }
    s->t=calloc(WORK_NODES,sizeof(Node));
    if(!s->t){strcpy(err,"内存不足");return 0;}
    s->count=e->count;
    memcpy(s->t,e->nodes,(size_t)e->count*sizeof(Node));
    s->var=var;s->bit=1<<var;s->log=log;
    s->v=object(s,X+var,0,0,0);
    s->zero=object(s,NUM,0,0,0);
    s->one=object(s,NUM,0,0,1);
    s->two=object(s,NUM,0,0,2);
    s->pi=object(s,PICON,0,0,PI);
    return 1;
}
static void vstep(StepLog *log,const char *fmt,va_list args)
{
    static const char note[]="\n（步骤篇幅较长，已省略后续推导。最终结果请见结果栏。）\n";
    if(!log||log->full||!log->buf||log->len>=log->cap)return;
    size_t room=log->cap-log->len;
    int n=vsnprintf(log->buf+log->len,room,fmt,args);
    if(n<0||(size_t)n>=room||(room>2*sizeof note&&(size_t)n+sizeof note>room)){
        log->buf[log->len]=0;log->full=1;
        if(room>=sizeof note){
            memcpy(log->buf+log->len,note,sizeof note);
            log->len+=sizeof note-1;
        }
    }else log->len+=(size_t)n;
}
void step(StepLog *log,const char *fmt,...)
{
    va_list ap;va_start(ap,fmt);vstep(log,fmt,ap);va_end(ap);
}
static void explanation(Sym *s,const char *fmt,...)
{
    if(!s->log||s->log->full)return;
    va_list ap;va_start(ap,fmt);vstep(s->log,fmt,ap);va_end(ap);
    step(s->log,"\n");
}
static void describe(Sym *s,int idx,char *buf,size_t cap)
{
    if(!cap)return;
    buf[0]=0;
    if(!idx)return;
    Sym copy=*s;
    copy.visits=0;copy.len=0;copy.cap=cap;copy.dst=buf;copy.limit=0;
    print_node(&copy,idx,0);
    if(copy.limit && cap>4){
        size_t at=copy.len<cap-4?copy.len:cap-4;
        memcpy(buf+at,"...",4);
    }
}
#include "differentiate.inc"
#include "integrate.inc"
#include "extra.inc"

static void put(Sym *s,const char *text)
{
    size_t n=strlen(text);
    if (s->len+n>=s->cap) { s->limit=1; return; }
    memcpy(s->dst+s->len,text,n+1); s->len+=n;
}
static int priority(const Node *n)
{
    if (n->op==ADD || n->op==SUB) return 1;
    if (n->op==MUL || n->op==DIV || n->op==MOD) return 2;
    if (n->op==NEG || (n->op==NUM && n->val<0)) return 3;
    if (n->op==POWER) return 4;
    if (n->op==FACT) return 5;
    return 6;
}
static void print_node(Sym *s,int idx,int context)
{
    const Node *n=s->t+idx;
    int rank=priority(n),parens=rank<context;
    static const char *const signs[]={"+","-","*","/","%","^"};
    static const char *const leaves[]={"","x","y","z","pi","e","tau","i"};
    char buf[64];
    if (s->limit) return;
    if (!idx || ++s->visits>200000) { s->limit=1; return; }
    if (parens) put(s,"(");
    if (n->op==NUM) {
        snprintf(buf,sizeof buf,"%.15g",n->val);
        if (strtod(buf,NULL)!=n->val) snprintf(buf,sizeof buf,"%.17g",n->val);
        put(s,buf);
    } else if (n->op<=ICON) put(s,leaves[n->op]);
    else if (n->op==NEG) { put(s,"-"); print_node(s,n->a,rank); }
    else if (n->op==FACT) { print_node(s,n->a,rank); put(s,"!"); }
    else if (n->op>=ADD && n->op<=POWER) {
        int right=rank+(n->op==SUB || n->op==DIV || n->op==MOD);
        if (n->op!=POWER && priority(s->t+n->b)==3) right=4;
        print_node(s,n->a,rank+(n->op==POWER));
        put(s,signs[n->op-ADD]);
        print_node(s,n->b,right);
    } else {
        const Fn *fn;
        for (fn=funcs;fn->name && fn->op!=n->op;fn++) {}
        put(s,fn->name ? fn->name:n->name);
        put(s,"("); print_node(s,n->a,0);
        if (n->nargs>1) { put(s,","); print_node(s,n->b,0); }
        if (n->nargs>2) { put(s,","); print_node(s,n->c,0); }
        put(s,")");
    }
    if (parens) put(s,")");
}
int expr_text(const Expr *e,int node,char *dst,size_t cap)
{
    if(!dst||!e||!cap||node<=0||node>=e->count)return 0;
    Sym s={0};s.t=e->nodes;s.dst=dst;s.cap=cap;dst[0]=0;
    print_node(&s,node,0);return !s.limit;
}
static int symbolic(const Expr *e,int var,char *out,size_t cap,char *err,int is_anti,StepLog *log)
{
    Sym s;
    int k;
    err[0]=0;
    if (!e || !out || cap<2 || var<0 || var>2) { strcpy(err,"符号计算参数无效"); return 0; }
    out[0]=0;
    if(!sym_init(&s,e,var,log,err))return 0;
    s.dst=out; s.cap=cap;
    k=is_anti ? anti(&s,e->root):diff(&s,e->root);
    if (k) print_node(&s,k,0);
    free(s.t);
    if (s.limit) strcpy(err,"符号结果过长或过于复杂，请拆分公式");
    else if (!k) strcpy(err,is_anti ? "当前规则无法给出原函数，可改用定积分数值计算"
                                     : "此式暂不支持符号求导，可尝试数值微分");
    if (*err) { out[0]=0; return 0; }
    return 1;
}
int expr_diff(const Expr *e,int var,char *out,size_t cap,char *err)
{
    return symbolic(e,var,out,cap,err,0,NULL);
}
int expr_anti(const Expr *e,int var,char *out,size_t cap,char *err)
{
    return symbolic(e,var,out,cap,err,1,NULL);
}
int expr_integral(const Expr *e,int var,char *out,size_t cap,char *err,StepLog *log)
{
    return symbolic(e,var,out,cap,err,1,log);
}

/* Definite integration of one layer. Use expression-tree substitution
   rather than replacing single letters in function names. */
static int bring_bound(Sym *s,const Expr *b)
{
    int offset=s->count-1;
    if(!b || b->count>WORK_NODES-s->count){s->limit=1;return 0;}
    for(int i=1;i<b->count;i++){
        Node *q=s->t+s->count++;
        *q=b->nodes[i];
        if(q->a)q->a+=offset;
        if(q->b)q->b+=offset;
        if(q->c)q->c+=offset;
    }
    return b->root+offset;
}
static int at_bound(Sym *s,int k,int val,int *memo)
{
    if(!k||s->limit)return 0;
    if(independent(s,k))return k;
    if(memo[k])return memo[k];
    const Node *n=s->t+k;
    if(n->op==X+s->var)return val;
    int a=at_bound(s,n->a,val,memo);
    int b=n->b?at_bound(s,n->b,val,memo):0;
    if(!a || (n->b&&!b) || n->op==PROB_OP || n->c)return 0;
    if(n->op==POWER&&exact(s,a,0)&&exact(s,b,0))return 0;
    return memo[k]=n->b?bi(s,n->op,a,b):un(s,n->op,a);
}
int expr_layer(const Expr *e,int var,const Expr *lo,const Expr *hi,char *out,
               size_t cap,char *err,StepLog *log)
{
    Sym s;
    if(!sym_init(&s,e,var,log,err))return 0;
    int ok=0,*memo=NULL;
    if(!out||!cap||!lo||!hi||((expr_vars(lo)|expr_vars(hi))&s.bit)){
        strcpy(err,"积分限不能包含本层积分变量。");goto done;
    }
    *out=0;
    int k=anti(&s,e->root);
    if(!k||s.limit){strcpy(err,"本层未能构造可用的原函数。");goto done;}
    int size=s.count;
    memo=calloc((size_t)size,sizeof(int));
    if(!memo){strcpy(err,"内存不足。");goto done;}
    int a=bring_bound(&s,lo),b=bring_bound(&s,hi);
    if(!a||!b){strcpy(err,"上下限表达式过长。");goto done;}
    int upper=at_bound(&s,k,b,memo);
    memset(memo,0,(size_t)size*sizeof(int));
    int lower=at_bound(&s,k,a,memo);
    int res=sub(&s,upper,lower);
    if(!res||s.limit){strcpy(err,"端点代入未定义或表达式过于复杂。");goto done;}
    if(log){
        char t[2048],l[2048],h[2048];
        describe(&s,k,t,sizeof t);
        describe(&s,lower,l,sizeof l); describe(&s,upper,h,sizeof h);
        step(log,"取原函数 F(%c) = %s。\n上限代入得到 %s\n下限代入得到 %s\n",'x'+var,t,h,l);
    }
    s.len=0;s.visits=0;s.cap=cap;s.dst=out;
    print_node(&s,res,0);
    if(s.limit){*out=0;strcpy(err,"本层结果过长。");goto done;}
    step(log,"由微积分基本定理，F(上限) − F(下限) = %s\n",out);
    ok=1;
done:
    free(memo);free(s.t);return ok;
}

#include "series.inc"
#include "logseries.inc"
#include "logistic.inc"
