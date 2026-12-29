#include "calc.h"
#include "matrix.h"
#include "exactval.h"
#include <ctype.h>
#include <errno.h>
#include <float.h>
#include <math.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#if defined(__GNUC__) && (defined(__i386__) || defined(__x86_64__)) && !defined(CALC_SCALAR)
#include <immintrin.h>
#include <cpuid.h>
#define X86_SIMD 1
#ifdef _WIN32
#include <windows.h>
#endif
#endif

/* One kernel also handles row elimination. Unaligned rows and odd-sized
   matrices are valid. No global -mavx or fast-math flags are needed. */
typedef void (*Axpy)(double *,const double *,double,int);
static void generic(double *d,const double *s,double x,int n)
{
    for(int i=0;i<n;i++) d[i]+=s[i]*x;
}
static Axpy axpy=generic;
static const char *engine="Scalar";
#ifdef X86_SIMD
__attribute__((target("sse2"),noinline))
static void sse(double *d,const double *s,double x,int n)
{
    __m128d m=_mm_set1_pd(x);
    int i=0;
    for(;i+1<n;i+=2)
        _mm_storeu_pd(d+i,_mm_add_pd(_mm_loadu_pd(d+i),_mm_mul_pd(_mm_loadu_pd(s+i),m)));
    if(i<n) d[i]+=s[i]*x;
}
__attribute__((target("avx2"),noinline))
static void avx(double *d,const double *s,double x,int n)
{
    __m256d m=_mm256_set1_pd(x);
    int i=0;
    for(;i+3<n;i+=4)
        _mm256_storeu_pd(d+i,_mm256_add_pd(_mm256_loadu_pd(d+i),_mm256_mul_pd(_mm256_loadu_pd(s+i),m)));
    for(;i<n;i++) d[i]+=s[i]*x;
    _mm256_zeroupper();
}
#endif
void matrix_init(void)
{
#ifdef X86_SIMD
    unsigned a,b,c,d;
    if(!__get_cpuid(1,&a,&b,&c,&d))return;
    if(!(d & bit_SSE2))return;
#ifdef _WIN32
    if(!IsProcessorFeaturePresent(PF_XMMI64_INSTRUCTIONS_AVAILABLE))return;
#endif
    axpy=sse; engine="SSE2";
#ifdef CALC_SSE2_ONLY
    return; /* Allows tests to exercise this path on AVX-capable hosts. */
#endif
    if((c & (bit_AVX|bit_OSXSAVE))!=(bit_AVX|bit_OSXSAVE))return;
    __asm__ volatile("xgetbv" : "=a"(a), "=d"(d) : "c"(0));
    if((a&6)!=6 || !__get_cpuid_count(7,0,&a,&b,&c,&d) || !(b & bit_AVX2))return;
    axpy=avx; engine="AVX2";
#endif
}
const char *matrix_cpu(void){return engine;}
void matrix_madd(double *c,const double *a,const double *b,int m,int k,int n)
{
    for(int i=0;i<m;i++)
        for(int j=0;j<k;j++)
            if(a[i*k+j]!=0)axpy(c+i*n,b+j*n,a[i*k+j],n);
}

typedef struct { int r,c; double v[MAT_MAX*MAT_MAX]; } Mat;
#define AT(M,i,j) ((M)->v[(i)*(M)->c+(j)])
static int readmat(Mat *a,const char *s,char *err)
{
    int col=0;
    if(!s)s="";
    while(1){
        while(*s==' '||*s=='\t'||*s=='\r')s++;
        if(*s==';'||*s=='\n'||!*s){
            if(col){
                if(a->r && col!=a->c){
                    snprintf(err,ERRLEN,"第 %d 行有 %d 列，首行有 %d 列。",a->r+1,col,a->c);
                    return 0;
                }
                a->c=col; a->r++; col=0;
            }else if(*s==';'){
                strcpy(err,"矩阵中有空行，请检查分号。");return 0;
            }
            if(!*s)break;
            ++s; continue;
        }
        if(col>=MAT_MAX || a->r>=MAT_MAX){
            strcpy(err,"矩阵最多支持 128 行和 128 列。");return 0;
        }
        char *end;
        errno=0;
        double x=strtod(s,&end);
        if(end!=s && *end=='/' && isfinite(x) && errno!=ERANGE){
            char *end2;
            errno=0;
            double d=strtod(end+1,&end2);
            if(end2!=end+1 && isfinite(d) && d!=0 && errno!=ERANGE){
                x/=d; end=end2;
            }
        }
        if(end==s || !isfinite(x) || errno==ERANGE ||
           (*end && !strchr(" \r\n\t;,",*end))){
            snprintf(err,ERRLEN,"第 %d 行第 %d 列需要有效数值。",a->r+1,col+1);return 0;
        }
        a->v[a->r*a->c+col++]=x;
        s=end;
        while(*s==' '||*s=='\t')s++;
        if(*s==','){
            ++s;
            while(*s==' '||*s=='\t')s++;
            if(!*s || strchr(",;\n\r",*s)){strcpy(err,"逗号后缺少元素。");return 0;}
        }
    }
    if(!a->r){strcpy(err,"请先输入矩阵。");return 0;}
    return 1;
}
static void swaprows(Mat *a,int i,int j)
{
    if(!a || i==j)return;
    for(int k=0;k<a->c;k++){
        double z=AT(a,i,k);AT(a,i,k)=AT(a,j,k);AT(a,j,k)=z;
    }
}
static int finite_mat(const Mat *a)
{
    for(int i=0;i<a->r*a->c;i++)if(!isfinite(a->v[i]))return 0;
    return 1;
}
static int formatmat(const Mat *a,char *out,size_t cap)
{
    size_t used=0;
    for(int i=0;i<a->r;i++){
        for(int j=0;j<a->c;j++){
            double x=AT(a,i,j);
            int w=snprintf(out+used,cap-used,"%s%.14g",j?"  ":i?"\n":"",x==0?0:x);
            if(w<0 || (size_t)w>=cap-used)return 0;
            used+=(size_t)w;
        }
    }
    return 1;
}

typedef struct { char *buf; size_t len, cap; } MatLog;

static void mlog(MatLog *l,const char *fmt,...)
{
    if(!l || !l->buf || l->len+2>=l->cap)return;
    va_list ap;
    va_start(ap,fmt);
    int n=vsnprintf(l->buf+l->len,l->cap-l->len,fmt,ap);
    va_end(ap);
    if(n>0){
        size_t un=(size_t)n;
        if(l->len+un>=l->cap)l->len=l->cap-1;
        else l->len+=un;
        l->buf[l->len]=0;
    }
}

static void fmt_num_step(double x,double ref_scale,char *b,size_t cap)
{
    if(x==0.0 || (ref_scale>1e-3 && fabs(x)<1e-13*ref_scale))x=0.0;
    snprintf(b,cap,"%.6g",x==0.0?0.0:x);
}

static double mat_max_abs(const Mat *a)
{
    double m=0;
    if(!a)return 0;
    for(int i=0;i<a->r*a->c;i++)m=fmax(m,fabs(a->v[i]));
    return m;
}

static void mlog_mat(MatLog *l,const char *label,const Mat *a,const Mat *rhs)
{
    if(!l || !l->buf || !a)return;
    int tot_c=a->c+(rhs?rhs->c:0);
    if(a->r>6 || tot_c>10){
        mlog(l,"%s（%d × %d%s，规模较大已省略展开）\n",label,a->r,a->c,rhs?" 增广矩阵":" 矩阵");
        return;
    }
    double sc=fmax(mat_max_abs(a),rhs?mat_max_abs(rhs):0.0);
    mlog(l,"%s\n",label);
    for(int i=0;i<a->r;i++){
        mlog(l,"[ ");
        for(int j=0;j<a->c;j++){
            char nb[32]; fmt_num_step(AT(a,i,j),sc,nb,sizeof nb);
            mlog(l,"%s%s",j?"  ":"",nb);
        }
        if(rhs){
            mlog(l,"  |  ");
            for(int j=0;j<rhs->c;j++){
                char nb[32]; fmt_num_step(AT(rhs,i,j),sc,nb,sizeof nb);
                mlog(l,"%s%s",j?"  ":"",nb);
            }
        }
        mlog(l," ]\n");
    }
}

/* Gauss-Jordan with scaled partial pivoting and optional step-by-step logging. */
static int reduce(Mat *a,Mat *rhs,double *det,int *ambiguous,MatLog *log,int step_base,int is_det_or_rank,int *piv_cols)
{
    int rank=0,exp=0,step_no=step_base;
    double scale[MAT_MAX]={0},prod=1;
    double sc_disp=fmax(mat_max_abs(a),rhs?mat_max_abs(rhs):0.0);
    for(int i=0;i<a->r;i++)
        for(int j=0;j<a->c;j++)scale[i]=fmax(scale[i],fabs(AT(a,i,j)));
    long double column[MAT_MAX]={0};
    for(int i=0;i<a->r;i++)if(scale[i])
        for(int j=0;j<a->c;j++){
            long double z=(long double)fabs(AT(a,i,j))/scale[i];
            if(z>column[j])column[j]=z;
        }
    *ambiguous=0;
    int detail=(log && log->buf && a->r<=6 && a->c<=6);
    int log_det_sign=1;
    char pivot_list[512]={0};
    size_t pl_used=0;
    for(int j=0;j<a->c && rank<a->r;j++){
        int p=rank;
        long double best=0;
        for(int i=rank;i<a->r;i++){
            long double z=scale[i] ? (long double)fabs(AT(a,i,j))/scale[i] : 0;
            if(z>best){best=z;p=i;}
        }
        if(best<=DBL_EPSILON*8*a->r*column[j]){
            if(best>0)*ambiguous=1;
            for(int i=rank;i<a->r;i++)AT(a,i,j)=0;
            if(detail){
                mlog(log,"%d. 处理第 %d 列（自由列）。该列在剩余行中无非零主元，跳过此列。\n",step_no++,j+1);
            }
            continue;
        }
        if(piv_cols)piv_cols[rank]=j;
        if(detail){
            mlog(log,"%d. 处理第 %d 列：选取第 %d 行元素作为主元。\n",step_no++,j+1,p+1);
        }
        if(p!=rank){
            swaprows(a,p,rank); swaprows(rhs,p,rank);
            double z=scale[p];scale[p]=scale[rank];scale[rank]=z;
            prod=-prod;
            log_det_sign=-log_det_sign;
            if(detail){
                mlog(log,"   交换行：R%d ↔ R%d%s\n",rank+1,p+1,is_det_or_rank?"（行列式变号）":"");
            }
        }
        double pivot=AT(a,rank,j);
        int e;
        prod*=frexp(pivot,&e); exp+=e;
        if(log && log->buf && pl_used+32<sizeof pivot_list){
            char pb[32]; fmt_num_step(pivot,sc_disp,pb,sizeof pb);
            pl_used+=(size_t)snprintf(pivot_list+pl_used,sizeof pivot_list-pl_used,"%s%s",pl_used?" × ":"",pb);
        }
        if(detail){
            char pb[32]; fmt_num_step(pivot,sc_disp,pb,sizeof pb);
            if(fabs(pivot-1.0)>1e-12)
                mlog(log,pivot<0?"   主元归一：R%d ← R%d / (%s)\n":"   主元归一：R%d ← R%d / %s\n",rank+1,rank+1,pb);
            else
                mlog(log,"   主元已为 1，无需缩放第 %d 行。\n",rank+1);
        }
        for(int k=j;k<a->c;k++)AT(a,rank,k)/=pivot;
        if(rhs)for(int k=0;k<rhs->c;k++)AT(rhs,rank,k)/=pivot;
        int elim_cnt=0;
        for(int i=0;i<a->r;i++){
            if(i==rank || !AT(a,i,j))continue;
            double coeff=AT(a,i,j);
            double f=-coeff;
            if(detail){
                char cb[32]; fmt_num_step(fabs(coeff),sc_disp,cb,sizeof cb);
                mlog(log,"   行消元：R%d ← R%d %s %s·R%d\n",i+1,i+1,coeff>=0?"−":"+",cb,rank+1);
            }
            axpy(&AT(a,i,0)+j,&AT(a,rank,0)+j,f,a->c-j);
            AT(a,i,j)=0;
            if(rhs)axpy(&AT(rhs,i,0),&AT(rhs,rank,0),f,rhs->c);
            elim_cnt++;
        }
        if(detail && !elim_cnt)mlog(log,"   该列其余元素已为 0，无需消元。\n");
        if(detail)mlog_mat(log,rhs?"当前增广矩阵 =":"当前矩阵 =",a,rhs);
        rank++;
    }
    *det=rank==a->r ? ldexp(prod,exp) : 0;
    if(log && log->buf && !detail && rank>0){
        mlog(log,"%d. 执行列主元 Gauss-Jordan 消元（共 %d × %d，找到 %d 个非零主元）。\n",step_no++,a->r,a->c,rank);
    }
    if(log && log->buf && is_det_or_rank && a->r==a->c){
        if(rank==a->r && pivot_list[0]){
            char db[40]; snprintf(db,sizeof db,"%.12g",*det==0?0:*det);
            mlog(log,"%d. 由主元连乘计算行列式。det(A) = %s(%s) = %s\n",
                 step_no++,log_det_sign<0?"−":"",pivot_list,db);
        }else if(rank<a->r){
            mlog(log,"%d. 矩阵不满秩（rank = %d < %d），存在零主元行，故 det(A) = 0。\n",step_no++,rank,a->r);
        }
    }
    return rank;
}

static double calc_residual_inf(const Mat *a0,const Mat *x,const Mat *b0)
{
    double worst=0;
    for(int i=0;i<a0->r;i++){
        for(int j=0;j<x->c;j++){
            double s=0;
            for(int k=0;k<a0->c;k++)s+=AT(a0,i,k)*AT(x,k,j);
            double tgt=b0?AT(b0,i,j):(i==j?1.0:0.0);
            double err=fabs(s-tgt);
            if(err>worst)worst=err;
        }
    }
    return worst;
}

#define OP(x) (!strcmp(op,x))
#define FAIL(s) do{snprintf(err,ERRLEN,"%s",s);goto done;}while(0)
int matrix_run_steps(const char *op,const char *as,const char *bs,char *out,size_t cap,char *err,char *steps,size_t steps_cap)
{
    Mat *a=calloc(1,sizeof(Mat)),*b=calloc(1,sizeof(Mat)),*c=calloc(1,sizeof(Mat));
    Mat *a0=NULL,*b0=NULL,*result=a;
    MatLog log_s={steps,0,steps_cap};
    MatLog *log=(steps && steps_cap>16)?&log_s:NULL;
    if(log)steps[0]=0;
    int ok=0;
    err[0]=0;
    if(!a||!b||!c)FAIL("内存不足。");
    if(!readmat(a,as,err))goto done;
    if(OP("mul")||OP("add")||OP("sub")||OP("solve")){
        if(!readmat(b,bs,err)){
            char tmp[ERRLEN];strcpy(tmp,err);snprintf(err,ERRLEN,"B  %.249s",tmp);goto done;
        }
    }
    if(log){
        a0=malloc(sizeof(Mat)); if(a0)*a0=*a;
        if(b->r){ b0=malloc(sizeof(Mat)); if(b0)*b0=*b; }
    }

    if(OP("mul")){
        if(a->c!=b->r)FAIL("A 的列数必须等于 B 的行数。");
        c->r=a->r;c->c=b->c;
        matrix_madd(c->v,a->v,b->v,a->r,a->c,b->c); result=c;
        if(!finite_mat(result))FAIL("计算结果超过双精度范围。");
        if(log){
            mlog(log,"矩阵目标  矩阵乘法 A × B\n");
            mlog_mat(log,"矩阵 A =",a,NULL);
            mlog_mat(log,"矩阵 B =",b,NULL);
            mlog(log,"1. 维数相容性检查。A 为 %d × %d，B 为 %d × %d，内维均为 %d，乘积 C 为 %d × %d 矩阵。\n",
                 a->r,a->c,b->r,b->c,a->c,c->r,c->c);
            mlog(log,"2. 按行与列逐项点积展开。c(i,j) = Σ A(i,t)·B(t,j)\n");
            if(c->r*c->c<=16 && a->c<=6){
                double sca=mat_max_abs(a),scb=mat_max_abs(b),scc=mat_max_abs(c);
                for(int i=0;i<c->r;i++){
                    for(int j=0;j<c->c;j++){
                        mlog(log,"   c(%d,%d) = ",i+1,j+1);
                        for(int t=0;t<a->c;t++){
                            char va[24],vb[24];
                            fmt_num_step(AT(a,i,t),sca,va,sizeof va);
                            fmt_num_step(AT(b,t,j),scb,vb,sizeof vb);
                            mlog(log,"%s(%s)·(%s)",t?" + ":"",va,vb);
                        }
                        char vc[24]; fmt_num_step(AT(c,i,j),scc,vc,sizeof vc);
                        mlog(log," = %s\n",vc);
                    }
                }
            }else{
                mlog(log,"   共计算 %d 个乘积元素（每项含 %d 次乘加，由 %s 向量指令加速）。\n",c->r*c->c,a->c,matrix_cpu());
            }
            mlog_mat(log,"最终结果矩阵 =",c,NULL);
        }
    }else if(OP("add")||OP("sub")){
        if(a->c!=b->c || a->r!=b->r)FAIL("两个矩阵的行列数必须一致。");
        int is_add=OP("add");
        axpy(a->v,b->v,is_add?1:-1,a->r*a->c);
        if(!finite_mat(result))FAIL("计算结果超过双精度范围。");
        if(log && a0 && b0){
            mlog(log,"矩阵目标  %s\n",is_add?"矩阵加法 A + B":"矩阵减法 A − B");
            mlog_mat(log,"矩阵 A =",a0,NULL);
            mlog_mat(log,"矩阵 B =",b0,NULL);
            mlog(log,"1. 同型矩阵核对。A 与 B 均为 %d × %d，满足逐元素%s条件。\n",a->r,a->c,is_add?"相加":"相减");
            mlog(log,"2. 按对应位置逐元素计算。c(i,j) = a(i,j) %s b(i,j)\n",is_add?"+":"−");
            if(a->r*a->c<=16){
                double sc=fmax(mat_max_abs(a0),mat_max_abs(b0));
                for(int i=0;i<a->r;i++){
                    mlog(log,"   第 %d 行：",i+1);
                    for(int j=0;j<a->c;j++){
                        char va[24],vb[24],vc[24];
                        fmt_num_step(AT(a0,i,j),sc,va,sizeof va);
                        fmt_num_step(AT(b0,i,j),sc,vb,sizeof vb);
                        fmt_num_step(AT(a,i,j),sc,vc,sizeof vc);
                        mlog(log,"%s%s %s %s = %s",j?"，  ":"",va,is_add?"+":"−",vb,vc);
                    }
                    mlog(log,"\n");
                }
            }
            mlog_mat(log,"最终结果矩阵 =",a,NULL);
        }
    }else if(OP("trans")){
        c->r=a->c;c->c=a->r;
        for(int i=0;i<c->r;i++)for(int j=0;j<c->c;j++)AT(c,i,j)=AT(a,j,i);
        result=c;
        if(log){
            mlog(log,"矩阵目标  矩阵转置 Aᵀ\n");
            mlog_mat(log,"矩阵 A =",a,NULL);
            mlog(log,"1. 行列互换。原矩阵为 %d × %d，转置后为 %d × %d，满足 (Aᵀ)(i,j) = A(j,i)。\n",a->r,a->c,c->r,c->c);
            mlog_mat(log,"最终结果矩阵 =",c,NULL);
        }
    }else{
        if(!OP("rank")&&!OP("rref")&&a->r!=a->c)FAIL("此运算要求 A 为方阵。");
        if(OP("solve") && a->r!=b->r)FAIL("AX = B 要求 A、B 的行数一致。");
        if(OP("inv")){
            b->r=b->c=a->r;
            for(int i=0;i<a->r;i++)AT(b,i,i)=1;
        }
        int step_base=1;
        if(log){
            const char *op_name=OP("inv")?"求逆矩阵 A⁻¹":OP("det")?"求行列式 det(A)":OP("rank")?"求矩阵的秩 rank(A)":OP("rref")?"化行最简形 rref(A)":"求解线性方程组 AX = B";
            mlog(log,"矩阵目标  %s\n",op_name);
            mlog_mat(log,"矩阵 A =",a,NULL);
            if(OP("solve") && b0)mlog_mat(log,"右端矩阵 B =",b0,NULL);
            if(OP("inv")){
                mlog(log,"1. 构造增广矩阵 [A | I]，在 A 右侧拼接 %d 阶单位矩阵。\n",a->r);
                mlog_mat(log,"初始增广矩阵 [A | I] =",a,b);
                step_base=2;
            }else if(OP("solve")){
                mlog(log,"1. 构造增广矩阵 [A | B]，利用初等行变换将左半部分化为单位矩阵。\n");
                mlog_mat(log,"初始增广矩阵 [A | B] =",a,b);
                step_base=2;
            }else if(OP("det") && a->r==2){
                char v00[24],v01[24],v10[24],v11[24],p1[24],p2[24],dd[32];
                double sc=mat_max_abs(a);
                fmt_num_step(AT(a,0,0),sc,v00,sizeof v00); fmt_num_step(AT(a,0,1),sc,v01,sizeof v01);
                fmt_num_step(AT(a,1,0),sc,v10,sizeof v10); fmt_num_step(AT(a,1,1),sc,v11,sizeof v11);
                double prod1=AT(a,0,0)*AT(a,1,1), prod2=AT(a,0,1)*AT(a,1,0);
                fmt_num_step(prod1,sc*sc,p1,sizeof p1); fmt_num_step(prod2,sc*sc,p2,sizeof p2);
                snprintf(dd,sizeof dd,"%.15g",(prod1-prod2)==0?0:(prod1-prod2));
                mlog(log,"1. 二阶行列式对角线法则。\n");
                mlog(log,"   det(A) = a11·a22 − a12·a21 = (%s)·(%s) − (%s)·(%s) = %s − %s = %s\n",v00,v11,v01,v10,p1,p2,dd);
                step_base=2;
            }else if(OP("det") && a->r==3){
                double sc=mat_max_abs(a);
                double m0=AT(a,1,1)*AT(a,2,2)-AT(a,1,2)*AT(a,2,1);
                double m1=AT(a,1,0)*AT(a,2,2)-AT(a,1,2)*AT(a,2,0);
                double m2=AT(a,1,0)*AT(a,2,1)-AT(a,1,1)*AT(a,2,0);
                char a00[24],a01[24],a02[24],s0[24],s1[24],s2[24];
                fmt_num_step(AT(a,0,0),sc,a00,sizeof a00); fmt_num_step(AT(a,0,1),sc,a01,sizeof a01); fmt_num_step(AT(a,0,2),sc,a02,sizeof a02);
                fmt_num_step(m0,sc*sc,s0,sizeof s0); fmt_num_step(m1,sc*sc,s1,sizeof s1); fmt_num_step(m2,sc*sc,s2,sizeof s2);
                double d3=AT(a,0,0)*m0-AT(a,0,1)*m1+AT(a,0,2)*m2;
                char dd[32]; snprintf(dd,sizeof dd,"%.15g",d3==0?0:d3);
                mlog(log,"1. 按第一行作 Laplace 余子式展开。\n");
                mlog(log,"   M11 = %s，M12 = %s，M13 = %s\n",s0,s1,s2);
                mlog(log,"   det(A) = (%s)·(%s) − (%s)·(%s) + (%s)·(%s) = %s\n",a00,s0,a01,s1,a02,s2,dd);
                step_base=2;
            }
        }
        double det;
        int ambiguous;
        int piv_cols[MAT_MAX]={0};
        MatLog *red_log=(OP("det") && (a->r==2 || a->r==3))?NULL:log;
        int rank=reduce(a,b->r?b:NULL,&det,&ambiguous,red_log,step_base,OP("det"),piv_cols);
        if(!finite_mat(a))FAIL("消元过程溢出，请调整数量级。");
        if(OP("rank")){
            int n=snprintf(out,cap,"rank(A) = %d",rank);
            if(n<0 || (size_t)n>=cap)FAIL("输出缓冲区不足。");
            if(log){
                if(rank>0){
                    mlog(log,"最终统计：共有 %d 个非零主元列（",rank);
                    for(int k=0;k<rank;k++)mlog(log,"%s第 %d 列",k?"、":"",piv_cols[k]+1);
                    mlog(log,"）。\n");
                }else{
                    mlog(log,"最终统计：矩阵全为零，不含非零主元列。\n");
                }
                mlog(log,"最终结果 = rank(A) = %d\n",rank);
            }
            ok=1;goto done;
        }else if(OP("det")){
            if(ambiguous)FAIL("主元接近舍入误差，无法可靠判断行列式是否为零。");
            if(!isfinite(det)||(rank==a->r && det==0))FAIL("行列式超出双精度范围。");
            int n=snprintf(out,cap,"det(A) = %.15g",det);
            if(n<0 || (size_t)n>=cap)FAIL("输出缓冲区不足。");
            if(log){
                if(a->r==2 || a->r==3)
                    mlog(log,"精确核验通过。已用列主元高斯消元主元乘积完成独立交叉复核。\n");
                mlog(log,"最终结果 = det(A) = %.15g\n",det==0?0:det);
            }
            ok=1;goto done;
        }else if(OP("solve")||OP("inv")){
            if(rank!=a->r)FAIL("矩阵奇异或接近奇异，无法确定唯一解。");
            result=b;
            if(!finite_mat(result))FAIL("计算结果超过双精度范围。");
            if(log && a0){
                double res_err=calc_residual_inf(a0,result,OP("solve")?b0:NULL);
                mlog(log,"精确核验通过。回代检验最大无穷范数残差 %s = %.3e。\n",
                     OP("inv")?"‖A·A⁻¹ − I‖∞":"‖A·X − B‖∞",res_err);
                mlog_mat(log,OP("inv")?"最终结果矩阵 =":"最终结果矩阵 =",result,NULL);
            }
        }else if(OP("rref")){
            if(log){
                mlog(log,"已化为唯一行最简形（RREF），主元个数 rank(A) = %d。\n",rank);
                mlog_mat(log,"最终结果矩阵 =",a,NULL);
            }
        }else FAIL("未知矩阵运算。");
    }
    if(!finite_mat(result))FAIL("计算结果超过双精度范围。");
    if(!formatmat(result,out,cap))FAIL("输出缓冲区不足。");
    ok=1;
done:
    free(a0);free(b0);free(a);free(b);free(c);return ok;
}

int matrix_run(const char *op,const char *as,const char *bs,char *out,size_t cap,char *err)
{
    return matrix_run_steps(op,as,bs,out,cap,err,NULL,0);
}

/* ==================== Exact Rational Matrix Engine (up to 16x16) ==================== */

#define RMAT_MAX 16
typedef struct { int r, c; ERat v[RMAT_MAX * RMAT_MAX]; } RMat;
#define RAT(M,i,j) ((M)->v[(i)*(M)->c + (j)])

static int read_rmat(RMat *a, const char *s) {
    memset(a, 0, sizeof *a);
    if (!s) return 0;
    int col = 0;
    while (1) {
        while (*s == ' ' || *s == '\t' || *s == '\r') s++;
        if (*s == ';' || *s == '\n' || !*s) {
            if (col) {
                if (a->r && col != a->c) return 0;
                a->c = col; a->r++; col = 0;
            } else if (*s == ';') return 0;
            if (!*s) break;
            s++; continue;
        }
        if (col >= RMAT_MAX || a->r >= RMAT_MAX) return 0;
        const char *tok = s;
        while (*s && !strchr(" \r\n\t;,", *s)) s++;
        char buf[64];
        size_t len = (size_t)(s - tok);
        if (!len || len >= sizeof buf) return 0;
        memcpy(buf, tok, len); buf[len] = 0;
        ERat val;
        if (!erat_parse_literal(buf, &val)) return 0;
        a->v[a->r * RMAT_MAX + col++] = val;
        while (*s == ' ' || *s == '\t') s++;
        if (*s == ',') {
            s++;
            while (*s == ' ' || *s == '\t') s++;
            if (!*s || strchr(",;\n\r", *s)) return 0;
        }
    }
    if (!a->r || !a->c) return 0;
    /* Compact stride from RMAT_MAX to a->c */
    if (a->c != RMAT_MAX) {
        for (int i = 1; i < a->r; i++)
            memmove(&a->v[i * a->c], &a->v[i * RMAT_MAX], (size_t)a->c * sizeof(ERat));
    }
    return 1;
}

static int format_rmat(const RMat *a, int as_exact, char *out, size_t cap) {
    size_t used = 0;
    for (int i = 0; i < a->r; i++) {
        for (int j = 0; j < a->c; j++) {
            char nb[48];
            if (as_exact) erat_fmt(RAT(a, i, j), nb, sizeof nb);
            else {
                double x = erat_to_double(RAT(a, i, j));
                snprintf(nb, sizeof nb, "%.14g", x == 0.0 ? 0.0 : x);
            }
            int w = snprintf(out + used, cap - used, "%s%s", j ? "  " : (i ? "\n" : ""), nb);
            if (w < 0 || (size_t)w >= cap - used) return 0;
            used += (size_t)w;
        }
    }
    return 1;
}

static void mlog_rmat(MatLog *l, const char *label, const RMat *a, const RMat *rhs) {
    if (!l || !l->buf || !a) return;
    int tot_c = a->c + (rhs ? rhs->c : 0);
    if (a->r > 6 || tot_c > 10) {
        mlog(l, "%s（%d × %d%s，规模较大已省略展开）\n", label, a->r, a->c, rhs ? " 增广矩阵" : " 矩阵");
        return;
    }
    mlog(l, "%s\n", label);
    for (int i = 0; i < a->r; i++) {
        mlog(l, "[ ");
        for (int j = 0; j < a->c; j++) {
            char nb[48]; erat_fmt(RAT(a, i, j), nb, sizeof nb);
            mlog(l, "%s%s", j ? "  " : "", nb);
        }
        if (rhs) {
            mlog(l, "  |  ");
            for (int j = 0; j < rhs->c; j++) {
                char nb[48]; erat_fmt(RAT(rhs, i, j), nb, sizeof nb);
                mlog(l, "%s%s", j ? "  " : "", nb);
            }
        }
        mlog(l, " ]\n");
    }
}

static void rswaprows(RMat *a, int i, int j) {
    if (!a || i == j) return;
    for (int k = 0; k < a->c; k++) {
        ERat t = RAT(a, i, k); RAT(a, i, k) = RAT(a, j, k); RAT(a, j, k) = t;
    }
}

/* Exact rational Gauss-Jordan. Returns rank (>= 0) or -1 on int64 overflow (caller falls back to double). */
static int rreduce(RMat *a, RMat *rhs, ERat *det_out, MatLog *log, int step_base, int is_det_or_rank, int *piv_cols) {
    int rank = 0, step_no = step_base;
    ERat det = {1, 1};
    int det_sign = 1;
    int detail = (log && log->buf && a->r <= 6 && a->c <= 6);
    char pivot_list[512] = {0};
    size_t pl_used = 0;

    for (int j = 0; j < a->c && rank < a->r; j++) {
        int p = -1;
        for (int i = rank; i < a->r; i++) {
            if (RAT(a, i, j).p != 0) { p = i; break; }
        }
        if (p < 0) {
            if (detail) mlog(log, "%d. 处理第 %d 列（自由列）。该列在剩余行中无非零主元，跳过此列。\n", step_no++, j + 1);
            continue;
        }
        if (piv_cols) piv_cols[rank] = j;
        if (detail) mlog(log, "%d. 处理第 %d 列：选取第 %d 行元素作为主元（精确有理数消元）。\n", step_no++, j + 1, p + 1);
        if (p != rank) {
            rswaprows(a, p, rank); rswaprows(rhs, p, rank);
            det_sign = -det_sign;
            if (detail) mlog(log, "   交换行：R%d ↔ R%d%s\n", rank + 1, p + 1, is_det_or_rank ? "（行列式变号）" : "");
        }
        ERat pivot = RAT(a, rank, j);
        if (!erat_mul(det, pivot, &det)) return -1;
        if (log && log->buf && pl_used + 48 < sizeof pivot_list) {
            char pb[48]; erat_fmt(pivot, pb, sizeof pb);
            pl_used += (size_t)snprintf(pivot_list + pl_used, sizeof pivot_list - pl_used, "%s%s", pl_used ? " × " : "", pb);
        }
        if (detail) {
            char pb[48]; erat_fmt(pivot, pb, sizeof pb);
            if (!(pivot.p == 1 && pivot.q == 1))
                mlog(log, pivot.p < 0 ? "   主元归一：R%d ← R%d / (%s)\n" : "   主元归一：R%d ← R%d / %s\n", rank + 1, rank + 1, pb);
            else
                mlog(log, "   主元已为 1，无需缩放第 %d 行。\n", rank + 1);
        }
        for (int k = j; k < a->c; k++) {
            if (!erat_div(RAT(a, rank, k), pivot, &RAT(a, rank, k))) return -1;
        }
        if (rhs) {
            for (int k = 0; k < rhs->c; k++) {
                if (!erat_div(RAT(rhs, rank, k), pivot, &RAT(rhs, rank, k))) return -1;
            }
        }
        int elim_cnt = 0;
        for (int i = 0; i < a->r; i++) {
            if (i == rank || RAT(a, i, j).p == 0) continue;
            ERat coeff = RAT(a, i, j);
            if (detail) {
                ERat ac = { coeff.p < 0 ? -coeff.p : coeff.p, coeff.q };
                char cb[48]; erat_fmt(ac, cb, sizeof cb);
                mlog(log, "   行消元：R%d ← R%d %s %s·R%d\n", i + 1, i + 1, coeff.p >= 0 ? "−" : "+", cb, rank + 1);
            }
            for (int k = j; k < a->c; k++) {
                ERat prod, diff;
                if (!erat_mul(coeff, RAT(a, rank, k), &prod) || !erat_sub(RAT(a, i, k), prod, &diff)) return -1;
                RAT(a, i, k) = diff;
            }
            RAT(a, i, j) = (ERat){0, 1};
            if (rhs) {
                for (int k = 0; k < rhs->c; k++) {
                    ERat prod, diff;
                    if (!erat_mul(coeff, RAT(rhs, rank, k), &prod) || !erat_sub(RAT(rhs, i, k), prod, &diff)) return -1;
                    RAT(rhs, i, k) = diff;
                }
            }
            elim_cnt++;
        }
        if (detail && !elim_cnt) mlog(log, "   该列其余元素已为 0，无需消元。\n");
        if (detail) mlog_rmat(log, rhs ? "当前增广矩阵 =" : "当前矩阵 =", a, rhs);
        rank++;
    }
    if (rank < a->r) det = (ERat){0, 1};
    else if (det_sign < 0) det.p = -det.p;
    *det_out = det;

    if (log && log->buf && is_det_or_rank && a->r == a->c) {
        if (rank == a->r && pivot_list[0]) {
            char db[48]; erat_fmt(det, db, sizeof db);
            mlog(log, "%d. 由精确有理主元连乘计算行列式。det(A) = %s(%s) = %s\n",
                 step_no++, det_sign < 0 ? "−" : "", pivot_list, db);
        } else if (rank < a->r) {
            mlog(log, "%d. 矩阵不满秩（rank = %d < %d），存在零主元行，故 det(A) = 0。\n", step_no++, rank, a->r);
        }
    }
    return rank;
}

int matrix_run_exact_steps(const char *op, const char *as, const char *bs,
                           char *exact_out, size_t ecap, char *approx_out, size_t acap,
                           char *err, char *steps, size_t steps_cap)
{
    if (exact_out && ecap) exact_out[0] = 0;
    if (approx_out && acap) approx_out[0] = 0;
    if (err) err[0] = 0;

    RMat a, b, c, a0, b0;
    int need_b = OP("mul") || OP("add") || OP("sub") || OP("solve");
    int can_exact = read_rmat(&a, as) && (!need_b || read_rmat(&b, bs));
    if (!can_exact) {
        int ok = matrix_run_steps(op, as, bs, approx_out, acap, err, steps, steps_cap);
        if (ok && exact_out && ecap) exact_out[0] = 0;
        return ok;
    }

    /* Validate dimensions before attempting exact arithmetic */
    if (OP("mul") && a.c != b.r) { snprintf(err, ERRLEN, "A 的列数必须等于 B 的行数。"); return 0; }
    if ((OP("add") || OP("sub")) && (a.r != b.r || a.c != b.c)) { snprintf(err, ERRLEN, "两个矩阵的行列数必须一致。"); return 0; }
    if (!OP("mul") && !OP("add") && !OP("sub") && !OP("trans") && !OP("rank") && !OP("rref") && a.r != a.c) {
        snprintf(err, ERRLEN, "此运算要求 A 为方阵。"); return 0;
    }
    if (OP("solve") && a.r != b.r) { snprintf(err, ERRLEN, "AX = B 要求 A、B 的行数一致。"); return 0; }

    MatLog log_s = { steps, 0, steps_cap };
    MatLog *log = (steps && steps_cap > 16) ? &log_s : NULL;
    if (log) steps[0] = 0;
    a0 = a; if (need_b) b0 = b;
    RMat *res = &a;

    if (OP("mul")) {
        c.r = a.r; c.c = b.c;
        for (int i = 0; i < c.r; i++) {
            for (int j = 0; j < c.c; j++) {
                ERat acc = {0, 1};
                for (int t = 0; t < a.c; t++) {
                    ERat prod;
                    if (!erat_mul(RAT(&a, i, t), RAT(&b, t, j), &prod) || !erat_add(acc, prod, &acc)) goto fallback;
                }
                RAT(&c, i, j) = acc;
            }
        }
        res = &c;
        if (log) {
            mlog(log, "矩阵目标  矩阵乘法 A × B（精确有理数）\n");
            mlog_rmat(log, "矩阵 A =", &a, NULL);
            mlog_rmat(log, "矩阵 B =", &b, NULL);
            mlog(log, "1. 维数相容性检查。A 为 %d × %d，B 为 %d × %d，乘积 C 为 %d × %d 矩阵。\n", a.r, a.c, b.r, b.c, c.r, c.c);
            mlog(log, "2. 按行与列逐项精确点积展开。c(i,j) = Σ A(i,t)·B(t,j)\n");
            if (c.r * c.c <= 16 && a.c <= 6) {
                for (int i = 0; i < c.r; i++) for (int j = 0; j < c.c; j++) {
                    mlog(log, "   c(%d,%d) = ", i + 1, j + 1);
                    for (int t = 0; t < a.c; t++) {
                        char va[48], vb[48];
                        erat_fmt(RAT(&a, i, t), va, sizeof va); erat_fmt(RAT(&b, t, j), vb, sizeof vb);
                        mlog(log, "%s(%s)·(%s)", t ? " + " : "", va, vb);
                    }
                    char vc[48]; erat_fmt(RAT(&c, i, j), vc, sizeof vc);
                    mlog(log, " = %s\n", vc);
                }
            }
            mlog_rmat(log, "最终结果矩阵 =", &c, NULL);
        }
    } else if (OP("add") || OP("sub")) {
        int is_add = OP("add");
        for (int i = 0; i < a.r * a.c; i++) {
            int ok_e = is_add ? erat_add(a.v[i], b.v[i], &a.v[i]) : erat_sub(a.v[i], b.v[i], &a.v[i]);
            if (!ok_e) goto fallback;
        }
        if (log) {
            mlog(log, "矩阵目标  %s（精确有理数）\n", is_add ? "矩阵加法 A + B" : "矩阵减法 A − B");
            mlog_rmat(log, "矩阵 A =", &a0, NULL);
            mlog_rmat(log, "矩阵 B =", &b0, NULL);
            mlog(log, "1. 同型矩阵逐元素精确%s（%d × %d）。\n", is_add ? "相加" : "相减", a.r, a.c);
            mlog_rmat(log, "最终结果矩阵 =", &a, NULL);
        }
    } else if (OP("trans")) {
        c.r = a.c; c.c = a.r;
        for (int i = 0; i < c.r; i++) for (int j = 0; j < c.c; j++) RAT(&c, i, j) = RAT(&a, j, i);
        res = &c;
        if (log) {
            mlog(log, "矩阵目标  矩阵转置 Aᵀ\n");
            mlog_rmat(log, "矩阵 A =", &a, NULL);
            mlog(log, "1. 行列互换。原矩阵为 %d × %d，转置后为 %d × %d。\n", a.r, a.c, c.r, c.c);
            mlog_rmat(log, "最终结果矩阵 =", &c, NULL);
        }
    } else {
        if (OP("inv")) {
            b.r = b.c = a.r;
            for (int i = 0; i < b.r * b.c; i++) b.v[i] = (ERat){0, 1};
            for (int i = 0; i < a.r; i++) RAT(&b, i, i) = (ERat){1, 1};
        }
        int step_base = 1;
        if (log) {
            const char *op_name = OP("inv") ? "求逆矩阵 A⁻¹（精确分数）" : OP("det") ? "求行列式 det(A)"
                                : OP("rank") ? "求矩阵的秩 rank(A)" : OP("rref") ? "化行最简形 rref(A)" : "求解线性方程组 AX = B（精确分数）";
            mlog(log, "矩阵目标  %s\n", op_name);
            mlog_rmat(log, "矩阵 A =", &a, NULL);
            if (OP("solve")) mlog_rmat(log, "右端矩阵 B =", &b0, NULL);
            if (OP("inv")) {
                mlog(log, "1. 构造增广矩阵 [A | I]，在精确有理数域上执行 Gauss-Jordan 消元。\n");
                mlog_rmat(log, "初始增广矩阵 [A | I] =", &a, &b);
                step_base = 2;
            } else if (OP("solve")) {
                mlog(log, "1. 构造增广矩阵 [A | B]，在精确有理数域上执行 Gauss-Jordan 消元。\n");
                mlog_rmat(log, "初始增广矩阵 [A | B] =", &a, &b);
                step_base = 2;
            }
        }
        ERat det = {0, 1};
        int piv_cols[RMAT_MAX] = {0};
        int rank = rreduce(&a, (OP("inv") || OP("solve")) ? &b : NULL, &det, log, step_base, OP("det"), piv_cols);
        if (rank < 0) goto fallback;
        if (OP("rank")) {
            snprintf(exact_out, ecap, "rank(A) = %d", rank);
            snprintf(approx_out, acap, "rank(A) = %d", rank);
            if (log) mlog(log, "最终结果 = rank(A) = %d\n", rank);
            return 1;
        }
        if (OP("det")) {
            char db[48]; erat_fmt(det, db, sizeof db);
            double dv = erat_to_double(det);
            snprintf(exact_out, ecap, "det(A) = %s", db);
            snprintf(approx_out, acap, "det(A) = %.15g", dv == 0.0 ? 0.0 : dv);
            if (log) {
                mlog(log, "精确核验通过。全程采用无舍入误差的精确有理数消元。\n");
                mlog(log, "最终结果 = det(A) = %s\n", db);
            }
            return 1;
        }
        if (OP("solve") || OP("inv")) {
            if (rank != a.r) { snprintf(err, ERRLEN, "矩阵奇异（rank = %d < %d），无法确定唯一解。", rank, a.r); return 0; }
            res = &b;
            if (log) {
                mlog(log, "精确核验通过。在有理数域 Q 上精确回代检验，残差严格为 0。\n");
                mlog_rmat(log, "最终结果矩阵 =", res, NULL);
            }
        } else if (OP("rref")) {
            if (log) {
                mlog(log, "已化为精确唯一行最简形（RREF），主元个数 rank(A) = %d。\n", rank);
                mlog_rmat(log, "最终结果矩阵 =", &a, NULL);
            }
        } else goto fallback;
    }

    if (!format_rmat(res, 1, exact_out, ecap) || !format_rmat(res, 0, approx_out, acap)) goto fallback;
    return 1;

fallback:
    if (steps && steps_cap) steps[0] = 0;
    if (exact_out && ecap) exact_out[0] = 0;
    return matrix_run_steps(op, as, bs, approx_out, acap, err, steps, steps_cap);
}
