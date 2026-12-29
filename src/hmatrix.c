/* Dense multiprecision matrices. Matrices own each scalar exactly once.
   Pivot by modulus. Recheck AX=B and A*inverse(A)=I in working precision. */
#include "hwork.h"
#include <ctype.h>
#define MAXSIDE 128
typedef struct {int nr,nc;H *a;} Mat;
#define M(m,r,c) ((m)->a[(r)*(m)->nc+(c)])
static void clear_mat(Mat *m)
{
    if(m->a){for(int k=0;k<m->nr*m->nc;k++)hp_drop(m->a[k]);free(m->a);}
    m->a=NULL;
}
static int allocate(HP *h,Mat *m,int r,int c)
{
    m->nr=r;m->nc=c;m->a=calloc((size_t)r*c,sizeof(H));
    if(!m->a)herror(h,"矩阵内存不足。");
    return !!m->a;
}
static int parse_mat(HP *h,Mat *m,const char *s)
{
    if(!s||strlen(s)>524288){herror(h,"矩阵文本缺失或过长。");return 0;}
    if(!allocate(h,m,MAXSIDE,MAXSIDE))return 0;
    int nr=0,nc=0,row=0,k=0;
    while(!*h->err){
        if(*s==';'||*s=='\n'||!*s){
            if(row){
                if(nc&&row!=nc){herror(h,"矩阵各行的列数应相同。");break;}
                nc=row;row=0;++nr;
            }
            if(!*s)break;
            ++s;continue;
        }
        if(*s==','||isspace((unsigned char)*s)){++s;continue;}
        if(row>=MAXSIDE||nr>=MAXSIDE){herror(h,"矩阵最多 128 行、128 列。");break;}
        const char *a=s;int depth=0;
        while(*s&&*s!=';'&&*s!='\n'&&(depth||(*s!=','&&!isspace((unsigned char)*s)))){
            if(*s=='(')++depth;
            if(*s==')')--depth;
            ++s;
        }
        size_t n=(size_t)(s-a);
        if(n>60000){herror(h,"矩阵单元公式过长。");break;}
        char *u=malloc(n+1);
        if(!u){herror(h,"内存不足。");break;}
        memcpy(u,a,n);u[n]=0;
        m->a[k++]=ht_const(h,u);free(u);++row;
    }
    if(!nr)herror(h,"矩阵不能为空。");
    if(*h->err){clear_mat(m);return 0;}
    m->nr=nr;m->nc=nc;return 1;
}
static H dot(HP *h,Mat *a,Mat *b,int i,int j)
{
    H z=hp_int(h,0);
    for(int k=0;k<a->nc&&!*h->err;k++){
        if(hp_zero(M(a,i,k))||hp_zero(M(b,k,j)))continue;
        H prod=hp_mul(h,M(a,i,k),M(b,k,j));
        ht_set(&z,hp_add(h,z,prod));hp_drop(prod);
    }
    return z;
}
static void show(HP *h,Mat *m,StepLog *o)
{
    for(int i=0;i<m->nr;i++){
        step(o,"[ ");
        for(int j=0;j<m->nc;j++){
            if(j)step(o,"   ");
            hp_print(h,o,M(m,i,j),h->digits);
            if(o->full||*h->err)return;
        }
        step(o," ]\n");
    }
}
static void verify(HP *h,Mat *a,Mat *b,Mat *x,StepLog *log)
{
    H worst=hp_int(h,0);
    for(int i=0;i<a->nr&&!*h->err;i++)for(int j=0;j<x->nc&&!*h->err;j++){
        H target=b?hp_copy(h,M(b,i,j)):hp_int(h,i==j);
        H c=dot(h,a,x,i,j),e=hp_sub(h,c,target),v=hp_fn(h,"abs",e),scale=hp_fn(h,"abs",target);
        if(scale&&!hp_zero(scale)&&mpd_adjexp(scale->r)>=0)ht_set(&v,hp_div(h,v,scale));
        if(v&&worst&&cmp_mpd(v->r,worst->r)>0){ht_set(&worst,v);v=NULL;}
        hp_drop(target);hp_drop(c);hp_drop(e);hp_drop(v);hp_drop(scale);
    }
    if(!*h->err){
        step(log,"乘回原矩阵，在内部精度下的最大比例残差为 ");hp_print(h,log,worst,10);
        step(log,"。分母取 1 与相应右端项模的较大者。病态矩阵还需提高精度复核。\n");
        if(!ht_small(worst,h->digits))herror(h,"线性方程组的回代误差过大，请增加精度。");
    }
    hp_drop(worst);
}
static void elim(HP *h,int op,Mat *a,Mat *b,StepLog *o,StepLog *log)
{
    Mat tmp={0},x={0};Mat *u=&tmp;
    int n=a->nr,m=a->nc,s=op==3?n:op==8?b->nc:0,rank=0;
    if((s||op==4)&&m!=n){herror(h,"该操作需要方阵。");return;}
    if(op==8&&b->nr!=n){herror(h,"右端矩阵的行数与 A 不相符。");return;}
    if(!allocate(h,u,n,m+s))return;
    H det=hp_int(h,1);
    for(int i=0;i<n&&!*h->err;i++)for(int j=0;j<m+s;j++)
        M(u,i,j)=j<m?hp_copy(h,M(a,i,j)):op==8?hp_copy(h,M(b,i,j-m)):hp_int(h,i==j-m);
    step(log,"矩阵目标  %s（高精度 %d 位）\n",
         op==3?"求逆矩阵 A⁻¹":op==4?"求行列式 det(A)":op==5?"求矩阵的秩 rank(A)":op==7?"化行最简形 rref(A)":"求解线性方程组 AX = B",
         h->digits);
    if(a->nr<=6 && a->nc<=6){ step(log,"矩阵 A =\n"); show(h,a,log); }
    if(op==8 && b->nr<=6 && b->nc<=6){ step(log,"右端矩阵 B =\n"); show(h,b,log); }
    step(log,"1. 按复数模选列主元，对 %d 行、%d 列的%s矩阵做消元。\n",n,m+s,s?"增广":"");
    /* Compare to the original column scale. Residuals near the working
       precision are ambiguous, never pretend they certify a full rank. */
    for(int j=0;j<m&&rank<n&&!*h->err;j++){
        H top=hp_int(h,0),scale=hp_int(h,0);int pivot=-1;
        for(int i=0;i<n&&!*h->err;i++){
            H norm=hp_fn(h,"abs",M(a,i,j));
            if(norm&&cmp_mpd(norm->r,scale->r)>0){ht_set(&scale,norm);norm=NULL;}
            hp_drop(norm);
            if(i>=rank){
                H v=hp_fn(h,"abs",M(u,i,j));
                if(v&&cmp_mpd(v->r,top->r)>0){ht_set(&top,v);v=NULL;pivot=i;}
                hp_drop(v);
            }
        }
        if(!*h->err&&pivot>=0&&!hp_zero(scale)&&mpd_adjexp(top->r)<mpd_adjexp(scale->r)-h->ctx.prec+6)
            herror(h,"主元接近当前精度极限，无法可靠判断秩，请提高精度。");
        hp_drop(top);hp_drop(scale);
        if(*h->err)break;
        if(pivot<0)continue;
        if(rank!=pivot){
            for(int k=0;k<m+s;k++){
                H cur=M(u,pivot,k);M(u,pivot,k)=M(u,rank,k);M(u,rank,k)=cur;
            }
            if(op==4)ht_set(&det,hp_neg(h,det));
            step(log,"交换第 %d 行和第 %d 行。\n",rank+1,pivot+1);
        }
        H d=hp_copy(h,M(u,rank,j));
        step(log,"列 %d，取主元 ",j+1);hp_print(h,log,d,nshow(h));step(log,"，第 %d 行除以主元。\n",rank+1);
        if(op==4)ht_set(&det,hp_mul(h,det,d));
        for(int k=j;k<m+s&&!*h->err;k++)
            ht_set(&M(u,rank,k),k==j?hp_int(h,1):hp_div(h,M(u,rank,k),d));
        hp_drop(d);
        for(int i=op==4||op==5?rank+1:0;i<n&&!*h->err;i++)if(i!=rank&&!hp_zero(M(u,i,j))){
            if(n<=10){step(log,"  R%d ← R%d − (",i+1,i+1);hp_print(h,log,M(u,i,j),nshow(h));step(log,") R%d\n",rank+1);}
            for(int k=j+1;k<m+s&&!*h->err;k++){
                if(hp_zero(M(u,rank,k)))continue;
                H w=hp_mul(h,M(u,rank,k),M(u,i,j));
                ht_set(&M(u,i,k),hp_sub(h,M(u,i,k),w));hp_drop(w);
            }
            ht_set(&M(u,i,j),hp_int(h,0));
        }
        rank++;
    }
    if(!*h->err){
        if(op==5)step(o,"秩 = %d",rank);
        else if(op==4){if(rank<n)ht_set(&det,hp_int(h,0));hp_print(h,o,det,h->digits);}
        else if(op==7)show(h,u,o);
        else if(rank<n)herror(h,"矩阵在当前精度下奇异，无法得到唯一解。");
        else if(allocate(h,&x,n,s)){
            for(int i=0;i<n;i++)for(int j=0;j<s;j++){
                M(&x,i,j)=M(u,i,m+j);M(u,i,m+j)=NULL;
            }
            verify(h,a,op==8?b:NULL,&x,log);
            if(!*h->err && x.nr<=6 && x.nc<=6){ step(log,"最终结果矩阵 =\n"); show(h,&x,log); }
            show(h,&x,o);
        }
    }
    clear_mat(&x);clear_mat(u);hp_drop(det);
}
void hmatrix(HP *h,int op,const char **v,StepLog *o,StepLog *log)
{
    Mat a={0},b={0},c={0};
    if(!parse_mat(h,&a,v[0]))goto end;
    if((op<=2||op==8)&&!parse_mat(h,&b,v[1]))goto end;
    if(op>=3&&op!=6&&op!=9){elim(h,op,&a,&b,o,log);goto end;}
    if((op==0&&a.nc!=b.nr)||((op==1||op==2)&&(a.nr!=b.nr||a.nc!=b.nc))){
        herror(h,"矩阵维数不相容。");goto end;
    }
    int trans=op==6||op==9;
    if(!allocate(h,&c,trans?a.nc:a.nr,trans?a.nr:op==0?b.nc:a.nc))goto end;
    step(log,"矩阵目标  %s（高精度 %d 位）\n",
         op==0?"矩阵乘法 A × B":op==1?"矩阵加法 A + B":op==2?"矩阵减法 A − B":op==9?"共轭转置 Aᴴ":"矩阵转置 Aᵀ",
         h->digits);
    if(a.nr<=6 && a.nc<=6){ step(log,"矩阵 A =\n"); show(h,&a,log); }
    if((op<=2) && b.nr<=6 && b.nc<=6){ step(log,"矩阵 B =\n"); show(h,&b,log); }
    step(log,"1. 结果为 %d × %d 矩阵。%s\n",c.nr,c.nc,
        op==0?"每项为 A 的对应行与 B 的对应列逐项相乘再求和。":
        op==9?"行列互换并逐元素取复共轭，满足 (Aᴴ)(i,j) = conj(A(j,i))。":trans?"行列互换，满足 (Aᵀ)(i,j) = A(j,i)。":"按对应位置逐元素运算。");
    for(int i=0;i<c.nr&&!*h->err;i++)for(int j=0;j<c.nc&&!*h->err;j++){
        M(&c,i,j)=op==0?dot(h,&a,&b,i,j):op==1?hp_add(h,M(&a,i,j),M(&b,i,j)):
            op==2?hp_sub(h,M(&a,i,j),M(&b,i,j)):op==9?hp_fn(h,"conj",M(&a,j,i)):hp_copy(h,M(&a,j,i));
    }
    if(!*h->err && c.nr<=6 && c.nc<=6){ step(log,"最终结果矩阵 =\n"); show(h,&c,log); }
    show(h,&c,o);
end:
    clear_mat(&a);clear_mat(&b);clear_mat(&c);
}
