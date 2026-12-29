/* High-precision field operators on analytic scalar expressions.
   Coordinates can be complex. The differential is complex-linear, while
   lengths of direction vectors use the Hermitian norm. */
#include "hwork.h"

static void show(HP *h,StepLog *s,H a,int digits)
{
    if(s&&!s->full&&a&&!*h->err)hp_print(h,s,a,digits);
}
static void row(HP *h,StepLog *s,H a[],int n,int digits,int square)
{
    step(s,square?"[ ":"(");
    for(int j=0;j<n;j++){
        if(j)step(s,", ");
        show(h,s,a[j],digits);
    }
    step(s,square?" ]\n":")\n");
}
static void line(HP *h,StepLog *s,const char *prefix,H a,int digits)
{
    step(s,"%s",prefix);show(h,s,a,digits);step(s,"\n");
}
static void clear_values(H x[],int n)
{
    for(int j=0;j<n;j++)hp_drop(x[j]);
}
static H add_three(HP *h,H a,H b,H c)
{
    H t=hp_add(h,a,b),r=hp_add(h,t,c);
    hp_drop(t);return r;
}
static H partial(HP *h,const HTree *t,H p[3],int a,int b,StepLog *log)
{
    int order[3]={0};
    ++order[a];if(b>=0)++order[b];
    return ht_diff(h,t,p,order,log);
}
static void vector(HP *h,int op,const char **v,const HTree *t,H p[3],
                   StepLog *o,StepLog *log)
{
    int dim=op==3?2:3;
    HTree *q=ht_parse(h,v[1]),*r=dim==3?ht_parse(h,v[2]):NULL;
    const HTree *part[3]={t,q,r};
    H j[9]={0},curl[3]={0},div=NULL;
    if(!q || (dim==3&&!r))goto done;
    step(log,"按分量 P、Q%s 排行，按变量 x、y%s 排列。\n",
         dim==3?"、R":"",dim==3?"、z":"");
    for(int a=0;a<dim;a++)for(int b=0;b<dim;b++){
        if((op==1 && a!=b)||(op==2 && a==b))continue;
        step(log,"\nJ[%d,%d] = ∂%c/∂%c\n",a+1,b+1,'P'+a,'x'+b);
        j[a*3+b]=partial(h,part[a],p,b,-1,log);
        if(!j[a*3+b])goto done;
    }
    if(op==1){
        step(log,"\n散度为雅可比矩阵的迹，即 P_x + Q_y + R_z。\n");
        div=add_three(h,j[0],j[4],j[8]);
        line(h,o,"div F = ",div,h->digits);
        line(h,log,"求和得到 ",div,nshow(h));
    }else if(op==2){
        step(log,"\n按右手坐标顺序取交叉偏导之差 (R_y−Q_z, P_z−R_x, Q_x−P_y)。\n");
        curl[0]=hp_sub(h,j[7],j[5]);
        curl[1]=hp_sub(h,j[2],j[6]);
        curl[2]=hp_sub(h,j[3],j[1]);
        step(o,"curl F = ");row(h,o,curl,3,h->digits,0);
        step(log,"合成旋度向量 ");row(h,log,curl,3,nshow(h),0);
    }else{
        step(o,"雅可比矩阵 J(P)\n");
        for(int a=0;a<dim;a++)row(h,o,j+3*a,dim,h->digits,1);
        step(log,"将各分量的一阶偏导按行排列得到 J(P)。\n");
    }
done:
    hp_drop(div);clear_values(j,9);clear_values(curl,3);ht_free(q);ht_free(r);
}

/* Scale by a decimal power before squaring. A direction with components
   around 1e60000 must not overflow merely because its norm was requested. */
static void direction(HP *h,const char **v,H g[3],StepLog *o,StepLog *log)
{
    H d[3]={0},squares[3]={0},terms[3]={0};
    H scale=NULL,sum=NULL,norm=NULL,value=NULL;
    int have=0;mpd_ssize_t e=0;
    for(int i=0;i<3;i++){
        d[i]=ht_const(h,v[i+4]);if(!d[i])goto done;
        mpd_t *parts[2]={d[i]->r,d[i]->i};
        for(int j=0;j<2;j++)if(!mpd_iszero(parts[j])){
            mpd_ssize_t k=mpd_adjexp(parts[j]);
            if(!have||k>e)e=k;
            have=1;
        }
    }
    if(!have){herror(h,"方向向量不能为零。");goto done;}
    step(log,"\n方向向量 d = ");row(h,log,d,3,nshow(h),0);
    char str[48];snprintf(str,sizeof str,"1e%ld",(long)e);
    scale=hp_str(h,str,"0");
    for(int i=0;i<3 && !*h->err;i++){
        ht_set(d+i,hp_div(h,d[i],scale));
        H c=hp_fn(h,"conj",d[i]);
        squares[i]=hp_mul(h,c,d[i]);hp_drop(c);
    }
    if(*h->err)goto done;
    sum=add_three(h,squares[0],squares[1],squares[2]);
    norm=hp_fn(h,"sqrt",sum);if(!norm)goto done;
    step(log,"用正实数 %s 缩放各分量，再按 L = sqrt(Σ |d_j|^2) 归一化。\n",str);
    line(h,log,"缩放后向量的长度为 ",norm,nshow(h));
    for(int i=0;i<3&&!*h->err;i++){
        ht_set(d+i,hp_div(h,d[i],norm));
        terms[i]=hp_mul(h,g[i],d[i]);
    }
    if(*h->err)goto done;
    step(log,"单位方向 u = ");row(h,log,d,3,nshow(h),0);
    step(log,"复解析微分沿 u 的值为 Σ f_j u_j。取模时用共轭，代入微分时直接乘。\n");
    step(log,"三项分别为 ");row(h,log,terms,3,nshow(h),0);
    value=add_three(h,terms[0],terms[1],terms[2]);
    line(h,o,"方向导数 = ",value,h->digits);
    step(o,"梯度 = ");row(h,o,g,3,h->digits,0);
    step(o,"单位方向 = ");row(h,o,d,3,h->digits,0);
    line(h,log,"求和得到 ",value,nshow(h));
done:
    clear_values(d,3);clear_values(squares,3);clear_values(terms,3);
    hp_drop(scale);hp_drop(sum);hp_drop(norm);hp_drop(value);
}

static void implicit(HP *h,int dep,H f,H g[3],H p[3],StepLog *o,StepLog *log)
{
    if(hp_zero(g[dep])){
        herror(h,"因变量对应的偏导为零，无法使用隐函数求导公式。");return;
    }
    /* A scale-invariant residual test. Multiplying F by a small constant
       must not make an off-surface point pass an absolute-value test. */
    if(!hp_zero(f)){
        H delta=hp_div(h,f,g[dep]);
        if(!delta)return;
        int target=h->digits<8?8:h->digits;
        int e=0;
        if(p[dep]){
            if(!mpd_iszero(p[dep]->r)&&mpd_adjexp(p[dep]->r)>e)e=(int)mpd_adjexp(p[dep]->r);
            if(!mpd_iszero(p[dep]->i)&&mpd_adjexp(p[dep]->i)>e)e=(int)mpd_adjexp(p[dep]->i);
        }
        line(h,log,"约束残差除以因变量偏导后的修正量 F/F_dep = ",delta,nshow(h));
        step(log,"实部与虚部的绝对值均应小于 10^(%d)，以因变量的量级调整阈值。\n",e-target);
        int ok=ht_small(delta,target-e);hp_drop(delta);
        if(!ok){herror(h,"给定点不满足隐函数约束，请检查方程和坐标精度。");return;}
    }
    step(log,"\n沿 F = 0 取全微分，令 dF = 0。因变量的偏导 F_%c 非零。\n",'x'+dep);
    for(int i=0;i<dep&&!*h->err;i++){
        step(log,"固定其余自变量，F_%c + F_%c · d%c/d%c = 0。\n",
             'x'+i,'x'+dep,'x'+dep,'x'+i);
        H neg=hp_neg(h,g[i]),d=hp_div(h,neg,g[dep]);hp_drop(neg);
        step(log,"移项得 d%c/d%c = −F_%c/F_%c = ",'x'+dep,'x'+i,'x'+i,'x'+dep);
        show(h,log,d,nshow(h));step(log,"\n");
        step(o,"d%c/d%c = ",'x'+dep,'x'+i);show(h,o,d,h->digits);step(o,"\n");
        hp_drop(d);
    }
    line(h,o,"约束残差 F(P) = ",f,h->digits);
}
static void linear_term(HP *h,StepLog *s,H coeff,const char *var)
{
    step(s,"(");show(h,s,coeff,h->digits);step(s,") %s",var);
}
static void plane(HP *h,H f,H g[3],H p[3],StepLog *o,StepLog *log)
{
    step(log,"\n固定 z，以函数值和一阶偏导构成 w = f(P) + f_x Δx + f_y Δy。\n");
    line(h,o,"固定 z = ",p[2],h->digits);
    step(o,"w = (");show(h,o,f,h->digits);step(o,")");
    for(int i=0;i<2;i++){
        step(o," + (");show(h,o,g[i],h->digits);
        step(o,") (%c - (",'x'+i);show(h,o,p[i],h->digits);step(o,"))");
    }
    step(o,"\n");
}
static void taylor(HP *h,H f,H g[3],H m[9],H p[3],StepLog *o,StepLog *log)
{
    static const char *var[]={"u","v","w","u^2","v^2","w^2","uv","uw","vw"};
    H two=hp_int(h,2);
    step(log,"\n令增量为 h = (u,v,w)，二阶泰勒式为 f(P) + ∇f(P)·h + hᵀH(P)h/2。\n"
         "纯二阶偏导除以 2。混合偏导成对相等，其交叉项系数直接取该偏导。\n");
    step(o,"(u,v,w) = (x,y,z) − ");row(h,o,p,3,h->digits,0);
    step(o,"T2 = (");show(h,o,f,h->digits);step(o,")");
    for(int i=0;i<3;i++){
        step(o," + ");linear_term(h,o,g[i],var[i]);
    }
    for(int i=0;i<3;i++){
        H half=hp_div(h,m[4*i],two);
        step(o,i==0?"\n     + ":" + ");linear_term(h,o,half,var[i+3]);
        hp_drop(half);
    }
    for(int i=0;i<3;i++){
        static const int cross[]={1,2,5};
        step(o,i==0?"\n     + ":" + ");linear_term(h,o,m[cross[i]],var[6+i]);
    }
    step(o,"\n");hp_drop(two);
}
static void scalar(HP *h,int mode,int op,const char **v,const HTree *t,H p[3],
                   StepLog *o,StepLog *log)
{
    H f=ht_eval(h,t,p),g[3]={0},m[9]={0};
    if(!f)return;
    line(h,log,"代入计算点得到 f(P) = ",f,nshow(h));
    int need=mode!=MULTI||op==2||op==3||op==4;
    int limit=(mode==IMPLICIT&&op==0)||(mode==MULTI&&op==4)?2:3;
    if(need)for(int i=0;i<limit;i++){
        step(log,"\n计算一阶偏导 f_%c\n",'x'+i);
        g[i]=partial(h,t,p,i,-1,log);if(!g[i])goto done;
    }
    if(mode==GRAD){
        step(log,"\n将各偏导按 x、y、z 排列。全微分为 df = f_x dx + f_y dy + f_z dz。\n");
        step(o,"梯度 = ");row(h,o,g,3,h->digits,0);
        step(o,"df = ");
        for(int i=0;i<3;i++){
            if(i)step(o," + ");
            linear_term(h,o,g[i],i==0?"dx":i==1?"dy":"dz");
        }
        step(o,"\n");line(h,o,"f(P) = ",f,h->digits);
    }else if(mode==IMPLICIT)implicit(h,op?2:1,f,g,p,o,log);
    else if(op==2)direction(h,v,g,o,log);
    else if(op==4)plane(h,f,g,p,o,log);
    else{
        int dim=op==5?2:3;
        /* Only the upper triangle is computed. Analyticity is already
           required by ht_diff, so the two mixed orders agree. */
        for(int i=0;i<dim;i++)for(int j=i;j<dim;j++){
            if(op==1&&i!=j)continue;
            step(log,"\nH[%d,%d] = f_%c%c\n",i+1,j+1,'x'+i,'x'+j);
            m[3*i+j]=partial(h,t,p,i,j,log);
            if(!m[3*i+j])goto done;
            if(i!=j){
                m[3*j+i]=hp_copy(h,m[3*i+j]);if(!m[3*j+i])goto done;
            }
        }
        if(op==1){
            step(log,"\n取海森矩阵的迹，Δf = f_xx + f_yy + f_zz。\n");
            H lap=add_three(h,m[0],m[4],m[8]);
            line(h,o,"Δf = ",lap,h->digits);line(h,log,"求和得到 ",lap,nshow(h));hp_drop(lap);
        }else if(op==3)taylor(h,f,g,m,p,o,log);
        else{
            step(log,"\n解析函数的混合偏导与顺序无关，用对称性填入海森矩阵下三角。\n");
            step(o,"海森矩阵 H(P)\n");
            for(int i=0;i<dim;i++)row(h,o,m+3*i,dim,h->digits,1);
        }
    }
done:
    hp_drop(f);clear_values(g,3);clear_values(m,9);
}
void hfields(HP *h,int mode,int op,const char **v,const HTree *t,H p[3],
             StepLog *o,StepLog *log)
{
    if(*h->err)return;
    if(!v||!t||!p||!o||op<0||
       !((mode==GRAD&&op==0)||(mode==MULTI&&op<=5)||
         (mode==VECTOR&&op<=3)||(mode==IMPLICIT&&op<=1))){
        herror(h,"高精度场运算的模式或参数无效。");return;
    }
    H coords[3]={0};
    for(int i=0;i<3;i++)coords[i]=p[i]?hp_copy(h,p[i]):hp_int(h,0);
    step(log,"计算点 P = ");row(h,log,coords,3,nshow(h),0);
    if(!*h->err){
        if(mode==VECTOR)vector(h,op,v,t,coords,o,log);
        else scalar(h,mode,op,v,t,coords,o,log);
    }
    if(o->full)herror(h,"高精度多元结果过长，请降低显示精度。");
    clear_values(coords,3);
}
