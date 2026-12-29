#include "work.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

typedef struct { char text[RESLEN]; double v; } Partial;
static int getpartial(const Expr *f,int i,int j,const double p[3],Partial *d,
                      StepLog *steps,char *err)
{
    char order[3]={(char)('x'+i),j<0?0:(char)('x'+j),0};
    if(!expr_mixed(f,order,d->text,sizeof d->text,err,steps))return 0;
    Expr *r=expr_parse(d->text,err);
    if(!r){
        strcpy(err,"导数表达式超出可代入的范围，请使用高阶求导查看符号结果。");return 0;
    }
    d->v=expr_eval(r,p[0],p[1],p[2]);
    expr_free(r);
    if(!isfinite(d->v)){strcpy(err,"偏导在指定点未定义或超出范围。");return 0;}
    if(d->v==0)d->v=0;
    step(steps,"在 (%.9g, %.9g, %.9g) 代入，得到 %.13g。\n",p[0],p[1],p[2],d->v);
    return 1;
}
static void showmatrix(StepLog *dst,Partial *m,int dim)
{
    for(int i=0;i<dim;i++){
        step(dst,"[ ");
        for(int j=0;j<dim;j++)step(dst,"%s%s",j?"  ,  ":"",m[i*3+j].text);
        step(dst," ]\n");
    }
    step(dst,"\n在指定点的矩阵\n");
    for(int i=0;i<dim;i++){
        step(dst,"[ ");
        for(int j=0;j<dim;j++)step(dst,"%s%.12g",j?"  ,  ":"",m[i*3+j].v);
        step(dst," ]\n");
    }
}
static int vector_field(int op,const Expr *f[3],const double p[3],Partial *m,StepLog *out,
                        StepLog *log,char *err)
{
    int dim=op==3?2:3;
    step(log,"约定 J[i,j] 为第 i 个分量对第 j 个坐标的偏导。\n");
    for(int i=0;i<dim;i++){
        if(!isfinite(expr_eval(f[i],p[0],p[1],p[2]))){
            strcpy(err,"向量场在当前点未定义。");return 0;
        }
        for(int j=0;j<dim;j++){
            if((op==1&&i!=j)||(op==2&&i==j))continue;
            step(log,"\n计算 J[%d,%d]  即 ∂%c/∂%c\n",i+1,j+1,'P'+i,'x'+j);
            if(!getpartial(f[i],j,-1,p,m+i*3+j,log,err))return 0;
        }
    }
    if(op==1){
        double v=m[0].v+m[4].v+m[8].v;
        if(!isfinite(v)){strcpy(err,"散度超出数值范围。");return 0;}
        step(log,"\n取雅可比矩阵的迹。散度 = P_x + Q_y + R_z。\n");
        step(out,"div F = (%s) + (%s) + (%s)\n点值 = %.13g\n",m[0].text,m[4].text,m[8].text,v);
    }else if(op==2){
        static const int pos[]={7,2,3},neg[]={5,6,1};
        step(log,"\n按右手坐标系计算旋度 (R_y − Q_z, P_z − R_x, Q_x − P_y)。\n");
        double v[3];
        for(int i=0;i<3;i++){
            v[i]=m[pos[i]].v-m[neg[i]].v;
            if(!isfinite(v[i])){strcpy(err,"旋度超出数值范围。");return 0;}
            step(out,"(curl F)_%c = (%s) - (%s)\n",'x'+i,m[pos[i]].text,m[neg[i]].text);
        }
        step(out,"点值 = (%.12g, %.12g, %.12g)\n",v[0],v[1],v[2]);
    }else{
        step(out,"雅可比矩阵 J\n");
        showmatrix(out,m,dim);
    }
    return 1;
}
static int scalar_field(int mode,int op,const Expr *f,const double p[3],const double direction[3],
                        Partial *g,StepLog *out,StepLog *log,char *err)
{
    Partial *m=g+3;
    double val=expr_eval(f,p[0],p[1],p[2]);
    if(!isfinite(val)){strcpy(err,"函数在指定点无实数值。");return 0;}
    step(log,"代入计算点，f(P) = %.14g。\n",val);
    if(mode==IMPLICIT&&fabs(val)>1e-8){
        snprintf(err,ERRLEN,"该点不满足方程，残差为 %.8g。请修改坐标。",val);return 0;
    }
    int need_grad=mode!=MULTI||op==2||op==3||op==4;
    if(need_grad)for(int i=0;i<3;i++){
        if(mode==IMPLICIT&&!op&&i==2)continue;
        step(log,"\n计算一阶偏导 f_%c\n",'x'+i);
        if(!getpartial(f,i,-1,p,g+i,log,err)){
            if(mode!=GRAD)return 0;
            step(log,"当前符号式无法直接代入，尝试数值微分。\n");
            if(!derivative_steps(f,i,1,p,&g[i].v,err,log))return 0;
            strcpy(g[i].text,"数值微分");
        }
    }
    double a=g[0].v,b=g[1].v,c=g[2].v;
    if(mode==GRAD){
        step(out,"梯度 = (%.12g, %.12g, %.12g)\ndf = %.12g dx %+.12g dy %+.12g dz\nf = %.14g\n",
             a,b,c,a,b,c,val);
        for(int i=0;i<3;i++)step(out,"f_%c = %s\n",'x'+i,g[i].text);
        step(log,"\n将三个偏导按 x、y、z 排列得到梯度。若函数可微，则全微分是梯度与位移 (dx, dy, dz) 的内积。\n");
    }else if(mode==IMPLICIT){
        int dep=op?2:1;
        double den=g[dep].v;
        if(den==0){strcpy(err,"因变量对应的偏导为零，无法用此隐函数公式求导。");return 0;}
        step(log,"\n沿约束 F = 0 有 dF = 0。移项并除以 F_%c = %.12g，要求该偏导非零。\n",'x'+dep,den);
        for(int i=0;i<dep;i++){
            double v=-g[i].v/den;
            if(!isfinite(v)){strcpy(err,"隐函数偏导超出数值范围。");return 0;}
            step(log,"F_%c + F_%c · d%c/d%c = 0\n",'x'+i,'x'+dep,'x'+dep,'x'+i);
            step(out,"d%c/d%c = -(%s)/(%s)\n点值 = %.12g\n",'x'+dep,'x'+i,g[i].text,g[dep].text,v==0?0:v);
        }
    }else if(op==2){
        double scale=fmax(fabs(direction[0]),fmax(fabs(direction[1]),fabs(direction[2])));
        if(!scale){strcpy(err,"方向向量不能为零。");return 0;}
        double x=direction[0]/scale,y=direction[1]/scale,z=direction[2]/scale;
        double norm=sqrt(x*x+y*y+z*z);
        x/=norm;y/=norm;z/=norm;
        double value=a*x+b*y+c*z;
        if(!isfinite(value)){strcpy(err,"方向导数计算溢出。");return 0;}
        step(log,"\n把方向 (%.12g, %.12g, %.12g) 除以其模。\n单位方向 = (%.12g, %.12g, %.12g)\n",
             direction[0],direction[1],direction[2],x,y,z);
        step(log,"若 f 可微，方向导数 = 梯度与单位方向的点积。\n(%.12g)(%.12g) + (%.12g)(%.12g) + (%.12g)(%.12g)\n",a,x,b,y,c,z);
        step(out,"方向导数 = %.13g\n梯度 = (%.12g, %.12g, %.12g)\n",value,a,b,c);
    }else if(op==4){
        step(log,"\n取 z 为固定参数。用函数值与一阶变化量建立切平面 w = f(P) + f_x Δx + f_y Δy。\n");
        step(out,"固定 z = %.12g 的图形 w = f(x,y,z)\nw = %.12g %+.12g (x - (%.12g)) %+.12g (y - (%.12g))\n",
             p[2],val,a,p[0],b,p[1]);
    }else{
        int dim=op==5?2:3;
        for(int i=0;i<dim;i++)for(int j=0;j<dim;j++){
            if(op==1&&i!=j)continue;
            step(log,"\n计算 H[%d,%d]，先对 %c 再对 %c 求偏导。\n",i+1,j+1,'x'+i,'x'+j);
            if(!getpartial(f,i,j,p,m+3*i+j,log,err))return 0;
        }
        if(op==1){
            double lap=m[0].v+m[4].v+m[8].v;
            if(!isfinite(lap)){strcpy(err,"拉普拉斯算子计算溢出。");return 0;}
            step(log,"\n取二阶纯偏导之和 Δf = f_xx + f_yy + f_zz。\n");
            step(out,"Δf = (%s) + (%s) + (%s)\n点值 = %.12g\n",m[0].text,m[4].text,m[8].text,lap);
        }else if(op==3){
            step(log,"\n在二阶连续可微的前提下，T₂(P+h) = f(P) + ∇f(P)·h + hᵀ H(P) h / 2。\n交叉项把对应的两个混合偏导相加后除以 2。\n");
            step(out,"令 (u,v,w) = (x-(%.10g), y-(%.10g), z-(%.10g))\n",p[0],p[1],p[2]);
            step(out,"T2 = %.12g %+.12g u %+.12g v %+.12g w\n",val,a,b,c);
            step(out,"     %+.12g u^2 %+.12g v^2 %+.12g w^2\n",m[0].v/2,m[4].v/2,m[8].v/2);
            step(out,"     %+.12g uv %+.12g uw %+.12g vw\n",m[1].v/2+m[3].v/2,m[2].v/2+m[6].v/2,m[5].v/2+m[7].v/2);
        }else{
            step(log,"\n按求导次序排列所有二阶偏导。二阶偏导连续时混合偏导对称。\n");
            step(out,"海森矩阵 H\n");showmatrix(out,m,dim);
        }
    }
    return 1;
}
int multi_calculus(int mode,int op,const Expr *f[3],const double p[3],const double dir[3],
                   char *output,char *err,StepLog *log)
{
    Partial *tmp=calloc(12,sizeof *tmp);
    if(!tmp){strcpy(err,"内存不足。");return 0;}
    StepLog out={output,0,OUTSIZE,0};
    step(log,"计算点 P = (%.12g, %.12g, %.12g)\n",p[0],p[1],p[2]);
    int ok=mode==VECTOR?vector_field(op,f,p,tmp,&out,log,err):
        scalar_field(mode,op,f[0],p,dir,tmp,&out,log,err);
    if(ok&&out.full){strcpy(err,"导数矩阵超过显示容量。");ok=0;}
    if(ok)step(log,"\n计算结果\n%s",output);
    free(tmp);return ok;
}
