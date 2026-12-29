/* Cross-check a computed primitive by symbolic differentiation followed
   by evaluation at independent regular points. This is a diagnostic,
   not an identity proof. Reject persistent large residuals. */
#include "work.h"
#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>
int check_primitive(const Expr *f,int var,const char *formula,StepLog *log,char *err)
{
    char buffer[RESLEN],local[ERRLEN];
    Expr *F=expr_parse(formula,local),*df=NULL;
    if(!F){step(log,"\n原函数超出本次回代解析范围，未自动核对。\n");return 1;}
    step(log,"\n反向检查  对原函数再求一次导数。\n");
    if(expr_diff(F,var,buffer,sizeof buffer,local)){
        df=expr_parse(buffer,local);
        step(log,"F' = %s\n",buffer);
    }
    if(!df)step(log,"导数表达式过长或不可用，改用数值微分抽查。\n");
    static const double xs[]={.375,-.625,1.25,-1.35,.76,2.125,-2.875,.119,3.61,-.24,7.31,-8.2};
    double worst=0;
    int hits=0,bad=0;
    for(int i=0;i<12;i++){
        double p[3]={xs[(i+2)%12],xs[(i+4)%12],xs[(i+6)%12]};p[var]=xs[i];
        double a=expr_eval(f,p[0],p[1],p[2]);
        double y=expr_eval(F,p[0],p[1],p[2]),b;
        if(!isfinite(a)||!isfinite(y))continue;
        if(df)b=expr_eval(df,p[0],p[1],p[2]);
        else if(!derivative(F,var,1,p,&b,local))continue;
        if(!isfinite(b))continue;
        double delta=fabs(a-b)/fmax(1,fabs(a));
        if(delta>worst)worst=delta;
        if(delta>(df?2e-7:1e-5))bad++;
        if(hits<3)step(log,"  (%.5g, %.5g, %.5g)    f = %.10g    F' = %.10g\n",p[0],p[1],p[2],a,b);
        hits++;
    }
    if(hits)step(log,"共比较 %d 个有效点，最大比例误差 |F'−f|/max(1,|f|) ≈ %.4g。抽查不能证明恒等。\n",hits,worst);
    else step(log,"预设点不在可核对的定义域内，未完成抽查。\n");
    expr_free(df);expr_free(F);
    if(bad){
        strcpy(err,"原函数回代存在明显偏差，可能发生消去误差。请拆分或化简被积式。");
        return 0;
    }
    return 1;
}
/* Build the inner-to-outer derivation separately. It must match the
   adaptive quadrature before the boundary computation is shown as a result. */
int check_layers_exact(const Expr *f,int dim,const Expr *bounds[6],const char **v,
                       const Integral *res,StepLog *log,char *exact_expr,size_t ecap)
{
    char current[RESLEN]={0},err[ERRLEN];
    const Expr *q=f;
    Expr *next=NULL;
    int verified=0;
    if(exact_expr && ecap)exact_expr[0]=0;
    for(int i=dim-1;i>=0;i--){
        step(log,"\n第 %d 层  对 %c 积分，下限 %s，上限 %s。\n",dim-i,'x'+i,v[1+2*i],v[2+2*i]);
        if(!expr_layer(q,i,bounds[2*i],bounds[2*i+1],current,sizeof current,err,log)){
            step(log,"%s 本次以数值求积为准。\n",err);goto done;
        }
        expr_free(next);next=expr_parse(current,err);q=next;
        if(!q){step(log,"下一层表达式超过解析范围，转入数值求积。\n");goto done;}
    }
    if(q&&!expr_vars(q)){
        double val=expr_eval(q,0,0,0);
        double e=fabs(val-res->value);
        if(isfinite(val)&&e<=5*res->error+2e-10*fmax(1,fabs(val))){
            step(log,"\n精确核验通过。逐层代入得到 %.15g，与独立数值求积相差 %.4g。\n",val,e);
            if(exact_expr && ecap)snprintf(exact_expr,ecap,"%.*s",(int)ecap-1,current);
            verified=1;
        }else step(log,"端点公式未通过数值核对，请检查原函数是否跨越分支或奇点。\n");
    }
done:
    expr_free(next);
    return verified;
}
void check_layers(const Expr *f,int dim,const Expr *bounds[6],const char **v,
                  const Integral *res,StepLog *log)
{
    check_layers_exact(f,dim,bounds,v,res,log,NULL,0);
}
