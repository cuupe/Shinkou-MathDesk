#include "work.h"
#include "risch.h"
#include "matrix.h"
#include "analysis.h"
#include "exactval.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <limits.h>
#include <errno.h>

#define AXES {"x","y","z"},{"对 x","对 y","对 z"}
#define LIMITS "x 下限","x 上限","y 下限","y 上限","z 下限","z 上限"
#define NONE {NULL},{NULL}
const Mode modes[MODES]={
    {"eval","科学计算","输入等式可核对两边数值。角度用 rad(30)。",
     {"表达式","x","y","z"},{"sin(pi/6)+sqrt(2)+x^2","3","0","0"},NONE},
    {"plot","函数图像","最多叠加三条曲线，空白的 g、h 会跳过。",
     {"f(x)","g(x)   可选","h(x)   可选","x 最小值","x 最大值"},
     {"sin(x)","cos(x)","","-2*pi","2*pi"},NONE},
    {"solve","方程求解","查找区间内实根。图中绘制左边减右边。",
     {"方程或表达式","x 下限","x 上限"},{"x^3-3x=1","-3","3"},NONE},
    {"poly","多项式","使用变量 x。除法显示商和余式。",
     {"P(x)","Q(x)","求值点 x"},{"(x-1)(x+2)(x^2+1)","x-1","2"},
     {"info","roots","add","sub","mul","div"},{"分析 P 与求值","P 的全部根（含复根）","P + Q","P - Q","P × Q","P ÷ Q"}},
    {"diff","高阶符号求导","阶数填正整数。按 F6 展开求导过程。",
     {"函数","求导阶数"},{"sin(x)*exp(-x/4)","3"},AXES},
    {"dval","数值微分","在给定点计算一阶或二阶偏导数。",
     {"函数","x","y","z"},{"x^2*sin(y)+z","2","pi/2","0"},
     {"x","y","z","xx","yy","zz"},{"一阶  x","一阶  y","一阶  z","二阶  x","二阶  y","二阶  z"}},
    {"grad","梯度与全微分","在指定点给出梯度和全微分的线性表达式。",
     {"函数","x","y","z"},{"x^2*y+sin(z)","2","3","0"},NONE},
    {"anti","不定积分","自动积分并求导验算。按 F6 查看步骤。",
     {"被积函数"},{"exp(2x)*sin(3x)"},AXES},
    {"int","定积分","自适应求积，曲线上下的色块表示积分区域。",
     {"f(x)","x 下限","x 上限","容差"},{"sin(x)","0","pi","1e-9"},NONE},
    {"int2","二重积分","先对 y，再对 x 积分。y 的限可含 x。",
     {"f(x, y)","x 下限","x 上限","y 下限","y 上限","容差"},
     {"x+y","0","1","0","1-x","1e-8"},NONE},
    {"int3","三重积分","按 z、y、x 积分。z 的限可含 x、y。",
     {"f(x, y, z)",LIMITS,"容差"},{"1","0","1","0","1-x","0","1-x-y","1e-8"},NONE},
    {"prob","概率分布","输入分布函数或组合表达式，可使用变量 x。",
     {"概率表达式","x"},{"normcdf(x,0,1)","1.96"},NONE},
    {"stats","描述统计","用空格、逗号、分号或换行分隔样本数据。",
     {"观测值"},{"12, 18, 19, 23, 29, 32, 35, 40"},NONE},
    {"matrix","矩阵运算","列用空格或逗号分隔，行用分号或换行。",
     {"矩阵 A","矩阵 B"},{"4 1 2; 1 3 0; 2 0 5","1 0 2; 0 3 1; 2 1 0"},
     {"mul","add","sub","inv","det","rank","trans","rref","solve","adjoint"},
     {"矩阵乘法   A × B","矩阵加法   A + B","矩阵减法   A - B","逆矩阵","行列式","矩阵的秩","转置","行最简形","解方程组   AX = B","共轭转置"}},
    {"mixed","混合偏导","依次输入变量，如 xxy。先对 x 两次，再对 y 一次。",
     {"函数","偏导顺序","x","y","z"},{"x^3*y^2+sin(x*y)","xxy","1","2","0"},NONE},
    {"multi","多元微分","输入函数与计算点。二元操作将 z 视为固定参数。",
     {"函数","x","y","z","方向 x","方向 y","方向 z"},{"x^2*y+sin(y*z)","1","2","0","3","4","0"},
     {"hessian","laplace","dir","taylor","plane","hess2"},{"三元海森矩阵","拉普拉斯算子","方向导数","二阶泰勒多项式","二元函数切平面","二元海森矩阵"}},
    {"vector","向量微积分","按分量填写向量场，坐标依次为 x、y、z。",
     {"P","Q","R","x","y","z"},{"x^2-y","x+y*z","x*z","1","2","3"},
     {"jacobian","div","curl","jac2"},{"三维雅可比矩阵","散度","旋度","二维雅可比矩阵"}},
    {"implicit","隐函数求导","给定点应在曲线或曲面上。求 dy/dx 时固定 z。",
     {"方程或左边减右边","x","y","z"},{"x^2+y^2+z^2=25","0","3","4"},
     {"y","z"},{"y 关于 x 的导数","z 关于 x 和 y 的偏导"}},
    {"param","含参变限积分","上下限可以含其他变量。需确认积分区间连续。",
     {"被积函数","下限","上限"},{"x*y+z","0","1"},AXES},
    {"complex","复数与虚数","i 为虚数单位，复变量 z 可直接输入 3+4i。",
     {"复数表达式","z 的值"},{"z^2","3+4i"},NONE},
    {"big","大整数与高精度小数","0 表示精确整数，1 至 10000 指定十进制有效位数。",
     {"高精度表达式","有效位数"},{"2^256+1","0"},NONE},
    {"family","参数批量不定积分","逐项代入 t 并独立积分。F6 显示每一题的详细步骤。",
     {"含参数 t 的被积函数","t 起始值","t 结束值"},{"1/(1+x^t)","1","6"},AXES},
    {"jet","高阶导数值","用泰勒系数计算高阶偏导。支持复数点，顶部可设置精度。",
     {"函数","阶数","x","y","z"},{"exp(x+y+z)","6","1","i","0"},AXES},
    {"newton","实数与复数求根","选求解变量并给出初值。迭代查找一个根，F6 检查残差。",
     {"方程或左边减右边","起始点"},{"x^2+y^2+z^2+1","1+i"},AXES},
    {"line","直线段积分","按指定方向积分，端点可为复数。下方坐标用于固定其余变量。",
     {"函数","起点","终点","x","y","z"},{"x+y+z","0","1+i","0","0","0"},AXES},
    {"risch","Risch 初等积分","显示初等性判定、求解与验算。按 F6 展开推导。",
     {"被积函数"},{"exp(x)/(1+exp(2*x))"},AXES},
    {"limit","求极限","支持有限点、+∞、-∞ 及左右单侧极限，自动应用洛必达法则与高精度外推。",
     {"函数表达式","趋近点 x₀"},{"sin(x)/x","0"},
     {"both","right","left"},{"双侧极限","右极限 x₀⁺","左极限 x₀⁻"}},
    {"seq","数列分析","支持通项 aₙ、一阶递推（x 表示 aₙ₋₁）及二阶递推（x, y 表示前两项）。",
     {"通项 / 递推公式","起始项 n₀ / 初值 a₁","项数 / 初值 a₂"},{"(1+1/n)^n","1","10"},
     {"explicit","recur1","recur2"},{"通项 aₙ","一阶递推","二阶递推"}},
    {"series","无穷级数","支持数项级数敛散性判别与 15 位加速求和，以及泰勒 / 麦克劳林展开。",
     {"通项 aₙ / 函数 f(x)","起始项 n₀ / 展开中心 x₀","展开阶数 N"},{"1/n^2","1","7"},
     {"sum","taylor"},{"数项级数求和","泰勒 / 麦克劳林展开"}}
};
void discard(Answer *a)
{
    if(!a)return;
    for(int i=0;i<3;i++)expr_free(a->plot.f[i]);
    free(a);
}
double plot_at(const Plot *p,int i,double x)
{
    return expr_eval(p->f[i],x,p->point[1],p->point[2]);
}
static int number(const char *s,double *value,char *err)
{
    Expr *e=expr_parse(s,err);
    if(!e)return 0;
    int mask=expr_vars(e);
    *value=expr_eval(e,0,0,0);expr_free(e);
    if(mask||!isfinite(*value)){strcpy(err,"此处需要常数或常量表达式。");return 0;}
    return 1;
}
static const char *find_equal(const char *s)
{
    const char *p=strchr(s,'='),*q=strstr(s,"＝");
    return !p?q:!q?p:p<q?p:q;
}
static Expr *equation(const char *s,char *err,Expr **right)
{
    const char *eq=find_equal(s);
    if(!eq)return expr_parse(s,err);
    const char *rhs=eq+(*eq=='='?1:3);
    if(eq==s||!*rhs||find_equal(rhs)){
        strcpy(err,"方程需要一个等号，且左右两边均不能为空。");return NULL;
    }
    char buf[4*EXPRLEN];
    if(strlen(s)+5>=sizeof buf){strcpy(err,"方程过长。");return NULL;}
    if(right){
        memcpy(buf,s,(size_t)(eq-s));buf[eq-s]=0;
        Expr *left=expr_parse(buf,err);
        if(!left)return NULL;
        *right=expr_parse(rhs,err);
        if(!*right){expr_free(left);return NULL;}
        return left;
    }
    snprintf(buf,sizeof buf,"(%.*s)-(%s)",(int)(eq-s),s,rhs);
    return expr_parse(buf,err);
}
static void curve(Plot *p,int idx,Expr **f,const char *text)
{
    p->f[idx]=*f;*f=NULL;
    snprintf(p->labels[idx],EXPRLEN,"%.*s",EXPRLEN-1,text);
}
static void table(const Plot *p,char *out)
{
    char *at=out;
    int i;
    at+=sprintf(at,"%-16s","x");
    for(i=0;i<3;i++)if(p->f[i])at+=sprintf(at,"%c(x)            ",'f'+i);
    for(int j=0;j<=20;j++){
        double x=p->xmin+(p->xmax-p->xmin)*(j/20.0);
        at+=sprintf(at,"\n%-16.8g",x);
        for(i=0;i<3;i++)if(p->f[i]){
            double y=plot_at(p,i,x);
            if(isfinite(y))at+=sprintf(at,"%-16.9g",y);
            else at+=sprintf(at,"%-16s","--");
        }
    }
}
static int natural(const char *s,unsigned *u)
{
    if(!*s||strspn(s,"0123456789")!=strlen(s))return 0;
    errno=0;
    unsigned long t=strtoul(s,NULL,10);
    if(errno||t>UINT_MAX)return 0;
    *u=(unsigned)t;return 1;
}
#define FAIL(msg) do {snprintf(err,ERRLEN,"%s",msg);goto end;}while(0)
#define NUM(i,x) do {if(!number(v[i],&(x),err)){field=i;goto end;}}while(0)
#define CHECKED() do{if(validate){ok=1;goto end;}}while(0)
/* Answer is calloc'd by caller. Only successful, plotted expressions are
   transferred to Answer. The worker never writes to live controls. */
int calculate(const Request *r,Answer *ans,int validate)
{
    int m=r->mode,op=r->op,ok=0,field=-1;
    StepLog log={ans->steps,0,STEPSIZE,0};
    char *err=ans->err,*out=ans->out;
    const char *v[NARGS],*choice;
    Plot *p=&ans->plot;
    Expr *f=NULL,*q=NULL,*h=NULL;
    const Expr *bounds[6]={0};
    double *pt=p->point;
    p->xmin=-6;p->xmax=6;
    if(m<0||m>=MODES||op<0||op>=10||(op && !modes[m].ops[op]))FAIL("无效的计算模式。");
    choice=modes[m].ops[op];
    for(int i=0;i<NARGS;i++)v[i]=r->a[i]?r->a[i]:"";
    if(m==FAMILY)return family_calc(r,ans,validate);
    if(m==ANTI&&has_parameter_t(v[0])){
        Request fam={FAMILY,op,{v[0],"1","6"}};
        return family_calc(&fam,ans,validate);
    }
    if(m==JET||m==LINEINT||m==NEWTON||(m==MATRIX&&op==9))
        return calculate_digits(r,ans,validate,50);
    if(m==M_BIG){
        unsigned prec;
        if(!natural(v[1],&prec)||prec>10000)FAIL("有效位数请输入 0 到 10000 的整数。");
        if(!*v[0])FAIL("请输入大数表达式。");
        CHECKED();
        ok=big_calc(v[0],(int)prec,out,OUTSIZE,err);
        if(ok)step(&log,prec?"按 %u 位十进制有效数字输出，内部使用 16 位保护数字，末位采用就近舍入、平局取偶。复杂表达式中仍可能发生消去误差。":"整数精确运算。结果共有 %u 位数字。",prec?prec:(unsigned)strlen(out)-(out[0]=='-'));
        goto end;
    }
    if(m==M_CPLX){
        ok=complex_calc(v[0],v[1],ans->approx,OUTSIZE,err);
        if(ok){
            snprintf(out,OUTSIZE,"%s",ans->approx);
            ExactComplex ec;
            if(!validate && exact_eval_complex(v[0],v[1],&ec) && ec.ok){
                int has_ex = (strchr(ec.exact,'/')!=NULL || strstr(ec.exact,"sqrt")!=NULL ||
                              strstr(ec.exact,"pi")!=NULL || strstr(ec.exact,"ln")!=NULL ||
                              (ec.mod_exact[0] && (strchr(ec.mod_exact,'/') || strstr(ec.mod_exact,"sqrt"))) ||
                              (ec.arg_exact[0] && strstr(ec.arg_exact,"pi")));
                if(has_ex){
                    char mod_s[160], arg_s[192];
                    if(ec.mod_exact[0]) snprintf(mod_s,sizeof mod_s,"%s",ec.mod_exact);
                    else snprintf(mod_s,sizeof mod_s,"%.15g",hypot(ec.re,ec.im));
                    if(ec.re==0 && ec.im==0) strcpy(arg_s,"辐角无定义");
                    else if(ec.arg_exact[0]){
                        double deg=atan2(ec.im,ec.re)*180.0/3.14159265358979323846;
                        snprintf(arg_s,sizeof arg_s,"主辐角 = %s rad  (%.12g°)",ec.arg_exact,deg);
                    }else{
                        double rad=atan2(ec.im,ec.re);
                        snprintf(arg_s,sizeof arg_s,"主辐角 = %.15g rad  (%.12g°)",rad,rad*180.0/3.14159265358979323846);
                    }
                    snprintf(ans->exact,OUTSIZE,"%s\n模 = %s\n%s",ec.exact,mod_s,arg_s);
                    ans->exact_is_irrational=!ec.is_rational;
                }
            }
        }
        goto end;
    }
    if(m==MATRIX){
        ok=matrix_run_exact_steps(choice,v[0],v[1],ans->exact,OUTSIZE,ans->approx,OUTSIZE,err,
                                  validate?NULL:ans->steps,validate?0:STEPSIZE);
        if(ok){
            ans->exact_is_irrational=0;
            snprintf(out,OUTSIZE,"%s",ans->exact[0]?ans->exact:ans->approx);
        }
        goto end;
    }
    if(m==STATS){ok=stats_full(v[0],ans);goto end;}
    if(m==LIMIT)return limit_calc(r,ans,validate);
    if(m==SEQ)return seq_calc(r,ans,validate);
    if(m==SERIES)return series_calc(r,ans,validate);
    f=(m==DIFF||m==ANTI||m==RISCH)?expr_symbolic(v[0],err):(m==SOLVE||m==EVAL||m==IMPLICIT)?equation(v[0],err,m==EVAL?&q:NULL):expr_parse(v[0],err);
    if(!f)goto end;
    int mask=expr_vars(f);
    if((m==PLOT||m==SOLVE||m==POLY||m==PROB) && (mask&~1))FAIL("当前模式只能使用变量 x。");
    if(m==MULTI||m==VECTOR||m==IMPLICIT||m==GRAD){
        double dir[3]={0};
        if(m==VECTOR){
            q=expr_parse(v[1],err);if(!q){field=1;goto end;}
            h=expr_parse(op==3?"0":v[2],err);if(!h){field=2;goto end;}
        }
        for(int i=0;i<3;i++)NUM(i+(m==VECTOR?3:1),pt[i]);
        if(m==MULTI&&op==2)for(int i=0;i<3;i++)NUM(i+4,dir[i]);
        CHECKED();
        if(m==VECTOR)step(&log,"向量场 F = (%s, %s, %s)\n",v[0],v[1],op==3?"0":v[2]);
        else step(&log,"%s    %s\n",modes[m].title,v[0]);
        const Expr *args[3]={f,q,h};
        if(!multi_calculus(m,op,args,pt,dir,out,err,&log))goto end;
        if(m==GRAD&&(mask&1)){p->mark=1;curve(p,0,&f,v[0]);}
    }else if(m==EVAL||m==DVAL||m==PROB){
        for(int i=0;i<(m==PROB?1:3);i++)NUM(i+1,pt[i]);
        double y=expr_eval(f,pt[0],pt[1],pt[2]);
        if(!isfinite(y))FAIL("在给定点无实数值或发生溢出，请检查定义域及参数。");
        if(q){
            double rhs=expr_eval(q,pt[0],pt[1],pt[2]);
            if(!isfinite(rhs))FAIL("等式右边在给定点无实数值或发生溢出。");
            double tol=1e-12*fmax(1,fmax(fabs(y),fabs(rhs)));
            snprintf(out,OUTSIZE,"在当前取值下，两边%s\n左边 = %.15g\n右边 = %.15g\n比较容差 %.4g",
                     fabs(y-rhs)<=tol?"数值相等":"数值不等",y,rhs,tol);
            ok=1;goto end;
        }
        CHECKED();
        if(m==DVAL){
            double d;
            step(&log,"函数 f = %s\n",v[0]);
            if(!derivative_steps(f,op%3,op/3+1,pt,&d,err,&log))goto end;
            snprintf(ans->approx,OUTSIZE,"%s = %.13g\nf = %.14g",modes[m].choices[op],d,y);
            snprintf(out,OUTSIZE,"%s",ans->approx);
            if(op<3){
                char dbuf[RESLEN],derr[ERRLEN];
                ExactVal ev;
                if(expr_diff(f,op%3,dbuf,sizeof dbuf,derr) && exact_eval_expr(dbuf,v[1],v[2],v[3],&ev) &&
                   ev.ok && fabs(ev.val-d)<=1e-9*fmax(1.0,fabs(d))){
                    ExactVal ey;
                    int oy=exact_eval_expr(v[0],v[1],v[2],v[3],&ey) && ey.ok;
                    snprintf(ans->exact,OUTSIZE,"%s = %s\nf = %s",modes[m].choices[op],ev.exact,oy?ey.exact:ev.approx);
                    if(!oy)snprintf(ans->exact,OUTSIZE,"%s = %s\nf = %.14g",modes[m].choices[op],ev.exact,y);
                    ans->exact_is_irrational=!ev.is_rational;
                    if(strcmp(ans->exact,ans->approx)!=0)snprintf(out,OUTSIZE,"%s",ans->exact);
                }
            }
        }else{
            char num_s[64];
            snprintf(num_s,sizeof num_s,"%.15g",y==0.0?0.0:y);
            ExactVal ev;
            int has_ev=exact_eval_expr(v[0],v[1],m==PROB?"0":v[2],m==PROB?"0":v[3],&ev) &&
                       ev.ok && fabs(ev.val-y)<=1e-10*fmax(1.0,fabs(y));
            if(has_ev){
                snprintf(ans->exact,OUTSIZE,"%s",ev.exact);
                snprintf(ans->approx,OUTSIZE,"%s",num_s);
                ans->exact_is_irrational=!ev.is_rational;
                if(strcmp(ans->exact,ans->approx)!=0)
                    snprintf(out,OUTSIZE,"%.256s\n近似值 ≈ %.64s",ans->exact,ans->approx);
                else
                    snprintf(out,OUTSIZE,"%.256s",ans->exact);
            }else{
                snprintf(out,OUTSIZE,"%s",num_s);
                snprintf(ans->approx,OUTSIZE,"%s",num_s);
            }
            if(m==PROB){
                step(&log,"原函数 f = %s\n",v[0]);
                if(mask&1)step(&log,"1. 代入参数 x = %s，按目标分布函数求值。\n",v[1]);
                else step(&log,"1. 按组合 / 概率分布公式精确计算。\n");
                if(has_ev && strcmp(ans->exact,ans->approx)!=0){
                    step(&log,"   精确分数 / 解析值 = %s\n",ans->exact);
                    step(&log,"   十进制近似值 ≈ %s\n",ans->approx);
                }else{
                    step(&log,"   计算值 = %s\n",num_s);
                }
                if(y>=0.0 && y<=1.0){
                    step(&log,"2. 概率与互补事件百分比。\n");
                    step(&log,"   发生概率 P = %.6f%%，互补概率 1 − P = %.6f%%。\n",y*100.0,(1.0-y)*100.0);
                }
                step(&log,"最终结果 = %s\n",has_ev?ans->exact:num_s);
            }
        }
        if(mask&1){
            p->mark=1;
            if(m==PROB){
                if(strstr(v[0],"expdf")||strstr(v[0],"expcdf")||strstr(v[0],"chi2")){
                    p->xmin=0.0; p->xmax=fmax(12.0,pt[0]*1.6+2.0);
                }else{
                    p->xmin=fmin(-4.0,pt[0]-2.5); p->xmax=fmax(4.0,pt[0]+2.5);
                }
                if(strstr(v[0],"pdf"))p->area=1;
            }else if(fabs(pt[0])>=5){
                p->xmin=pt[0]-6;p->xmax=pt[0]+6;
            }
            curve(p,0,&f,v[0]);
        }
    }else if(m==PLOT||m==SOLVE){
        int k=m==PLOT?3:1;
        NUM(k,p->xmin);NUM(k+1,p->xmax);
        if(!(p->xmin<p->xmax)||!isfinite(p->xmax-p->xmin))FAIL("x 上限应大于下限，且区间长度必须有限。");
        if(m==PLOT){
            for(int i=1;i<=2;i++)if(*v[i]){
                Expr *g=expr_parse(v[i],err);
                if(!g){field=i;goto end;}
                if(expr_vars(g)&~1){expr_free(g);FAIL("曲线只可包含变量 x。");}
                curve(p,i,&g,v[i]);
            }
            CHECKED();
            curve(p,0,&f,v[0]);table(p,out);
        }else{
            CHECKED();
            if(!solve(f,p->xmin,p->xmax,p->roots,MAXROOTS,&p->nroots,err))goto end;
            char *at=out;
            StepLog exl={ans->exact,0,OUTSIZE,0};
            int any_ex=0;
            at+=sprintf(at,"区间内检测到 %d 个实根（数值搜索）",p->nroots);
            step(&exl,"区间内检测到 %d 个实根（精确识别 + 数值校验）",p->nroots);
            for(int i=0;i<p->nroots;i++){
                double rv=p->roots[i];
                double resv=fabs(expr_eval(f,rv,0,0));
                at+=sprintf(at,"\nx%d = %.14g    残差 %.3g",i+1,rv,resv);
                char sym[64]={0}; int is_r=0;
                int verified_ex=0;
                if(exact_recognize_const(rv,sym,sizeof sym,&is_r)){
                    char e2[ERRLEN]; Expr *ce=expr_parse(sym,e2);
                    if(ce){
                        double cv=expr_eval(ce,0,0,0); expr_free(ce);
                        if(isfinite(cv) && fabs(expr_eval(f,cv,0,0))<=1e-12*fmax(1.0,fabs(cv))){
                            verified_ex=1;
                            if(strcmp(sym,"0")!=0 && (strchr(sym,'/') || !is_r)) any_ex=1;
                        }
                    }
                }
                if(verified_ex) step(&exl,"\nx%d = %s    (≈ %.14g)",i+1,sym,rv);
                else step(&exl,"\nx%d = %.14g    残差 %.3g",i+1,rv,resv);
            }
            snprintf(ans->approx,OUTSIZE,"%s",out);
            if(!any_ex) ans->exact[0]=0;
            else snprintf(out,OUTSIZE,"%s",ans->exact);
            curve(p,0,&f,find_equal(v[0])?"左边 - 右边":v[0]);
        }
    }else if(m==POLY){
        if(op==0){NUM(2,pt[0]);p->mark=1;}
        if(op>=2 && !(q=expr_parse(v[1],err))){field=1;goto end;}
        if(validate){
            double coef[65];int deg;
            if(!expr_poly(f,coef,64,&deg,err))goto end;
            if(q && !expr_poly(q,coef,64,&deg,err)){field=1;goto end;}
        }
        CHECKED();
        if(!poly_report_exact(f,q,choice,v[2],pt[0],ans->exact,OUTSIZE,ans->approx,OUTSIZE,err))goto end;
        snprintf(out,OUTSIZE,"%s",ans->exact[0]?ans->exact:ans->approx);
        curve(p,0,&f,v[0]);if(q)curve(p,1,&q,v[1]);
    }else if(m==DIFF||m==ANTI||m==RISCH||m==MIXED){
        char str[RESLEN],temp[ERRLEN];
        unsigned order=1;
        if(m==DIFF&&r->a[1]&&(!natural(v[1],&order)||!order))
            FAIL("阶数应为 1 至 4294967295 的正整数。");
        if(m==MIXED){
            if(!*v[1]||strlen(v[1])>=EXPRLEN||strspn(v[1],"xyz")!=strlen(v[1]))
                FAIL("偏导顺序只能由小写 x、y、z 组成，例如 xxy。");
            for(int i=0;i<3;i++)NUM(i+2,pt[i]);
        }
        CHECKED();
        if(m==ANTI||m==RISCH){
            if(!symbolic_report(f,v[0],op,m==RISCH,out,str,err,&log))goto end;
        }else if(m==MIXED){
            if(!expr_mixed(f,v[1],str,sizeof str,err,&log))goto end;
            snprintf(out,OUTSIZE,"f_%s = %s",v[1],str);
            h=expr_parse(str,temp);
            double val=expr_eval(h,pt[0],pt[1],pt[2]);
            if(isfinite(val)&&isfinite(expr_eval(f,pt[0],pt[1],pt[2]))){
                snprintf(out+strlen(out),OUTSIZE-strlen(out),"\n点值 = %.14g",val);
                step(&log,"在 (%.10g, %.10g, %.10g) 代入导数表达式，得到 %.14g。\n",pt[0],pt[1],pt[2],val);
            }else strcat(out,"\n当前点无法代入，请检查定义域和浮点范围。");
        }else{
            if(!expr_nth(f,op,order,str,sizeof str,err,&log))goto end;
            snprintf(out,OUTSIZE,"%s",str);
        }
        if(*str&&!op&&!(mask&~1)&&m!=MIXED){
            h=expr_parse(str,temp);
            if(h){
                curve(p,0,&f,v[0]);curve(p,1,&h,str);
            }
        }
    }else if(m==PARAM){
        for(int i=0;i<2;i++){
            bounds[i]=expr_parse(v[i+1],err);
            if(!bounds[i]){field=i+1;goto end;}
            if(expr_vars(bounds[i])&(1<<op))FAIL("上下限不能包含当前积分变量。");
        }
        CHECKED();
        step(&log,"将其他变量视为参数，对 %c 从 %s 到 %s 积分。\n被积式 %s\n",'x'+op,v[1],v[2],v[0]);
        if(!expr_layer(f,op,bounds[0],bounds[1],out,OUTSIZE,err,&log))goto end;
        step(&log,"该表达式假设被积函数连续，且原函数在积分区间有效。\n");
        if(!expr_vars(bounds[0])&&!expr_vars(bounds[1])&&expr_as_x(f,op)){
            Integral val;
            if(!integrate(f,1,bounds,1e-9,&val,err))goto end;
            h=expr_parse(out,err);if(!h)goto end;
            double chk=expr_eval(h,0,0,0);
            if(!isfinite(chk)||fabs(chk-val.value)>1e-8*fmax(1,fabs(chk))+5*val.error)
                FAIL("端点结果与数值积分不一致，请检查分支或奇点。");
            step(&log,"数值积分核对  %.14g，端点代入  %.14g。\n",val.value,chk);
        }else if(strlen(out)+128<OUTSIZE){
            strcat(out,"\n条件  参数应使被积函数连续，原函数在整个积分区间成立。");
        }
    }else if(m>=INT1&&m<=INT3){
        int dim=m-INT1+1;
        double tol;
        Integral res;
        if(mask&~((1<<dim)-1))FAIL("被积函数包含未指定的变量。");
        for(int i=0;i<dim*2;i++){
            bounds[i]=expr_parse(v[i+1],err);
            if(!bounds[i]){field=i+1;goto end;}
            if(expr_vars(bounds[i])&~((1<<(i/2))-1))FAIL("积分限只可包含外层变量。");
        }
        NUM(2*dim+1,tol);
        if(tol<1e-12||tol>.1)FAIL("容差应在 1e-12 和 0.1 之间。");
        CHECKED();
        step(&log,"被积函数  %s\n",v[0]);
        for(int i=dim-1;i>=0;i--)step(&log,"  d%c    [%s, %s]\n",'x'+i,v[2*i+1],v[2*i+2]);
        char *numeric=calloc(1,STEPSIZE);
        StepLog nlog={numeric,0,numeric?STEPSIZE:0,0};
        char exact_sym[RESLEN]={0};
        int done=integrate_steps(f,dim,bounds,tol,&res,err,&nlog);
        int has_sym=done && check_layers_exact(f,dim,bounds,v,&res,&log,exact_sym,sizeof exact_sym);
        if(numeric){step(&log,"\n%s",numeric);free(numeric);}
        if(!done)goto end;
        snprintf(ans->approx,OUTSIZE,"%.14g",res.value==0.0?0.0:res.value);
        if(has_sym && exact_sym[0]){
            ExactVal ev;
            char sym_clean[256]={0};
            int is_rat=0, ok_ex=0;
            if(exact_eval_expr(exact_sym,NULL,NULL,NULL,&ev) && ev.ok &&
               fabs(ev.val-res.value)<=5*res.error+1e-9*fmax(1.0,fabs(res.value))){
                snprintf(sym_clean,sizeof sym_clean,"%s",ev.exact);
                is_rat=ev.is_rational;
                ok_ex=1;
            }else if(exact_recognize_const(res.value,sym_clean,sizeof sym_clean,&is_rat)){
                ok_ex=1;
            }
            if(ok_ex && sym_clean[0]){
                snprintf(ans->exact,OUTSIZE,"%s",sym_clean);
                ans->exact_is_irrational=!is_rat;
                if(strcmp(ans->exact,ans->approx)!=0)
                    snprintf(out,OUTSIZE,"积分值 = %.256s\n近似值 ≈ %.64s     估计绝对误差 %.4g     采样次数 %d",ans->exact,ans->approx,res.error,res.evals);
                else
                    snprintf(out,OUTSIZE,"积分值 = %.256s\n估计绝对误差 %.4g     采样次数 %d",ans->exact,res.error,res.evals);
            }else{
                snprintf(out,OUTSIZE,"积分值 ≈ %.14g\n估计绝对误差 %.4g     采样次数 %d",res.value,res.error,res.evals);
            }
        }else{
            snprintf(out,OUTSIZE,"积分值 ≈ %.14g\n估计绝对误差 %.4g     采样次数 %d",res.value,res.error,res.evals);
        }
        if(dim==1){
            double x0=expr_eval(bounds[0],0,0,0),x1=expr_eval(bounds[1],0,0,0);
            if(x0!=x1){p->area=1;p->xmin=fmin(x0,x1);p->xmax=fmax(x0,x1);}
            curve(p,0,&f,v[0]);
        }
    }
    ok=1;
end:
    if(!ok && field>=0){
        char msg[ERRLEN];strcpy(msg,err);
        snprintf(err,ERRLEN,"%s  %.190s",modes[m].labels[field],msg);
    }
    expr_free(f);expr_free(q);expr_free(h);
    for(int i=0;i<6;i++)expr_free((Expr*)bounds[i]);
    return ok;
}
