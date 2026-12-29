/* Front end shared by Win32, command line and parameter batches. */
#include "risch.h"
#include "work.h"
#include <stdio.h>
#include <ctype.h>
#include <stdlib.h>
#include <string.h>

static void reset(StepLog *log,StepLog old){
    *log=old;if(old.len<old.cap)old.buf[old.len]=0;
}
static int elementary(const Expr *f){
    if(!f)return 0;
    for(int i=1;i<=f->root;i++)
        if(f->nodes[i].op>=ERF&&f->nodes[i].op<=CLAUSEN)return 0;
    return 1;
}
static int verify(const Expr *f,const char *source,int var,const char *str,int strict,
                  int proof,StepLog *log,char *err){
    char local[ERRLEN];Expr *F=expr_symbolic(str,local);
    int check=F?exact_check(f,F,var,log):0;
    expr_free(F);
    if(check<0){
        strcpy(err,"精确回代得到非零余项，已拒绝候选原函数。");return 0;
    }
    if(check==0){
        if(proof)step(log,"已在求解过程中按分解恒等式核验，未能独立完成第二次符号化简。\n");
        else if(strict)return 0;
        else step(log,"精确化简未完成，下方为辅助检查。\n");
    }
    int ok=expr_vars(f)&16?complex_check(source,str,var,log,err):check_primitive(f,var,str,log,err);
    if(!ok&&check==1){
        step(log,"浮点抽查与精确结果不一致，可能涉及消去误差或分支。请核对定义域。\n");
        err[0]=0;
    }else if(!ok)return 0;
    return check==1?2:1;
}
static int by_rules(const Expr *f,int var,int strict,char *str,char *err,StepLog *log){
    StepLog old=*log;
    if(expr_integral(f,var,str,RESLEN,err,log)){
        if(!strict)return 1;
        char local[ERRLEN];Expr *F=expr_symbolic(str,local);
        int ok=elementary(f)&&elementary(F)&&exact_check(f,F,var,NULL)==1;
        expr_free(F);
        if(ok)return 1;
    }
    reset(log,old);str[0]=err[0]=0;return 0;
}
static int reductions(const Expr *f,int var,int strict,char *str,char *err,StepLog *log,int *proof){
    char x[2]={(char)('x'+var),0};int status=0;
    *proof=0;
    int single_var=!(expr_vars(f)&~(1<<var));
    if(single_var){
        QF v=qfparse(f->nodes,f->root,var);
        if(qfok(v)){
            /* Retain real closed forms and their traditional derivations.
               Always run an independent exact check before reporting. */
            StepLog initial=*log;
            if(!strict&&by_rules(f,var,0,str,err,log)){
                char tmp[ERRLEN];
                Expr *F=expr_symbolic(str,tmp);
                int verdict=F?exact_check(f,F,var,NULL):0;
                expr_free(F);
                if(verdict>=0)return 1;
                reset(log,initial);
                step(log,"传统规则产生的表达式未通过精确回代，改用原始字面量上的有理运算。\n");
                str[0]=err[0]=0;
            }
            status=rat_integrate(v,x,str,RESLEN,log);
            if(status==2){
                char compact[RESLEN];
                StepLog old=*log;
                step(log,"\n把代数根的有限和改写为实对数与反正切，再独立验算。\n");
                if(by_rules(f,var,1,compact,err,log)){
                    strcpy(str,compact);return 1;
                }
                reset(log,old);
            }
            if(!status)status=risch_full_integrate(f,var,str,RESLEN,log);
            *proof=status>0;
            return status;
        }
    }
    /* Full general Risch integration engine (transcendental + algebraic + mixed + parametric) */
    status=risch_full_integrate(f,var,str,RESLEN,log);
    if(!status&&single_var){
        status=rde_integrate(f,var,str,RESLEN,log);
        if(!status)status=tower_integrate(f,var,str,RESLEN,log);
        if(!status)status=euler_integrate(f,var,str,RESLEN,log);
        if(!status&&strict)status=weier_integrate(f,var,str,RESLEN,log);
    }
    *proof=status>0;
    return status;
}
#include "substitute.inc"

int symbolic_report(const Expr *f,const char *source,int var,int strict,char *out,char *str,char *err,StepLog *log){
    step(log,"目标  ∫(%s) d%c\n其余变量在积分过程中保持不变。\n\n",source,'x'+var);
    *str=*err=*out=0;
    int proof=0,status=reductions(f,var,strict,str,err,log,&proof);
    if(!status)status=invertible(f,var,str,log);
    if(!status)status=lower_by_parts(f,var,str,log);
    if(status==2){
        snprintf(out,OUTSIZE,"%s + C\n精确有限根和，已按代数恒等式求导核验。",str);
        step(log,"\n原函数  %s\nLog 取局部连续分支。有限根和为精确表达式，不能直接输入绘图框。\n",out);
        *str=0;return 1;
    }
    const char *none="已证明无初等原函数。";
    if(status<0){
        step(log,"\n%s\n",none);
        if(strict){strcpy(out,none);*str=0;return 1;}
        step(log,"继续寻找特殊函数或收敛级数表示。\n");
    }
    if(status<=0){
        int candidate=by_rules(f,var,strict,str,err,log);
        if(!candidate&&!strict&&!status){
            status=weier_integrate(f,var,str,RESLEN,log);
            if(status==2){
                snprintf(out,OUTSIZE,"%s + C\n精确有限根和，已按代数恒等式求导核验。",str);
                step(log,"\n原函数  %s\n",out);
                *str=0;return 1;
            }
            proof=candidate=status==1;
        }
        if(!candidate&&status==0){
            int budget=14;
            candidate=search_nested(f,var,str,0,&budget,log);
            if(!candidate&&elementary(f))candidate=ansatz_integrate(f,var,str,RESLEN,log);
        }
        if(!candidate){
            *str=0;
            if(!strict){
                StepLog old=*log;
                step(log,"未取得闭式，改求包含全部系数定义的收敛级数。\n");
                if(logistic_primitive(f,var,out,OUTSIZE,err,log)||
                    log_primitive(f,var,out,OUTSIZE,err,log)||
                    entire_primitive(f,var,out,OUTSIZE,err,log)){
                    if(status<0&&strlen(out)+64<OUTSIZE)strcat(out,"\n已证明无初等原函数。");
                    *err=0;return 1;
                }
                reset(log,old);
            }
            *err=0;
            strcpy(out,status<0?none:"未判定。当前扩张、系数范围或资源限额不足以得出结论。");
            if(!status)step(log,"有理函数、指数或对数扩张、二次根式、三角代换及构造搜索均未完成证明。\n"
              "这不说明原函数不存在，也不说明原函数一定非初等。\n");
            return 1;
        }
    }
    step(log,"\n原函数  %s + C\n在各连续区间上分别选取积分常数，参数需使分母非零。\n",str);
    if((expr_vars(f)&7)&~(1<<var))step(log,"C 可依赖除 %c 以外的变量。\n",'x'+var);
    int verified=verify(f,source,var,str,strict,proof,log,err);
    if(!verified)return 0;
    snprintf(out,OUTSIZE,"%s + C",str);
    if(status<0)strcat(out,"\n已证明无初等原函数。上式使用特殊函数。");
    else if(strict)strcat(out,verified==2?"\n已求得初等原函数，精确求导验算通过。":"\n已求得初等原函数，分步恒等式核验通过。");
    else if(verified!=2&&!proof)strcat(out,"\n独立符号验算未完成，请查看计算步骤。");
    return 1;
}
