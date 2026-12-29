/* Run each parameter value through the same symbolic engine and verification
   used for a single input. The placeholder t never replaces part of a name. */
#include "work.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
static int replace_t(const char *src,unsigned t,char *dst,size_t size)
{
    size_t used=0;int replaced=0;
    for(size_t i=0;src[i];i++){
        unsigned char ch=(unsigned char)src[i];
        if((ch=='t'||ch=='T')&&(!i||!isalpha((unsigned char)src[i-1]))&&
           !isalpha((unsigned char)src[i+1])){
            if(size-used<12)return -1;
            used+=(size_t)snprintf(dst+used,size-used,"(%u)",t);
            replaced=1;
        }else{
            if(used+1>=size)return -1;
            dst[used++]=(char)ch;
        }
    }
    dst[used]=0;
    return replaced;
}
int has_parameter_t(const char *s)
{
    char temp[EXPRLEN*4];return s&&replace_t(s,1,temp,sizeof temp)==1;
}
static int index_value(const char *s)
{
    if(!s||!*s||strlen(s)>5||s[strspn(s,"0123456789")])return -1;
    return atoi(s);
}
int family_calc(const Request *r,Answer *ans,int validate)
{
    int first=index_value(r->a[1]),last=index_value(r->a[2]);
    char buf[EXPRLEN*4];int solved=0;
    if(first<1||last<first||last-first>=32||!r->a[0]||r->op<0||r->op>2){
        strcpy(ans->err,"请给出正整数起止值，每次最多计算 32 项，最大参数 99999。");return 0;
    }
    StepLog o={ans->out,0,OUTSIZE,0},log={ans->steps,0,STEPSIZE,0};
    step(&o,"∫ (%s) d%c     t = %d … %d\n",r->a[0],'x'+r->op,first,last);
    step(&log,"参数 t 逐个取整数 %d 至 %d。每题的积分常数相互独立。\n",first,last);
    for(int j=first;j<=last;j++){
        int changed=replace_t(r->a[0],(unsigned)j,buf,sizeof buf);
        if(changed!=1){strcpy(ans->err,changed<0?"代入后公式过长。":"公式需要独立的参数 t，例如 1/(1+x^t)。");return 0;}
        Request one={ANTI,r->op,{buf}};
        Answer *a=calloc(1,sizeof *a);
        if(!a){strcpy(ans->err,"内存不足。");return 0;}
        int ok=calculate(&one,a,validate);
        if(validate&&!ok){snprintf(ans->err,ERRLEN,"t=%d  %.210s",j,a->err);discard(a);return 0;}
        step(&o,"\nt = %d\n%s%s\n",j,ok?"":"本项未求出。",ok?a->out:a->err);
        step(&log,"\n────────  t = %d  ────────\n%s\n",j,ok?a->steps:a->err);
        if(ok&&strstr(a->out,"级数"))step(&log,"%s\n",a->out);
        solved+=ok&&strncmp(a->out,"未判定",strlen("未判定"))&&strncmp(a->out,"已证明无",strlen("已证明无"));
        discard(a);
    }
    if(o.full){strcpy(ans->err,"结果过长，请拆分参数区间。");return 0;}
    step(&o,"\n已求得 %d / %d 项。",solved,last-first+1);
    if(!solved)step(&o," 请参阅逐项判定与推导。");
    return 1;
}
