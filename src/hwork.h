#ifndef MD_HWORK_H
#define MD_HWORK_H
#include "work.h"
#include "htree.h"
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
static inline void herror(HP *h,const char *s){if(!*h->err)snprintf(h->err,ERRLEN,"%s",s);}
static inline void ht_set(H *a,H b){hp_drop(*a);*a=b;}
static inline int cmp_mpd(mpd_t *a,mpd_t *b){uint32_t flags=0;return mpd_qcmp(a,b,&flags);}
static inline void hp_print(HP *h,StepLog *o,H v,int digits)
{
    if(!v||*h->err)return;
    size_t n=(size_t)digits*2+256;
    if(n<20480)n=20480;
    char *s=malloc(n);
    if(!s){herror(h,"内存不足。");return;}
    if(hp_fmt(h,v,digits,s,n))step(o,"%s",s);
    else herror(h,"数值输出超出长度。");
    free(s);
}
static inline int nshow(HP *h){return h->digits>26?26:h->digits;}
static inline int ht_small(H v,int decimals)
{
    return v&&(mpd_iszero(v->r)||mpd_adjexp(v->r)<-decimals)&&
              (mpd_iszero(v->i)||mpd_adjexp(v->i)<-decimals);
}
void hmatrix(HP *h,int op,const char **v,StepLog *o,StepLog *log);
void hmultiple(HP *h,const HTree *tree,int dim,const char **v,StepLog *o,StepLog *log);
void hfields(HP *h,int mode,int op,const char **v,const HTree *t,H p[3],StepLog *o,StepLog *log);
#endif
