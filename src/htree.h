#ifndef MD_HTREE_H
#define MD_HTREE_H
#include "hp.h"
/* Nodes are in postorder. root=count-1. Leaf op 'n' with owned H constant,
   'x','y','z'. Other ops '+','-','*','/','^', '~' unary minus, 'f' unary with name.
   subtrees without x/y/z are folded on creation. mask is 1,2,4 respectively.
   Numeric literals retain precision. H arguments borrowed. */
typedef struct {char op;char name[12];int a,b,mask;H c;} HNode;
typedef struct {HNode *t;int count;} HTree;
HTree *ht_parse(HP *h,const char *formula);
void ht_free(HTree *t);
H ht_eval(HP *h,const HTree *t,H pt[3]); /* NULL point coordinate = 0 */
H ht_const(HP *h,const char *text);
H ht_diff(HP *h,const HTree *t,H pt[3],const int orders[3],StepLog *log);
H ht_integrate(HP *h,const HTree *t,H pt[3],int var,H lo,H hi,StepLog *log);
#endif
