#ifndef MD_EXACT_H
#define MD_EXACT_H
#include "ast.h"
#include <stdint.h>
/* Reduced checked rational. A zero-initialized slot is 0/1. d<0 invalid.
   Overflow, division by zero or unsupported input propagate invalid.
   qzero is false for an invalid fraction. */
typedef struct {int64_t n,d;} Q;
Q qi(int64_t k);
Q qfrac(int64_t n,int64_t d);
Q qadd(Q a,Q b);
Q qsub(Q a,Q b);
Q qneg(Q a);
Q qmul(Q a,Q b);
Q qdiv(Q a,Q b);
Q qpow(Q a,int n);
int qok(Q a);
int qzero(Q a);
int qeq(Q a,Q b);
int qsmall(Q a,int *integer); /* int in [-1000000,1000000] */
Q qliteral(const Node *n); /* op==NUM exact from original token */
Q qnumber(const Node *t,int root); /* constant rational arithmetic */
void qfmt(char *buf,size_t cap,Q a); /* n or n/d */
#define QDEG 48
typedef struct {Q c[QDEG+1];int deg;} QP; /* zero deg=0 and c[0]=zero, invalid deg=-1 */
typedef struct {QP p,d;} QF;
QP qpconst(Q a);
QP qpx(void);
int qpzero(QP a);
QP qpfix(QP a); /* trim/check through deg */
QP qpadd(QP a,QP b);
QP qpsub(QP a,QP b);
QP qpmul(QP a,QP b);
QP qpscale(QP a,Q k);
QP qpdiv(QP a,QP b,QP *remainder); /* NULL remainder requires exact */
QP qpgcd(QP a,QP b); /* monic */
QP qpder(QP a);
QP qppow(QP a,int n);
int qpeq(QP a,QP b);
QF qfnorm(QP p,QP d); /* cancel, denominator monic */
QF qfadd(QF a,QF b);
QF qfsub(QF a,QF b);
QF qfmul(QF a,QF b);
QF qfdiv(QF a,QF b);
QF qfder(QF a);
int qfok(QF r);
QF qfparse(const Node *t,int k,int var);
int qpfmt(char *buf,size_t cap,const char *variable,QP p);
int qffmt(char *buf,size_t cap,const char *variable,QF f);
#endif
