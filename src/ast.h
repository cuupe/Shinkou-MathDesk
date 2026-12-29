#ifndef MDAST_H
#define MDAST_H
#include "calc.h"
enum Op {
    NUM, X, Y, Z, PICON, ECON, TAU, ICON, ADD, SUB, MUL, DIV, MOD, POWER, NEG, FACT,
    SIN, COS, TAN, COT, ASIN, ACOS, ATAN, SINH, COSH, TANH,
    SQRT, CBRT, EXP, LN, LOG10, LOG2, ABS, SIGN, FLOOR, CEIL, ROUND, DEG, RAD,
    MINIMUM, MAXIMUM, ATAN2, HYPOT, PROB_OP, ERF, ERFC, SINEINT, EIINT, CIINT, ERFI, FRESNEL_S, FRESNEL_C, DILOG, ATANINT, CLAUSEN,
    /* Evaluator-only opcodes. */
    SQUARE, CUBE, NEG_SQUARE, ADD_K, MUL_K, SUB_K, DIV_K, K_SUB, K_DIV
};
typedef struct {
    double val;
    int a,b,c;
    unsigned short depth;
    unsigned char op,mask,nargs;
    char name[32]; /* Probability names or original NUM literals. */
} Node;
typedef struct { double val; int op,idx; } Instr;
struct Expr {
    Node *nodes;
    Instr *code;
    int count,root,ncode;
};

#endif
