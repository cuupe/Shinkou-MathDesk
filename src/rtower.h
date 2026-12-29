#ifndef MD_RTOWER_H
#define MD_RTOWER_H
#include "ast.h"
#include "dfield.h"

/* Result of compiling an Expr AST into an algebraically independent
   differential tower via the Risch Structure Theorem. */
typedef struct {
    DFTower T;
    DFElem integrand;
    int var;                /* 0=x, 1=y, 2=z */
    int input_has_imag;     /* 1 if input AST explicitly contained i */
    int has_algebraic;      /* 1 if input contains non-constant algebraic radicals (sqrt/cbrt/frac pow) */
    int has_unsupported;    /* 1 if input contains non-elementary ops (erf, floor, abs outside ln, etc.) */
    int ok;                 /* 1 iff successfully compiled into purely transcendental tower over C(x) */
} RTBuild;

/* Compile an elementary AST into a minimal independent transcendental tower C(x)(t_1,...,t_n).
   Applies the Risch Structure Theorem at every log/exp adjunction, performs
   base-rooting refinement for rational multiples of exponentials, and factors
   rational log arguments over Q[x]. */
int rt_build_transcendental(RischArena *ar, const Expr *e, int var, RTBuild *out, StepLog *log);

/* Compile TWO elementary ASTs into a SINGLE shared transcendental tower C(x)(t_1,...,t_n). */
int rt_build_pair(RischArena *ar, const Expr *e1, const Expr *e2, int var,
                  RTBuild *out, DFElem *v1, DFElem *v2);

/* Format a DFElem back into a valid MathDesk expression string using generator expr_strs.
   If realify != 0 and T->imag_level > 0, takes the exact symbolic real part, converting
   exp(i*theta) back to cos(theta)/sin(theta). */
int rt_format_elem(const DFTower *T, DFElem a, int realify, char *buf, size_t cap);

/* Format a logarithmic term coeff * ln(arg) in realified or complex form.
   Handles conjugate pairing, atan conversion, and real Rioboo/atan extraction. */
int rt_format_log_term(const DFTower *T, DFElem coeff, DFElem arg, int abslog,
                       int realify, char *buf, size_t cap);

/* Compute the symbolic real and imaginary parts of a DFElem as strings (when T->imag_level > 0).
   Both outputs are guaranteed free of 'i' and exp(i*theta). */
int rt_split_real_imag(const DFTower *T, DFElem a, char *re_buf, size_t re_cap,
                       char *im_buf, size_t im_cap, int *re_zero, int *im_zero);

#endif
