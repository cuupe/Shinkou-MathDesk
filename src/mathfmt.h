#ifndef MD_MATHFMT_H
#define MD_MATHFMT_H
#include <stddef.h>

/* 2D Mathematical Expression Tree for textbook typesetting & LaTeX export.
   Supports automatic algebraic prettification (stripping redundant parens,
   cleaning signs, converting exp(u)->e^u, u^(1/n)->n-th root, ln(abs(u))->ln|u|,
   RootSum->Sigma, matrices, integrals, derivatives). */

typedef enum {
    MN_NUM = 0,      /* number literal (upright) */
    MN_VAR,          /* variable / italic constant: x, y, z, e, i, t */
    MN_SYM,          /* upright Greek/special symbol: pi, tau, alpha, inf, C */
    MN_TEXT,         /* upright roman text / operator name */
    MN_NEG,          /* unary minus: -a */
    MN_ADD,          /* a + b */
    MN_SUB,          /* a - b */
    MN_MUL,          /* a * b (implicit or middle-dot rendered) */
    MN_FRAC,         /* stacked vertical fraction a / b */
    MN_POW,          /* superscript base^exp */
    MN_SUBSCRIPT,    /* base_sub */
    MN_SQRT,         /* square root sqrt(a) */
    MN_NROOT,        /* n-th root: a = radicand, b = index */
    MN_ABS,          /* |a| with stretchy bars */
    MN_PAREN,        /* (a) with stretchy parens */
    MN_FUNC,         /* upright function name(a): sin, cos, ln, arcsin, ... */
    MN_FACT,         /* a! */
    MN_EQ,           /* a = b (or a ≈ b when text is "approx") */
    MN_ROOTSUM,      /* sum_{var: poly=0} body: text=var, a=poly, b=body */
    MN_INT,          /* integral: text=var (e.g. "dx"), a=integrand, b=lo (opt), c=hi (opt) */
    MN_DERIV,        /* derivative d^n/dx^n (a): text=var, b=order (opt) */
    MN_LIMIT,        /* limit: text=var+dir ("x", "x+", "x-"), a=body, b=point */
    MN_SUM,          /* summation: text=var ("n"), a=body, b=lo, c=hi */
    MN_MATRIX        /* rows x cols grid of child indices stored in children[] */
} MNodeKind;

typedef struct {
    MNodeKind kind;
    int a, b, c;           /* child node indices (0 = none) */
    int rows, cols;        /* for MN_MATRIX */
    int child_off;         /* offset into MTree.extra[] for MN_MATRIX */
    char text[64];         /* UTF-8 token / symbol / function name */
} MNode;

typedef struct {
    MNode *nodes;
    int count, cap;
    int *extra;
    int extra_count, extra_cap;
    int root;
} MTree;

void mtree_init(MTree *t);
void mtree_free(MTree *t);

/* Parse a raw Shinkou MathDesk formula string (including RootSum, + C, =,
   unicode Greek/operators, scientific notation) into a prettified MTree.
   Returns 1 on success, 0 on parse failure. */
int mtree_parse(MTree *t, const char *src);

/* Parse a multi-line or semicolon-separated matrix text into MN_MATRIX. */
int mtree_parse_matrix(MTree *t, const char *src);

/* Construct textbook wrapper equations in an existing MTree */
int mtree_add_node(MTree *t, MNodeKind kind, int a, int b, int c, const char *text);
int mtree_wrap_integral(MTree *t, int integrand, const char *dvar, int lo, int hi, int rhs, int plus_c);
int mtree_wrap_deriv(MTree *t, int expr_node, const char *var, const char *order_str, int rhs);
int mtree_wrap_limit(MTree *t, int body, const char *var_dir, int pt, int rhs);
int mtree_wrap_sum(MTree *t, int body, const char *var, int lo, int hi, int rhs);
int mtree_wrap_eq(MTree *t, int lhs, int rhs, int approx);

/* Export MTree to clean LaTeX string (for Copy LaTeX button) */
int mtree_to_latex(const MTree *t, int node, char *out, size_t cap);

/* Export MTree to clean human-readable Unicode string (for dropdowns, legends, plain preview) */
int mtree_to_unicode(const MTree *t, int node, char *out, size_t cap);

#endif
