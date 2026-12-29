/* Mathematical Formula Prettifier, 2D Layout AST Builder, LaTeX & Unicode Exporter. */
#include "mathfmt.h"
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

void mtree_init(MTree *t) {
    memset(t, 0, sizeof *t);
    t->cap = 64;
    t->nodes = calloc((size_t)t->cap, sizeof(MNode));
    t->count = 1; /* index 0 reserved as null */
}

void mtree_free(MTree *t) {
    if (!t) return;
    free(t->nodes);
    free(t->extra);
    memset(t, 0, sizeof *t);
}

int mtree_add_node(MTree *t, MNodeKind kind, int a, int b, int c, const char *text) {
    if (!t || !t->nodes) return 0;
    if (t->count >= t->cap) {
        int ncap = t->cap * 2;
        MNode *nn = realloc(t->nodes, (size_t)ncap * sizeof(MNode));
        if (!nn) return 0;
        t->nodes = nn;
        t->cap = ncap;
    }
    int id = t->count++;
    MNode *nd = &t->nodes[id];
    memset(nd, 0, sizeof *nd);
    nd->kind = kind;
    nd->a = a;
    nd->b = b;
    nd->c = c;
    if (text) snprintf(nd->text, sizeof nd->text, "%s", text);
    return id;
}

static int mtree_push_extra(MTree *t, int val) {
    if (t->extra_count >= t->extra_cap) {
        int ncap = t->extra_cap ? t->extra_cap * 2 : 64;
        int *ne = realloc(t->extra, (size_t)ncap * sizeof(int));
        if (!ne) return -1;
        t->extra = ne;
        t->extra_cap = ncap;
    }
    t->extra[t->extra_count] = val;
    return t->extra_count++;
}

/* ==================== Recursive-Descent Parser ==================== */

typedef struct {
    MTree *t;
    const char *s;
    size_t p;
    int err;
} MParser;

static void skip_ws(MParser *mp) {
    while (mp->s[mp->p] && (mp->s[mp->p] == ' ' || mp->s[mp->p] == '\t' ||
                            mp->s[mp->p] == '\r' || mp->s[mp->p] == '\n'))
        mp->p++;
}

static int match_str(MParser *mp, const char *lit) {
    skip_ws(mp);
    size_t n = strlen(lit);
    if (strncmp(mp->s + mp->p, lit, n) == 0) {
        mp->p += n;
        return 1;
    }
    return 0;
}

static int peek_utf8_minus(const char *s, size_t p, size_t *adv) {
    /* ASCII '-' or UTF-8 U+2212 (E2 88 92) */
    if (s[p] == '-') { *adv = 1; return 1; }
    if ((unsigned char)s[p] == 0xE2 && (unsigned char)s[p + 1] == 0x88 && (unsigned char)s[p + 2] == 0x92) {
        *adv = 3; return 1;
    }
    return 0;
}

static int peek_utf8_mul(const char *s, size_t p, size_t *adv) {
    /* ASCII '*', UTF-8 '×' (C3 97), '·' (C2 B7) */
    if (s[p] == '*') { *adv = 1; return 1; }
    if ((unsigned char)s[p] == 0xC3 && (unsigned char)s[p + 1] == 0x97) { *adv = 2; return 1; }
    if ((unsigned char)s[p] == 0xC2 && (unsigned char)s[p + 1] == 0xB7) { *adv = 2; return 1; }
    return 0;
}

static int peek_utf8_div(const char *s, size_t p, size_t *adv) {
    if (s[p] == '/') { *adv = 1; return 1; }
    if ((unsigned char)s[p] == 0xC3 && (unsigned char)s[p + 1] == 0xB7) { *adv = 2; return 1; }
    return 0;
}

static int parse_expr(MParser *mp);
static int parse_add(MParser *mp);

static int is_implicit_mul_start(const char *s, size_t p) {
    unsigned char c = (unsigned char)s[p];
    if (!c) return 0;
    if (c == '(' || isalpha(c)) return 1;
    /* UTF-8 pi (CF 80) or alpha (CE B1) */
    if ((c == 0xCF && (unsigned char)s[p + 1] == 0x80) ||
        (c == 0xCE && (unsigned char)s[p + 1] == 0xB1)) return 1;
    return 0;
}

static int parse_atom(MParser *mp) {
    skip_ws(mp);
    const char *s = mp->s;
    size_t p = mp->p;
    if (!s[p]) { mp->err = 1; return 0; }

    /* Parenthesized group */
    if (s[p] == '(' || s[p] == '[') {
        char close = (s[p] == '(') ? ')' : ']';
        mp->p++;
        int inner = parse_expr(mp);
        skip_ws(mp);
        if (mp->s[mp->p] == close) mp->p++;
        else { mp->err = 1; return 0; }
        return mtree_add_node(mp->t, MN_PAREN, inner, 0, 0, NULL);
    }

    /* Fullwidth parens （ ） */
    if ((unsigned char)s[p] == 0xEF && (unsigned char)s[p + 1] == 0xBC && (unsigned char)s[p + 2] == 0x88) {
        mp->p += 3;
        int inner = parse_expr(mp);
        skip_ws(mp);
        if ((unsigned char)mp->s[mp->p] == 0xEF && (unsigned char)mp->s[mp->p + 1] == 0xBC &&
            (unsigned char)mp->s[mp->p + 2] == 0x89) mp->p += 3;
        else { mp->err = 1; return 0; }
        return mtree_add_node(mp->t, MN_PAREN, inner, 0, 0, NULL);
    }

    /* Absolute value |...| */
    if (s[p] == '|') {
        mp->p++;
        int inner = parse_expr(mp);
        skip_ws(mp);
        if (mp->s[mp->p] == '|') mp->p++;
        else { mp->err = 1; return 0; }
        return mtree_add_node(mp->t, MN_ABS, inner, 0, 0, NULL);
    }

    /* Number literal (supports decimals & scientific notation like 1.2e-5) */
    if (isdigit((unsigned char)s[p]) || (s[p] == '.' && isdigit((unsigned char)s[p + 1]))) {
        size_t start = p;
        while (isdigit((unsigned char)s[p])) p++;
        if (s[p] == '.') { p++; while (isdigit((unsigned char)s[p])) p++; }
        if ((s[p] == 'e' || s[p] == 'E') &&
            (isdigit((unsigned char)s[p + 1]) ||
             ((s[p + 1] == '+' || s[p + 1] == '-') && isdigit((unsigned char)s[p + 2])))) {
            p++;
            if (s[p] == '+' || s[p] == '-') p++;
            while (isdigit((unsigned char)s[p])) p++;
        }
        char buf[64];
        size_t len = p - start;
        if (len >= sizeof buf) len = sizeof buf - 1;
        memcpy(buf, s + start, len);
        buf[len] = 0;
        mp->p = p;
        return mtree_add_node(mp->t, MN_NUM, 0, 0, 0, buf);
    }

    /* UTF-8 π (CF 80), α (CE B1), ∞ (E2 88 9E) */
    if ((unsigned char)s[p] == 0xCF && (unsigned char)s[p + 1] == 0x80) {
        mp->p += 2;
        return mtree_add_node(mp->t, MN_SYM, 0, 0, 0, "pi");
    }
    if ((unsigned char)s[p] == 0xCE && (unsigned char)s[p + 1] == 0xB1) {
        mp->p += 2;
        return mtree_add_node(mp->t, MN_SYM, 0, 0, 0, "alpha");
    }
    if ((unsigned char)s[p] == 0xE2 && (unsigned char)s[p + 1] == 0x88 && (unsigned char)s[p + 2] == 0x9E) {
        mp->p += 3;
        return mtree_add_node(mp->t, MN_SYM, 0, 0, 0, "inf");
    }

    /* Special: RootSum(α | P(α)=0, body) */
    if (strncmp(s + p, "RootSum(", 8) == 0) {
        mp->p += 8;
        skip_ws(mp);
        char vbuf[16] = "alpha";
        if ((unsigned char)mp->s[mp->p] == 0xCE && (unsigned char)mp->s[mp->p + 1] == 0xB1) {
            mp->p += 2;
            strcpy(vbuf, "alpha");
        } else if (isalpha((unsigned char)mp->s[mp->p])) {
            vbuf[0] = mp->s[mp->p++];
            vbuf[1] = 0;
        }
        skip_ws(mp);
        if (mp->s[mp->p] == '|') mp->p++;
        int poly = parse_add(mp);
        skip_ws(mp);
        if (mp->s[mp->p] == '=') {
            mp->p++;
            skip_ws(mp);
            if (mp->s[mp->p] == '0') mp->p++;
        }
        skip_ws(mp);
        if (mp->s[mp->p] == ',') mp->p++;
        int body = parse_add(mp);
        skip_ws(mp);
        if (mp->s[mp->p] == ')') mp->p++;
        else { mp->err = 1; return 0; }
        return mtree_add_node(mp->t, MN_ROOTSUM, poly, body, 0, vbuf);
    }

    /* Identifier / function name */
    if (isalpha((unsigned char)s[p])) {
        size_t start = p;
        while (isalnum((unsigned char)s[p]) || s[p] == '_') p++;
        char id[64];
        size_t len = p - start;
        if (len >= sizeof id) len = sizeof id - 1;
        memcpy(id, s + start, len);
        id[len] = 0;
        char low[64];
        for (size_t i = 0; i <= len; i++) low[i] = (char)tolower((unsigned char)id[i]);
        mp->p = p;

        skip_ws(mp);
        /* Function call? Supports 1, 2, or 3 arguments (e.g. normcdf(x, 0, 1), binompdf(k, n, p)) */
        if (mp->s[mp->p] == '(') {
            mp->p++;
            int arg1 = parse_expr(mp);
            int arg2 = 0, arg3 = 0;
            skip_ws(mp);
            if (mp->s[mp->p] == ',') {
                mp->p++;
                arg2 = parse_expr(mp);
                skip_ws(mp);
                if (mp->s[mp->p] == ',') {
                    mp->p++;
                    arg3 = parse_expr(mp);
                    skip_ws(mp);
                }
            }
            if (mp->s[mp->p] == ')') mp->p++;
            else { mp->err = 1; return 0; }

            if (strcmp(low, "sqrt") == 0 && !arg2) return mtree_add_node(mp->t, MN_SQRT, arg1, 0, 0, NULL);
            if (strcmp(low, "cbrt") == 0 && !arg2) {
                int three = mtree_add_node(mp->t, MN_NUM, 0, 0, 0, "3");
                return mtree_add_node(mp->t, MN_NROOT, arg1, three, 0, NULL);
            }
            if (strcmp(low, "abs") == 0 && !arg2) return mtree_add_node(mp->t, MN_ABS, arg1, 0, 0, NULL);
            if (strcmp(low, "exp") == 0 && !arg2) {
                int ev = mtree_add_node(mp->t, MN_VAR, 0, 0, 0, "e");
                return mtree_add_node(mp->t, MN_POW, ev, arg1, 0, NULL);
            }
            if (strcmp(low, "pow") == 0 && arg2 && !arg3) {
                return mtree_add_node(mp->t, MN_POW, arg1, arg2, 0, NULL);
            }
            /* Canonical textbook function names */
            const char *fname = low;
            if (strcmp(low, "log") == 0) fname = "ln";
            else if (strcmp(low, "asin") == 0) fname = "arcsin";
            else if (strcmp(low, "acos") == 0) fname = "arccos";
            else if (strcmp(low, "atan") == 0) fname = "arctan";
            else if (strcmp(low, "si") == 0) fname = "Si";
            else if (strcmp(low, "ci") == 0) fname = "Ci";
            else if (strcmp(low, "ei") == 0) fname = "Ei";
            else if (strcmp(low, "erfi") == 0) fname = "erfi";
            else if (strcmp(low, "fresnels") == 0) fname = "S";
            else if (strcmp(low, "fresnelc") == 0) fname = "C";
            else if (strcmp(low, "li2") == 0) fname = "Li_2";
            else if (strcmp(low, "ti2") == 0) fname = "Ti_2";
            else if (strcmp(low, "cl2") == 0) fname = "Cl_2";
            else if (strcmp(low, "log10") == 0) fname = "log_10";
            else if (strcmp(low, "log2") == 0) fname = "log_2";
            else if (strcmp(low, "zeta") == 0) fname = "\xCE\xB6";
            return mtree_add_node(mp->t, MN_FUNC, arg1, arg2, arg3, fname);
        }

        /* Constants & symbols */
        if (strcmp(low, "pi") == 0) return mtree_add_node(mp->t, MN_SYM, 0, 0, 0, "pi");
        if (strcmp(low, "tau") == 0) return mtree_add_node(mp->t, MN_SYM, 0, 0, 0, "tau");
        if (strcmp(low, "alpha") == 0) return mtree_add_node(mp->t, MN_SYM, 0, 0, 0, "alpha");
        if (strcmp(low, "inf") == 0) return mtree_add_node(mp->t, MN_SYM, 0, 0, 0, "inf");
        if (strcmp(id, "C") == 0) return mtree_add_node(mp->t, MN_VAR, 0, 0, 0, "C");

        /* Multi-letter implicit product like "xy" -> x * y when all letters are x/y/z/t/i/e */
        if (len > 1 && len <= 4) {
            int all_vars = 1;
            for (size_t i = 0; i < len; i++) {
                char c = id[i];
                if (c != 'x' && c != 'y' && c != 'z' && c != 't' && c != 'i' && c != 'e') all_vars = 0;
            }
            if (all_vars) {
                char ch[2] = {id[0], 0};
                int acc = mtree_add_node(mp->t, MN_VAR, 0, 0, 0, ch);
                for (size_t i = 1; i < len; i++) {
                    ch[0] = id[i];
                    int nxt = mtree_add_node(mp->t, MN_VAR, 0, 0, 0, ch);
                    acc = mtree_add_node(mp->t, MN_MUL, acc, nxt, 0, NULL);
                }
                return acc;
            }
        }
        return mtree_add_node(mp->t, MN_VAR, 0, 0, 0, id);
    }

    mp->err = 1;
    return 0;
}

static int parse_postfix(MParser *mp) {
    int a = parse_atom(mp);
    if (mp->err) return 0;
    for (;;) {
        skip_ws(mp);
        if (mp->s[mp->p] == '!') {
            mp->p++;
            a = mtree_add_node(mp->t, MN_FACT, a, 0, 0, NULL);
        } else break;
    }
    return a;
}

static int parse_unary(MParser *mp);

static int parse_pow(MParser *mp) {
    int base = parse_postfix(mp);
    if (mp->err) return 0;
    skip_ws(mp);
    if (mp->s[mp->p] == '^' || (mp->s[mp->p] == '*' && mp->s[mp->p + 1] == '*')) {
        mp->p += (mp->s[mp->p] == '^') ? 1 : 2;
        int ex = parse_unary(mp);
        if (mp->err) return 0;
        return mtree_add_node(mp->t, MN_POW, base, ex, 0, NULL);
    }
    /* Superscript digits ² (C2 B2), ³ (C2 B3), ⁴ (E2 81 B4) */
    if ((unsigned char)mp->s[mp->p] == 0xC2 && (unsigned char)mp->s[mp->p + 1] == 0xB2) {
        mp->p += 2;
        return mtree_add_node(mp->t, MN_POW, base, mtree_add_node(mp->t, MN_NUM, 0, 0, 0, "2"), 0, NULL);
    }
    if ((unsigned char)mp->s[mp->p] == 0xC2 && (unsigned char)mp->s[mp->p + 1] == 0xB3) {
        mp->p += 2;
        return mtree_add_node(mp->t, MN_POW, base, mtree_add_node(mp->t, MN_NUM, 0, 0, 0, "3"), 0, NULL);
    }
    if ((unsigned char)mp->s[mp->p] == 0xE2 && (unsigned char)mp->s[mp->p + 1] == 0x81 &&
        (unsigned char)mp->s[mp->p + 2] == 0xB4) {
        mp->p += 3;
        return mtree_add_node(mp->t, MN_POW, base, mtree_add_node(mp->t, MN_NUM, 0, 0, 0, "4"), 0, NULL);
    }
    return base;
}

static int parse_unary(MParser *mp) {
    skip_ws(mp);
    size_t adv = 0;
    if (peek_utf8_minus(mp->s, mp->p, &adv)) {
        mp->p += adv;
        int a = parse_unary(mp);
        if (mp->err) return 0;
        return mtree_add_node(mp->t, MN_NEG, a, 0, 0, NULL);
    }
    if (mp->s[mp->p] == '+') {
        mp->p++;
        return parse_unary(mp);
    }
    return parse_pow(mp);
}

static int parse_mul(MParser *mp) {
    int left = parse_unary(mp);
    if (mp->err) return 0;
    for (;;) {
        skip_ws(mp);
        size_t adv = 0;
        if (peek_utf8_mul(mp->s, mp->p, &adv)) {
            mp->p += adv;
            int right = parse_unary(mp);
            if (mp->err) return 0;
            left = mtree_add_node(mp->t, MN_MUL, left, right, 0, NULL);
        } else if (peek_utf8_div(mp->s, mp->p, &adv)) {
            mp->p += adv;
            int right = parse_unary(mp);
            if (mp->err) return 0;
            left = mtree_add_node(mp->t, MN_FRAC, left, right, 0, NULL);
        } else if (is_implicit_mul_start(mp->s, mp->p)) {
            int right = parse_pow(mp);
            if (mp->err) return 0;
            left = mtree_add_node(mp->t, MN_MUL, left, right, 0, NULL);
        } else {
            break;
        }
    }
    return left;
}

static int parse_add(MParser *mp) {
    int left = parse_mul(mp);
    if (mp->err) return 0;
    for (;;) {
        skip_ws(mp);
        size_t adv = 0;
        if (mp->s[mp->p] == '+') {
            mp->p++;
            int right = parse_mul(mp);
            if (mp->err) return 0;
            left = mtree_add_node(mp->t, MN_ADD, left, right, 0, NULL);
        } else if (peek_utf8_minus(mp->s, mp->p, &adv)) {
            mp->p += adv;
            int right = parse_mul(mp);
            if (mp->err) return 0;
            left = mtree_add_node(mp->t, MN_SUB, left, right, 0, NULL);
        } else {
            break;
        }
    }
    return left;
}

static int parse_expr(MParser *mp) {
    int lhs = parse_add(mp);
    if (mp->err) return 0;
    skip_ws(mp);
    if (mp->s[mp->p] == '=') {
        mp->p++;
        int rhs = parse_add(mp);
        if (mp->err) return 0;
        return mtree_add_node(mp->t, MN_EQ, lhs, rhs, 0, "=");
    }
    if (match_str(mp, "≈")) {
        int rhs = parse_add(mp);
        if (mp->err) return 0;
        return mtree_add_node(mp->t, MN_EQ, lhs, rhs, 0, "approx");
    }
    return lhs;
}

/* ==================== Algebraic Prettification Pass ==================== */

static int is_num_str(const MTree *t, int id, const char *val) {
    return id > 0 && t->nodes[id].kind == MN_NUM && strcmp(t->nodes[id].text, val) == 0;
}

static int unwrap_paren(const MTree *t, int id) {
    while (id > 0 && t->nodes[id].kind == MN_PAREN) id = t->nodes[id].a;
    return id;
}

static int prettify(MTree *t, int id) {
    if (id <= 0) return 0;
    MNode nd = t->nodes[id];

    /* Recursively simplify children first */
    int a = prettify(t, nd.a);
    int b = prettify(t, nd.b);
    int c = prettify(t, nd.c);
    t->nodes[id].a = a;
    t->nodes[id].b = b;
    t->nodes[id].c = c;
    nd = t->nodes[id];

    switch (nd.kind) {
    case MN_PAREN: {
        int inner = a;
        if (inner <= 0) return 0;
        MNodeKind k = t->nodes[inner].kind;
        /* Strip redundant parens around atoms, roots, abs, fractions, funcs, parens */
        if (k == MN_NUM || k == MN_VAR || k == MN_SYM || k == MN_SQRT ||
            k == MN_NROOT || k == MN_ABS || k == MN_PAREN || k == MN_FUNC ||
            k == MN_FRAC || k == MN_POW || k == MN_FACT) {
            return inner;
        }
        return id;
    }
    case MN_NEG: {
        int inner = unwrap_paren(t, a);
        if (t->nodes[inner].kind == MN_NEG) return t->nodes[inner].a;
        if (is_num_str(t, inner, "0")) return inner;
        /* -((a)/b) stays -(a/b) cleanly without inner parens */
        t->nodes[id].a = inner;
        return id;
    }
    case MN_ADD: {
        /* a + (-b) -> a - b */
        int ra = a, rb = b;
        int ru = unwrap_paren(t, rb);
        if (t->nodes[ru].kind == MN_NEG) {
            return prettify(t, mtree_add_node(t, MN_SUB, ra, t->nodes[ru].a, 0, NULL));
        }
        /* (-a) + b where a is a simple term -> keep or flip (-x^2 + 1) -> (1 - x^2) */
        int lu = unwrap_paren(t, ra);
        if (t->nodes[lu].kind == MN_NEG && is_num_str(t, unwrap_paren(t, rb), "1")) {
            return mtree_add_node(t, MN_SUB, rb, t->nodes[lu].a, 0, NULL);
        }
        if (is_num_str(t, lu, "0")) return rb;
        if (is_num_str(t, ru, "0")) return ra;
        /* Strip needless outer parens around additive terms */
        if (t->nodes[ra].kind == MN_PAREN && t->nodes[t->nodes[ra].a].kind != MN_NEG) t->nodes[id].a = t->nodes[ra].a;
        if (t->nodes[rb].kind == MN_PAREN && t->nodes[t->nodes[rb].a].kind != MN_NEG) t->nodes[id].b = t->nodes[rb].a;
        return id;
    }
    case MN_SUB: {
        int ru = unwrap_paren(t, b);
        if (t->nodes[ru].kind == MN_NEG) {
            return prettify(t, mtree_add_node(t, MN_ADD, a, t->nodes[ru].a, 0, NULL));
        }
        if (is_num_str(t, ru, "0")) return a;
        if (is_num_str(t, unwrap_paren(t, a), "0")) {
            return prettify(t, mtree_add_node(t, MN_NEG, b, 0, 0, NULL));
        }
        if (t->nodes[a].kind == MN_PAREN && t->nodes[t->nodes[a].a].kind != MN_NEG) t->nodes[id].a = t->nodes[a].a;
        /* Keep parens on RHS of sub only if RHS is ADD or SUB */
        if (t->nodes[b].kind == MN_PAREN) {
            MNodeKind rk = t->nodes[t->nodes[b].a].kind;
            if (rk != MN_ADD && rk != MN_SUB && rk != MN_NEG) t->nodes[id].b = t->nodes[b].a;
        }
        return id;
    }
    case MN_MUL: {
        int lu = unwrap_paren(t, a);
        int ru = unwrap_paren(t, b);
        if (is_num_str(t, lu, "1")) return ru;
        if (is_num_str(t, ru, "1")) return lu;
        if (is_num_str(t, lu, "0")) return lu;
        if (is_num_str(t, ru, "0")) return ru;
        if (t->nodes[lu].kind == MN_NEG) {
            int prod = prettify(t, mtree_add_node(t, MN_MUL, t->nodes[lu].a, b, 0, NULL));
            return prettify(t, mtree_add_node(t, MN_NEG, prod, 0, 0, NULL));
        }
        if (t->nodes[ru].kind == MN_NEG) {
            int prod = prettify(t, mtree_add_node(t, MN_MUL, a, t->nodes[ru].a, 0, NULL));
            return prettify(t, mtree_add_node(t, MN_NEG, prod, 0, 0, NULL));
        }
        /* Strip parens on factors that aren't ADD/SUB */
        if (t->nodes[a].kind == MN_PAREN) {
            MNodeKind lk = t->nodes[t->nodes[a].a].kind;
            if (lk != MN_ADD && lk != MN_SUB) t->nodes[id].a = t->nodes[a].a;
        }
        if (t->nodes[b].kind == MN_PAREN) {
            MNodeKind rk = t->nodes[t->nodes[b].a].kind;
            if (rk != MN_ADD && rk != MN_SUB) t->nodes[id].b = t->nodes[b].a;
        }
        return id;
    }
    case MN_FRAC: {
        /* Fraction bar itself groups numerator & denominator — strip outer parens! */
        int num = unwrap_paren(t, a);
        int den = unwrap_paren(t, b);
        if (is_num_str(t, den, "1")) return num;
        /* Pull unary minus cleanly in front of fraction: (-p)/q -> -(p/q) */
        if (t->nodes[num].kind == MN_NEG) {
            int fr = prettify(t, mtree_add_node(t, MN_FRAC, t->nodes[num].a, den, 0, NULL));
            return prettify(t, mtree_add_node(t, MN_NEG, fr, 0, 0, NULL));
        }
        /* (p/q) / r -> p / (q*r) when q and r are simple (e.g., (20/27)/sqrt(3) -> 20 / (27*sqrt(3))) */
        if (t->nodes[num].kind == MN_FRAC) {
            int p = t->nodes[num].a, q = t->nodes[num].b;
            if (t->nodes[q].kind == MN_NUM && (t->nodes[den].kind == MN_SQRT || t->nodes[den].kind == MN_NUM ||
                                               t->nodes[den].kind == MN_VAR)) {
                int new_den = prettify(t, mtree_add_node(t, MN_MUL, q, den, 0, NULL));
                return prettify(t, mtree_add_node(t, MN_FRAC, p, new_den, 0, NULL));
            }
        }
        t->nodes[id].a = num;
        t->nodes[id].b = den;
        return id;
    }
    case MN_POW: {
        int base = a;
        int ex = unwrap_paren(t, b);
        /* u^1 -> u */
        if (is_num_str(t, ex, "1")) return unwrap_paren(t, base);
        /* u^(1/2) -> sqrt(u), u^(1/n) -> n-th root */
        if (t->nodes[ex].kind == MN_FRAC && is_num_str(t, t->nodes[ex].a, "1")) {
            int rden = unwrap_paren(t, t->nodes[ex].b);
            if (is_num_str(t, rden, "2")) return prettify(t, mtree_add_node(t, MN_SQRT, unwrap_paren(t, base), 0, 0, NULL));
            if (t->nodes[rden].kind == MN_NUM) {
                return prettify(t, mtree_add_node(t, MN_NROOT, unwrap_paren(t, base), rden, 0, NULL));
            }
        }
        /* Strip outer parens on base if base is atom/var/num/sym */
        if (t->nodes[base].kind == MN_PAREN) {
            MNodeKind bk = t->nodes[t->nodes[base].a].kind;
            if (bk == MN_NUM || bk == MN_VAR || bk == MN_SYM) base = t->nodes[base].a;
        }
        t->nodes[id].a = base;
        t->nodes[id].b = ex;
        return id;
    }
    case MN_SQRT: {
        int inner = unwrap_paren(t, a);
        if (is_num_str(t, inner, "1")) return inner;
        if (is_num_str(t, inner, "4")) return mtree_add_node(t, MN_NUM, 0, 0, 0, "2");
        if (t->nodes[inner].kind == MN_FRAC && is_num_str(t, t->nodes[inner].a, "1") &&
            is_num_str(t, t->nodes[inner].b, "4")) {
            return mtree_add_node(t, MN_FRAC,
                                  mtree_add_node(t, MN_NUM, 0, 0, 0, "1"),
                                  mtree_add_node(t, MN_NUM, 0, 0, 0, "2"), 0, NULL);
        }
        t->nodes[id].a = inner;
        return id;
    }
    case MN_NROOT:
    case MN_ABS:
    case MN_FUNC: {
        t->nodes[id].a = unwrap_paren(t, a);
        if (b > 0) t->nodes[id].b = unwrap_paren(t, b);
        if (c > 0) t->nodes[id].c = unwrap_paren(t, c);
        return id;
    }
    default:
        return id;
    }
}

int mtree_parse(MTree *t, const char *src) {
    if (!t || !src) return 0;
    if (!t->nodes) mtree_init(t);
    MParser mp = {t, src, 0, 0};
    int r = parse_expr(&mp);
    skip_ws(&mp);
    if (mp.err || !r || mp.s[mp.p] != 0) return 0;
    t->root = prettify(t, r);
    return t->root > 0;
}

int mtree_parse_matrix(MTree *t, const char *src) {
    if (!t || !src) return 0;
    if (!t->nodes) mtree_init(t);
    /* Split rows by ';' or '\n', columns by whitespace or ',';
       strips optional row brackets [ ... ] and records optional augmented divider '|'. */
    int cells[256];
    int rows = 0, cols = 0, total = 0, aug_col = 0;
    const char *p = src;
    while (*p) {
        while (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n' || *p == ';') p++;
        if (!*p) break;
        const char *row_end = p;
        while (*row_end && *row_end != ';' && *row_end != '\n') row_end++;
        const char *q = p, *re = row_end;
        while (q < re && (*q == ' ' || *q == '\t' || *q == '\r')) q++;
        while (re > q && (re[-1] == ' ' || re[-1] == '\t' || re[-1] == '\r')) re--;
        if (q < re && *q == '[') q++;
        if (re > q && re[-1] == ']') re--;
        int c = 0;
        while (q < re) {
            while (q < re && (*q == ' ' || *q == '\t' || *q == ',' || *q == '\r')) q++;
            if (q >= re) break;
            const char *tok_start = q;
            int depth = 0;
            while (q < re && (depth > 0 || (*q != ' ' && *q != '\t' && *q != ',' && *q != '\r'))) {
                if (*q == '(') depth++;
                else if (*q == ')') depth--;
                q++;
            }
            char tok[64];
            size_t len = (size_t)(q - tok_start);
            if (len == 1 && tok_start[0] == '|') {
                if (rows == 0 && c > 0) aug_col = c;
                continue;
            }
            if (len >= sizeof tok) len = sizeof tok - 1;
            memcpy(tok, tok_start, len);
            tok[len] = 0;
            MParser mp = {t, tok, 0, 0};
            int cell = parse_expr(&mp);
            if (mp.err || !cell) cell = mtree_add_node(t, MN_TEXT, 0, 0, 0, tok);
            else cell = prettify(t, cell);
            if (total >= 256) return 0;
            cells[total++] = cell;
            c++;
        }
        if (c > 0) {
            if (rows == 0) cols = c;
            else if (c != cols) return 0;
            rows++;
        }
        p = *row_end ? row_end + 1 : row_end;
    }
    if (rows == 0 || cols == 0) return 0;
    int off = t->extra_count;
    for (int i = 0; i < total; i++) {
        if (mtree_push_extra(t, cells[i]) < 0) return 0;
    }
    int mat = mtree_add_node(t, MN_MATRIX, aug_col, 0, 0, NULL);
    t->nodes[mat].rows = rows;
    t->nodes[mat].cols = cols;
    t->nodes[mat].child_off = off;
    t->root = mat;
    return 1;
}

int mtree_wrap_integral(MTree *t, int integrand, const char *dvar, int lo, int hi, int rhs, int plus_c) {
    char dv[16];
    snprintf(dv, sizeof dv, "d%s", dvar ? dvar : "x");
    int lhs = mtree_add_node(t, MN_INT, integrand, lo, hi, dv);
    if (!rhs) { t->root = lhs; return lhs; }
    int full_rhs = rhs;
    if (plus_c) {
        int cn = mtree_add_node(t, MN_VAR, 0, 0, 0, "C");
        full_rhs = mtree_add_node(t, MN_ADD, rhs, cn, 0, NULL);
    }
    int eq = mtree_add_node(t, MN_EQ, lhs, full_rhs, 0, "=");
    t->root = eq;
    return eq;
}

int mtree_wrap_deriv(MTree *t, int expr_node, const char *var, const char *order_str, int rhs) {
    int ord = (order_str && order_str[0] && strcmp(order_str, "1") != 0)
              ? mtree_add_node(t, MN_NUM, 0, 0, 0, order_str) : 0;
    int lhs = mtree_add_node(t, MN_DERIV, expr_node, ord, 0, var ? var : "x");
    if (!rhs) { t->root = lhs; return lhs; }
    int eq = mtree_add_node(t, MN_EQ, lhs, rhs, 0, "=");
    t->root = eq;
    return eq;
}

int mtree_wrap_limit(MTree *t, int body, const char *var_dir, int pt, int rhs) {
    int lhs = mtree_add_node(t, MN_LIMIT, body, pt, 0, var_dir ? var_dir : "x");
    if (!rhs) { t->root = lhs; return lhs; }
    int eq = mtree_add_node(t, MN_EQ, lhs, rhs, 0, "=");
    t->root = eq;
    return eq;
}

int mtree_wrap_sum(MTree *t, int body, const char *var, int lo, int hi, int rhs) {
    int lhs = mtree_add_node(t, MN_SUM, body, lo, hi, var ? var : "n");
    if (!rhs) { t->root = lhs; return lhs; }
    int eq = mtree_add_node(t, MN_EQ, lhs, rhs, 0, "=");
    t->root = eq;
    return eq;
}

int mtree_wrap_eq(MTree *t, int lhs, int rhs, int approx) {
    int eq = mtree_add_node(t, MN_EQ, lhs, rhs, 0, approx ? "approx" : "=");
    t->root = eq;
    return eq;
}

/* ==================== LaTeX & Unicode Exporters ==================== */

typedef struct { char *buf; size_t len, cap; int full; } OutBuf;

static void ob_puts(OutBuf *o, const char *s) {
    if (o->full || !s) return;
    size_t n = strlen(s);
    if (o->len + n >= o->cap) { o->full = 1; return; }
    memcpy(o->buf + o->len, s, n);
    o->len += n;
    o->buf[o->len] = 0;
}

static int needs_mul_dot(const MTree *t, int a, int b) {
    MNodeKind ka = t->nodes[a].kind, kb = t->nodes[b].kind;
    if (kb == MN_NUM) return 1;
    if (ka == MN_FRAC && kb == MN_FRAC) return 1;
    if (ka == MN_SQRT && kb == MN_SQRT) return 1;
    if (ka == MN_FUNC && (kb == MN_VAR || kb == MN_NUM || kb == MN_SYM)) return 1;
    return 0;
}

static int func_arg_needs_parens(const MTree *t, int arg) {
    if (arg <= 0) return 1;
    MNodeKind k = t->nodes[arg].kind;
    if (k == MN_ABS) return 0; /* ln|u| never needs extra parens! */
    if (k == MN_VAR || k == MN_SYM || k == MN_NUM) return 0;
    return 1;
}

static void emit_latex(const MTree *t, int id, OutBuf *o) {
    if (id <= 0 || o->full) return;
    const MNode *nd = &t->nodes[id];
    switch (nd->kind) {
    case MN_NUM: case MN_VAR: ob_puts(o, nd->text); break;
    case MN_TEXT: ob_puts(o, "\\text{"); ob_puts(o, nd->text); ob_puts(o, "}"); break;
    case MN_SYM:
        if (strcmp(nd->text, "pi") == 0) ob_puts(o, "\\pi");
        else if (strcmp(nd->text, "tau") == 0) ob_puts(o, "\\tau");
        else if (strcmp(nd->text, "alpha") == 0) ob_puts(o, "\\alpha");
        else if (strcmp(nd->text, "inf") == 0) ob_puts(o, "\\infty");
        else ob_puts(o, nd->text);
        break;
    case MN_NEG:
        ob_puts(o, "-");
        if (t->nodes[nd->a].kind == MN_ADD || t->nodes[nd->a].kind == MN_SUB) {
            ob_puts(o, "\\left("); emit_latex(t, nd->a, o); ob_puts(o, "\\right)");
        } else emit_latex(t, nd->a, o);
        break;
    case MN_ADD:
        emit_latex(t, nd->a, o); ob_puts(o, " + "); emit_latex(t, nd->b, o); break;
    case MN_SUB:
        emit_latex(t, nd->a, o); ob_puts(o, " - ");
        if (t->nodes[nd->b].kind == MN_ADD || t->nodes[nd->b].kind == MN_SUB) {
            ob_puts(o, "\\left("); emit_latex(t, nd->b, o); ob_puts(o, "\\right)");
        } else emit_latex(t, nd->b, o);
        break;
    case MN_MUL: {
        int pa = (t->nodes[nd->a].kind == MN_ADD || t->nodes[nd->a].kind == MN_SUB);
        int pb = (t->nodes[nd->b].kind == MN_ADD || t->nodes[nd->b].kind == MN_SUB);
        if (pa) ob_puts(o, "\\left(");
        emit_latex(t, nd->a, o);
        if (pa) ob_puts(o, "\\right)");
        ob_puts(o, needs_mul_dot(t, nd->a, nd->b) ? " \\cdot " : " ");
        if (pb) ob_puts(o, "\\left(");
        emit_latex(t, nd->b, o);
        if (pb) ob_puts(o, "\\right)");
        break;
    }
    case MN_FRAC:
        ob_puts(o, "\\frac{"); emit_latex(t, nd->a, o); ob_puts(o, "}{"); emit_latex(t, nd->b, o); ob_puts(o, "}");
        break;
    case MN_POW: {
        MNodeKind bk = t->nodes[nd->a].kind;
        int pb = (bk == MN_ADD || bk == MN_SUB || bk == MN_MUL || bk == MN_FRAC ||
                  bk == MN_NEG || bk == MN_POW || bk == MN_FUNC || bk == MN_SQRT || bk == MN_NROOT);
        if (pb) ob_puts(o, "\\left(");
        emit_latex(t, nd->a, o);
        if (pb) ob_puts(o, "\\right)");
        ob_puts(o, "^{"); emit_latex(t, nd->b, o); ob_puts(o, "}");
        break;
    }
    case MN_SQRT:
        ob_puts(o, "\\sqrt{"); emit_latex(t, nd->a, o); ob_puts(o, "}"); break;
    case MN_NROOT:
        ob_puts(o, "\\sqrt["); emit_latex(t, nd->b, o); ob_puts(o, "]{"); emit_latex(t, nd->a, o); ob_puts(o, "}"); break;
    case MN_ABS:
        ob_puts(o, "\\left|"); emit_latex(t, nd->a, o); ob_puts(o, "\\right|"); break;
    case MN_PAREN:
        ob_puts(o, "\\left("); emit_latex(t, nd->a, o); ob_puts(o, "\\right)"); break;
    case MN_FUNC: {
        const char *fn = nd->text;
        if (!strcmp(fn, "sin") || !strcmp(fn, "cos") || !strcmp(fn, "tan") || !strcmp(fn, "cot") ||
            !strcmp(fn, "arcsin") || !strcmp(fn, "arccos") || !strcmp(fn, "arctan") ||
            !strcmp(fn, "sinh") || !strcmp(fn, "cosh") || !strcmp(fn, "tanh") || !strcmp(fn, "ln")) {
            ob_puts(o, "\\"); ob_puts(o, fn);
        } else if (!strcmp(fn, "log_10")) ob_puts(o, "\\log_{10}");
        else if (!strcmp(fn, "log_2")) ob_puts(o, "\\log_{2}");
        else if (!strcmp(fn, "Li_2")) ob_puts(o, "\\operatorname{Li}_{2}");
        else if (!strcmp(fn, "Ti_2")) ob_puts(o, "\\operatorname{Ti}_{2}");
        else if (!strcmp(fn, "Cl_2")) ob_puts(o, "\\operatorname{Cl}_{2}");
        else if (!strcmp(fn, "\xCE\xB6")) ob_puts(o, "\\zeta");
        else { ob_puts(o, "\\operatorname{"); ob_puts(o, fn); ob_puts(o, "}"); }
        if (func_arg_needs_parens(t, nd->a) || nd->b > 0 || nd->c > 0) {
            ob_puts(o, "\\left("); emit_latex(t, nd->a, o);
            if (nd->b > 0) { ob_puts(o, ", "); emit_latex(t, nd->b, o); }
            if (nd->c > 0) { ob_puts(o, ", "); emit_latex(t, nd->c, o); }
            ob_puts(o, "\\right)");
        } else {
            ob_puts(o, " "); emit_latex(t, nd->a, o);
        }
        break;
    }
    case MN_FACT:
        emit_latex(t, nd->a, o); ob_puts(o, "!"); break;
    case MN_EQ:
        emit_latex(t, nd->a, o);
        ob_puts(o, strcmp(nd->text, "approx") == 0 ? " \\approx " : " = ");
        emit_latex(t, nd->b, o);
        break;
    case MN_ROOTSUM:
        ob_puts(o, "\\sum_{\\alpha:\\, "); emit_latex(t, nd->a, o); ob_puts(o, " = 0} ");
        emit_latex(t, nd->b, o);
        break;
    case MN_INT:
        ob_puts(o, "\\int");
        if (nd->b > 0) { ob_puts(o, "_{"); emit_latex(t, nd->b, o); ob_puts(o, "}"); }
        if (nd->c > 0) { ob_puts(o, "^{"); emit_latex(t, nd->c, o); ob_puts(o, "}"); }
        ob_puts(o, " "); emit_latex(t, nd->a, o); ob_puts(o, "\\, "); ob_puts(o, nd->text);
        break;
    case MN_DERIV:
        ob_puts(o, "\\frac{d");
        if (nd->b > 0) { ob_puts(o, "^{"); emit_latex(t, nd->b, o); ob_puts(o, "}"); }
        ob_puts(o, "}{d"); ob_puts(o, nd->text);
        if (nd->b > 0) { ob_puts(o, "^{"); emit_latex(t, nd->b, o); ob_puts(o, "}"); }
        ob_puts(o, "}\\left("); emit_latex(t, nd->a, o); ob_puts(o, "\\right)");
        break;
    case MN_LIMIT: {
        char vn[2] = { nd->text[0] ? nd->text[0] : 'x', 0 };
        ob_puts(o, "\\lim_{"); ob_puts(o, vn); ob_puts(o, " \\to ");
        emit_latex(t, nd->b, o);
        if (nd->text[1] == '+') ob_puts(o, "^{+}");
        else if (nd->text[1] == '-') ob_puts(o, "^{-}");
        ob_puts(o, "} ");
        int wrap = (t->nodes[nd->a].kind == MN_ADD || t->nodes[nd->a].kind == MN_SUB);
        if (wrap) ob_puts(o, "\\left(");
        emit_latex(t, nd->a, o);
        if (wrap) ob_puts(o, "\\right)");
        break;
    }
    case MN_SUM: {
        ob_puts(o, "\\sum_{"); ob_puts(o, nd->text[0] ? nd->text : "n"); ob_puts(o, "=");
        emit_latex(t, nd->b, o); ob_puts(o, "}");
        if (nd->c > 0) { ob_puts(o, "^{"); emit_latex(t, nd->c, o); ob_puts(o, "}"); }
        ob_puts(o, " ");
        int wrap = (t->nodes[nd->a].kind == MN_ADD || t->nodes[nd->a].kind == MN_SUB);
        if (wrap) ob_puts(o, "\\left(");
        emit_latex(t, nd->a, o);
        if (wrap) ob_puts(o, "\\right)");
        break;
    }
    case MN_MATRIX:
        ob_puts(o, "\\begin{pmatrix}");
        for (int r = 0; r < nd->rows; r++) {
            if (r > 0) ob_puts(o, " \\\\ ");
            for (int c = 0; c < nd->cols; c++) {
                if (c > 0) ob_puts(o, " & ");
                emit_latex(t, t->extra[nd->child_off + r * nd->cols + c], o);
            }
        }
        ob_puts(o, "\\end{pmatrix}");
        break;
    default: break;
    }
}

int mtree_to_latex(const MTree *t, int node, char *out, size_t cap) {
    if (!t || !out || cap < 2) return 0;
    if (node <= 0) node = t->root;
    out[0] = 0;
    OutBuf o = {out, 0, cap, 0};
    emit_latex(t, node, &o);
    return !o.full;
}

static void emit_sup_unicode(const char *s, OutBuf *o) {
    for (; *s; s++) {
        switch (*s) {
        case '0': ob_puts(o, "⁰"); break; case '1': ob_puts(o, "¹"); break;
        case '2': ob_puts(o, "²"); break; case '3': ob_puts(o, "³"); break;
        case '4': ob_puts(o, "⁴"); break; case '5': ob_puts(o, "⁵"); break;
        case '6': ob_puts(o, "⁶"); break; case '7': ob_puts(o, "⁷"); break;
        case '8': ob_puts(o, "⁸"); break; case '9': ob_puts(o, "⁹"); break;
        case '-': ob_puts(o, "⁻"); break; case '+': ob_puts(o, "⁺"); break;
        case 'x': ob_puts(o, "ˣ"); break; case 'n': ob_puts(o, "ⁿ"); break;
        default: { char b[2] = {*s, 0}; ob_puts(o, b); break; }
        }
    }
}

static int can_sup_unicode(const MTree *t, int id) {
    if (id <= 0) return 0;
    const MNode *nd = &t->nodes[id];
    if (nd->kind == MN_NUM) {
        for (const char *p = nd->text; *p; p++) if (!isdigit((unsigned char)*p)) return 0;
        return 1;
    }
    if (nd->kind == MN_VAR && (strcmp(nd->text, "x") == 0 || strcmp(nd->text, "n") == 0)) return 1;
    if (nd->kind == MN_NEG && can_sup_unicode(t, nd->a)) return 1;
    return 0;
}

static void emit_unicode(const MTree *t, int id, OutBuf *o) {
    if (id <= 0 || o->full) return;
    const MNode *nd = &t->nodes[id];
    switch (nd->kind) {
    case MN_NUM: case MN_VAR: case MN_TEXT: ob_puts(o, nd->text); break;
    case MN_SYM:
        if (strcmp(nd->text, "pi") == 0) ob_puts(o, "π");
        else if (strcmp(nd->text, "tau") == 0) ob_puts(o, "τ");
        else if (strcmp(nd->text, "alpha") == 0) ob_puts(o, "α");
        else if (strcmp(nd->text, "inf") == 0) ob_puts(o, "∞");
        else ob_puts(o, nd->text);
        break;
    case MN_NEG:
        ob_puts(o, "−");
        if (t->nodes[nd->a].kind == MN_ADD || t->nodes[nd->a].kind == MN_SUB) {
            ob_puts(o, "("); emit_unicode(t, nd->a, o); ob_puts(o, ")");
        } else emit_unicode(t, nd->a, o);
        break;
    case MN_ADD:
        emit_unicode(t, nd->a, o); ob_puts(o, " + "); emit_unicode(t, nd->b, o); break;
    case MN_SUB:
        emit_unicode(t, nd->a, o); ob_puts(o, " − ");
        if (t->nodes[nd->b].kind == MN_ADD || t->nodes[nd->b].kind == MN_SUB) {
            ob_puts(o, "("); emit_unicode(t, nd->b, o); ob_puts(o, ")");
        } else emit_unicode(t, nd->b, o);
        break;
    case MN_MUL: {
        int pa = (t->nodes[nd->a].kind == MN_ADD || t->nodes[nd->a].kind == MN_SUB);
        int pb = (t->nodes[nd->b].kind == MN_ADD || t->nodes[nd->b].kind == MN_SUB);
        if (pa) ob_puts(o, "(");
        emit_unicode(t, nd->a, o);
        if (pa) ob_puts(o, ")");
        if (needs_mul_dot(t, nd->a, nd->b)) ob_puts(o, "·");
        else if (t->nodes[nd->b].kind == MN_FUNC || t->nodes[nd->a].kind == MN_FRAC) ob_puts(o, " ");
        if (pb) ob_puts(o, "(");
        emit_unicode(t, nd->b, o);
        if (pb) ob_puts(o, ")");
        break;
    }
    case MN_FRAC: {
        MNodeKind ka = t->nodes[nd->a].kind, kb = t->nodes[nd->b].kind;
        int pa = (ka == MN_ADD || ka == MN_SUB);
        int pb = (kb == MN_ADD || kb == MN_SUB || kb == MN_MUL || kb == MN_FRAC);
        if (pa) ob_puts(o, "(");
        emit_unicode(t, nd->a, o);
        if (pa) ob_puts(o, ")");
        ob_puts(o, "/");
        if (pb) ob_puts(o, "(");
        emit_unicode(t, nd->b, o);
        if (pb) ob_puts(o, ")");
        break;
    }
    case MN_POW: {
        MNodeKind bk = t->nodes[nd->a].kind;
        int pb = (bk == MN_ADD || bk == MN_SUB || bk == MN_MUL || bk == MN_FRAC ||
                  bk == MN_NEG || bk == MN_POW || bk == MN_FUNC || bk == MN_SQRT || bk == MN_NROOT);
        if (pb) ob_puts(o, "(");
        emit_unicode(t, nd->a, o);
        if (pb) ob_puts(o, ")");
        if (can_sup_unicode(t, nd->b)) {
            if (t->nodes[nd->b].kind == MN_NEG) {
                emit_sup_unicode("-", o);
                emit_sup_unicode(t->nodes[t->nodes[nd->b].a].text, o);
            } else emit_sup_unicode(t->nodes[nd->b].text, o);
        } else {
            ob_puts(o, "^("); emit_unicode(t, nd->b, o); ob_puts(o, ")");
        }
        break;
    }
    case MN_SQRT:
        ob_puts(o, "√("); emit_unicode(t, nd->a, o); ob_puts(o, ")"); break;
    case MN_NROOT:
        if (is_num_str(t, nd->b, "3")) ob_puts(o, "∛(");
        else { ob_puts(o, "√["); emit_unicode(t, nd->b, o); ob_puts(o, "]("); }
        emit_unicode(t, nd->a, o); ob_puts(o, ")");
        break;
    case MN_ABS:
        ob_puts(o, "|"); emit_unicode(t, nd->a, o); ob_puts(o, "|"); break;
    case MN_PAREN:
        ob_puts(o, "("); emit_unicode(t, nd->a, o); ob_puts(o, ")"); break;
    case MN_FUNC:
        ob_puts(o, nd->text);
        if (func_arg_needs_parens(t, nd->a) || nd->b > 0 || nd->c > 0) {
            ob_puts(o, "("); emit_unicode(t, nd->a, o);
            if (nd->b > 0) { ob_puts(o, ", "); emit_unicode(t, nd->b, o); }
            if (nd->c > 0) { ob_puts(o, ", "); emit_unicode(t, nd->c, o); }
            ob_puts(o, ")");
        } else {
            if (t->nodes[nd->a].kind != MN_ABS) ob_puts(o, " ");
            emit_unicode(t, nd->a, o);
        }
        break;
    case MN_FACT: emit_unicode(t, nd->a, o); ob_puts(o, "!"); break;
    case MN_EQ:
        emit_unicode(t, nd->a, o);
        ob_puts(o, strcmp(nd->text, "approx") == 0 ? " ≈ " : " = ");
        emit_unicode(t, nd->b, o);
        break;
    case MN_ROOTSUM:
        ob_puts(o, "∑[α: "); emit_unicode(t, nd->a, o); ob_puts(o, "=0] ");
        emit_unicode(t, nd->b, o);
        break;
    case MN_INT:
        ob_puts(o, "∫ "); emit_unicode(t, nd->a, o); ob_puts(o, " "); ob_puts(o, nd->text);
        break;
    case MN_LIMIT: {
        char vn[2] = { nd->text[0] ? nd->text[0] : 'x', 0 };
        ob_puts(o, "lim["); ob_puts(o, vn); ob_puts(o, "→");
        emit_unicode(t, nd->b, o);
        if (nd->text[1] == '+') ob_puts(o, "⁺");
        else if (nd->text[1] == '-') ob_puts(o, "⁻");
        ob_puts(o, "] ");
        emit_unicode(t, nd->a, o);
        break;
    }
    case MN_SUM:
        ob_puts(o, "∑["); ob_puts(o, nd->text[0] ? nd->text : "n"); ob_puts(o, "=");
        emit_unicode(t, nd->b, o);
        if (nd->c > 0) { ob_puts(o, ".."); emit_unicode(t, nd->c, o); }
        ob_puts(o, "] ");
        emit_unicode(t, nd->a, o);
        break;
    default: break;
    }
}

int mtree_to_unicode(const MTree *t, int node, char *out, size_t cap) {
    if (!t || !out || cap < 2) return 0;
    if (node <= 0) node = t->root;
    out[0] = 0;
    OutBuf o = {out, 0, cap, 0};
    emit_unicode(t, node, &o);
    return !o.full;
}
