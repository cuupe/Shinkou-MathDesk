/* Shinkou MathDesk — True Direct-on-Formula WYSIWYG 2D Mathematical Editor (Pure C99 Win32 + GDI+).
   No raw string box: edit fractions, powers, roots, absolute values, functions, definite integral
   bounds (∫_a^b f dx), and derivative orders (d^n/dx^n f) directly on the live 2D rendered formula!
   Includes 64-level multi-slot tree Undo/Redo, mouse drag & Shift+Arrow selection with smart
   template wrapping, LaTeX/Unicode paste, full-width Chinese IME, Tab autocomplete chips,
   directional navigation hints, right-click context menu, O(n) layout cache & persistent back-buffer. */
#include "mathedit.h"
#include "mathfmt.h"
#include "mathview.h"
#include "ui_draw.h"
#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <windowsx.h>

#define ME_TIMER_CARET 42
#define ME_UNDO_CAP    64
#define ME_MAX_PATH    32
#define ME_MAX_SUGG    5

typedef enum {
    MI_CHAR = 0,  /* symbol/char: "x", "2", "+", "-", "*", "=", "pi", "e", "i", etc. */
    MI_FRAC,      /* sub[0]=num, sub[1]=den */
    MI_POW,       /* sub[0]=exponent */
    MI_SQRT,      /* sub[0]=radicand */
    MI_NROOT,     /* sub[0]=index, sub[1]=radicand */
    MI_ABS,       /* sub[0]=inner */
    MI_PAREN,     /* sub[0]=inner */
    MI_FUNC       /* text=canonical engine name; sub[0]=arg */
} MItemKind;

typedef struct MSlot MSlot;

typedef struct {
    MItemKind kind;
    char text[64];
    MSlot *sub[2];
    int nsub;
    MBox box;
    float x, y, w, h, baseline;
} MItem;

struct MSlot {
    MItem *items;
    int len, cap;
    MSlot *parent;
    int parent_item;
    int parent_sub;
    MBox box;
    float x, y, w, h, baseline;
    float *caret_x;
    int caret_cap;
};

typedef struct {
    MSlot *root;
    MSlot *aux[2];
    int active_region; /* 0 = root, 1 = aux[0], 2 = aux[1] */
    int path_item[ME_MAX_PATH];
    int path_sub[ME_MAX_PATH];
    int path_len;
    int caret;
} MESnap;

typedef struct {
    const char *trigger;
    const char *label;
    const char *hint;
    MathTplKind tpl;
    const char *arg;
} AutocompleteDef;

static const AutocompleteDef ac_table[] = {
    { "sqrt",      "√□",       "平方根",   MTPL_SQRT,  NULL },
    { "cbrt",      "∛□",       "立方根",   MTPL_CBRT,  NULL },
    { "nroot",     "ⁿ√□",      "n次根",    MTPL_NROOT, NULL },
    { "sin",       "sin",      "正弦",     MTPL_FUNC,  "sin" },
    { "cos",       "cos",      "余弦",     MTPL_FUNC,  "cos" },
    { "tan",       "tan",      "正切",     MTPL_FUNC,  "tan" },
    { "cot",       "cot",      "余切",     MTPL_FUNC,  "cot" },
    { "arcsin",    "arcsin",   "反正弦",   MTPL_FUNC,  "asin" },
    { "arccos",    "arccos",   "反余弦",   MTPL_FUNC,  "acos" },
    { "arctan",    "arctan",   "反正切",   MTPL_FUNC,  "atan" },
    { "asin",      "arcsin",   "反正弦",   MTPL_FUNC,  "asin" },
    { "acos",      "arccos",   "反余弦",   MTPL_FUNC,  "acos" },
    { "atan",      "arctan",   "反正切",   MTPL_FUNC,  "atan" },
    { "atan2",     "atan2",    "二元反正切",MTPL_FUNC, "atan2" },
    { "sinh",      "sinh",     "双曲正弦", MTPL_FUNC,  "sinh" },
    { "cosh",      "cosh",     "双曲余弦", MTPL_FUNC,  "cosh" },
    { "tanh",      "tanh",     "双曲正切", MTPL_FUNC,  "tanh" },
    { "exp",       "eˣ",       "自然指数", MTPL_EXP,   NULL },
    { "ln",        "ln",       "自然对数", MTPL_FUNC,  "ln" },
    { "log",       "ln",       "自然对数", MTPL_FUNC,  "ln" },
    { "log10",     "log₁₀",    "常用对数", MTPL_FUNC,  "log10" },
    { "log2",      "log₂",     "以2为底",  MTPL_FUNC,  "log2" },
    { "abs",       "|x|",      "绝对值",   MTPL_ABS,   NULL },
    { "erf",       "erf",      "误差函数", MTPL_FUNC,  "erf" },
    { "erfc",      "erfc",     "互补误差", MTPL_FUNC,  "erfc" },
    { "erfi",      "erfi",     "虚误差",   MTPL_FUNC,  "erfi" },
    { "ei",        "Ei",       "指数积分", MTPL_FUNC,  "ei" },
    { "si",        "Si",       "正弦积分", MTPL_FUNC,  "si" },
    { "ci",        "Ci",       "余弦积分", MTPL_FUNC,  "ci" },
    { "li2",       "Li₂",      "双对数",   MTPL_FUNC,  "li2" },
    { "ti2",       "Ti₂",      "反正切积", MTPL_FUNC,  "ti2" },
    { "cl2",       "Cl₂",      "克劳森",   MTPL_FUNC,  "cl2" },
    { "fresnels",  "S(x)",     "菲涅耳S",  MTPL_FUNC,  "fresnels" },
    { "fresnelc",  "C(x)",     "菲涅耳C",  MTPL_FUNC,  "fresnelc" },
    { "floor",     "floor",    "向下取整", MTPL_FUNC,  "floor" },
    { "ceil",      "ceil",     "向上取整", MTPL_FUNC,  "ceil" },
    { "round",     "round",    "四舍五入", MTPL_FUNC,  "round" },
    { "sign",      "sign",     "符号函数", MTPL_FUNC,  "sign" },
    { "min",       "min",      "最小值",   MTPL_FUNC,  "min" },
    { "max",       "max",      "最大值",   MTPL_FUNC,  "max" },
    { "hypot",     "hypot",    "斜边长",   MTPL_FUNC,  "hypot" },
    { "comb",      "comb",     "组合数",   MTPL_FUNC,  "comb" },
    { "perm",      "perm",     "排列数",   MTPL_FUNC,  "perm" },
    { "normcdf",   "normcdf",  "正态分布", MTPL_FUNC,  "normcdf" },
    { "normpdf",   "normpdf",  "正态密度", MTPL_FUNC,  "normpdf" },
    { "norminv",   "norminv",  "正态分位", MTPL_FUNC,  "norminv" },
    { "binom",     "binom",    "二项概率", MTPL_FUNC,  "binom" },
    { "poisson",   "poisson",  "泊松概率", MTPL_FUNC,  "poisson" },
    { "pi",        "π",        "圆周率",   MTPL_PI,    NULL },
    { "tau",       "τ",        "2π",       MTPL_TEXT,  "tau" },
    { "inf",       "∞",        "无穷大",   MTPL_TEXT,  "inf" },
    { "rad",       "rad",      "度转弧度", MTPL_FUNC,  "rad" },
    { "deg",       "deg",      "弧度转度", MTPL_FUNC,  "deg" }
};
#define AC_COUNT ((int)(sizeof ac_table / sizeof ac_table[0]))

typedef struct {
    MSlot *root;
    MSlot *aux[2];       /* aux[0] = lower bound or deriv order; aux[1] = upper bound */
    int active_region;   /* 0 = root, 1 = aux[0], 2 = aux[1] */
    MSlot *cur_slot;
    int caret;
    int sel_anchor;      /* -1 = no slot range selection */
    int selected_all;    /* selects active region's top slot */
    int dragging;
    int focused;
    int caret_on;
    int dpi;
    int error_state;
    float scroll_x;
    float last_caret_x;
    float content_total_w;

    MathFrameKind frame_kind;
    char frame_var[32];
    char placeholder[128];
    int notify_suppress;

    /* Autocomplete */
    int ac_matches[ME_MAX_SUGG];
    int ac_count;
    int ac_word_len;
    int ac_sel;
    int ac_dismissed;
    RECT ac_rects[ME_MAX_SUGG];
    int ac_hover;

    /* Inline clear '×' button */
    RECT rc_clear;
    int hover_clear;

    /* Undo / Redo */
    MESnap undo_stack[ME_UNDO_CAP];
    int undo_n;
    MESnap redo_stack[ME_UNDO_CAP];
    int redo_n;

    /* Layout cache + persistent offscreen back-buffer */
    int layout_dirty;
    int cached_h;
    float cached_base_px;
    HDC buf_dc;
    HBITMAP buf_bm;
    HGDIOBJ buf_old;
    int buf_w, buf_h;
} MEState;

static MSlot *region_root(MEState *st, int reg) {
    if (reg == 1) return st->aux[0];
    if (reg == 2) return st->aux[1];
    return st->root;
}

static MSlot *active_root(MEState *st) {
    return region_root(st, st->active_region);
}

/* ==================== Slot Tree Allocation, Cloning & Editing ==================== */

static MSlot *slot_new(MSlot *parent, int parent_item, int parent_sub) {
    MSlot *s = calloc(1, sizeof *s);
    if (!s) return NULL;
    s->parent = parent;
    s->parent_item = parent_item;
    s->parent_sub = parent_sub;
    return s;
}

static void slot_free(MSlot *s) {
    if (!s) return;
    for (int i = 0; i < s->len; i++) {
        for (int k = 0; k < s->items[i].nsub; k++) slot_free(s->items[i].sub[k]);
    }
    free(s->items);
    free(s->caret_x);
    free(s);
}

static MSlot *slot_clone(const MSlot *src, MSlot *parent, int parent_item, int parent_sub) {
    if (!src) return NULL;
    MSlot *dst = slot_new(parent, parent_item, parent_sub);
    if (!dst) return NULL;
    if (src->len > 0) {
        dst->items = calloc((size_t)src->len, sizeof(MItem));
        if (!dst->items) { free(dst); return NULL; }
        dst->cap = src->len;
        dst->len = src->len;
        for (int i = 0; i < src->len; i++) {
            dst->items[i] = src->items[i];
            dst->items[i].sub[0] = NULL;
            dst->items[i].sub[1] = NULL;
            for (int k = 0; k < src->items[i].nsub; k++) {
                dst->items[i].sub[k] = slot_clone(src->items[i].sub[k], dst, i, k);
            }
        }
    }
    return dst;
}

static void slot_relink(MSlot *s) {
    if (!s) return;
    for (int i = 0; i < s->len; i++) {
        for (int k = 0; k < s->items[i].nsub; k++) {
            if (s->items[i].sub[k]) {
                s->items[i].sub[k]->parent = s;
                s->items[i].sub[k]->parent_item = i;
                s->items[i].sub[k]->parent_sub = k;
            }
        }
    }
}

static int slot_insert_item(MSlot *s, int pos, MItem it) {
    if (pos < 0) pos = 0;
    if (pos > s->len) pos = s->len;
    if (s->len >= s->cap) {
        int ncap = s->cap ? s->cap * 2 : 16;
        MItem *ni = realloc(s->items, (size_t)ncap * sizeof(MItem));
        if (!ni) return 0;
        s->items = ni;
        s->cap = ncap;
    }
    if (pos < s->len) memmove(s->items + pos + 1, s->items + pos, (size_t)(s->len - pos) * sizeof(MItem));
    s->items[pos] = it;
    s->len++;
    slot_relink(s);
    return 1;
}

static void slot_remove_item(MSlot *s, int pos, int free_subs) {
    if (pos < 0 || pos >= s->len) return;
    if (free_subs) {
        for (int k = 0; k < s->items[pos].nsub; k++) slot_free(s->items[pos].sub[k]);
    }
    if (pos + 1 < s->len) memmove(s->items + pos, s->items + pos + 1, (size_t)(s->len - pos - 1) * sizeof(MItem));
    s->len--;
    slot_relink(s);
}

static MItem make_char_item(const char *txt) {
    MItem it; memset(&it, 0, sizeof it);
    it.kind = MI_CHAR;
    snprintf(it.text, sizeof it.text, "%s", txt);
    return it;
}

static MItem make_sub_item(MItemKind kind, const char *txt, int nsub, MSlot *parent) {
    MItem it; memset(&it, 0, sizeof it);
    it.kind = kind;
    it.nsub = nsub;
    if (txt) snprintf(it.text, sizeof it.text, "%s", txt);
    for (int k = 0; k < nsub; k++) it.sub[k] = slot_new(parent, 0, k);
    return it;
}

/* ==================== Multi-Slot Undo / Redo Stack ==================== */

static void snap_free(MESnap *sn) {
    slot_free(sn->root); sn->root = NULL;
    slot_free(sn->aux[0]); sn->aux[0] = NULL;
    slot_free(sn->aux[1]); sn->aux[1] = NULL;
    sn->path_len = 0;
    sn->caret = 0;
}

static void clear_stack(MESnap *stk, int *cnt) {
    for (int i = 0; i < *cnt; i++) snap_free(&stk[i]);
    *cnt = 0;
}

static MESnap capture_snap(const MEState *st) {
    MESnap sn; memset(&sn, 0, sizeof sn);
    sn.root = slot_clone(st->root, NULL, 0, 0);
    sn.aux[0] = slot_clone(st->aux[0], NULL, 0, 0);
    sn.aux[1] = slot_clone(st->aux[1], NULL, 0, 0);
    sn.active_region = st->active_region;
    sn.caret = st->caret;
    int rev_item[ME_MAX_PATH], rev_sub[ME_MAX_PATH], n = 0;
    for (const MSlot *s = st->cur_slot; s && s->parent && n < ME_MAX_PATH; s = s->parent) {
        rev_item[n] = s->parent_item;
        rev_sub[n] = s->parent_sub;
        n++;
    }
    sn.path_len = n;
    for (int i = 0; i < n; i++) {
        sn.path_item[i] = rev_item[n - 1 - i];
        sn.path_sub[i] = rev_sub[n - 1 - i];
    }
    return sn;
}

static void restore_snap(MEState *st, MESnap *sn) {
    slot_free(st->root); st->root = sn->root; sn->root = NULL;
    slot_free(st->aux[0]); st->aux[0] = sn->aux[0]; sn->aux[0] = NULL;
    slot_free(st->aux[1]); st->aux[1] = sn->aux[1]; sn->aux[1] = NULL;
    st->active_region = sn->active_region;
    MSlot *s = active_root(st);
    for (int i = 0; i < sn->path_len && s; i++) {
        int pi = sn->path_item[i], ps = sn->path_sub[i];
        if (pi >= 0 && pi < s->len && ps >= 0 && ps < s->items[pi].nsub && s->items[pi].sub[ps]) {
            s = s->items[pi].sub[ps];
        } else break;
    }
    st->cur_slot = s ? s : st->root;
    st->caret = sn->caret;
    if (st->caret < 0) st->caret = 0;
    if (st->caret > st->cur_slot->len) st->caret = st->cur_slot->len;
    st->sel_anchor = -1;
    st->selected_all = 0;
    st->layout_dirty = 1;
}

static void push_undo(MEState *st) {
    clear_stack(st->redo_stack, &st->redo_n);
    if (st->undo_n >= ME_UNDO_CAP) {
        snap_free(&st->undo_stack[0]);
        memmove(&st->undo_stack[0], &st->undo_stack[1], (ME_UNDO_CAP - 1) * sizeof(MESnap));
        st->undo_n = ME_UNDO_CAP - 1;
    }
    st->undo_stack[st->undo_n++] = capture_snap(st);
}

/* ==================== Selection Helpers ==================== */

static int has_range_sel(const MEState *st) {
    return st->sel_anchor >= 0 && st->sel_anchor != st->caret;
}

static void get_sel_range(const MEState *st, int *lo, int *hi) {
    if (st->sel_anchor < st->caret) { *lo = st->sel_anchor; *hi = st->caret; }
    else { *lo = st->caret; *hi = st->sel_anchor; }
    if (*lo < 0) *lo = 0;
    if (*hi > st->cur_slot->len) *hi = st->cur_slot->len;
}

static void clear_selection_state(MEState *st) {
    st->sel_anchor = -1;
    st->selected_all = 0;
}

static int extract_selection_into(MEState *st, MSlot *dst) {
    if (st->selected_all) {
        MSlot *ar = active_root(st);
        int n = ar->len;
        for (int i = 0; i < n; i++) {
            slot_insert_item(dst, dst->len, ar->items[0]);
            slot_remove_item(ar, 0, 0);
        }
        st->cur_slot = ar;
        st->caret = 0;
        clear_selection_state(st);
        slot_relink(dst);
        return n;
    }
    if (has_range_sel(st)) {
        int lo, hi;
        get_sel_range(st, &lo, &hi);
        int n = hi - lo;
        for (int i = 0; i < n; i++) {
            slot_insert_item(dst, dst->len, st->cur_slot->items[lo]);
            slot_remove_item(st->cur_slot, lo, 0);
        }
        st->caret = lo;
        clear_selection_state(st);
        slot_relink(dst);
        return n;
    }
    return 0;
}

static int delete_selection(MEState *st) {
    if (st->selected_all) {
        MSlot **target = st->active_region == 1 ? &st->aux[0] : (st->active_region == 2 ? &st->aux[1] : &st->root);
        slot_free(*target);
        *target = slot_new(NULL, 0, 0);
        st->cur_slot = *target;
        st->caret = 0;
        clear_selection_state(st);
        st->layout_dirty = 1;
        return 1;
    }
    if (has_range_sel(st)) {
        int lo, hi;
        get_sel_range(st, &lo, &hi);
        for (int i = lo; i < hi; i++) slot_remove_item(st->cur_slot, lo, 1);
        st->caret = lo;
        clear_selection_state(st);
        st->layout_dirty = 1;
        return 1;
    }
    return 0;
}

/* ==================== Serialization: Slot Tree -> Engine Expression ==================== */

typedef struct { char *buf; size_t len, cap; int full; } SOut;

static void so_puts(SOut *o, const char *s) {
    if (o->full || !s) return;
    size_t n = strlen(s);
    if (o->len + n >= o->cap) { o->full = 1; return; }
    memcpy(o->buf + o->len, s, n);
    o->len += n;
    o->buf[o->len] = 0;
}

static int item_ends_value(const MItem *it) {
    if (it->kind != MI_CHAR) return 1;
    const char *t = it->text;
    if (isalnum((unsigned char)t[0]) || t[0] == ')' || t[0] == '!') return 1;
    return 0;
}

static int item_starts_value(const MItem *it) {
    if (it->kind == MI_POW) return 0;
    if (it->kind != MI_CHAR) return 1;
    const char *t = it->text;
    if (isalnum((unsigned char)t[0]) || t[0] == '(') return 1;
    return 0;
}

static int slot_is_simple_atom(const MSlot *s) {
    if (!s || s->len <= 0) return 0;
    if (s->len == 1) {
        const MItem *it = &s->items[0];
        if (it->kind == MI_PAREN || it->kind == MI_SQRT || it->kind == MI_ABS || it->kind == MI_FUNC) return 1;
        if (it->kind == MI_CHAR && isalnum((unsigned char)it->text[0])) return 1;
        return 0;
    }
    /* e^(...) serializes as a single exp(...) call */
    if (s->len == 2 && s->items[0].kind == MI_CHAR && strcmp(s->items[0].text, "e") == 0 &&
        s->items[1].kind == MI_POW) return 1;
    /* Pure multi-digit unsigned number like 12 or 3.14 */
    for (int i = 0; i < s->len; i++) {
        if (s->items[i].kind != MI_CHAR) return 0;
        char c = s->items[i].text[0];
        if (s->items[i].text[1] != 0 || (!isdigit((unsigned char)c) && c != '.')) return 0;
    }
    return 1;
}

static void serialize_slot_range(const MSlot *s, int from, int to, SOut *o) {
    if (!s || o->full) return;
    if (from < 0) from = 0;
    if (to > s->len) to = s->len;
    for (int i = from; i < to && !o->full; i++) {
        const MItem *it = &s->items[i];
        if (i > from) {
            const MItem *prev = &s->items[i - 1];
            int need_mul = 0;
            if (item_ends_value(prev) && item_starts_value(it)) {
                int prev_num = (prev->kind == MI_CHAR && (isdigit((unsigned char)prev->text[0]) || prev->text[0] == '.'));
                int cur_num = (it->kind == MI_CHAR && (isdigit((unsigned char)it->text[0]) || it->text[0] == '.'));
                if (!(prev_num && cur_num)) need_mul = 1;
            }
            if (need_mul) so_puts(o, "*");
        }

        if (it->kind == MI_CHAR && strcmp(it->text, "e") == 0 &&
            i + 1 < to && s->items[i + 1].kind == MI_POW) {
            so_puts(o, "exp(");
            serialize_slot_range(s->items[i + 1].sub[0], 0, s->items[i + 1].sub[0]->len, o);
            so_puts(o, ")");
            i++;
            continue;
        }

        switch (it->kind) {
        case MI_CHAR:
            so_puts(o, it->text);
            break;
        case MI_FRAC: {
            int need_outer = 0;
            if (i > from) {
                const MItem *pr = &s->items[i - 1];
                if (!(pr->kind == MI_CHAR && (pr->text[0] == '+' || pr->text[0] == '-' || pr->text[0] == '=' || pr->text[0] == ',')))
                    need_outer = 1;
            }
            if (i + 1 < to) {
                const MItem *nx = &s->items[i + 1];
                if (!(nx->kind == MI_CHAR && (nx->text[0] == '+' || nx->text[0] == '-' || nx->text[0] == '=' || nx->text[0] == ',')))
                    need_outer = 1;
            }
            int np = !slot_is_simple_atom(it->sub[0]);
            int dp = !slot_is_simple_atom(it->sub[1]);
            if (need_outer) so_puts(o, "(");
            if (np) so_puts(o, "(");
            serialize_slot_range(it->sub[0], 0, it->sub[0]->len, o);
            if (np) so_puts(o, ")");
            so_puts(o, "/");
            if (dp) so_puts(o, "(");
            serialize_slot_range(it->sub[1], 0, it->sub[1]->len, o);
            if (dp) so_puts(o, ")");
            if (need_outer) so_puts(o, ")");
            break;
        }
        case MI_POW:
            if (slot_is_simple_atom(it->sub[0])) {
                so_puts(o, "^");
                serialize_slot_range(it->sub[0], 0, it->sub[0]->len, o);
            } else {
                so_puts(o, "^(");
                serialize_slot_range(it->sub[0], 0, it->sub[0]->len, o);
                so_puts(o, ")");
            }
            break;
        case MI_SQRT:
            so_puts(o, "sqrt(");
            serialize_slot_range(it->sub[0], 0, it->sub[0]->len, o);
            so_puts(o, ")");
            break;
        case MI_NROOT: {
            char ibuf[64] = {0};
            SOut io = {ibuf, 0, sizeof ibuf, 0};
            serialize_slot_range(it->sub[0], 0, it->sub[0]->len, &io);
            if (strcmp(ibuf, "3") == 0) {
                so_puts(o, "cbrt(");
                serialize_slot_range(it->sub[1], 0, it->sub[1]->len, o);
                so_puts(o, ")");
            } else {
                so_puts(o, "((");
                serialize_slot_range(it->sub[1], 0, it->sub[1]->len, o);
                so_puts(o, ")^(1/(");
                so_puts(o, ibuf[0] ? ibuf : "2");
                so_puts(o, ")))");
            }
            break;
        }
        case MI_ABS:
            so_puts(o, "abs(");
            serialize_slot_range(it->sub[0], 0, it->sub[0]->len, o);
            so_puts(o, ")");
            break;
        case MI_PAREN:
            so_puts(o, "(");
            serialize_slot_range(it->sub[0], 0, it->sub[0]->len, o);
            so_puts(o, ")");
            break;
        case MI_FUNC:
            so_puts(o, it->text);
            so_puts(o, "(");
            serialize_slot_range(it->sub[0], 0, it->sub[0]->len, o);
            so_puts(o, ")");
            break;
        }
    }
}

static void serialize_slot(const MSlot *s, SOut *o) {
    serialize_slot_range(s, 0, s ? s->len : 0, o);
}

/* ==================== LaTeX & Unicode Smart Normalization ==================== */

static int read_brace_group(const char *p, char *dst, size_t cap, const char **end_out) {
    while (*p == ' ' || *p == '\t') p++;
    if (*p != '{') {
        if (!*p) { dst[0] = 0; *end_out = p; return 0; }
        if (*p == '\\') {
            const char *q = p + 1;
            while (isalpha((unsigned char)*q)) q++;
            size_t n = (size_t)(q - p);
            if (n >= cap) n = cap - 1;
            memcpy(dst, p, n); dst[n] = 0;
            *end_out = q;
            return 1;
        }
        dst[0] = *p; dst[1] = 0;
        *end_out = p + 1;
        return 1;
    }
    p++;
    int depth = 1;
    size_t len = 0;
    while (*p && depth > 0) {
        if (*p == '{') depth++;
        else if (*p == '}') { depth--; if (depth == 0) { p++; break; } }
        if (len + 1 < cap) dst[len++] = *p;
        p++;
    }
    dst[len] = 0;
    *end_out = p;
    return 1;
}

static void normalize_latex_str(const char *src, char *out, size_t cap) {
    if (!src || !out || cap < 4) { if (out && cap) out[0] = 0; return; }
    SOut o = {out, 0, cap, 0};
    out[0] = 0;
    const char *p = src;
    while (*p && !o.full) {
        if (*p == '$') { p++; continue; }
        if ((unsigned char)*p >= 0x80) {
            if (strncmp(p, "\xE2\x88\x92", 3) == 0 || strncmp(p, "\xE2\x80\x93", 3) == 0) { so_puts(&o, "-"); p += 3; continue; }
            if (strncmp(p, "\xC3\x97", 2) == 0 || strncmp(p, "\xC2\xB7", 2) == 0) { so_puts(&o, "*"); p += 2; continue; }
            if (strncmp(p, "\xC3\xB7", 2) == 0) { so_puts(&o, "/"); p += 2; continue; }
            if (strncmp(p, "\xCF\x80", 2) == 0) { so_puts(&o, "pi"); p += 2; continue; }
            if (strncmp(p, "\xCF\x84", 2) == 0) { so_puts(&o, "tau"); p += 2; continue; }
            if (strncmp(p, "\xE2\x88\x9E", 3) == 0) { so_puts(&o, "inf"); p += 3; continue; }
            if (strncmp(p, "\xC2\xB2", 2) == 0) { so_puts(&o, "^2"); p += 2; continue; }
            if (strncmp(p, "\xC2\xB3", 2) == 0) { so_puts(&o, "^3"); p += 2; continue; }
            if (strncmp(p, "\xEF\xBC\x88", 3) == 0) { so_puts(&o, "("); p += 3; continue; }
            if (strncmp(p, "\xEF\xBC\x89", 3) == 0) { so_puts(&o, ")"); p += 3; continue; }
            if (strncmp(p, "\xEF\xBC\x8B", 3) == 0) { so_puts(&o, "+"); p += 3; continue; }
            if (strncmp(p, "\xEF\xBC\x8D", 3) == 0) { so_puts(&o, "-"); p += 3; continue; }
            if (strncmp(p, "\xEF\xBC\x8A", 3) == 0) { so_puts(&o, "*"); p += 3; continue; }
            if (strncmp(p, "\xEF\xBC\x8F", 3) == 0) { so_puts(&o, "/"); p += 3; continue; }
            if (strncmp(p, "\xEF\xBC\x9D", 3) == 0) { so_puts(&o, "="); p += 3; continue; }
            if (strncmp(p, "\xEF\xBC\x8C", 3) == 0) { so_puts(&o, ","); p += 3; continue; }
            if (strncmp(p, "\xEF\xBC\xBE", 3) == 0) { so_puts(&o, "^"); p += 3; continue; }
            if (strncmp(p, "\xE2\x88\x9A", 3) == 0) { so_puts(&o, "sqrt"); p += 3; continue; }
            char ch[2] = {*p++, 0};
            so_puts(&o, ch);
            continue;
        }
        if (*p == '\\') {
            p++;
            if (*p == ',' || *p == ';' || *p == '!' || *p == ' ' || *p == '[' || *p == ']') { p++; continue; }
            if (*p == '{' || *p == '}') { char b[2] = {*p == '{' ? '(' : ')', 0}; so_puts(&o, b); p++; continue; }
            char cmd[32]; int cl = 0;
            while (isalpha((unsigned char)*p) && cl < 30) cmd[cl++] = *p++;
            cmd[cl] = 0;
            if (!strcmp(cmd, "left") || !strcmp(cmd, "right") || !strcmp(cmd, "displaystyle") ||
                !strcmp(cmd, "textstyle") || !strcmp(cmd, "big") || !strcmp(cmd, "Big") ||
                !strcmp(cmd, "bigg") || !strcmp(cmd, "Bigg") || !strcmp(cmd, "mathrm")) continue;
            if (!strcmp(cmd, "frac") || !strcmp(cmd, "dfrac") || !strcmp(cmd, "tfrac")) {
                char num_r[1024] = {0}, den_r[1024] = {0}, num_n[1024] = {0}, den_n[1024] = {0};
                read_brace_group(p, num_r, sizeof num_r, &p);
                read_brace_group(p, den_r, sizeof den_r, &p);
                normalize_latex_str(num_r, num_n, sizeof num_n);
                normalize_latex_str(den_r, den_n, sizeof den_n);
                so_puts(&o, "(("); so_puts(&o, num_n); so_puts(&o, ")/("); so_puts(&o, den_n); so_puts(&o, "))");
                continue;
            }
            if (!strcmp(cmd, "sqrt")) {
                char idx_r[256] = {0}, rad_r[1024] = {0}, idx_n[256] = {0}, rad_n[1024] = {0};
                while (*p == ' ') p++;
                int has_idx = 0;
                if (*p == '[') {
                    p++;
                    size_t il = 0;
                    while (*p && *p != ']') { if (il + 1 < sizeof idx_r) idx_r[il++] = *p; p++; }
                    if (*p == ']') p++;
                    idx_r[il] = 0;
                    has_idx = 1;
                }
                read_brace_group(p, rad_r, sizeof rad_r, &p);
                normalize_latex_str(rad_r, rad_n, sizeof rad_n);
                if (has_idx) {
                    normalize_latex_str(idx_r, idx_n, sizeof idx_n);
                    if (!strcmp(idx_n, "3")) { so_puts(&o, "cbrt("); so_puts(&o, rad_n); so_puts(&o, ")"); }
                    else { so_puts(&o, "(("); so_puts(&o, rad_n); so_puts(&o, ")^(1/("); so_puts(&o, idx_n); so_puts(&o, ")))"); }
                } else {
                    so_puts(&o, "sqrt("); so_puts(&o, rad_n); so_puts(&o, ")");
                }
                continue;
            }
            if (!strcmp(cmd, "cdot") || !strcmp(cmd, "times")) { so_puts(&o, "*"); continue; }
            if (!strcmp(cmd, "div")) { so_puts(&o, "/"); continue; }
            if (!strcmp(cmd, "pi")) { so_puts(&o, "pi"); continue; }
            if (!strcmp(cmd, "tau")) { so_puts(&o, "tau"); continue; }
            if (!strcmp(cmd, "alpha")) { so_puts(&o, "alpha"); continue; }
            if (!strcmp(cmd, "infty")) { so_puts(&o, "inf"); continue; }
            if (!strcmp(cmd, "arcsin")) { so_puts(&o, "asin"); continue; }
            if (!strcmp(cmd, "arccos")) { so_puts(&o, "acos"); continue; }
            if (!strcmp(cmd, "arctan")) { so_puts(&o, "atan"); continue; }
            if (!strcmp(cmd, "operatorname")) {
                char fn[64] = {0};
                read_brace_group(p, fn, sizeof fn, &p);
                so_puts(&o, fn);
                continue;
            }
            if (cl > 0) { so_puts(&o, cmd); continue; }
            continue;
        }
        if (*p == '{') {
            char grp[1024] = {0}, ngrp[1024] = {0};
            read_brace_group(p, grp, sizeof grp, &p);
            normalize_latex_str(grp, ngrp, sizeof ngrp);
            so_puts(&o, "("); so_puts(&o, ngrp); so_puts(&o, ")");
            continue;
        }
        if (*p == '\r' || *p == '\n') { p++; continue; }
        char ch[2] = {*p++, 0};
        so_puts(&o, ch);
    }
}

/* ==================== Deserialization: Engine Expression -> Live 2D Slot Tree ==================== */

static const char *canonical_engine_fn(const char *mfmt_name) {
    if (!strcmp(mfmt_name, "arcsin")) return "asin";
    if (!strcmp(mfmt_name, "arccos")) return "acos";
    if (!strcmp(mfmt_name, "arctan")) return "atan";
    if (!strcmp(mfmt_name, "log_10")) return "log10";
    if (!strcmp(mfmt_name, "log_2"))  return "log2";
    if (!strcmp(mfmt_name, "Li_2"))   return "li2";
    if (!strcmp(mfmt_name, "Ti_2"))   return "ti2";
    if (!strcmp(mfmt_name, "Cl_2"))   return "cl2";
    if (!strcmp(mfmt_name, "Si"))     return "si";
    if (!strcmp(mfmt_name, "Ci"))     return "ci";
    if (!strcmp(mfmt_name, "Ei"))     return "ei";
    if (!strcmp(mfmt_name, "S"))      return "fresnels";
    if (!strcmp(mfmt_name, "C"))      return "fresnelc";
    return mfmt_name;
}

static void append_text_chars(MSlot *s, const char *txt) {
    for (const char *p = txt; *p; p++) {
        char ch[2] = {*p, 0};
        slot_insert_item(s, s->len, make_char_item(ch));
    }
}

static void populate_from_mtree(MSlot *s, const MTree *t, int id) {
    if (!t || id <= 0 || id >= t->count) return;
    const MNode *nd = &t->nodes[id];
    switch (nd->kind) {
    case MN_NUM:
    case MN_VAR:
    case MN_TEXT:
        append_text_chars(s, nd->text);
        break;
    case MN_SYM:
        slot_insert_item(s, s->len, make_char_item(nd->text));
        break;
    case MN_NEG:
        slot_insert_item(s, s->len, make_char_item("-"));
        if (t->nodes[nd->a].kind == MN_ADD || t->nodes[nd->a].kind == MN_SUB) {
            MItem p = make_sub_item(MI_PAREN, NULL, 1, s);
            populate_from_mtree(p.sub[0], t, nd->a);
            slot_insert_item(s, s->len, p);
        } else {
            populate_from_mtree(s, t, nd->a);
        }
        break;
    case MN_ADD:
        populate_from_mtree(s, t, nd->a);
        slot_insert_item(s, s->len, make_char_item("+"));
        populate_from_mtree(s, t, nd->b);
        break;
    case MN_SUB:
        populate_from_mtree(s, t, nd->a);
        slot_insert_item(s, s->len, make_char_item("-"));
        if (t->nodes[nd->b].kind == MN_ADD || t->nodes[nd->b].kind == MN_SUB) {
            MItem p = make_sub_item(MI_PAREN, NULL, 1, s);
            populate_from_mtree(p.sub[0], t, nd->b);
            slot_insert_item(s, s->len, p);
        } else {
            populate_from_mtree(s, t, nd->b);
        }
        break;
    case MN_MUL: {
        int pa = (t->nodes[nd->a].kind == MN_ADD || t->nodes[nd->a].kind == MN_SUB);
        int pb = (t->nodes[nd->b].kind == MN_ADD || t->nodes[nd->b].kind == MN_SUB);
        if (pa) {
            MItem p = make_sub_item(MI_PAREN, NULL, 1, s);
            populate_from_mtree(p.sub[0], t, nd->a);
            slot_insert_item(s, s->len, p);
        } else populate_from_mtree(s, t, nd->a);
        MNodeKind ka = t->nodes[nd->a].kind, kb = t->nodes[nd->b].kind;
        if (kb == MN_NUM || (ka == MN_FRAC && kb == MN_FRAC) || (ka == MN_SQRT && kb == MN_SQRT))
            slot_insert_item(s, s->len, make_char_item("*"));
        if (pb) {
            MItem p = make_sub_item(MI_PAREN, NULL, 1, s);
            populate_from_mtree(p.sub[0], t, nd->b);
            slot_insert_item(s, s->len, p);
        } else populate_from_mtree(s, t, nd->b);
        break;
    }
    case MN_FRAC: {
        MItem fr = make_sub_item(MI_FRAC, NULL, 2, s);
        populate_from_mtree(fr.sub[0], t, nd->a);
        populate_from_mtree(fr.sub[1], t, nd->b);
        slot_insert_item(s, s->len, fr);
        break;
    }
    case MN_POW: {
        MNodeKind bk = t->nodes[nd->a].kind;
        int pb = (bk == MN_ADD || bk == MN_SUB || bk == MN_MUL || bk == MN_FRAC ||
                  bk == MN_NEG || bk == MN_POW || bk == MN_SQRT || bk == MN_NROOT);
        if (pb) {
            MItem p = make_sub_item(MI_PAREN, NULL, 1, s);
            populate_from_mtree(p.sub[0], t, nd->a);
            slot_insert_item(s, s->len, p);
        } else populate_from_mtree(s, t, nd->a);
        MItem pw = make_sub_item(MI_POW, NULL, 1, s);
        populate_from_mtree(pw.sub[0], t, nd->b);
        slot_insert_item(s, s->len, pw);
        break;
    }
    case MN_SQRT: {
        MItem sq = make_sub_item(MI_SQRT, NULL, 1, s);
        populate_from_mtree(sq.sub[0], t, nd->a);
        slot_insert_item(s, s->len, sq);
        break;
    }
    case MN_NROOT: {
        MItem nr = make_sub_item(MI_NROOT, NULL, 2, s);
        populate_from_mtree(nr.sub[0], t, nd->b);
        populate_from_mtree(nr.sub[1], t, nd->a);
        slot_insert_item(s, s->len, nr);
        break;
    }
    case MN_ABS: {
        MItem ab = make_sub_item(MI_ABS, NULL, 1, s);
        populate_from_mtree(ab.sub[0], t, nd->a);
        slot_insert_item(s, s->len, ab);
        break;
    }
    case MN_PAREN: {
        MItem pr = make_sub_item(MI_PAREN, NULL, 1, s);
        populate_from_mtree(pr.sub[0], t, nd->a);
        slot_insert_item(s, s->len, pr);
        break;
    }
    case MN_FUNC: {
        MItem fn = make_sub_item(MI_FUNC, canonical_engine_fn(nd->text), 1, s);
        populate_from_mtree(fn.sub[0], t, nd->a);
        if (nd->b > 0) {
            slot_insert_item(fn.sub[0], fn.sub[0]->len, make_char_item(","));
            populate_from_mtree(fn.sub[0], t, nd->b);
        }
        if (nd->c > 0) {
            slot_insert_item(fn.sub[0], fn.sub[0]->len, make_char_item(","));
            populate_from_mtree(fn.sub[0], t, nd->c);
        }
        slot_insert_item(s, s->len, fn);
        break;
    }
    case MN_FACT:
        populate_from_mtree(s, t, nd->a);
        slot_insert_item(s, s->len, make_char_item("!"));
        break;
    case MN_EQ:
        populate_from_mtree(s, t, nd->a);
        slot_insert_item(s, s->len, make_char_item("="));
        populate_from_mtree(s, t, nd->b);
        break;
    default:
        break;
    }
}

static void populate_slot_from_expr(MSlot *s, const char *expr) {
    if (!expr || !expr[0]) return;
    char norm[4096];
    normalize_latex_str(expr, norm, sizeof norm);
    MTree mt; mtree_init(&mt);
    if (mtree_parse(&mt, norm)) {
        populate_from_mtree(s, &mt, mt.root);
    } else {
        append_text_chars(s, norm);
    }
    mtree_free(&mt);
}

/* ==================== O(n) Cached 2D Measurement & Rendering ==================== */

static HFONT me_font(float px, int italic, int ui) {
    int ipx = (int)(px + 0.5f);
    if (ipx < 10) ipx = 10;
    if (ipx > 54) ipx = 54;
    static struct { int px, it, ui; HFONT f; } fc[48];
    static int fn = 0;
    for (int i = 0; i < fn; i++) if (fc[i].px == ipx && fc[i].it == italic && fc[i].ui == ui) return fc[i].f;
    HFONT f = CreateFontW(-ipx, 0, 0, 0, FW_NORMAL, italic ? TRUE : FALSE, FALSE, FALSE,
                          DEFAULT_CHARSET, OUT_DEFAULT_PRECIS, CLIP_DEFAULT_PRECIS,
                          CLEARTYPE_QUALITY, DEFAULT_PITCH | FF_DONTCARE,
                          ui ? L"Microsoft YaHei UI" : L"Cambria");
    if (fn < 48) { fc[fn].px = ipx; fc[fn].it = italic; fc[fn].ui = ui; fc[fn].f = f; fn++; }
    return f;
}

static MBox me_measure_w(HDC dc, const wchar_t *ws, float px, int italic) {
    HFONT f = me_font(px, italic, 0);
    HGDIOBJ old = SelectObject(dc, f);
    SIZE sz = {0, 0};
    GetTextExtentPoint32W(dc, ws, (int)wcslen(ws), &sz);
    SelectObject(dc, old);
    MBox b = {(float)sz.cx + (italic ? px * 0.07f : 0.0f), px * 0.78f, px * 0.24f};
    return b;
}

static void me_draw_w(HDC dc, const wchar_t *ws, float x, float baseline, float px, int italic, COLORREF col) {
    HFONT f = me_font(px, italic, 0);
    HGDIOBJ old = SelectObject(dc, f);
    UINT old_align = SetTextAlign(dc, TA_BASELINE | TA_LEFT);
    SetBkMode(dc, TRANSPARENT);
    SetTextColor(dc, col);
    TextOutW(dc, (int)(x + 0.5f), (int)(baseline + 0.5f), ws, (int)wcslen(ws));
    SetTextAlign(dc, old_align);
    SelectObject(dc, old);
}

static int is_unary_minus(const MSlot *s, int idx) {
    if (!s || idx == 0) return 1;
    const MItem *prev = &s->items[idx - 1];
    if (prev->kind == MI_CHAR) {
        char c = prev->text[0];
        if (c == '+' || c == '-' || c == '*' || c == '=' || c == ',' || c == '%') return 1;
    }
    return 0;
}

static const wchar_t *me_display_char(const MSlot *s, int idx, const char *txt, int *italic, COLORREF *col) {
    *italic = 0;
    *col = ST_INK;
    if (strcmp(txt, "+") == 0) { *col = ST_INK_SOFT; return L" + "; }
    if (strcmp(txt, "-") == 0) {
        *col = ST_INK_SOFT;
        return is_unary_minus(s, idx) ? L"\u2212" : L" \u2212 ";
    }
    if (strcmp(txt, "*") == 0) { *col = ST_INK_SOFT; return L"\u00B7"; }
    if (strcmp(txt, "=") == 0) { *col = ST_ACCENT_DARK; return L" = "; }
    if (strcmp(txt, ",") == 0) { *col = ST_INK_SOFT; return L", "; }
    if (strcmp(txt, "pi") == 0) return L"\u03C0";
    if (strcmp(txt, "tau") == 0) return L"\u03C4";
    if (strcmp(txt, "alpha") == 0) { *italic = 1; return L"\u03B1"; }
    if (strcmp(txt, "inf") == 0) return L"\u221E";
    if (isalpha((unsigned char)txt[0]) && txt[1] == 0) { *italic = 1; return NULL; }
    return NULL;
}

static const char *me_display_func(const char *fn) {
    if (!strcmp(fn, "asin")) return "arcsin";
    if (!strcmp(fn, "acos")) return "arccos";
    if (!strcmp(fn, "atan")) return "arctan";
    if (!strcmp(fn, "log10")) return "log\xE2\x82\x81\xE2\x82\x80";
    if (!strcmp(fn, "log2")) return "log\xE2\x82\x82";
    if (!strcmp(fn, "li2")) return "Li\xE2\x82\x82";
    if (!strcmp(fn, "ti2")) return "Ti\xE2\x82\x82";
    if (!strcmp(fn, "cl2")) return "Cl\xE2\x82\x82";
    if (!strcmp(fn, "ei")) return "Ei";
    if (!strcmp(fn, "si")) return "Si";
    if (!strcmp(fn, "ci")) return "Ci";
    if (!strcmp(fn, "fresnels")) return "S";
    if (!strcmp(fn, "fresnelc")) return "C";
    return fn;
}

static float me_fmax(float a, float b) { return a > b ? a : b; }
static float me_paren_w(float h) { float w = h * 0.20f; if (w < 5.0f) w = 5.0f; if (w > 12.0f) w = 12.0f; return w + 3.0f; }
static float me_rad_hw(float h) { float w = h * 0.34f; if (w < 10.0f) w = 10.0f; if (w > 20.0f) w = 20.0f; return w; }
static float me_frac_px(float px) { float s = px * 0.84f; return s < 13.0f ? 13.0f : s; }
static float me_pow_px(float px) { float s = px * 0.68f; return s < 11.5f ? 11.5f : s; }

static MBox layout_slot(HDC dc, MSlot *s, float px);

static MBox layout_item(HDC dc, MSlot *parent, int idx, MItem *it, float px, float prev_ascent) {
    float axis = px * 0.30f;
    MBox r = {px * 0.5f, px * 0.72f, px * 0.24f};
    switch (it->kind) {
    case MI_CHAR: {
        int italic = 0; COLORREF col = ST_INK;
        const wchar_t *g = me_display_char(parent, idx, it->text, &italic, &col);
        if (g) { r = me_measure_w(dc, g, px, italic); break; }
        wchar_t wbuf[64];
        if (uid_to_wide_buf(it->text, wbuf, 64) >= 0) r = me_measure_w(dc, wbuf, px, italic);
        break;
    }
    case MI_FRAC: {
        float cpx = me_frac_px(px);
        MBox nb = layout_slot(dc, it->sub[0], cpx);
        MBox db = layout_slot(dc, it->sub[1], cpx);
        float gap = px * 0.17f, pad = px * 0.26f;
        r.w = me_fmax(nb.w, db.w) + pad * 2.0f;
        r.ascent = axis + gap + nb.ascent + nb.descent;
        r.descent = me_fmax(px * 0.26f, db.ascent + db.descent + gap - axis);
        break;
    }
    case MI_POW: {
        float spx = me_pow_px(px);
        MBox eb = layout_slot(dc, it->sub[0], spx);
        float lift = me_fmax(prev_ascent * 0.46f, px * 0.42f);
        r.w = eb.w + 2.0f;
        r.ascent = me_fmax(px * 0.74f, lift + eb.ascent);
        r.descent = px * 0.22f;
        break;
    }
    case MI_SQRT:
    case MI_NROOT: {
        MBox ib = layout_slot(dc, it->sub[it->kind == MI_SQRT ? 0 : 1], px);
        float top_pad = px * 0.19f;
        float h = ib.ascent + ib.descent + top_pad;
        float hw = me_rad_hw(h);
        float idx_extra = 0.0f;
        if (it->kind == MI_NROOT) {
            MBox nb = layout_slot(dc, it->sub[0], me_pow_px(px) * 0.90f);
            idx_extra = me_fmax(0.0f, nb.w - hw * 0.32f);
        }
        r.w = idx_extra + hw + ib.w + 5.5f;
        r.ascent = ib.ascent + top_pad;
        r.descent = ib.descent + 1.5f;
        break;
    }
    case MI_ABS: {
        MBox ib = layout_slot(dc, it->sub[0], px);
        float pad = px * 0.25f;
        r.w = ib.w + pad * 2.0f;
        r.ascent = ib.ascent + 1.0f;
        r.descent = ib.descent + 1.0f;
        break;
    }
    case MI_PAREN: {
        MBox ib = layout_slot(dc, it->sub[0], px);
        float pw = me_paren_w(ib.ascent + ib.descent);
        r.w = ib.w + 2.0f * pw + 2.5f;
        r.ascent = ib.ascent + 1.0f;
        r.descent = ib.descent + 1.0f;
        break;
    }
    case MI_FUNC: {
        wchar_t wbuf[64];
        MBox fb = {px, px * 0.72f, px * 0.24f};
        if (uid_to_wide_buf(me_display_func(it->text), wbuf, 64) >= 0) fb = me_measure_w(dc, wbuf, px, 0);
        MBox ab = layout_slot(dc, it->sub[0], px);
        float pw = me_paren_w(ab.ascent + ab.descent);
        r.w = fb.w + px * 0.06f + ab.w + 2.0f * pw + 2.5f;
        r.ascent = me_fmax(fb.ascent, ab.ascent + 1.0f);
        r.descent = me_fmax(fb.descent, ab.descent + 1.0f);
        break;
    }
    }
    it->box = r;
    return r;
}

static MBox layout_slot(HDC dc, MSlot *s, float px) {
    if (!s) return (MBox){px * 0.68f, px * 0.72f, px * 0.24f};
    if (s->len == 0) {
        MBox b = {px * 0.74f, px * 0.72f, px * 0.24f};
        s->box = b;
        return b;
    }
    MBox acc = {0.0f, px * 0.72f, px * 0.24f};
    float prev_asc = px * 0.72f;
    for (int i = 0; i < s->len; i++) {
        MBox ib = layout_item(dc, s, i, &s->items[i], px, prev_asc);
        acc.w += ib.w + (i > 0 && s->items[i].kind != MI_POW ? 1.0f : 0.0f);
        acc.ascent = me_fmax(acc.ascent, ib.ascent);
        acc.descent = me_fmax(acc.descent, ib.descent);
        if (s->items[i].kind != MI_POW) prev_asc = ib.ascent;
    }
    s->box = acc;
    return acc;
}

static void draw_slot(HDC dc, MEState *st, MSlot *s, float x, float baseline, float px, int show_box_when_empty);

static int is_active_parent_item(const MEState *st, const MItem *it) {
    if (!st->focused || !st->cur_slot) return 0;
    for (int k = 0; k < it->nsub; k++) if (it->sub[k] == st->cur_slot) return 1;
    return 0;
}

static void draw_item(HDC dc, MEState *st, MSlot *parent, int idx, MItem *it, float x, float baseline, float px, float prev_asc) {
    float axis = px * 0.30f;
    float thick = px * 0.068f;
    if (thick < 1.2f) thick = 1.2f;
    MBox mb = it->box;
    it->x = x; it->y = baseline - mb.ascent; it->w = mb.w; it->h = mb.ascent + mb.descent; it->baseline = baseline;

    COLORREF delim_col = is_active_parent_item(st, it) ? ST_ACCENT : ST_INK;

    switch (it->kind) {
    case MI_CHAR: {
        int italic = 0; COLORREF col = ST_INK;
        const wchar_t *g = me_display_char(parent, idx, it->text, &italic, &col);
        if (g) me_draw_w(dc, g, x, baseline, px, italic, col);
        else {
            wchar_t wbuf[64];
            if (uid_to_wide_buf(it->text, wbuf, 64) >= 0) me_draw_w(dc, wbuf, x, baseline, px, italic, col);
        }
        break;
    }
    case MI_FRAC: {
        float cpx = me_frac_px(px);
        MBox nb = it->sub[0]->box;
        MBox db = it->sub[1]->box;
        float gap = px * 0.17f, pad = px * 0.26f;
        float bar_y = baseline - axis;
        draw_slot(dc, st, it->sub[0], x + (mb.w - nb.w) * 0.5f, bar_y - gap - nb.descent, cpx, 1);
        uid_line(dc, x + pad * 0.38f, bar_y, x + mb.w - pad * 0.38f, bar_y, RGB_TO_ARGB(delim_col), thick);
        draw_slot(dc, st, it->sub[1], x + (mb.w - db.w) * 0.5f, bar_y + gap + db.ascent, cpx, 1);
        break;
    }
    case MI_POW: {
        float spx = me_pow_px(px);
        float lift = me_fmax(prev_asc * 0.46f, px * 0.42f);
        draw_slot(dc, st, it->sub[0], x + 1.0f, baseline - lift, spx, 1);
        break;
    }
    case MI_SQRT:
    case MI_NROOT: {
        MSlot *rad = it->sub[it->kind == MI_SQRT ? 0 : 1];
        MBox ib = rad->box;
        float top_pad = px * 0.19f;
        float top = baseline - ib.ascent - top_pad;
        float h = ib.ascent + ib.descent + top_pad;
        float hw = me_rad_hw(h);
        float idx_extra = 0.0f;
        if (it->kind == MI_NROOT) {
            float ipx = me_pow_px(px) * 0.90f;
            MBox nb = it->sub[0]->box;
            idx_extra = me_fmax(0.0f, nb.w - hw * 0.32f);
            draw_slot(dc, st, it->sub[0], x + idx_extra + hw * 0.32f - nb.w, top + h * 0.46f, ipx, 1);
        }
        math_draw_radical(dc, x + idx_extra, top, ib.w, h, delim_col, thick * 1.05f);
        draw_slot(dc, st, rad, x + idx_extra + hw + 1.5f, baseline, px, 1);
        break;
    }
    case MI_ABS: {
        MBox ib = it->sub[0]->box;
        float pad = px * 0.25f;
        uid_line(dc, x + pad * 0.5f, baseline - ib.ascent, x + pad * 0.5f, baseline + ib.descent, RGB_TO_ARGB(delim_col), thick);
        draw_slot(dc, st, it->sub[0], x + pad, baseline, px, 1);
        uid_line(dc, x + pad + ib.w + pad * 0.5f, baseline - ib.ascent, x + pad + ib.w + pad * 0.5f, baseline + ib.descent,
                 RGB_TO_ARGB(delim_col), thick);
        break;
    }
    case MI_PAREN: {
        MBox ib = it->sub[0]->box;
        float h = ib.ascent + ib.descent, pw = me_paren_w(h);
        math_draw_paren(dc, x, baseline - ib.ascent, h, 0, delim_col, thick);
        draw_slot(dc, st, it->sub[0], x + pw, baseline, px, 1);
        math_draw_paren(dc, x + pw + ib.w + 2.5f, baseline - ib.ascent, h, 1, delim_col, thick);
        break;
    }
    case MI_FUNC: {
        wchar_t wbuf[64];
        MBox fb = {px, px * 0.72f, px * 0.24f};
        if (uid_to_wide_buf(me_display_func(it->text), wbuf, 64) >= 0) {
            fb = me_measure_w(dc, wbuf, px, 0);
            me_draw_w(dc, wbuf, x, baseline, px, 0, ST_INK);
        }
        MBox ab = it->sub[0]->box;
        float h = ab.ascent + ab.descent, pw = me_paren_w(h);
        float ax = x + fb.w + px * 0.06f;
        math_draw_paren(dc, ax, baseline - ab.ascent, h, 0, delim_col, thick);
        draw_slot(dc, st, it->sub[0], ax + pw, baseline, px, 1);
        math_draw_paren(dc, ax + pw + ab.w + 2.5f, baseline - ab.ascent, h, 1, delim_col, thick);
        break;
    }
    }
}

static void draw_slot(HDC dc, MEState *st, MSlot *s, float x, float baseline, float px, int show_box_when_empty) {
    const UITheme *th = uid_theme();
    MBox sb = s->box;
    s->x = x; s->y = baseline - sb.ascent; s->w = sb.w; s->h = sb.ascent + sb.descent; s->baseline = baseline;
    if (s->len + 1 > s->caret_cap) {
        int nc = s->len + 16;
        float *cx = realloc(s->caret_x, (size_t)nc * sizeof(float));
        if (cx) { s->caret_x = cx; s->caret_cap = nc; }
    }

    int is_active = (st->focused && st->cur_slot == s);
    int is_top_root = (s == st->root);

    if (s->len == 0) {
        if (show_box_when_empty) {
            unsigned int fill_c = is_active ? th->slot_active_bg : th->slot_empty_bg;
            unsigned int brd_c = is_active ? RGB_TO_ARGB(ST_ACCENT) : RGB_ALPHA(ST_BORDER_HI, 220);
            uid_fill_round(dc, x + 1.0f, baseline - px * 0.68f, sb.w - 2.0f, px * 0.88f, 4.0f, fill_c);
            uid_stroke_round_dash(dc, x + 1.0f, baseline - px * 0.68f, sb.w - 2.0f, px * 0.88f, 4.0f, brd_c, is_active ? 1.35f : 1.0f);
        }
        if (s->caret_x) s->caret_x[0] = x + (show_box_when_empty ? sb.w * 0.5f : 2.0f);
    } else {
        float cx = x;
        for (int i = 0; i < s->len; i++) {
            if (i > 0 && s->items[i].kind != MI_POW) cx += 1.0f;
            if (s->caret_x) s->caret_x[i] = cx;
            cx += s->items[i].box.w;
        }
        if (s->caret_x) s->caret_x[s->len] = cx;

        /* Subtle backdrop on active nested slot or active bound/order slot */
        if (!is_top_root && is_active) {
            uid_fill_round(dc, x - 3.0f, s->y - 1.5f, s->w + 6.0f, s->h + 3.0f, 5.0f, th->slot_active_fill);
            if (s == st->aux[0] || s == st->aux[1]) {
                uid_stroke_round(dc, x - 3.0f, s->y - 1.5f, s->w + 6.0f, s->h + 3.0f, 5.0f, RGB_TO_ARGB(ST_ACCENT), 1.2f);
            }
        } else if (s == st->aux[0] || s == st->aux[1]) {
            /* Subtle clickable dashed pill cue on integral bounds / derivative order */
            uid_fill_round(dc, x - 3.0f, s->y - 1.0f, s->w + 6.0f, s->h + 2.0f, 4.0f, RGB_ALPHA(ST_ACCENT, 20));
            uid_stroke_round_dash(dc, x - 3.0f, s->y - 1.0f, s->w + 6.0f, s->h + 2.0f, 4.0f, RGB_ALPHA(ST_ACCENT, 105), 0.95f);
        }

        /* Whole-region selection highlight */
        if (st->selected_all && s == active_root(st)) {
            uid_fill_round(dc, x - 3.0f, s->y - 2.0f, s->w + 6.0f, s->h + 4.0f, 5.0f, th->sel_bg);
        }
        /* Contiguous range selection highlight */
        if (st->cur_slot == s && has_range_sel(st) && s->caret_x) {
            int lo, hi;
            get_sel_range(st, &lo, &hi);
            float sx0 = s->caret_x[lo], sx1 = s->caret_x[hi];
            if (sx1 > sx0) {
                uid_fill_round(dc, sx0 - 1.5f, s->y - 1.5f, (sx1 - sx0) + 3.0f, s->h + 3.0f, 4.0f, th->sel_bg);
            }
        }

        float prev_asc = px * 0.72f;
        for (int i = 0; i < s->len; i++) {
            float ix = s->caret_x ? s->caret_x[i] : x;
            draw_item(dc, st, s, i, &s->items[i], ix, baseline, px, prev_asc);
            if (s->items[i].kind != MI_POW) prev_asc = s->items[i].box.ascent;
        }
    }

    if (st->cur_slot == s) {
        int ci = st->caret;
        if (ci < 0) ci = 0;
        if (ci > s->len) ci = s->len;
        float caretx = s->caret_x ? s->caret_x[ci] : x;
        st->last_caret_x = caretx;
        if (st->focused && st->caret_on && !st->selected_all) {
            uid_line(dc, caretx, baseline - px * 0.80f, caretx, baseline + px * 0.26f, RGB_TO_ARGB(ST_ACCENT), 2.1f);
        }
    }
}

/* Contextual navigation hint shown subtly when caret is inside a nested or bound/order slot */
static const char *me_context_hint(const MEState *st) {
    if (!st->focused) return NULL;
    if (st->cur_slot && st->cur_slot->parent) {
        MItemKind pk = st->cur_slot->parent->items[st->cur_slot->parent_item].kind;
        int sub = st->cur_slot->parent_sub;
        if (pk == MI_POW) return "上标 · 按 → 或空格退出";
        if (pk == MI_FRAC) return sub == 0 ? "分子 · 按 ↓ 切到分母" : "分母 · 按 → 退出分式";
        if (pk == MI_SQRT) return "根号内 · 按 → 或空格退出";
        if (pk == MI_NROOT) return sub == 0 ? "根指数 · 按 → 进被开方数" : "根号内 · 按 → 退出";
        if (pk == MI_ABS) return "绝对值内 · 按 | 或 → 退出";
        if (pk == MI_PAREN || pk == MI_FUNC) return "括号内 · 按 ) 或 → 退出";
    }
    if (st->frame_kind == MFRM_DEF_INT) {
        if (st->active_region == 1) return "积分下限 · 按 ↑ 或 Tab 到上限";
        if (st->active_region == 2) return "积分上限 · 按 → 或 Tab 到被积式";
    } else if (st->frame_kind == MFRM_DERIV) {
        if (st->active_region == 1) return "求导阶数 · 按 → 或 Tab 到函数";
    } else if (st->frame_kind == MFRM_LIMIT) {
        if (st->active_region == 1) return "趋近点 x₀ · 可填数字或 ∞，按 → 或 Tab 到函数";
    } else if (st->frame_kind == MFRM_SUM) {
        if (st->active_region == 1) return "起始项 n₀ · 按 → 或 Tab 到通项公式";
    }
    return NULL;
}

/* ==================== Autocomplete Matching ==================== */

static void update_autocomplete(MEState *st) {
    st->ac_count = 0;
    st->ac_word_len = 0;
    if (!st->focused || st->ac_dismissed || st->selected_all || has_range_sel(st)) return;
    MSlot *s = st->cur_slot;
    if (!s || st->caret <= 0) return;

    int start = st->caret;
    while (start > 0) {
        MItem *it = &s->items[start - 1];
        if (it->kind == MI_CHAR && it->text[1] == 0 &&
            (isalpha((unsigned char)it->text[0]) || (isdigit((unsigned char)it->text[0]) && start < st->caret))) {
            start--;
        } else break;
    }
    while (start < st->caret && !isalpha((unsigned char)s->items[start].text[0])) start++;
    int wlen = st->caret - start;
    if (wlen < 2 || wlen > 10) return;

    char word[16];
    for (int i = 0; i < wlen; i++) word[i] = (char)tolower((unsigned char)s->items[start + i].text[0]);
    word[wlen] = 0;

    int found = 0;
    for (int i = 0; i < AC_COUNT && found < ME_MAX_SUGG; i++) {
        if (strncmp(ac_table[i].trigger, word, (size_t)wlen) == 0) {
            int dup = 0;
            for (int j = 0; j < found; j++) {
                if (strcmp(ac_table[st->ac_matches[j]].label, ac_table[i].label) == 0) dup = 1;
            }
            if (!dup) st->ac_matches[found++] = i;
        }
    }
    st->ac_count = found;
    st->ac_word_len = wlen;
    if (st->ac_sel >= found) st->ac_sel = 0;
}

/* ==================== Mouse Hit-Testing ==================== */

static int nearest_caret_in_slot(const MSlot *s, float mx) {
    if (!s || s->len == 0 || !s->caret_x) return 0;
    int best = 0;
    float best_d = 1e9f;
    for (int i = 0; i <= s->len; i++) {
        float d = fabsf(mx - s->caret_x[i]);
        if (d < best_d) { best_d = d; best = i; }
    }
    return best;
}

static int hit_test_slot(MSlot *s, float mx, float my, MSlot **out_slot, int *out_caret) {
    if (!s) return 0;
    for (int i = 0; i < s->len; i++) {
        MItem *it = &s->items[i];
        if (mx >= it->x - 3.0f && mx <= it->x + it->w + 3.0f &&
            my >= it->y - 3.0f && my <= it->y + it->h + 3.0f) {
            for (int k = 0; k < it->nsub; k++) {
                if (it->sub[k] && hit_test_slot(it->sub[k], mx, my, out_slot, out_caret))
                    return 1;
            }
        }
    }
    if (mx >= s->x - 5.0f && mx <= s->x + s->w + 5.0f &&
        my >= s->y - 5.0f && my <= s->y + s->h + 5.0f) {
        *out_slot = s;
        *out_caret = nearest_caret_in_slot(s, mx);
        return 1;
    }
    return 0;
}

/* ==================== Navigation & Smart Math Typing ==================== */

static void me_notify(HWND win, MEState *st, int code) {
    if (st->notify_suppress) return;
    HWND parent = GetParent(win);
    if (parent) SendMessageW(parent, WM_COMMAND, MAKEWPARAM(GetDlgCtrlID(win), code), (LPARAM)win);
}

static void me_reset_blink(HWND win, MEState *st) {
    st->caret_on = 1;
    if (st->focused) SetTimer(win, ME_TIMER_CARET, 530, NULL);
}

static void me_move_left(MEState *st, int shift, int ctrl) {
    st->ac_dismissed = 0;
    if (!shift) {
        if (st->selected_all) { clear_selection_state(st); st->cur_slot = active_root(st); st->caret = 0; return; }
        if (has_range_sel(st)) { int lo, hi; get_sel_range(st, &lo, &hi); st->caret = lo; st->sel_anchor = -1; return; }
    } else {
        if (st->selected_all) { st->selected_all = 0; st->cur_slot = active_root(st); st->sel_anchor = st->cur_slot->len; st->caret = 0; return; }
        if (st->sel_anchor < 0) st->sel_anchor = st->caret;
    }

    MSlot *s = st->cur_slot;
    if (shift) {
        if (st->caret > 0) st->caret--;
        else if (s->parent) {
            st->cur_slot = s->parent;
            st->sel_anchor = s->parent_item + 1;
            st->caret = s->parent_item;
        }
        if (st->sel_anchor == st->caret) st->sel_anchor = -1;
        return;
    }

    if (st->caret > 0) {
        if (ctrl) {
            MItem *prev = &s->items[st->caret - 1];
            if (prev->kind == MI_CHAR && (isdigit((unsigned char)prev->text[0]) || prev->text[0] == '.')) {
                while (st->caret > 0 && s->items[st->caret - 1].kind == MI_CHAR &&
                       (isdigit((unsigned char)s->items[st->caret - 1].text[0]) || s->items[st->caret - 1].text[0] == '.'))
                    st->caret--;
            } else st->caret--;
            return;
        }
        MItem *prev = &s->items[st->caret - 1];
        if (prev->nsub > 0) {
            st->cur_slot = prev->sub[prev->nsub - 1];
            st->caret = st->cur_slot->len;
        } else st->caret--;
    } else if (s->parent) {
        MSlot *par = s->parent;
        int pi = s->parent_item, ps = s->parent_sub;
        if (ps > 0) { st->cur_slot = par->items[pi].sub[ps - 1]; st->caret = st->cur_slot->len; }
        else { st->cur_slot = par; st->caret = pi; }
    } else {
        /* Step across contextual frame slots! */
        if (st->frame_kind == MFRM_DEF_INT) {
            if (st->active_region == 0) { st->active_region = 2; st->cur_slot = st->aux[1]; st->caret = st->cur_slot->len; }
            else if (st->active_region == 2) { st->active_region = 1; st->cur_slot = st->aux[0]; st->caret = st->cur_slot->len; }
        } else if ((st->frame_kind == MFRM_DERIV || st->frame_kind == MFRM_LIMIT || st->frame_kind == MFRM_SUM) && st->active_region == 0) {
            st->active_region = 1; st->cur_slot = st->aux[0]; st->caret = st->cur_slot->len;
        }
    }
}

static void me_move_right(MEState *st, int shift, int ctrl) {
    st->ac_dismissed = 0;
    if (!shift) {
        if (st->selected_all) { clear_selection_state(st); st->cur_slot = active_root(st); st->caret = st->cur_slot->len; return; }
        if (has_range_sel(st)) { int lo, hi; get_sel_range(st, &lo, &hi); st->caret = hi; st->sel_anchor = -1; return; }
    } else {
        if (st->selected_all) { st->selected_all = 0; st->cur_slot = active_root(st); st->sel_anchor = 0; st->caret = st->cur_slot->len; return; }
        if (st->sel_anchor < 0) st->sel_anchor = st->caret;
    }

    MSlot *s = st->cur_slot;
    if (shift) {
        if (st->caret < s->len) st->caret++;
        else if (s->parent) {
            st->cur_slot = s->parent;
            st->sel_anchor = s->parent_item;
            st->caret = s->parent_item + 1;
        }
        if (st->sel_anchor == st->caret) st->sel_anchor = -1;
        return;
    }

    if (st->caret < s->len) {
        if (ctrl) {
            MItem *nxt = &s->items[st->caret];
            if (nxt->kind == MI_CHAR && (isdigit((unsigned char)nxt->text[0]) || nxt->text[0] == '.')) {
                while (st->caret < s->len && s->items[st->caret].kind == MI_CHAR &&
                       (isdigit((unsigned char)s->items[st->caret].text[0]) || s->items[st->caret].text[0] == '.'))
                    st->caret++;
            } else st->caret++;
            return;
        }
        MItem *nxt = &s->items[st->caret];
        if (nxt->nsub > 0) { st->cur_slot = nxt->sub[0]; st->caret = 0; }
        else st->caret++;
    } else if (s->parent) {
        MSlot *par = s->parent;
        int pi = s->parent_item, ps = s->parent_sub;
        if (ps + 1 < par->items[pi].nsub) { st->cur_slot = par->items[pi].sub[ps + 1]; st->caret = 0; }
        else { st->cur_slot = par; st->caret = pi + 1; }
    } else {
        /* Step across contextual frame slots! */
        if (st->frame_kind == MFRM_DEF_INT) {
            if (st->active_region == 1) { st->active_region = 2; st->cur_slot = st->aux[1]; st->caret = 0; }
            else if (st->active_region == 2) { st->active_region = 0; st->cur_slot = st->root; st->caret = 0; }
        } else if ((st->frame_kind == MFRM_DERIV || st->frame_kind == MFRM_LIMIT || st->frame_kind == MFRM_SUM) && st->active_region == 1) {
            st->active_region = 0; st->cur_slot = st->root; st->caret = 0;
        }
    }
}

static void me_move_vertical(MEState *st, int down) {
    clear_selection_state(st);
    if (!down && st->caret < st->cur_slot->len && st->cur_slot->items[st->caret].kind == MI_POW) {
        st->cur_slot = st->cur_slot->items[st->caret].sub[0];
        st->caret = 0;
        return;
    }
    if (!down && st->caret > 0 && st->cur_slot->items[st->caret - 1].kind == MI_POW) {
        st->cur_slot = st->cur_slot->items[st->caret - 1].sub[0];
        st->caret = st->cur_slot->len;
        return;
    }
    for (MSlot *s = st->cur_slot; s && s->parent; s = s->parent) {
        MItem *pit = &s->parent->items[s->parent_item];
        if (pit->kind == MI_FRAC) {
            if (down && s->parent_sub == 0) { st->cur_slot = pit->sub[1]; st->caret = st->cur_slot->len; return; }
            if (!down && s->parent_sub == 1) { st->cur_slot = pit->sub[0]; st->caret = st->cur_slot->len; return; }
        } else if (pit->kind == MI_POW && down) {
            st->cur_slot = s->parent; st->caret = s->parent_item + 1; return;
        } else if (pit->kind == MI_NROOT) {
            if (down && s->parent_sub == 0) { st->cur_slot = pit->sub[1]; st->caret = 0; return; }
            if (!down && s->parent_sub == 1) { st->cur_slot = pit->sub[0]; st->caret = st->cur_slot->len; return; }
        }
    }
    /* Vertical jump between lower and upper integral bounds, or deriv order -> function */
    if (st->frame_kind == MFRM_DEF_INT) {
        if (!down && st->active_region == 1) { st->active_region = 2; st->cur_slot = st->aux[1]; st->caret = st->cur_slot->len; return; }
        if (down && st->active_region == 2)  { st->active_region = 1; st->cur_slot = st->aux[0]; st->caret = st->cur_slot->len; return; }
    } else if (st->frame_kind == MFRM_DERIV) {
        if (down && st->active_region == 1) { st->active_region = 0; st->cur_slot = st->root; st->caret = 0; return; }
    } else if (st->frame_kind == MFRM_LIMIT || st->frame_kind == MFRM_SUM) {
        if (!down && st->active_region == 1) { st->active_region = 0; st->cur_slot = st->root; st->caret = 0; return; }
    }
}

static int match_typed_word(MSlot *s, int caret, const char *word) {
    int wl = (int)strlen(word);
    if (caret < wl) return 0;
    for (int i = 0; i < wl; i++) {
        MItem *it = &s->items[caret - wl + i];
        if (it->kind != MI_CHAR || it->text[1] != 0 || tolower((unsigned char)it->text[0]) != word[i])
            return 0;
    }
    return 1;
}

static void delete_word_before(MSlot *s, int *caret, int len) {
    for (int i = 0; i < len; i++) {
        slot_remove_item(s, *caret - 1, 1);
        (*caret)--;
    }
}

static int me_has_operand_before(const MSlot *s, int caret) {
    if (!s || caret <= 0) return 0;
    const MItem *prev = &s->items[caret - 1];
    if (prev->kind != MI_CHAR) return 1;
    char c = prev->text[0];
    return !(c == '+' || c == '-' || c == '*' || c == '=' || c == ',' || c == '%');
}

static void me_insert_fixed_pow(MEState *st, MSlot *sel_buf, const char *exp_txt) {
    MSlot *s = st->cur_slot;
    if (sel_buf && sel_buf->len > 0) {
        if (sel_buf->len > 1) {
            MItem pr = make_sub_item(MI_PAREN, NULL, 1, s);
            slot_free(pr.sub[0]); pr.sub[0] = sel_buf; sel_buf = NULL;
            slot_insert_item(s, st->caret++, pr);
        } else {
            slot_insert_item(s, st->caret++, sel_buf->items[0]);
            slot_remove_item(sel_buf, 0, 0);
        }
    } else if (!me_has_operand_before(s, st->caret)) {
        slot_insert_item(s, st->caret++, make_char_item("x"));
    }
    MItem pw = make_sub_item(MI_POW, NULL, 1, s);
    append_text_chars(pw.sub[0], exp_txt);
    slot_insert_item(s, st->caret++, pw); /* auto-exits straight back to baseline! */
    if (sel_buf) slot_free(sel_buf);
}

static void me_insert_template_internal(MEState *st, MathTplKind kind, const char *arg) {
    int had_sel = (st->selected_all || has_range_sel(st));
    MSlot *sel_buf = NULL;
    if (had_sel) {
        sel_buf = slot_new(NULL, 0, 0);
        extract_selection_into(st, sel_buf);
    }

    MSlot *s = st->cur_slot;
    switch (kind) {
    case MTPL_FRAC: {
        MItem fr = make_sub_item(MI_FRAC, NULL, 2, s);
        int grabbed = 0;
        if (sel_buf && sel_buf->len > 0) {
            slot_free(fr.sub[0]);
            fr.sub[0] = sel_buf;
            sel_buf = NULL;
            grabbed = fr.sub[0]->len;
        } else {
            int start = st->caret;
            while (start > 0) {
                MItem *it = &s->items[start - 1];
                if (it->kind == MI_CHAR && (it->text[0] == '+' || it->text[0] == '-' ||
                                            it->text[0] == '=' || it->text[0] == ',' || it->text[0] == '*'))
                    break;
                start--;
            }
            grabbed = st->caret - start;
            if (grabbed > 0) {
                if (grabbed == 1 && s->items[start].kind == MI_PAREN) {
                    slot_free(fr.sub[0]);
                    fr.sub[0] = s->items[start].sub[0];
                    s->items[start].sub[0] = NULL;
                    slot_remove_item(s, start, 0);
                    st->caret = start;
                } else {
                    for (int k = 0; k < grabbed; k++) {
                        slot_insert_item(fr.sub[0], fr.sub[0]->len, s->items[start]);
                        slot_remove_item(s, start, 0);
                    }
                    st->caret = start;
                }
            }
        }
        slot_insert_item(s, st->caret, fr);
        MItem *inserted = &s->items[st->caret];
        slot_relink(inserted->sub[0]);
        st->cur_slot = grabbed > 0 ? inserted->sub[1] : inserted->sub[0];
        st->caret = 0;
        break;
    }
    case MTPL_POW: {
        if (sel_buf && sel_buf->len > 0) {
            if (sel_buf->len > 1) {
                MItem pr = make_sub_item(MI_PAREN, NULL, 1, s);
                slot_free(pr.sub[0]); pr.sub[0] = sel_buf; sel_buf = NULL;
                slot_insert_item(s, st->caret++, pr);
            } else {
                slot_insert_item(s, st->caret++, sel_buf->items[0]);
                slot_remove_item(sel_buf, 0, 0);
            }
        } else if (!me_has_operand_before(s, st->caret)) {
            slot_insert_item(s, st->caret++, make_char_item("x"));
        }
        MItem pw = make_sub_item(MI_POW, NULL, 1, s);
        slot_insert_item(s, st->caret, pw);
        st->cur_slot = s->items[st->caret].sub[0];
        st->caret = 0;
        break;
    }
    case MTPL_SQ:
        me_insert_fixed_pow(st, sel_buf, "2");
        sel_buf = NULL;
        break;
    case MTPL_CUBE:
        me_insert_fixed_pow(st, sel_buf, "3");
        sel_buf = NULL;
        break;
    case MTPL_INV:
        me_insert_fixed_pow(st, sel_buf, "-1");
        sel_buf = NULL;
        break;
    case MTPL_SQRT: {
        MItem sq = make_sub_item(MI_SQRT, NULL, 1, s);
        if (sel_buf && sel_buf->len > 0) { slot_free(sq.sub[0]); sq.sub[0] = sel_buf; sel_buf = NULL; }
        slot_insert_item(s, st->caret, sq);
        st->cur_slot = s->items[st->caret].sub[0];
        st->caret = st->cur_slot->len;
        break;
    }
    case MTPL_CBRT: {
        MItem nr = make_sub_item(MI_NROOT, NULL, 2, s);
        slot_insert_item(nr.sub[0], 0, make_char_item("3"));
        if (sel_buf && sel_buf->len > 0) { slot_free(nr.sub[1]); nr.sub[1] = sel_buf; sel_buf = NULL; }
        slot_insert_item(s, st->caret, nr);
        st->cur_slot = s->items[st->caret].sub[1];
        st->caret = st->cur_slot->len;
        break;
    }
    case MTPL_NROOT: {
        MItem nr = make_sub_item(MI_NROOT, NULL, 2, s);
        if (sel_buf && sel_buf->len > 0) { slot_free(nr.sub[1]); nr.sub[1] = sel_buf; sel_buf = NULL; }
        slot_insert_item(s, st->caret, nr);
        st->cur_slot = s->items[st->caret].sub[0];
        st->caret = 0;
        break;
    }
    case MTPL_EXP: {
        slot_insert_item(s, st->caret++, make_char_item("e"));
        MItem pw = make_sub_item(MI_POW, NULL, 1, s);
        if (sel_buf && sel_buf->len > 0) { slot_free(pw.sub[0]); pw.sub[0] = sel_buf; sel_buf = NULL; }
        slot_insert_item(s, st->caret, pw);
        st->cur_slot = s->items[st->caret].sub[0];
        st->caret = st->cur_slot->len;
        break;
    }
    case MTPL_POW10: {
        slot_insert_item(s, st->caret++, make_char_item("1"));
        slot_insert_item(s, st->caret++, make_char_item("0"));
        MItem pw = make_sub_item(MI_POW, NULL, 1, s);
        if (sel_buf && sel_buf->len > 0) { slot_free(pw.sub[0]); pw.sub[0] = sel_buf; sel_buf = NULL; }
        slot_insert_item(s, st->caret, pw);
        st->cur_slot = s->items[st->caret].sub[0];
        st->caret = st->cur_slot->len;
        break;
    }
    case MTPL_ABS: {
        MItem ab = make_sub_item(MI_ABS, NULL, 1, s);
        if (sel_buf && sel_buf->len > 0) { slot_free(ab.sub[0]); ab.sub[0] = sel_buf; sel_buf = NULL; }
        slot_insert_item(s, st->caret, ab);
        st->cur_slot = s->items[st->caret].sub[0];
        st->caret = st->cur_slot->len;
        break;
    }
    case MTPL_PAREN: {
        MItem pr = make_sub_item(MI_PAREN, NULL, 1, s);
        if (sel_buf && sel_buf->len > 0) { slot_free(pr.sub[0]); pr.sub[0] = sel_buf; sel_buf = NULL; }
        slot_insert_item(s, st->caret, pr);
        st->cur_slot = s->items[st->caret].sub[0];
        st->caret = st->cur_slot->len;
        break;
    }
    case MTPL_PI:
        slot_insert_item(s, st->caret++, make_char_item("pi"));
        break;
    case MTPL_FACT:
        if (sel_buf && sel_buf->len > 0) {
            MItem pr = make_sub_item(MI_PAREN, NULL, 1, s);
            slot_free(pr.sub[0]); pr.sub[0] = sel_buf; sel_buf = NULL;
            slot_insert_item(s, st->caret++, pr);
        }
        slot_insert_item(s, st->caret++, make_char_item("!"));
        break;
    case MTPL_FUNC: {
        MItem fn = make_sub_item(MI_FUNC, arg ? arg : "sin", 1, s);
        if (sel_buf && sel_buf->len > 0) { slot_free(fn.sub[0]); fn.sub[0] = sel_buf; sel_buf = NULL; }
        slot_insert_item(s, st->caret, fn);
        st->cur_slot = s->items[st->caret].sub[0];
        st->caret = st->cur_slot->len;
        break;
    }
    case MTPL_FUNC_POW2: {
        MItem fn = make_sub_item(MI_FUNC, arg ? arg : "sin", 1, s);
        if (sel_buf && sel_buf->len > 0) { slot_free(fn.sub[0]); fn.sub[0] = sel_buf; sel_buf = NULL; }
        slot_insert_item(s, st->caret, fn);
        MItem pw = make_sub_item(MI_POW, NULL, 1, s);
        slot_insert_item(pw.sub[0], 0, make_char_item("2"));
        slot_insert_item(s, st->caret + 1, pw);
        st->cur_slot = s->items[st->caret].sub[0];
        st->caret = st->cur_slot->len;
        break;
    }
    case MTPL_TEXT:
        if (arg) {
            if (!strcmp(arg, "pi") || !strcmp(arg, "tau") || !strcmp(arg, "inf") || !strcmp(arg, "alpha")) {
                slot_insert_item(s, st->caret++, make_char_item(arg));
            } else {
                for (const char *p = arg; *p; p++) {
                    char b[2] = {*p, 0};
                    slot_insert_item(s, st->caret++, make_char_item(b));
                }
            }
        }
        break;
    case MTPL_EXPR:
        if (arg && arg[0]) {
            MSlot *tmp = slot_new(NULL, 0, 0);
            populate_slot_from_expr(tmp, arg);
            for (int i = 0; i < tmp->len; i++) slot_insert_item(s, st->caret++, tmp->items[i]);
            free(tmp->items); free(tmp->caret_x); free(tmp);
        }
        break;
    case MTPL_BACKSPACE:
        break;
    }
    if (sel_buf) slot_free(sel_buf);
    slot_relink(s);
    st->layout_dirty = 1;
    st->ac_dismissed = 0;
}

static void accept_autocomplete(HWND win, MEState *st, int idx) {
    if (idx < 0 || idx >= st->ac_count) return;
    const AutocompleteDef *def = &ac_table[st->ac_matches[idx]];
    push_undo(st);
    delete_word_before(st->cur_slot, &st->caret, st->ac_word_len);
    me_insert_template_internal(st, def->tpl, def->arg);
    st->ac_count = 0;
    me_notify(win, st, MEN_CHANGE);
}

static void me_handle_char(HWND win, MEState *st, wchar_t ch) {
    if (ch < 32) return;
    st->ac_dismissed = 0;

    switch (ch) {
    case 0xFF08: ch = L'('; break;
    case 0xFF09: ch = L')'; break;
    case 0xFF0B: ch = L'+'; break;
    case 0xFF0D: case 0x2212: case 0x2013: ch = L'-'; break;
    case 0xFF0A: case 0x00D7: case 0x00B7: ch = L'*'; break;
    case 0xFF0F: case 0x00F7: ch = L'/'; break;
    case 0xFF1D: ch = L'='; break;
    case 0xFF3E: ch = L'^'; break;
    case 0xFF5C: ch = L'|'; break;
    case 0xFF0C: ch = L','; break;
    case 0x3002: case 0xFF0E: ch = L'.'; break;
    case 0xFF01: ch = L'!'; break;
    case 0xFF05: ch = L'%'; break;
    case 0x03C0: push_undo(st); me_insert_template_internal(st, MTPL_PI, NULL); update_autocomplete(st); me_notify(win, st, MEN_CHANGE); return;
    case 0x221A: push_undo(st); me_insert_template_internal(st, MTPL_SQRT, NULL); update_autocomplete(st); me_notify(win, st, MEN_CHANGE); return;
    case 0x00B2: push_undo(st); me_insert_template_internal(st, MTPL_SQ, NULL); update_autocomplete(st); me_notify(win, st, MEN_CHANGE); return;
    case 0x00B3: push_undo(st); me_insert_template_internal(st, MTPL_CUBE, NULL); update_autocomplete(st); me_notify(win, st, MEN_CHANGE); return;
    case 0x221E: push_undo(st); me_insert_template_internal(st, MTPL_TEXT, "inf"); update_autocomplete(st); me_notify(win, st, MEN_CHANGE); return;
    default:
        if (ch >= 0xFF10 && ch <= 0xFF19) ch = (wchar_t)(L'0' + (ch - 0xFF10));
        else if (ch >= 0xFF21 && ch <= 0xFF3A) ch = (wchar_t)(L'A' + (ch - 0xFF21));
        else if (ch >= 0xFF41 && ch <= 0xFF5A) ch = (wchar_t)(L'a' + (ch - 0xFF41));
        break;
    }

    if (ch == ' ') {
        if (match_typed_word(st->cur_slot, st->caret, "sqrt")) { push_undo(st); delete_word_before(st->cur_slot, &st->caret, 4); me_insert_template_internal(st, MTPL_SQRT, NULL); }
        else if (match_typed_word(st->cur_slot, st->caret, "cbrt")) { push_undo(st); delete_word_before(st->cur_slot, &st->caret, 4); me_insert_template_internal(st, MTPL_CBRT, NULL); }
        else if (match_typed_word(st->cur_slot, st->caret, "nroot")) { push_undo(st); delete_word_before(st->cur_slot, &st->caret, 5); me_insert_template_internal(st, MTPL_NROOT, NULL); }
        else if (match_typed_word(st->cur_slot, st->caret, "pi")) { push_undo(st); delete_word_before(st->cur_slot, &st->caret, 2); me_insert_template_internal(st, MTPL_PI, NULL); }
        else if (match_typed_word(st->cur_slot, st->caret, "inf")) { push_undo(st); delete_word_before(st->cur_slot, &st->caret, 3); me_insert_template_internal(st, MTPL_TEXT, "inf"); }
        else me_move_right(st, 0, 0);
        update_autocomplete(st);
        me_notify(win, st, MEN_CHANGE);
        return;
    }
    if (ch == '/') { push_undo(st); me_insert_template_internal(st, MTPL_FRAC, NULL); update_autocomplete(st); me_notify(win, st, MEN_CHANGE); return; }
    if (ch == '^') { push_undo(st); me_insert_template_internal(st, MTPL_POW, NULL); update_autocomplete(st); me_notify(win, st, MEN_CHANGE); return; }
    if (ch == '|') {
        if (!has_range_sel(st) && !st->selected_all && st->cur_slot->parent &&
            st->cur_slot->parent->items[st->cur_slot->parent_item].kind == MI_ABS &&
            st->caret == st->cur_slot->len) {
            me_move_right(st, 0, 0);
        } else {
            push_undo(st);
            me_insert_template_internal(st, MTPL_ABS, NULL);
        }
        update_autocomplete(st);
        me_notify(win, st, MEN_CHANGE);
        return;
    }
    if (ch == '(') {
        static const char *const fns[] = {
            "poissonpdf", "poissoncdf", "binompdf", "binomcdf", "fresnels", "fresnelc",
            "normpdf", "normcdf", "norminv", "chi2cdf", "poisson", "arcsin", "arccos", "arctan",
            "expcdf", "invphi", "expdf", "binom", "floor", "round", "atan2", "hypot", "log10",
            "sinh", "cosh", "tanh", "asin", "acos", "atan", "log2", "erfc", "erfi", "ceil",
            "sign", "comb", "perm", "tcdf", "sin", "cos", "tan", "cot", "erf", "li2", "ti2",
            "cl2", "abs", "log", "min", "max", "pow", "rad", "deg", "phi", "ncr", "npr",
            "ln", "si", "ci", "ei", NULL
        };
        push_undo(st);
        if (!has_range_sel(st) && !st->selected_all) {
            if (match_typed_word(st->cur_slot, st->caret, "sqrt")) { delete_word_before(st->cur_slot, &st->caret, 4); me_insert_template_internal(st, MTPL_SQRT, NULL); update_autocomplete(st); me_notify(win, st, MEN_CHANGE); return; }
            if (match_typed_word(st->cur_slot, st->caret, "cbrt")) { delete_word_before(st->cur_slot, &st->caret, 4); me_insert_template_internal(st, MTPL_CBRT, NULL); update_autocomplete(st); me_notify(win, st, MEN_CHANGE); return; }
            if (match_typed_word(st->cur_slot, st->caret, "exp"))  { delete_word_before(st->cur_slot, &st->caret, 3); me_insert_template_internal(st, MTPL_EXP, NULL); update_autocomplete(st); me_notify(win, st, MEN_CHANGE); return; }
            for (int i = 0; fns[i]; i++) {
                if (match_typed_word(st->cur_slot, st->caret, fns[i])) {
                    delete_word_before(st->cur_slot, &st->caret, (int)strlen(fns[i]));
                    if (!strcmp(fns[i], "abs")) me_insert_template_internal(st, MTPL_ABS, NULL);
                    else if (!strcmp(fns[i], "arcsin")) me_insert_template_internal(st, MTPL_FUNC, "asin");
                    else if (!strcmp(fns[i], "arccos")) me_insert_template_internal(st, MTPL_FUNC, "acos");
                    else if (!strcmp(fns[i], "arctan")) me_insert_template_internal(st, MTPL_FUNC, "atan");
                    else if (!strcmp(fns[i], "log")) me_insert_template_internal(st, MTPL_FUNC, "ln");
                    else me_insert_template_internal(st, MTPL_FUNC, fns[i]);
                    update_autocomplete(st);
                    me_notify(win, st, MEN_CHANGE);
                    return;
                }
            }
        }
        me_insert_template_internal(st, MTPL_PAREN, NULL);
        update_autocomplete(st);
        me_notify(win, st, MEN_CHANGE);
        return;
    }
    if (ch == ')') {
        for (MSlot *s = st->cur_slot; s && s->parent; s = s->parent) {
            MItemKind pk = s->parent->items[s->parent_item].kind;
            if (pk == MI_PAREN || pk == MI_FUNC) {
                clear_selection_state(st);
                st->cur_slot = s->parent;
                st->caret = s->parent_item + 1;
                update_autocomplete(st);
                return;
            }
        }
        return;
    }

    if (ch < 127 && (isalnum((unsigned char)ch) || strchr("+-*=.,!%", (int)ch))) {
        push_undo(st);
        delete_selection(st);
        char buf[2] = {(char)ch, 0};
        slot_insert_item(st->cur_slot, st->caret++, make_char_item(buf));
        if (ch == 'i' && match_typed_word(st->cur_slot, st->caret, "pi")) {
            delete_word_before(st->cur_slot, &st->caret, 2);
            slot_insert_item(st->cur_slot, st->caret++, make_char_item("pi"));
        } else if (ch == 'u' && match_typed_word(st->cur_slot, st->caret, "tau")) {
            delete_word_before(st->cur_slot, &st->caret, 3);
            slot_insert_item(st->cur_slot, st->caret++, make_char_item("tau"));
        }
        st->layout_dirty = 1;
        update_autocomplete(st);
        me_notify(win, st, MEN_CHANGE);
    }
}

static void me_backspace(HWND win, MEState *st) {
    if (st->selected_all || has_range_sel(st)) {
        push_undo(st);
        delete_selection(st);
        update_autocomplete(st);
        me_notify(win, st, MEN_CHANGE);
        return;
    }
    MSlot *s = st->cur_slot;
    if (st->caret > 0) {
        MItem *prev = &s->items[st->caret - 1];
        if (prev->nsub > 0) {
            int all_empty = 1;
            for (int k = 0; k < prev->nsub; k++) if (prev->sub[k]->len > 0) all_empty = 0;
            if (all_empty) {
                push_undo(st);
                slot_remove_item(s, st->caret - 1, 1);
                st->caret--;
                st->layout_dirty = 1;
                update_autocomplete(st);
                me_notify(win, st, MEN_CHANGE);
            } else {
                st->cur_slot = prev->sub[prev->nsub - 1];
                st->caret = st->cur_slot->len;
                update_autocomplete(st);
            }
        } else {
            push_undo(st);
            slot_remove_item(s, st->caret - 1, 1);
            st->caret--;
            st->layout_dirty = 1;
            update_autocomplete(st);
            me_notify(win, st, MEN_CHANGE);
        }
    } else if (s->parent) {
        MSlot *par = s->parent;
        int pi = s->parent_item;
        MItem *pit = &par->items[pi];
        if (pit->kind == MI_FRAC && s->parent_sub == 1 && pit->sub[1]->len == 0) {
            push_undo(st);
            MSlot *num = pit->sub[0];
            pit->sub[0] = NULL;
            slot_remove_item(par, pi, 1);
            for (int i = 0; i < num->len; i++) slot_insert_item(par, pi + i, num->items[i]);
            st->cur_slot = par;
            st->caret = pi + num->len;
            free(num->items); free(num->caret_x); free(num);
            st->layout_dirty = 1;
            update_autocomplete(st);
            me_notify(win, st, MEN_CHANGE);
        } else if (pit->kind == MI_NROOT && s->parent_sub == 1 && pit->sub[1]->len == 0) {
            push_undo(st);
            slot_remove_item(par, pi, 1);
            st->cur_slot = par; st->caret = pi;
            st->layout_dirty = 1;
            update_autocomplete(st);
            me_notify(win, st, MEN_CHANGE);
        } else if (pit->nsub == 1) {
            push_undo(st);
            MSlot *inner = pit->sub[0];
            pit->sub[0] = NULL;
            slot_remove_item(par, pi, 1);
            for (int i = 0; i < inner->len; i++) slot_insert_item(par, pi + i, inner->items[i]);
            st->cur_slot = par; st->caret = pi;
            free(inner->items); free(inner->caret_x); free(inner);
            st->layout_dirty = 1;
            update_autocomplete(st);
            me_notify(win, st, MEN_CHANGE);
        } else {
            me_move_left(st, 0, 0);
        }
    }
}

static void me_delete_key(HWND win, MEState *st) {
    if (st->selected_all || has_range_sel(st)) {
        push_undo(st); delete_selection(st); update_autocomplete(st); me_notify(win, st, MEN_CHANGE); return;
    }
    MSlot *s = st->cur_slot;
    if (st->caret < s->len) {
        MItem *nxt = &s->items[st->caret];
        if (nxt->nsub > 0) {
            int all_empty = 1;
            for (int k = 0; k < nxt->nsub; k++) if (nxt->sub[k]->len > 0) all_empty = 0;
            if (all_empty) { push_undo(st); slot_remove_item(s, st->caret, 1); st->layout_dirty = 1; me_notify(win, st, MEN_CHANGE); }
            else { st->cur_slot = nxt->sub[0]; st->caret = 0; }
        } else {
            push_undo(st); slot_remove_item(s, st->caret, 1); st->layout_dirty = 1; me_notify(win, st, MEN_CHANGE);
        }
        update_autocomplete(st);
    }
}

/* ==================== Clipboard & Context Menu ==================== */

static void copy_str_clipboard(HWND win, const char *utf8) {
    wchar_t *ws = uid_to_wide(utf8, 0);
    if (!ws) return;
    size_t bytes = (wcslen(ws) + 1) * sizeof(wchar_t);
    HGLOBAL hg = GlobalAlloc(GMEM_MOVEABLE, bytes);
    if (hg) {
        void *dst = GlobalLock(hg);
        if (dst) { memcpy(dst, ws, bytes); GlobalUnlock(hg); }
        if (OpenClipboard(win)) { EmptyClipboard(); SetClipboardData(CF_UNICODETEXT, hg); CloseClipboard(); }
        else GlobalFree(hg);
    }
    free(ws);
}

static void me_copy_clipboard(HWND win, MEState *st, int as_latex) {
    char buf[4096] = {0};
    SOut o = {buf, 0, sizeof buf, 0};
    if (has_range_sel(st)) {
        int lo, hi; get_sel_range(st, &lo, &hi);
        serialize_slot_range(st->cur_slot, lo, hi, &o);
    } else {
        serialize_slot(active_root(st), &o);
    }
    if (as_latex) {
        MTree mt; mtree_init(&mt);
        char tex[4096] = {0};
        if (mtree_parse(&mt, buf) && mtree_to_latex(&mt, 0, tex, sizeof tex)) {
            copy_str_clipboard(win, tex);
            mtree_free(&mt);
            return;
        }
        mtree_free(&mt);
    }
    copy_str_clipboard(win, buf);
}

static void me_paste_clipboard(HWND win, MEState *st) {
    if (!OpenClipboard(win)) return;
    HANDLE h = GetClipboardData(CF_UNICODETEXT);
    if (h) {
        const wchar_t *ws = GlobalLock(h);
        if (ws) {
            int n = WideCharToMultiByte(CP_UTF8, 0, ws, -1, NULL, 0, NULL, NULL);
            if (n > 0) {
                char *u8 = malloc((size_t)n);
                if (u8) {
                    WideCharToMultiByte(CP_UTF8, 0, ws, -1, u8, n, NULL, NULL);
                    push_undo(st);
                    delete_selection(st);
                    MSlot *tmp = slot_new(NULL, 0, 0);
                    populate_slot_from_expr(tmp, u8);
                    for (int i = 0; i < tmp->len; i++) slot_insert_item(st->cur_slot, st->caret++, tmp->items[i]);
                    free(tmp->items); free(tmp->caret_x); free(tmp);
                    free(u8);
                    st->layout_dirty = 1;
                    update_autocomplete(st);
                    me_notify(win, st, MEN_CHANGE);
                }
            }
            GlobalUnlock(h);
        }
    }
    CloseClipboard();
}

static void me_show_context_menu(HWND win, MEState *st, int sx, int sy) {
    HMENU m = CreatePopupMenu();
    AppendMenuW(m, MF_STRING | (st->undo_n > 0 ? 0 : MF_GRAYED), 1, L"撤销\tCtrl+Z");
    AppendMenuW(m, MF_STRING | (st->redo_n > 0 ? 0 : MF_GRAYED), 2, L"重做\tCtrl+Y");
    AppendMenuW(m, MF_SEPARATOR, 0, NULL);
    AppendMenuW(m, MF_STRING, 3, L"剪切\tCtrl+X");
    AppendMenuW(m, MF_STRING, 4, L"复制公式源码\tCtrl+C");
    AppendMenuW(m, MF_STRING, 5, L"复制 LaTeX");
    AppendMenuW(m, MF_STRING, 6, L"粘贴（支持文本 / LaTeX）\tCtrl+V");
    AppendMenuW(m, MF_SEPARATOR, 0, NULL);
    AppendMenuW(m, MF_STRING, 7, L"全选\tCtrl+A");
    AppendMenuW(m, MF_STRING, 8, L"清空公式");
    int sel = TrackPopupMenu(m, TPM_RETURNCMD | TPM_NONOTIFY, sx, sy, 0, win, NULL);
    DestroyMenu(m);
    switch (sel) {
    case 1: mathedit_undo(win); break;
    case 2: mathedit_redo(win); break;
    case 3:
        me_copy_clipboard(win, st, 0);
        if (!has_range_sel(st)) st->selected_all = 1;
        me_backspace(win, st);
        InvalidateRect(win, NULL, FALSE);
        break;
    case 4: me_copy_clipboard(win, st, 0); break;
    case 5: me_copy_clipboard(win, st, 1); break;
    case 6: me_paste_clipboard(win, st); InvalidateRect(win, NULL, FALSE); break;
    case 7: st->selected_all = 1; st->sel_anchor = -1; InvalidateRect(win, NULL, FALSE); break;
    case 8: mathedit_clear(win); break;
    }
}

/* ==================== Persistent Back-Buffer ==================== */

static void me_free_backbuf(MEState *st) {
    if (st->buf_dc) {
        SelectObject(st->buf_dc, st->buf_old);
        DeleteObject(st->buf_bm);
        DeleteDC(st->buf_dc);
        st->buf_dc = NULL; st->buf_bm = NULL; st->buf_old = NULL;
        st->buf_w = 0; st->buf_h = 0;
    }
}

static HDC me_ensure_backbuf(MEState *st, HDC dc, int W, int H) {
    if (st->buf_dc && st->buf_w == W && st->buf_h == H) return st->buf_dc;
    me_free_backbuf(st);
    st->buf_dc = CreateCompatibleDC(dc);
    st->buf_bm = CreateCompatibleBitmap(dc, W, H);
    if (!st->buf_dc || !st->buf_bm) { me_free_backbuf(st); return NULL; }
    st->buf_old = SelectObject(st->buf_dc, st->buf_bm);
    st->buf_w = W; st->buf_h = H;
    return st->buf_dc;
}

/* ==================== Paint Complete Direct-on-Formula Canvas ==================== */

static void me_paint(HWND win, HDC dc, MEState *st, int W, int H) {
    HDC mem = me_ensure_backbuf(st, dc, W, H);
    if (!mem) return;
    float sc = (float)st->dpi / 96.0f;

    RECT bg = {0, 0, W, H};
    HBRUSH pb = CreateSolidBrush(ST_SURFACE);
    FillRect(mem, &bg, pb);
    DeleteObject(pb);

    uid_begin(mem);

    float rad = 12.0f * sc;
    COLORREF canvas_bg = st->focused ? ST_SURFACE : ST_CARD_SOFT;
    uid_fill_round(mem, 1.0f, 1.0f, (float)W - 2.0f, (float)H - 2.0f, rad, RGB_TO_ARGB(canvas_bg));

    if (st->error_state) {
        uid_stroke_round(mem, 1.0f, 1.0f, (float)W - 2.0f, (float)H - 2.0f, rad, RGB_ALPHA(ST_WARN_FG, 58), 3.0f);
        uid_stroke_round(mem, 1.5f, 1.5f, (float)W - 3.0f, (float)H - 3.0f, rad, RGB_TO_ARGB(ST_WARN_FG), 1.5f);
    } else if (st->focused) {
        uid_stroke_round(mem, 1.0f, 1.0f, (float)W - 2.0f, (float)H - 2.0f, rad, RGB_ALPHA(ST_ACCENT, 55), 3.0f);
        uid_stroke_round(mem, 1.5f, 1.5f, (float)W - 3.0f, (float)H - 3.0f, rad, RGB_TO_ARGB(ST_ACCENT), 1.6f);
    } else {
        uid_stroke_round(mem, 1.0f, 1.0f, (float)W - 2.0f, (float)H - 2.0f, rad, RGB_TO_ARGB(ST_BORDER), 1.15f);
    }

    int clr_sz = (int)(22.0f * sc);
    int right_reserve = (int)(16.0f * sc);
    if (st->root->len > 0) {
        SetRect(&st->rc_clear, W - clr_sz - (int)(10.0f * sc), (int)(10.0f * sc),
                W - (int)(10.0f * sc), (int)(10.0f * sc) + clr_sz);
        right_reserve = clr_sz + (int)(18.0f * sc);
    } else {
        SetRectEmpty(&st->rc_clear);
    }

    int pad_x = (int)(16.0f * sc);
    float clip_x = (float)(pad_x - 4), clip_w = (float)(W - pad_x - right_reserve + 6);
    if (clip_w < 24.0f) clip_w = 24.0f;
    HRGN rgn = CreateRectRgn((int)clip_x, 4, (int)(clip_x + clip_w), H - 4);
    SelectClipRgn(mem, rgn);
    uid_set_clip(mem, clip_x, 4.0f, clip_w, (float)(H - 8));

    /* O(n) layout pass for root + active auxiliary slots */
    float base_px = 23.0f * sc;
    if (st->layout_dirty || st->cached_h != H) {
        MBox rb = layout_slot(mem, st->root, base_px);
        float avail_h = (float)H - 26.0f * sc;
        float tot_h = rb.ascent + rb.descent;
        if (st->frame_kind == MFRM_DEF_INT) tot_h = me_fmax(tot_h, base_px * 2.45f);
        else if (st->frame_kind == MFRM_SUM) tot_h = me_fmax(tot_h, base_px * 2.60f);
        else if (st->frame_kind == MFRM_LIMIT) tot_h = me_fmax(tot_h, base_px * 2.10f);
        if (tot_h > avail_h && avail_h > 24.0f) {
            float f = avail_h / tot_h;
            if (f < 0.60f) f = 0.60f;
            base_px *= f;
            layout_slot(mem, st->root, base_px);
        }
        if (st->frame_kind == MFRM_DEF_INT) {
            float lpx = me_pow_px(base_px);
            layout_slot(mem, st->aux[0], lpx);
            layout_slot(mem, st->aux[1], lpx);
        } else if (st->frame_kind == MFRM_DERIV) {
            float opx = me_pow_px(me_frac_px(base_px));
            layout_slot(mem, st->aux[0], opx);
        } else if (st->frame_kind == MFRM_LIMIT || st->frame_kind == MFRM_SUM) {
            float lpx = me_pow_px(base_px);
            layout_slot(mem, st->aux[0], lpx);
        }
        st->cached_base_px = base_px;
        st->cached_h = H;
        st->layout_dirty = 0;
    } else {
        base_px = st->cached_base_px;
    }

    MBox root_b = st->root->box;
    float axis = base_px * 0.30f;
    float baseline = ((float)H - (root_b.ascent + root_b.descent)) * 0.5f + root_b.ascent;
    float cur_x = (float)pad_x - st->scroll_x;
    float thick = base_px * 0.068f;
    if (thick < 1.2f) thick = 1.2f;

    /* Draw Contextual Live 2D Frame + All Editable Slots */
    if (st->frame_kind == MFRM_INDEF_INT || st->frame_kind == MFRM_DEF_INT) {
        float ih = me_fmax(base_px * 2.10f, (root_b.ascent + root_b.descent) * 1.08f);
        if (ih > (float)H - 20.0f * sc) ih = (float)H - 20.0f * sc;
        float iw = ih * 0.40f;
        float itop = (baseline - axis) - ih * 0.5f;
        math_draw_integral_sign(mem, cur_x, itop, ih, ST_ACCENT_DARK);
        float lim_w = 0.0f;
        if (st->frame_kind == MFRM_DEF_INT) {
            float lpx = me_pow_px(base_px);
            MBox lb = st->aux[0]->box, hb = st->aux[1]->box;
            lim_w = me_fmax(lb.w, hb.w);
            draw_slot(mem, st, st->aux[0], cur_x + iw * 0.85f, itop + ih - lb.descent * 0.35f, lpx, 1);
            draw_slot(mem, st, st->aux[1], cur_x + iw * 0.96f, itop + hb.ascent * 0.85f, lpx, 1);
        }
        cur_x += iw + lim_w + base_px * 0.28f;
        draw_slot(mem, st, st->root, cur_x, baseline, base_px, 1);
        cur_x += root_b.w + base_px * 0.32f;

        /* Trailing differential dx / dy / dz */
        MBox db = me_measure_w(mem, L"d", base_px * 0.95f, 0);
        me_draw_w(mem, L"d", cur_x, baseline, base_px * 0.95f, 0, ST_MUTED);
        wchar_t vw[4] = {(wchar_t)(st->frame_var[0] ? st->frame_var[0] : 'x'), 0};
        MBox vb = me_measure_w(mem, vw, base_px * 0.95f, 1);
        me_draw_w(mem, vw, cur_x + db.w, baseline, base_px * 0.95f, 1, ST_ACCENT_DARK);
        cur_x += db.w + vb.w;
    } else if (st->frame_kind == MFRM_DERIV) {
        float cpx = me_frac_px(base_px);
        float opx = me_pow_px(cpx);
        MBox dtop = me_measure_w(mem, L"d", cpx, 0);
        wchar_t vw[4] = {(wchar_t)(st->frame_var[0] ? st->frame_var[0] : 'x'), 0};
        MBox dvar = me_measure_w(mem, vw, cpx, 1);
        MBox ob = st->aux[0]->box;
        float num_w = dtop.w + ob.w + 2.0f;
        float den_w = dtop.w + dvar.w + ob.w + 2.0f;
        float frac_w = me_fmax(num_w, den_w) + base_px * 0.34f;
        float gap = base_px * 0.16f;
        float bar_y = baseline - axis;

        /* Top d^[editable order] */
        float nx = cur_x + (frac_w - num_w) * 0.5f;
        float nbase = bar_y - gap - dtop.descent;
        me_draw_w(mem, L"d", nx, nbase, cpx, 0, ST_ACCENT_DARK);
        draw_slot(mem, st, st->aux[0], nx + dtop.w + 1.0f, nbase - cpx * 0.38f, opx, 1);

        /* Fraction bar */
        uid_line(mem, cur_x + 3.0f, bar_y, cur_x + frac_w - 3.0f, bar_y, RGB_TO_ARGB(ST_ACCENT_DARK), thick);

        /* Bottom dx^(mirrored order text) */
        float dx = cur_x + (frac_w - den_w) * 0.5f;
        float dbase = bar_y + gap + dtop.ascent;
        me_draw_w(mem, L"d", dx, dbase, cpx, 0, ST_ACCENT_DARK);
        me_draw_w(mem, vw, dx + dtop.w, dbase, cpx, 1, ST_ACCENT_DARK);
        char obuf[32] = {0}; SOut oo = {obuf, 0, sizeof obuf, 0}; serialize_slot(st->aux[0], &oo);
        if (obuf[0] && strcmp(obuf, "1") != 0) {
            wchar_t ow[32];
            if (uid_to_wide_buf(obuf, ow, 32) >= 0)
                me_draw_w(mem, ow, dx + dtop.w + dvar.w + 1.0f, dbase - cpx * 0.38f, opx, 0, ST_ACCENT_DARK);
        }

        cur_x += frac_w + base_px * 0.16f;
        float ah = root_b.ascent + root_b.descent;
        float pw = me_paren_w(ah);
        math_draw_paren(mem, cur_x, baseline - root_b.ascent, ah, 0, ST_INK, thick);
        draw_slot(mem, st, st->root, cur_x + pw, baseline, base_px, 1);
        math_draw_paren(mem, cur_x + pw + root_b.w + 2.5f, baseline - root_b.ascent, ah, 1, ST_INK, thick);
        cur_x += pw * 2.0f + root_b.w + 3.0f;
    } else if (st->frame_kind == MFRM_LIMIT) {
        float lpx = me_pow_px(base_px);
        MBox lb = me_measure_w(mem, L"lim", base_px, 0);
        wchar_t vw[4] = {(wchar_t)(st->frame_var[0] ? st->frame_var[0] : 'x'), 0};
        MBox vb = me_measure_w(mem, vw, lpx, 1);
        MBox ab = me_measure_w(mem, L"\u2192", lpx, 0);
        MBox pb = st->aux[0]->box;
        char dir_c = st->frame_var[1];
        float dir_w = (dir_c == '+' || dir_c == '-')
                      ? me_measure_w(mem, dir_c == '+' ? L"+" : L"\u2212", lpx * 0.78f, 0).w : 0.0f;
        float sub_w = vb.w + lpx * 0.28f + ab.w + pb.w + dir_w + 4.0f;
        float sub_a = me_fmax(vb.ascent, pb.ascent);
        float sub_d = me_fmax(vb.descent, pb.descent);
        float col_w = me_fmax(lb.w, sub_w);
        float comb_a = me_fmax(root_b.ascent, lb.ascent);
        float comb_d = me_fmax(root_b.descent, lb.descent + 3.0f + sub_a + sub_d);
        baseline = ((float)H - (comb_a + comb_d)) * 0.5f + comb_a;

        me_draw_w(mem, L"lim", cur_x + (col_w - lb.w) * 0.5f, baseline, base_px, 0, ST_ACCENT_DARK);
        float sx = cur_x + (col_w - sub_w) * 0.5f;
        float sy = baseline + lb.descent + 3.0f + sub_a;
        me_draw_w(mem, vw, sx, sy, lpx, 1, ST_INK_SOFT);
        me_draw_w(mem, L"\u2192", sx + vb.w + lpx * 0.14f, sy, lpx, 0, ST_ACCENT_DARK);
        float px0 = sx + vb.w + lpx * 0.28f + ab.w + 2.0f;
        draw_slot(mem, st, st->aux[0], px0, sy, lpx, 1);
        if (dir_c == '+' || dir_c == '-') {
            me_draw_w(mem, dir_c == '+' ? L"+" : L"\u2212", px0 + pb.w + 3.0f, sy - lpx * 0.36f,
                      lpx * 0.78f, 0, ST_ACCENT_DARK);
        }
        cur_x += col_w + base_px * 0.30f;
        draw_slot(mem, st, st->root, cur_x, baseline, base_px, 1);
        cur_x += root_b.w;
    } else if (st->frame_kind == MFRM_SUM) {
        float lpx = me_pow_px(base_px);
        float sh = base_px * 1.44f;
        float sw = base_px * 1.08f;
        MBox infb = me_measure_w(mem, L"\u221E", lpx, 0);
        wchar_t vw[4] = {(wchar_t)(st->frame_var[0] ? st->frame_var[0] : 'n'), 0};
        MBox vb = me_measure_w(mem, vw, lpx, 1);
        MBox eqb = me_measure_w(mem, L"=", lpx, 0);
        MBox lob = st->aux[0]->box;
        float lo_w = vb.w + eqb.w + lob.w + lpx * 0.22f + 4.0f;
        float lo_a = me_fmax(vb.ascent, lob.ascent);
        float lo_d = me_fmax(vb.descent, lob.descent);
        float col_w = me_fmax(sw, me_fmax(infb.w, lo_w));
        float sum_a = sh * 0.5f + axis + infb.ascent + infb.descent + 2.0f;
        float sum_d = sh * 0.5f - axis + lo_a + lo_d + 4.0f;
        float comb_a = me_fmax(root_b.ascent, sum_a);
        float comb_d = me_fmax(root_b.descent, sum_d);
        baseline = ((float)H - (comb_a + comb_d)) * 0.5f + comb_a;

        float top = (baseline - axis) - sh * 0.5f;
        math_draw_sigma_sign(mem, cur_x + (col_w - sw) * 0.5f, top, sw, sh, ST_ACCENT_DARK);
        me_draw_w(mem, L"\u221E", cur_x + (col_w - infb.w) * 0.5f, top - 2.0f - infb.descent, lpx, 0, ST_INK_SOFT);
        float sx = cur_x + (col_w - lo_w) * 0.5f;
        float sy = top + sh + 4.0f + lo_a;
        me_draw_w(mem, vw, sx, sy, lpx, 1, ST_INK_SOFT);
        me_draw_w(mem, L"=", sx + vb.w + lpx * 0.08f, sy, lpx, 0, ST_INK_SOFT);
        draw_slot(mem, st, st->aux[0], sx + vb.w + eqb.w + lpx * 0.22f + 2.0f, sy, lpx, 1);

        cur_x += col_w + base_px * 0.30f;
        draw_slot(mem, st, st->root, cur_x, baseline, base_px, 1);
        cur_x += root_b.w;
    } else {
        if (st->frame_kind == MFRM_PREFIX && st->frame_var[0]) {
            wchar_t pw[48];
            if (uid_to_wide_buf(st->frame_var, pw, 48) >= 0) {
                MBox pb2 = me_measure_w(mem, pw, base_px * 0.88f, 0);
                me_draw_w(mem, pw, cur_x, baseline, base_px * 0.88f, 0, ST_MUTED);
                cur_x += pb2.w + base_px * 0.30f;
            }
        }
        if (st->root->len == 0 && st->placeholder[0] && !st->focused) {
            uid_text(mem, (int)cur_x + 2, 0, W - (int)cur_x - right_reserve, H, st->placeholder,
                     me_font(13.5f * sc, 0, 1), ST_MUTED, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
        }
        draw_slot(mem, st, st->root, cur_x, baseline, base_px, st->focused ? 0 : 0);
        cur_x += root_b.w;
    }

    st->content_total_w = (cur_x + st->scroll_x) - (float)pad_x;

    /* Smooth horizontal follow of caret */
    if (st->focused) {
        float vis_left = (float)pad_x + 4.0f;
        float vis_right = (float)(W - right_reserve - 6);
        if (st->last_caret_x > vis_right) {
            st->scroll_x += (st->last_caret_x - vis_right) + 28.0f * sc;
            InvalidateRect(win, NULL, FALSE);
        } else if (st->last_caret_x < vis_left && st->scroll_x > 0) {
            st->scroll_x -= (vis_left - st->last_caret_x) + 28.0f * sc;
            if (st->scroll_x < 0) st->scroll_x = 0;
            InvalidateRect(win, NULL, FALSE);
        }
    }

    /* Subtle horizontal scroll overflow edge fades */
    if (st->scroll_x > 2.0f) {
        uid_fill_grad_round(mem, clip_x, 4.0f, 18.0f * sc, (float)(H - 8), 0,
                            RGB_ALPHA(canvas_bg, 235), RGB_ALPHA(canvas_bg, 0), 0);
    }
    if (cur_x > clip_x + clip_w - 4.0f) {
        uid_fill_grad_round(mem, clip_x + clip_w - 18.0f * sc, 4.0f, 18.0f * sc, (float)(H - 8), 0,
                            RGB_ALPHA(canvas_bg, 0), RGB_ALPHA(canvas_bg, 235), 0);
    }

    uid_reset_clip(mem);
    SelectClipRgn(mem, NULL);
    DeleteObject(rgn);

    /* Inline clear '×' button */
    if (st->root->len > 0 && st->rc_clear.right > st->rc_clear.left) {
        float cx0 = (float)st->rc_clear.left, cy0 = (float)st->rc_clear.top;
        float cw = (float)(st->rc_clear.right - st->rc_clear.left);
        uid_fill_ellipse(mem, cx0, cy0, cw, cw,
                         st->hover_clear ? RGB_ALPHA(ST_WARN_FG, 34) : RGB_ALPHA(ST_MUTED, 22));
        float pad = cw * 0.30f;
        unsigned int xc = st->hover_clear ? RGB_TO_ARGB(ST_WARN_FG) : RGB_TO_ARGB(ST_MUTED);
        uid_line(mem, cx0 + pad, cy0 + pad, cx0 + cw - pad, cy0 + cw - pad, xc, 1.5f);
        uid_line(mem, cx0 + cw - pad, cy0 + pad, cx0 + pad, cy0 + cw - pad, xc, 1.5f);
    }

    /* Quiet contextual navigation micro-hint at bottom-right (or autocomplete chips if typing a word!) */
    if (st->ac_count > 0 && st->focused) {
        HFONT acf = me_font(11.5f * sc, 0, 1);
        int ch = (int)(21.0f * sc);
        int cy = H - ch - (int)(6.0f * sc);
        int rx = W - (int)(10.0f * sc);
        for (int i = st->ac_count - 1; i >= 0; i--) {
            const AutocompleteDef *d = &ac_table[st->ac_matches[i]];
            char chip[64];
            if (i == st->ac_sel) snprintf(chip, sizeof chip, "Tab %s · %s", d->label, d->hint);
            else snprintf(chip, sizeof chip, "%s", d->label);
            int tw = uid_measure_text(mem, chip, acf) + (int)(14.0f * sc);
            rx -= tw;
            if (rx < pad_x) { SetRectEmpty(&st->ac_rects[i]); continue; }
            SetRect(&st->ac_rects[i], rx, cy, rx + tw, cy + ch);
            int hi = (i == st->ac_sel || i == st->ac_hover);
            uid_fill_round(mem, (float)rx, (float)cy, (float)tw, (float)ch, (float)ch * 0.45f,
                           hi ? RGB_TO_ARGB(ST_ACCENT_SOFT) : RGB_TO_ARGB(ST_SURFACE));
            uid_stroke_round(mem, (float)rx + 0.5f, (float)cy + 0.5f, (float)tw - 1.0f, (float)ch - 1.0f,
                             (float)ch * 0.45f, hi ? RGB_TO_ARGB(ST_ACCENT) : RGB_TO_ARGB(ST_BORDER), 1.0f);
            uid_text(mem, rx, cy, tw, ch, chip, acf, hi ? ST_ACCENT_DARK : ST_INK_SOFT,
                     DT_CENTER | DT_VCENTER | DT_SINGLELINE);
            rx -= (int)(4.0f * sc);
        }
    } else {
        const char *hint = me_context_hint(st);
        if (hint) {
            HFONT hf = me_font(11.0f * sc, 0, 1);
            int hw = uid_measure_text(mem, hint, hf) + (int)(14.0f * sc);
            int hh = (int)(19.0f * sc);
            int hx = W - hw - (int)(10.0f * sc);
            int hy = H - hh - (int)(6.0f * sc);
            uid_fill_round(mem, (float)hx, (float)hy, (float)hw, (float)hh, (float)hh * 0.5f, RGB_TO_ARGB(ST_ACCENT_SOFT));
            uid_text(mem, hx, hy, hw, hh, hint, hf, ST_ACCENT_DARK, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        }
    }

    uid_end();
    BitBlt(dc, 0, 0, W, H, mem, 0, 0, SRCCOPY);
}

/* ==================== Window Procedure ==================== */

static LRESULT CALLBACK me_proc(HWND win, UINT msg, WPARAM wp, LPARAM lp) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    switch (msg) {
    case WM_CREATE:
        st = calloc(1, sizeof *st);
        if (!st) return -1;
        st->root = slot_new(NULL, 0, 0);
        st->aux[0] = slot_new(NULL, 0, 0);
        st->aux[1] = slot_new(NULL, 0, 0);
        st->cur_slot = st->root;
        st->sel_anchor = -1;
        st->ac_hover = -1;
        st->dpi = uid_window_dpi(win);
        st->caret_on = 1;
        st->layout_dirty = 1;
        SetWindowLongPtrW(win, GWLP_USERDATA, (LONG_PTR)st);
        return 0;
    case WM_ERASEBKGND:
        return 1;
    case WM_SETFOCUS:
        if (st) {
            st->focused = 1;
            me_reset_blink(win, st);
            update_autocomplete(st);
            me_notify(win, st, MEN_FOCUS);
            InvalidateRect(win, NULL, FALSE);
        }
        return 0;
    case WM_KILLFOCUS:
        if (st) {
            st->focused = 0;
            st->dragging = 0;
            st->ac_count = 0;
            clear_selection_state(st);
            KillTimer(win, ME_TIMER_CARET);
            InvalidateRect(win, NULL, FALSE);
        }
        return 0;
    case WM_TIMER:
        if (wp == ME_TIMER_CARET && st && st->focused) {
            st->caret_on = !st->caret_on;
            InvalidateRect(win, NULL, FALSE);
        }
        return 0;
    case WM_MOUSEWHEEL:
        if (st) {
            int delta = GET_WHEEL_DELTA_WPARAM(wp);
            RECT rc; GetClientRect(win, &rc);
            float max_scr = st->content_total_w - (float)rc.right + 48.0f * ((float)st->dpi / 96.0f);
            if (max_scr < 0) max_scr = 0;
            st->scroll_x -= (float)delta * 0.45f;
            if (st->scroll_x < 0) st->scroll_x = 0;
            if (st->scroll_x > max_scr) st->scroll_x = max_scr;
            InvalidateRect(win, NULL, FALSE);
        }
        return 0;
    case WM_LBUTTONDOWN:
        if (st) {
            int x = GET_X_LPARAM(lp), y = GET_Y_LPARAM(lp);
            POINT pt = {x, y};
            SetFocus(win);
            me_reset_blink(win, st);

            if (st->root->len > 0 && PtInRect(&st->rc_clear, pt)) {
                mathedit_clear(win);
                return 0;
            }
            for (int i = 0; i < st->ac_count; i++) {
                if (PtInRect(&st->ac_rects[i], pt)) {
                    accept_autocomplete(win, st, i);
                    InvalidateRect(win, NULL, FALSE);
                    return 0;
                }
            }

            int shift = (GetKeyState(VK_SHIFT) & 0x8000) != 0;
            MSlot *hs = NULL; int hc = 0; int hit_reg = -1;
            if (st->frame_kind == MFRM_DEF_INT) {
                if (hit_test_slot(st->aux[0], (float)x, (float)y, &hs, &hc)) hit_reg = 1;
                else if (hit_test_slot(st->aux[1], (float)x, (float)y, &hs, &hc)) hit_reg = 2;
            } else if (st->frame_kind == MFRM_DERIV || st->frame_kind == MFRM_LIMIT || st->frame_kind == MFRM_SUM) {
                if (hit_test_slot(st->aux[0], (float)x, (float)y, &hs, &hc)) hit_reg = 1;
            }
            if (hit_reg < 0 && hit_test_slot(st->root, (float)x, (float)y, &hs, &hc)) hit_reg = 0;

            if (hit_reg >= 0 && hs) {
                if (shift && hit_reg == st->active_region && hs == st->cur_slot) {
                    if (st->sel_anchor < 0) st->sel_anchor = st->caret;
                    st->caret = hc;
                    st->selected_all = 0;
                } else {
                    st->active_region = hit_reg;
                    st->cur_slot = hs;
                    st->caret = hc;
                    st->sel_anchor = hc;
                    st->selected_all = 0;
                }
            } else {
                st->active_region = 0;
                st->cur_slot = st->root;
                st->caret = (float)x < st->root->x ? 0 : st->root->len;
                st->sel_anchor = st->caret;
                st->selected_all = 0;
            }
            st->dragging = 1;
            SetCapture(win);
            update_autocomplete(st);
            InvalidateRect(win, NULL, FALSE);
        }
        return 0;
    case WM_MOUSEMOVE:
        if (st) {
            int x = GET_X_LPARAM(lp), y = GET_Y_LPARAM(lp);
            POINT pt = {x, y};
            if (st->dragging) {
                int nc = nearest_caret_in_slot(st->cur_slot, (float)x);
                if (nc != st->caret) {
                    st->caret = nc;
                    st->selected_all = 0;
                    InvalidateRect(win, NULL, FALSE);
                }
                return 0;
            }
            int hc = (st->root->len > 0 && PtInRect(&st->rc_clear, pt));
            int ha = -1;
            for (int i = 0; i < st->ac_count; i++) if (PtInRect(&st->ac_rects[i], pt)) { ha = i; break; }
            if (hc != st->hover_clear || ha != st->ac_hover) {
                st->hover_clear = hc;
                st->ac_hover = ha;
                InvalidateRect(win, NULL, FALSE);
            }
            SetCursor(LoadCursor(NULL, (hc || ha >= 0) ? IDC_HAND : IDC_IBEAM));
        }
        return 0;
    case WM_LBUTTONUP:
        if (st && st->dragging) {
            st->dragging = 0;
            if (GetCapture() == win) ReleaseCapture();
            if (st->sel_anchor == st->caret) st->sel_anchor = -1;
            InvalidateRect(win, NULL, FALSE);
        }
        return 0;
    case WM_CAPTURECHANGED:
        if (st) st->dragging = 0;
        return 0;
    case WM_LBUTTONDBLCLK:
        if (st) {
            SetFocus(win);
            st->dragging = 0;
            if (GetCapture() == win) ReleaseCapture();
            if (st->cur_slot != active_root(st) && !has_range_sel(st) && st->cur_slot->len > 0) {
                st->sel_anchor = 0; st->caret = st->cur_slot->len; st->selected_all = 0;
            } else {
                st->selected_all = 1; st->sel_anchor = -1;
            }
            InvalidateRect(win, NULL, FALSE);
        }
        return 0;
    case WM_RBUTTONUP:
        if (st) {
            SetFocus(win);
            POINT pt = {GET_X_LPARAM(lp), GET_Y_LPARAM(lp)};
            ClientToScreen(win, &pt);
            me_show_context_menu(win, st, pt.x, pt.y);
        }
        return 0;
    case WM_KEYDOWN:
        if (st) {
            me_reset_blink(win, st);
            int ctrl = (GetKeyState(VK_CONTROL) & 0x8000) != 0;
            int shift = (GetKeyState(VK_SHIFT) & 0x8000) != 0;
            if (ctrl && wp == 'Z') { if (shift) mathedit_redo(win); else mathedit_undo(win); return 0; }
            if (ctrl && wp == 'Y') { mathedit_redo(win); return 0; }
            if (ctrl && wp == 'A') { st->selected_all = 1; st->sel_anchor = -1; st->ac_count = 0; InvalidateRect(win, NULL, FALSE); return 0; }
            if (ctrl && wp == 'C') { me_copy_clipboard(win, st, shift); return 0; }
            if (ctrl && wp == 'V') { me_paste_clipboard(win, st); InvalidateRect(win, NULL, FALSE); return 0; }
            if (ctrl && wp == 'X') {
                me_copy_clipboard(win, st, 0);
                if (!has_range_sel(st)) st->selected_all = 1;
                me_backspace(win, st);
                InvalidateRect(win, NULL, FALSE);
                return 0;
            }
            switch (wp) {
            case VK_LEFT:   me_move_left(st, shift, ctrl); update_autocomplete(st); break;
            case VK_RIGHT:  me_move_right(st, shift, ctrl); update_autocomplete(st); break;
            case VK_UP:     me_move_vertical(st, 0); update_autocomplete(st); break;
            case VK_DOWN:   me_move_vertical(st, 1); update_autocomplete(st); break;
            case VK_TAB:
                if (st->ac_count > 0) accept_autocomplete(win, st, st->ac_sel);
                else { me_move_right(st, 0, 0); update_autocomplete(st); }
                break;
            case VK_ESCAPE:
                if (st->ac_count > 0) { st->ac_count = 0; st->ac_dismissed = 1; }
                else clear_selection_state(st);
                break;
            case VK_HOME:
                if (shift) { if (st->sel_anchor < 0) st->sel_anchor = st->caret; st->caret = 0; }
                else { clear_selection_state(st); st->cur_slot = active_root(st); st->caret = 0; }
                update_autocomplete(st);
                break;
            case VK_END:
                if (shift) { if (st->sel_anchor < 0) st->sel_anchor = st->caret; st->caret = st->cur_slot->len; }
                else { clear_selection_state(st); st->cur_slot = active_root(st); st->caret = st->cur_slot->len; }
                update_autocomplete(st);
                break;
            case VK_BACK:   me_backspace(win, st); break;
            case VK_DELETE: me_delete_key(win, st); break;
            case VK_RETURN: st->ac_count = 0; me_notify(win, st, MEN_SUBMIT); return 0;
            default:        return DefWindowProcW(win, msg, wp, lp);
            }
            InvalidateRect(win, NULL, FALSE);
        }
        return 0;
    case WM_CHAR:
        if (st && !(GetKeyState(VK_CONTROL) & 0x8000)) {
            me_reset_blink(win, st);
            me_handle_char(win, st, (wchar_t)wp);
            InvalidateRect(win, NULL, FALSE);
        }
        return 0;
    case WM_PAINT: {
        PAINTSTRUCT ps;
        HDC dc = BeginPaint(win, &ps);
        RECT rc; GetClientRect(win, &rc);
        if (rc.right > 0 && rc.bottom > 0 && st) me_paint(win, dc, st, rc.right, rc.bottom);
        EndPaint(win, &ps);
        return 0;
    }
    case WM_SETTEXT:
        if (st && lp) {
            const wchar_t *ws = (const wchar_t *)lp;
            int n = WideCharToMultiByte(CP_UTF8, 0, ws, -1, NULL, 0, NULL, NULL);
            if (n > 0) {
                char *u8 = malloc((size_t)n);
                if (u8) {
                    WideCharToMultiByte(CP_UTF8, 0, ws, -1, u8, n, NULL, NULL);
                    mathedit_set_expr(win, u8);
                    me_notify(win, st, MEN_CHANGE);
                    free(u8);
                }
            }
            return TRUE;
        }
        return FALSE;
    case WM_DESTROY:
        if (st) {
            KillTimer(win, ME_TIMER_CARET);
            clear_stack(st->undo_stack, &st->undo_n);
            clear_stack(st->redo_stack, &st->redo_n);
            me_free_backbuf(st);
            slot_free(st->root);
            slot_free(st->aux[0]);
            slot_free(st->aux[1]);
            free(st);
            SetWindowLongPtrW(win, GWLP_USERDATA, 0);
        }
        return 0;
    }
    return DefWindowProcW(win, msg, wp, lp);
}

/* ==================== Public API ==================== */

int mathedit_register(HINSTANCE inst) {
    WNDCLASSW wc = {0};
    wc.hInstance = inst;
    wc.lpszClassName = MATHEDIT_CLASS;
    wc.lpfnWndProc = me_proc;
    wc.hCursor = LoadCursor(NULL, IDC_IBEAM);
    wc.style = CS_HREDRAW | CS_VREDRAW | CS_DBLCLKS;
    return RegisterClassW(&wc) != 0;
}

void mathedit_set_expr(HWND win, const char *expr) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    clear_stack(st->undo_stack, &st->undo_n);
    clear_stack(st->redo_stack, &st->redo_n);
    slot_free(st->root);
    st->root = slot_new(NULL, 0, 0);
    clear_selection_state(st);
    st->scroll_x = 0;
    st->ac_count = 0;
    populate_slot_from_expr(st->root, expr);
    st->active_region = 0;
    st->cur_slot = st->root;
    st->caret = st->root->len;
    st->layout_dirty = 1;
    InvalidateRect(win, NULL, FALSE);
}

int mathedit_get_expr(HWND win, char *buf, size_t cap) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st || !buf || cap < 2) return 0;
    buf[0] = 0;
    SOut o = {buf, 0, cap, 0};
    serialize_slot(st->root, &o);
    return !o.full;
}

void mathedit_set_aux(HWND win, int slot_idx, const char *expr) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st || (slot_idx != 1 && slot_idx != 2)) return;
    int ai = slot_idx - 1;
    slot_free(st->aux[ai]);
    st->aux[ai] = slot_new(NULL, 0, 0);
    populate_slot_from_expr(st->aux[ai], expr);
    if (st->active_region == slot_idx) {
        st->cur_slot = st->aux[ai];
        st->caret = st->aux[ai]->len;
    }
    st->layout_dirty = 1;
    InvalidateRect(win, NULL, FALSE);
}

int mathedit_get_aux(HWND win, int slot_idx, char *buf, size_t cap) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st || !buf || cap < 2 || (slot_idx != 1 && slot_idx != 2)) return 0;
    buf[0] = 0;
    SOut o = {buf, 0, cap, 0};
    serialize_slot(st->aux[slot_idx - 1], &o);
    return !o.full;
}

void mathedit_set_frame(HWND win, MathFrameKind kind, const char *var_or_prefix) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    st->frame_kind = kind;
    snprintf(st->frame_var, sizeof st->frame_var, "%s", var_or_prefix ? var_or_prefix : "");
    if (kind != MFRM_DEF_INT && st->active_region == 2) {
        st->active_region = 0; st->cur_slot = st->root; st->caret = st->root->len;
    }
    if (kind != MFRM_DEF_INT && kind != MFRM_DERIV && kind != MFRM_LIMIT && kind != MFRM_SUM && st->active_region == 1) {
        st->active_region = 0; st->cur_slot = st->root; st->caret = st->root->len;
    }
    st->layout_dirty = 1;
    InvalidateRect(win, NULL, FALSE);
}

int mathedit_get_latex(HWND win, char *buf, size_t cap) {
    char expr[4096] = {0};
    if (!mathedit_get_expr(win, expr, sizeof expr) || !expr[0]) return 0;
    MTree mt; mtree_init(&mt);
    int ok = mtree_parse(&mt, expr) && mtree_to_latex(&mt, 0, buf, cap);
    mtree_free(&mt);
    return ok;
}

void mathedit_insert_tpl(HWND win, MathTplKind kind, const char *arg) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    SetFocus(win);
    me_reset_blink(win, st);
    if (kind == MTPL_BACKSPACE) {
        me_backspace(win, st);
        InvalidateRect(win, NULL, FALSE);
        return;
    }
    push_undo(st);
    me_insert_template_internal(st, kind, arg);
    update_autocomplete(st);
    me_notify(win, st, MEN_CHANGE);
    InvalidateRect(win, NULL, FALSE);
}

void mathedit_nav(HWND win, MathNavDir dir) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    SetFocus(win);
    me_reset_blink(win, st);
    switch (dir) {
    case MNAV_LEFT:  me_move_left(st, 0, 0); break;
    case MNAV_RIGHT: me_move_right(st, 0, 0); break;
    case MNAV_UP:    me_move_vertical(st, 0); break;
    case MNAV_DOWN:  me_move_vertical(st, 1); break;
    }
    update_autocomplete(st);
    InvalidateRect(win, NULL, FALSE);
}

void mathedit_clear(HWND win) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    push_undo(st);
    MSlot **target = st->active_region == 1 ? &st->aux[0] : (st->active_region == 2 ? &st->aux[1] : &st->root);
    slot_free(*target);
    *target = slot_new(NULL, 0, 0);
    st->cur_slot = *target;
    st->caret = 0;
    clear_selection_state(st);
    st->scroll_x = 0;
    st->ac_count = 0;
    st->layout_dirty = 1;
    me_notify(win, st, MEN_CHANGE);
    InvalidateRect(win, NULL, FALSE);
}

void mathedit_focus_all(HWND win) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    SetFocus(win);
    st->selected_all = 1;
    st->sel_anchor = -1;
    InvalidateRect(win, NULL, FALSE);
}

int mathedit_undo(HWND win) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st || st->undo_n <= 0) return 0;
    if (st->redo_n >= ME_UNDO_CAP) {
        snap_free(&st->redo_stack[0]);
        memmove(&st->redo_stack[0], &st->redo_stack[1], (ME_UNDO_CAP - 1) * sizeof(MESnap));
        st->redo_n = ME_UNDO_CAP - 1;
    }
    st->redo_stack[st->redo_n++] = capture_snap(st);
    MESnap sn = st->undo_stack[--st->undo_n];
    restore_snap(st, &sn);
    update_autocomplete(st);
    me_notify(win, st, MEN_CHANGE);
    InvalidateRect(win, NULL, FALSE);
    return 1;
}

int mathedit_redo(HWND win) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st || st->redo_n <= 0) return 0;
    if (st->undo_n >= ME_UNDO_CAP) {
        snap_free(&st->undo_stack[0]);
        memmove(&st->undo_stack[0], &st->undo_stack[1], (ME_UNDO_CAP - 1) * sizeof(MESnap));
        st->undo_n = ME_UNDO_CAP - 1;
    }
    st->undo_stack[st->undo_n++] = capture_snap(st);
    MESnap sn = st->redo_stack[--st->redo_n];
    restore_snap(st, &sn);
    update_autocomplete(st);
    me_notify(win, st, MEN_CHANGE);
    InvalidateRect(win, NULL, FALSE);
    return 1;
}

int mathedit_can_undo(HWND win) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    return st ? (st->undo_n > 0) : 0;
}

int mathedit_can_redo(HWND win) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    return st ? (st->redo_n > 0) : 0;
}

void mathedit_set_error_state(HWND win, int is_err) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    int v = is_err ? 1 : 0;
    if (st->error_state != v) { st->error_state = v; InvalidateRect(win, NULL, FALSE); }
}

int mathedit_has_autocomplete(HWND win) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    return st ? (st->ac_count > 0) : 0;
}

void mathedit_set_placeholder(HWND win, const char *utf8) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    snprintf(st->placeholder, sizeof st->placeholder, "%s", utf8 ? utf8 : "");
    InvalidateRect(win, NULL, FALSE);
}

void mathedit_set_dpi(HWND win, int dpi) {
    MEState *st = (MEState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (st && dpi > 0) { st->dpi = dpi; st->layout_dirty = 1; InvalidateRect(win, NULL, FALSE); }
}

void mathedit_refresh_theme(HWND win) {
    InvalidateRect(win, NULL, FALSE);
}
