#ifndef MD_MATHEDIT_H
#define MD_MATHEDIT_H
#include <windows.h>

#define MATHEDIT_CLASS L"ShinkouMathEdit"

/* WM_COMMAND notification codes sent to parent window */
#define MEN_CHANGE 0x0300   /* formula or bound/order changed */
#define MEN_SUBMIT 0x0301   /* user pressed Enter -> trigger calculation */
#define MEN_FOCUS  0x0302   /* editor received keyboard focus */

/* Visual 2D template kinds inserted directly onto the live formula */
typedef enum {
    MTPL_FRAC = 0,   /* stacked fraction a / b */
    MTPL_POW,        /* superscript ^□ */
    MTPL_SQ,         /* ^2 (auto-exits to baseline) */
    MTPL_CUBE,       /* ^3 (auto-exits to baseline) */
    MTPL_INV,        /* ^(-1) (auto-exits to baseline) */
    MTPL_SQRT,       /* square root √□ */
    MTPL_CBRT,       /* cube root ∛□ */
    MTPL_NROOT,      /* n-th root ⁿ√□ */
    MTPL_EXP,        /* e^□ */
    MTPL_POW10,      /* 10^□ */
    MTPL_ABS,        /* |□| */
    MTPL_PAREN,      /* (□) */
    MTPL_PI,         /* π */
    MTPL_FUNC,       /* named function f(□) using arg */
    MTPL_FUNC_POW2,  /* named function squared f(□)^2 using arg (e.g. sin, cos) */
    MTPL_TEXT,       /* digit, variable, constant, or operator */
    MTPL_EXPR,       /* pre-parsed 2D formula snippet */
    MTPL_FACT,       /* factorial ! */
    MTPL_BACKSPACE   /* backspace key */
} MathTplKind;

/* Directional cursor navigation (for on-screen arrow pad) */
typedef enum {
    MNAV_LEFT = 0,
    MNAV_RIGHT,
    MNAV_UP,
    MNAV_DOWN
} MathNavDir;

/* Live editable 2D contextual mathematical framing */
typedef enum {
    MFRM_NONE = 0,      /* pure formula */
    MFRM_INDEF_INT,     /* ∫ [main] d(var) */
    MFRM_DEF_INT,       /* ∫_[aux1]^[aux2] [main] d(var) — ALL 3 SLOTS DIRECTLY EDITABLE! */
    MFRM_DERIV,         /* d^[aux1]/d(var)^[aux1] ([main]) — ORDER & FUNC DIRECTLY EDITABLE! */
    MFRM_LIMIT,         /* lim_{x→[aux1]} [main] — TARGET POINT & FUNC DIRECTLY EDITABLE! */
    MFRM_SUM,           /* Σ_{n=[aux1]}^∞ [main] — START INDEX & TERM DIRECTLY EDITABLE! */
    MFRM_PREFIX         /* prefix = [main] (e.g. f(x) = ...) */
} MathFrameKind;

int  mathedit_register(HINSTANCE inst);

/* Set/get main formula slot (0) — parses ASCII/Unicode/LaTeX into live 2D slots */
void mathedit_set_expr(HWND win, const char *expr);
int  mathedit_get_expr(HWND win, char *buf, size_t cap);

/* Set/get live editable auxiliary 2D slots: slot_idx 1 = lower bound / deriv order, 2 = upper bound */
void mathedit_set_aux(HWND win, int slot_idx, const char *expr);
int  mathedit_get_aux(HWND win, int slot_idx, char *buf, size_t cap);

/* Configure live contextual 2D framing (integral bounds, derivative order, prefix) */
void mathedit_set_frame(HWND win, MathFrameKind kind, const char *var_or_prefix);

/* Export full live 2D formula as LaTeX */
int  mathedit_get_latex(HWND win, char *buf, size_t cap);

/* Insert visual 2D template at caret (wraps active selection) & directional navigation */
void mathedit_insert_tpl(HWND win, MathTplKind kind, const char *arg);
void mathedit_nav(HWND win, MathNavDir dir);

/* Clear / Focus / Select All / Undo / Redo */
void mathedit_clear(HWND win);
void mathedit_focus_all(HWND win);
int  mathedit_undo(HWND win);
int  mathedit_redo(HWND win);
int  mathedit_can_undo(HWND win);
int  mathedit_can_redo(HWND win);

/* Validation state, autocomplete status, placeholder, DPI, theme refresh */
void mathedit_set_error_state(HWND win, int is_err);
int  mathedit_has_autocomplete(HWND win);
void mathedit_set_placeholder(HWND win, const char *utf8);
void mathedit_set_dpi(HWND win, int dpi);
void mathedit_refresh_theme(HWND win);

#endif
