#ifndef MD_MATHVIEW_H
#define MD_MATHVIEW_H
#include <windows.h>
#include "mathfmt.h"
#include "work.h"

#define MATHVIEW_CLASS L"ShinkouMathView"

/* Metrics returned by 2D math box measurement */
typedef struct {
    float w;
    float ascent;   /* distance above baseline */
    float descent;  /* distance below baseline */
} MBox;

/* Reusable 2D mathematical expression renderer on any Win32 HDC (shared by MathView & MathEdit!) */
MBox math_measure_node(HDC dc, const MTree *t, int id, float font_px);
void math_draw_node(HDC dc, const MTree *t, int id, float x, float baseline_y, float font_px, COLORREF color);

/* Stretchy anti-aliased delimiters & symbols (reused by MathEdit too!) */
void math_draw_paren(HDC dc, float x, float top, float h, int is_right, COLORREF color, float thick);
void math_draw_radical(HDC dc, float x, float top, float content_w, float content_h, COLORREF color, float thick);
void math_draw_integral_sign(HDC dc, float x, float top, float h, COLORREF color);
void math_draw_sigma_sign(HDC dc, float x, float top, float w, float h, COLORREF color);

/* Status badge kind shown at top of Result Card */
typedef enum {
    MV_BADGE_NONE = 0,
    MV_BADGE_OK,      /* green: elementary / verified */
    MV_BADGE_WARN,    /* rose/red: proved non-elementary or error */
    MV_BADGE_INFO     /* indigo: RootSum / special function / series */
} MVBadgeKind;

/* Register MATHVIEW_CLASS window class */
int mathview_register(HINSTANCE inst);

/* Set structured 2D math display content on a MathView window */
void mathview_set_math(HWND win, MVBadgeKind badge_kind, const char *badge_text,
                       const MTree *tree, const char *notes);

/* Set multi-formula content (e.g., family batch results, multiple equations) */
void mathview_set_multi(HWND win, MVBadgeKind badge_kind, const char *badge_text,
                        const char *const *exprs, int count, const char *notes);

/* Set clean formatted plain-text view (stats, root lists, notes) */
void mathview_set_text(HWND win, const char *title, const char *body, int is_error);

/* Set rich card-based 2D derivation & proof steps document */
void mathview_set_steps(HWND win, const char *steps_text);

/* Set rich visual KPI + 2-column Statistics Dashboard (respects exact vs approx mode) */
void mathview_set_stats(HWND win, const StatsReport *sr, int show_exact);

/* Attach an optional visual [0, 1] probability bar gauge below the current 2D formula */
void mathview_set_prob_gauge(HWND win, int enabled, double prob_val);

/* Export currently displayed primary formula as LaTeX (returns 1 if available) */
int mathview_get_latex(HWND win, char *buf, size_t cap);

/* Adjust DPI scale & zoom (70..160 percent) */
void mathview_set_dpi(HWND win, int dpi);
void mathview_set_zoom(HWND win, int pct);
int  mathview_get_zoom(HWND win);

#endif
