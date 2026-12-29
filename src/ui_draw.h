#ifndef MD_UI_DRAW_H
#define MD_UI_DRAW_H
#include <windows.h>

/* Color Packing Helpers */
#define ARGB_MK(a,r,g,b) (((unsigned int)(a)<<24)|((unsigned int)(r)<<16)|((unsigned int)(g)<<8)|(unsigned int)(b))
#define RGB_TO_ARGB(c)   ARGB_MK(255, GetRValue(c), GetGValue(c), GetBValue(c))
#define RGB_ALPHA(c,a)   ARGB_MK((a), GetRValue(c), GetGValue(c), GetBValue(c))

/* Minimalist Apple / Notion Studio Palette (Light & Dark) */
typedef struct {
    COLORREF bg;          /* main stage background (#F6F7F9 / #13161B) */
    COLORREF surface;     /* elevated white / dark-slate panel (#FFFFFF / #1A1E26) */
    COLORREF card;        /* alias for surface */
    COLORREF card_soft;   /* subtle tinted recessed well (#F2F4F7 / #212630) */
    COLORREF track;       /* segmented control track (#EEF1F5 / #232833) */
    COLORREF border;      /* whisper hairline border (#E3E7EE / #2D3340) */
    COLORREF border_hi;   /* interactive hover border (#CBD3DF / #424B5E) */
    COLORREF topbar;      /* crisp top navigation bar (#FFFFFF / #161920) */
    COLORREF ink;         /* primary crisp text (#111827 / #F1F5F9) */
    COLORREF ink_soft;    /* secondary body text (#374151 / #CBD5E1) */
    COLORREF muted;       /* quiet caption/label text (#6B7280 / #8C98AC) */
    COLORREF accent;      /* Shinkou Teal primary (#0D9488 / #14B8A6) */
    COLORREF accent_dark; /* high-contrast accent ink (#0F766E / #2DD4BF) */
    COLORREF accent_soft; /* pale teal tint (#EBFBF8 / #14363A) */
    COLORREF indigo;      /* mathematical indigo (#4F46E5 / #818CF8) */
    COLORREF ok_bg, ok_fg;
    COLORREF warn_bg, warn_fg;
    COLORREF info_bg, info_fg;
    COLORREF gold;
    unsigned int shadow1;
    unsigned int shadow2;
    unsigned int slot_empty_bg;
    unsigned int slot_active_bg;
    unsigned int slot_active_fill;
    unsigned int sel_bg;
    unsigned int pill_hover_bg;
    unsigned int pill_down_bg;
    unsigned int pill_hover_brd;
    int is_dark;
} UITheme;

const UITheme *uid_theme(void);
void uid_set_dark(int dark);
int  uid_is_dark(void);

#define ST_BG           (uid_theme()->bg)
#define ST_SURFACE      (uid_theme()->surface)
#define ST_CARD         (uid_theme()->card)
#define ST_CARD_SOFT    (uid_theme()->card_soft)
#define ST_TRACK        (uid_theme()->track)
#define ST_BORDER       (uid_theme()->border)
#define ST_BORDER_HI    (uid_theme()->border_hi)
#define ST_TOPBAR       (uid_theme()->topbar)
#define ST_INK          (uid_theme()->ink)
#define ST_INK_SOFT     (uid_theme()->ink_soft)
#define ST_MUTED        (uid_theme()->muted)
#define ST_ACCENT       (uid_theme()->accent)
#define ST_ACCENT_DARK  (uid_theme()->accent_dark)
#define ST_ACCENT_SOFT  (uid_theme()->accent_soft)
#define ST_INDIGO       (uid_theme()->indigo)
#define ST_OK_BG        (uid_theme()->ok_bg)
#define ST_OK_FG        (uid_theme()->ok_fg)
#define ST_WARN_BG      (uid_theme()->warn_bg)
#define ST_WARN_FG      (uid_theme()->warn_fg)
#define ST_INFO_BG      (uid_theme()->info_bg)
#define ST_INFO_FG      (uid_theme()->info_fg)
#define ST_GOLD         (uid_theme()->gold)

/* Lifecycle & DPI */
void uid_init(void);
void uid_shutdown(void);
void uid_enable_dpi(void);
int  uid_window_dpi(HWND hwnd);
void uid_apply_titlebar_theme(HWND hwnd, COLORREF caption_rgb, COLORREF text_rgb, int dark_caption);

/* High-Performance GDI+ Batched Paint Context (nestable per HDC) */
void uid_begin(HDC dc);
void uid_end(void);
void uid_set_clip(HDC dc, float x, float y, float w, float h);
void uid_reset_clip(HDC dc);

/* GDI+ Anti-Aliased Vector Primitives */
void uid_fill_round(HDC dc, float x, float y, float w, float h, float r, unsigned int argb);
void uid_stroke_round(HDC dc, float x, float y, float w, float h, float r, unsigned int argb, float stroke_w);
void uid_stroke_round_dash(HDC dc, float x, float y, float w, float h, float r, unsigned int argb, float stroke_w);
void uid_fill_grad_round(HDC dc, float x, float y, float w, float h, float r,
                         unsigned int argb1, unsigned int argb2, int vertical);
void uid_card(HDC dc, float x, float y, float w, float h, float r);
void uid_line(HDC dc, float x1, float y1, float x2, float y2, unsigned int argb, float width);
void uid_polyline(HDC dc, const float *xy, int count, unsigned int argb, float width);
void uid_bezier(HDC dc, float x0, float y0, float x1, float y1, float x2, float y2, float x3, float y3,
                unsigned int argb, float width);
void uid_fill_ellipse(HDC dc, float x, float y, float w, float h, unsigned int argb);

/* Crisp UTF-8 text drawing & measurement (stack-buffered fast path) */
wchar_t *uid_to_wide(const char *utf8, int crlf);
int  uid_to_wide_buf(const char *utf8, wchar_t *buf, int cap);
int  uid_measure_text(HDC dc, const char *utf8, HFONT fnt);
void uid_text(HDC dc, int x, int y, int w, int h, const char *utf8, HFONT fnt, COLORREF col, UINT flags);
void uid_text_w(HDC dc, int x, int y, int w, int h, const wchar_t *ws, HFONT fnt, COLORREF col, UINT flags);
int  uid_badge(HDC dc, int x, int y, int h, COLORREF bg, COLORREF fg, const char *utf8, HFONT fnt);

/* Mini vector Shinkou MathDesk emblem (for header branding) */
void uid_draw_emblem(HDC dc, float x, float y, float sz);

#endif
