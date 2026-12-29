/* Minimalist Apple/Notion Studio GDI+ Batched Drawing, Brush/Pen Cache, & Dual-Theme Engine (Pure C99). */
#include "ui_draw.h"
#include <stdlib.h>
#include <string.h>

/* ==================== Minimal Pure-C99 GDI+ Flat API Declarations ==================== */
typedef int GpStatus;
typedef unsigned int ARGB;
typedef float REAL;
typedef void GpGraphics;
typedef void GpBrush;
typedef void GpSolidFill;
typedef void GpLineGradient;
typedef void GpPen;
typedef void GpPath;

typedef struct { REAL X, Y; } GpPointF;
typedef struct { REAL X, Y, Width, Height; } GpRectF;
typedef struct {
    UINT32 GdiplusVersion;
    void *DebugEventCallback;
    BOOL SuppressBackgroundThread;
    BOOL SuppressExternalCodecs;
} GdiplusStartupInput;

#ifndef WINGDIPAPI
#define WINGDIPAPI __stdcall
#endif

extern GpStatus WINGDIPAPI GdiplusStartup(ULONG_PTR *token, const GdiplusStartupInput *in, void *out);
extern void     WINGDIPAPI GdiplusShutdown(ULONG_PTR token);
extern GpStatus WINGDIPAPI GdipCreateFromHDC(HDC hdc, GpGraphics **graphics);
extern GpStatus WINGDIPAPI GdipDeleteGraphics(GpGraphics *graphics);
extern GpStatus WINGDIPAPI GdipSetSmoothingMode(GpGraphics *graphics, int smoothingMode);
extern GpStatus WINGDIPAPI GdipSetClipRect(GpGraphics *graphics, REAL x, REAL y, REAL width, REAL height, int combineMode);
extern GpStatus WINGDIPAPI GdipResetClip(GpGraphics *graphics);
extern GpStatus WINGDIPAPI GdipCreateSolidFill(ARGB color, GpSolidFill **brush);
extern GpStatus WINGDIPAPI GdipCreateLineBrushFromRect(const GpRectF *rect, ARGB c1, ARGB c2, int mode, int wrap, GpLineGradient **brush);
extern GpStatus WINGDIPAPI GdipDeleteBrush(GpBrush *brush);
extern GpStatus WINGDIPAPI GdipCreatePen1(ARGB color, REAL width, int unit, GpPen **pen);
extern GpStatus WINGDIPAPI GdipSetPenStartCap(GpPen *pen, int cap);
extern GpStatus WINGDIPAPI GdipSetPenEndCap(GpPen *pen, int cap);
extern GpStatus WINGDIPAPI GdipSetPenLineJoin(GpPen *pen, int join);
extern GpStatus WINGDIPAPI GdipSetPenDashStyle(GpPen *pen, int dashStyle);
extern GpStatus WINGDIPAPI GdipDeletePen(GpPen *pen);
extern GpStatus WINGDIPAPI GdipCreatePath(int fillMode, GpPath **path);
extern GpStatus WINGDIPAPI GdipDeletePath(GpPath *path);
extern GpStatus WINGDIPAPI GdipAddPathArc(GpPath *path, REAL x, REAL y, REAL w, REAL h, REAL startAngle, REAL sweepAngle);
extern GpStatus WINGDIPAPI GdipClosePathFigure(GpPath *path);
extern GpStatus WINGDIPAPI GdipFillPath(GpGraphics *graphics, GpBrush *brush, GpPath *path);
extern GpStatus WINGDIPAPI GdipDrawPath(GpGraphics *graphics, GpPen *pen, GpPath *path);
extern GpStatus WINGDIPAPI GdipFillRectangle(GpGraphics *graphics, GpBrush *brush, REAL x, REAL y, REAL w, REAL h);
extern GpStatus WINGDIPAPI GdipDrawLine(GpGraphics *graphics, GpPen *pen, REAL x1, REAL y1, REAL x2, REAL y2);
extern GpStatus WINGDIPAPI GdipDrawLines(GpGraphics *graphics, GpPen *pen, const GpPointF *pts, INT count);
extern GpStatus WINGDIPAPI GdipDrawBezier(GpGraphics *graphics, GpPen *pen, REAL x1, REAL y1, REAL x2, REAL y2, REAL x3, REAL y3, REAL x4, REAL y4);
extern GpStatus WINGDIPAPI GdipFillEllipse(GpGraphics *graphics, GpBrush *brush, REAL x, REAL y, REAL w, REAL h);

/* ==================== Minimalist Light (Apple/Notion) & Dark (Obsidian) Themes ==================== */

static const UITheme theme_light = {
    /* bg */          RGB(246, 247, 249),  /* #F6F7F9 airy alabaster canvas */
    /* surface */     RGB(255, 255, 255),  /* #FFFFFF pure crisp surface */
    /* card */        RGB(255, 255, 255),
    /* card_soft */   RGB(243, 245, 248),  /* #F3F5F8 calm recessed well */
    /* track */       RGB(238, 241, 245),  /* #EEF1F5 segmented pill track */
    /* border */      RGB(228, 232, 239),  /* #E4E8EF whisper hairline */
    /* border_hi */   RGB(196, 206, 218),  /* #C4CEDA crisp hover border */
    /* topbar */      RGB(255, 255, 255),  /* #FFFFFF unified light header */
    /* ink */         RGB(17, 24, 39),     /* #111827 crisp charcoal */
    /* ink_soft */    RGB(55, 65, 81),     /* #374151 calm body ink */
    /* muted */       RGB(107, 114, 128),  /* #6B7280 subtle neutral */
    /* accent */      RGB(13, 148, 136),   /* #0D9488 Shinkou Teal */
    /* accent_dark */ RGB(15, 118, 110),   /* #0F766E high-contrast teal */
    /* accent_soft */ RGB(236, 253, 249),  /* #ECFDF9 whisper mint */
    /* indigo */      RGB(79, 70, 229),    /* #4F46E5 math indigo */
    /* ok */          RGB(236, 253, 245), RGB(4, 120, 87),
    /* warn */        RGB(254, 242, 242), RGB(185, 28, 28),
    /* info */        RGB(238, 242, 255), RGB(67, 56, 202),
    /* gold */        RGB(245, 158, 11),
    /* shadow1 */     ARGB_MK(10, 15, 23, 42),
    /* shadow2 */     ARGB_MK(14, 15, 23, 42),
    /* slot_empty */  ARGB_MK(255, 243, 246, 250),
    /* slot_act_bg */ ARGB_MK(255, 224, 249, 245),
    /* slot_act_fl */ ARGB_MK(135, 212, 247, 242),
    /* sel_bg */      ARGB_MK(76, 13, 148, 136),
    /* pill_hover */  ARGB_MK(255, 236, 241, 246),
    /* pill_down */   ARGB_MK(255, 226, 232, 240),
    /* pill_h_brd */  ARGB_MK(255, 184, 198, 212),
    /* is_dark */     0
};

static const UITheme theme_dark = {
    /* bg */          RGB(17, 19, 24),     /* #111318 calm obsidian canvas */
    /* surface */     RGB(25, 28, 35),     /* #191C23 elevated dark slate */
    /* card */        RGB(25, 28, 35),
    /* card_soft */   RGB(32, 37, 46),     /* #20252E recessed dark well */
    /* track */       RGB(31, 36, 45),     /* #1F242D segmented track */
    /* border */      RGB(45, 52, 66),     /* #2D3442 clean subtle border */
    /* border_hi */   RGB(68, 79, 99),     /* #444F63 hover border */
    /* topbar */      RGB(22, 25, 31),     /* #16191F unified dark header */
    /* ink */         RGB(243, 246, 251),  /* #F3F6FB crisp white */
    /* ink_soft */    RGB(203, 213, 225),  /* #CBD5E1 soft light gray */
    /* muted */       RGB(142, 154, 174),  /* #8E9AAE muted slate */
    /* accent */      RGB(20, 184, 166),   /* #14B8A6 luminous teal */
    /* accent_dark */ RGB(45, 212, 191),   /* #2DD4BF aqua-teal ink */
    /* accent_soft */ RGB(19, 51, 56),     /* #133338 deep teal tint */
    /* indigo */      RGB(129, 140, 248),  /* #818CF8 luminous indigo */
    /* ok */          RGB(16, 49, 41),    RGB(52, 211, 153),
    /* warn */        RGB(64, 24, 34),    RGB(251, 113, 133),
    /* info */        RGB(32, 36, 74),    RGB(165, 180, 252),
    /* gold */        RGB(251, 191, 36),
    /* shadow1 */     ARGB_MK(48, 0, 0, 0),
    /* shadow2 */     ARGB_MK(70, 0, 0, 0),
    /* slot_empty */  ARGB_MK(255, 34, 41, 54),
    /* slot_act_bg */ ARGB_MK(255, 19, 58, 64),
    /* slot_act_fl */ ARGB_MK(78, 20, 184, 166),
    /* sel_bg */      ARGB_MK(112, 20, 184, 166),
    /* pill_hover */  ARGB_MK(255, 42, 49, 62),
    /* pill_down */   ARGB_MK(255, 34, 40, 52),
    /* pill_h_brd */  ARGB_MK(255, 76, 92, 116),
    /* is_dark */     1
};

static int dark_mode = 0;

const UITheme *uid_theme(void) {
    return dark_mode ? &theme_dark : &theme_light;
}

void uid_set_dark(int dark) {
    dark_mode = dark ? 1 : 0;
}

int uid_is_dark(void) {
    return dark_mode;
}

/* ==================== GDI+ Lifecycle, Batched Graphics & Object Pool ==================== */

static ULONG_PTR gdip_token = 0;

#define GFX_STACK_MAX 8
static struct { HDC dc; GpGraphics *g; } gfx_stack[GFX_STACK_MAX];
static int gfx_depth = 0;

#define BRUSH_CACHE_CAP 24
static struct { ARGB col; GpSolidFill *br; } br_cache[BRUSH_CACHE_CAP];
static int br_next = 0;

#define PEN_CACHE_CAP 24
static struct { ARGB col; int w10; int flags; GpPen *pen; } pen_cache[PEN_CACHE_CAP];
static int pen_next = 0;

static void clear_object_pools(void) {
    for (int i = 0; i < BRUSH_CACHE_CAP; i++) {
        if (br_cache[i].br) { GdipDeleteBrush(br_cache[i].br); br_cache[i].br = NULL; }
    }
    for (int i = 0; i < PEN_CACHE_CAP; i++) {
        if (pen_cache[i].pen) { GdipDeletePen(pen_cache[i].pen); pen_cache[i].pen = NULL; }
    }
    br_next = 0;
    pen_next = 0;
}

void uid_init(void) {
    if (gdip_token) return;
    GdiplusStartupInput in;
    memset(&in, 0, sizeof in);
    in.GdiplusVersion = 1;
    GdiplusStartup(&gdip_token, &in, NULL);
}

void uid_shutdown(void) {
    while (gfx_depth > 0) uid_end();
    clear_object_pools();
    if (gdip_token) {
        GdiplusShutdown(gdip_token);
        gdip_token = 0;
    }
}

void uid_begin(HDC dc) {
    if (!dc || gfx_depth >= GFX_STACK_MAX) return;
    GpGraphics *g = NULL;
    if (GdipCreateFromHDC(dc, &g) == 0 && g) {
        GdipSetSmoothingMode(g, 4);
        gfx_stack[gfx_depth].dc = dc;
        gfx_stack[gfx_depth].g = g;
        gfx_depth++;
    }
}

void uid_end(void) {
    if (gfx_depth <= 0) return;
    gfx_depth--;
    if (gfx_stack[gfx_depth].g) {
        GdipDeleteGraphics(gfx_stack[gfx_depth].g);
        gfx_stack[gfx_depth].g = NULL;
    }
    gfx_stack[gfx_depth].dc = NULL;
}

static GpGraphics *acquire_gfx(HDC dc, int *owned) {
    if (gfx_depth > 0 && gfx_stack[gfx_depth - 1].dc == dc) {
        *owned = 0;
        return gfx_stack[gfx_depth - 1].g;
    }
    GpGraphics *g = NULL;
    if (GdipCreateFromHDC(dc, &g) != 0 || !g) { *owned = 0; return NULL; }
    GdipSetSmoothingMode(g, 4);
    *owned = 1;
    return g;
}

static void release_gfx(GpGraphics *g, int owned) {
    if (owned && g) GdipDeleteGraphics(g);
}

void uid_set_clip(HDC dc, float x, float y, float w, float h) {
    if (gfx_depth > 0 && gfx_stack[gfx_depth - 1].dc == dc) {
        GdipSetClipRect(gfx_stack[gfx_depth - 1].g, x, y, w, h, 0);
    }
}

void uid_reset_clip(HDC dc) {
    if (gfx_depth > 0 && gfx_stack[gfx_depth - 1].dc == dc) {
        GdipResetClip(gfx_stack[gfx_depth - 1].g);
    }
}

static GpSolidFill *get_solid_brush(ARGB col) {
    for (int i = 0; i < BRUSH_CACHE_CAP; i++) {
        if (br_cache[i].br && br_cache[i].col == col) return br_cache[i].br;
    }
    GpSolidFill *br = NULL;
    if (GdipCreateSolidFill(col, &br) != 0 || !br) return NULL;
    int slot = br_next;
    br_next = (br_next + 1) % BRUSH_CACHE_CAP;
    if (br_cache[slot].br) GdipDeleteBrush(br_cache[slot].br);
    br_cache[slot].col = col;
    br_cache[slot].br = br;
    return br;
}

static GpPen *get_pen(ARGB col, float width, int flags) {
    int w10 = (int)(width * 20.0f + 0.5f);
    if (w10 < 1) w10 = 1;
    for (int i = 0; i < PEN_CACHE_CAP; i++) {
        if (pen_cache[i].pen && pen_cache[i].col == col &&
            pen_cache[i].w10 == w10 && pen_cache[i].flags == flags)
            return pen_cache[i].pen;
    }
    GpPen *pen = NULL;
    if (GdipCreatePen1(col, (float)w10 / 20.0f, 2, &pen) != 0 || !pen) return NULL;
    if (flags & 1) {
        GdipSetPenStartCap(pen, 2);
        GdipSetPenEndCap(pen, 2);
        GdipSetPenLineJoin(pen, 2);
    }
    if (flags & 2) {
        GdipSetPenDashStyle(pen, 1);
    }
    int slot = pen_next;
    pen_next = (pen_next + 1) % PEN_CACHE_CAP;
    if (pen_cache[slot].pen) GdipDeletePen(pen_cache[slot].pen);
    pen_cache[slot].col = col;
    pen_cache[slot].w10 = w10;
    pen_cache[slot].flags = flags;
    pen_cache[slot].pen = pen;
    return pen;
}

/* ==================== DPI & DWM Titlebar ==================== */

void uid_enable_dpi(void) {
    HMODULE u32 = GetModuleHandleW(L"user32.dll");
    if (u32) {
        typedef BOOL (WINAPI *SetDpiCtxFn)(HANDLE);
        union { FARPROC raw; SetDpiCtxFn fn; } f;
        f.raw = GetProcAddress(u32, "SetProcessDpiAwarenessContext");
        if (f.fn && f.fn((HANDLE)(INT_PTR)-4)) return;
        typedef BOOL (WINAPI *SetDpiAwareFn)(void);
        union { FARPROC raw; SetDpiAwareFn fn; } g;
        g.raw = GetProcAddress(u32, "SetProcessDPIAware");
        if (g.fn) g.fn();
    }
}

int uid_window_dpi(HWND hwnd) {
    HMODULE u32 = GetModuleHandleW(L"user32.dll");
    if (u32 && hwnd) {
        typedef UINT (WINAPI *GetDpiWinFn)(HWND);
        union { FARPROC raw; GetDpiWinFn fn; } f;
        f.raw = GetProcAddress(u32, "GetDpiForWindow");
        if (f.fn) {
            UINT d = f.fn(hwnd);
            if (d >= 72 && d <= 480) return (int)d;
        }
    }
    HDC dc = GetDC(hwnd);
    int dpi = dc ? GetDeviceCaps(dc, LOGPIXELSX) : 96;
    if (dc) ReleaseDC(hwnd, dc);
    return dpi > 0 ? dpi : 96;
}

void uid_apply_titlebar_theme(HWND hwnd, COLORREF caption_rgb, COLORREF text_rgb, int dark_caption) {
    HMODULE dwm = LoadLibraryW(L"dwmapi.dll");
    if (!dwm) return;
    typedef HRESULT (WINAPI *DwmSetAttrFn)(HWND, DWORD, LPCVOID, DWORD);
    union { FARPROC raw; DwmSetAttrFn fn; } f;
    f.raw = GetProcAddress(dwm, "DwmSetWindowAttribute");
    if (f.fn) {
        BOOL dark = dark_caption ? TRUE : FALSE;
        f.fn(hwnd, 20, &dark, sizeof dark);
        f.fn(hwnd, 35, &caption_rgb, sizeof caption_rgb);
        f.fn(hwnd, 36, &text_rgb, sizeof text_rgb);
    }
    FreeLibrary(dwm);
}

/* ==================== Vector Drawing Primitives ==================== */

static GpPath *make_round_path(float x, float y, float w, float h, float r) {
    GpPath *path = NULL;
    if (GdipCreatePath(0, &path) != 0 || !path) return NULL;
    if (r * 2.0f > w) r = w * 0.5f;
    if (r * 2.0f > h) r = h * 0.5f;
    if (r < 0.5f) r = 0.5f;
    float d = r * 2.0f;
    GdipAddPathArc(path, x, y, d, d, 180.0f, 90.0f);
    GdipAddPathArc(path, x + w - d, y, d, d, 270.0f, 90.0f);
    GdipAddPathArc(path, x + w - d, y + h - d, d, d, 0.0f, 90.0f);
    GdipAddPathArc(path, x, y + h - d, d, d, 90.0f, 90.0f);
    GdipClosePathFigure(path);
    return path;
}

void uid_fill_round(HDC dc, float x, float y, float w, float h, float r, unsigned int argb) {
    if (w <= 0 || h <= 0) return;
    int owned = 0;
    GpGraphics *g = acquire_gfx(dc, &owned);
    if (!g) return;
    GpSolidFill *br = get_solid_brush(argb);
    if (br) {
        if (r <= 0.5f) {
            GdipFillRectangle(g, br, x, y, w, h);
        } else {
            GpPath *p = make_round_path(x, y, w, h, r);
            if (p) { GdipFillPath(g, br, p); GdipDeletePath(p); }
        }
    }
    release_gfx(g, owned);
}

void uid_stroke_round(HDC dc, float x, float y, float w, float h, float r, unsigned int argb, float stroke_w) {
    if (w <= 0 || h <= 0) return;
    int owned = 0;
    GpGraphics *g = acquire_gfx(dc, &owned);
    if (!g) return;
    GpPen *pen = get_pen(argb, stroke_w, 0);
    if (pen) {
        GpPath *p = make_round_path(x, y, w, h, r);
        if (p) { GdipDrawPath(g, pen, p); GdipDeletePath(p); }
    }
    release_gfx(g, owned);
}

void uid_stroke_round_dash(HDC dc, float x, float y, float w, float h, float r, unsigned int argb, float stroke_w) {
    if (w <= 0 || h <= 0) return;
    int owned = 0;
    GpGraphics *g = acquire_gfx(dc, &owned);
    if (!g) return;
    GpPen *pen = get_pen(argb, stroke_w, 2);
    if (pen) {
        GpPath *p = make_round_path(x, y, w, h, r);
        if (p) { GdipDrawPath(g, pen, p); GdipDeletePath(p); }
    }
    release_gfx(g, owned);
}

void uid_fill_grad_round(HDC dc, float x, float y, float w, float h, float r,
                         unsigned int argb1, unsigned int argb2, int vertical) {
    if (w <= 0 || h <= 0) return;
    int owned = 0;
    GpGraphics *g = acquire_gfx(dc, &owned);
    if (!g) return;
    GpRectF rc = {x, y, w + 1.0f, h + 1.0f};
    GpLineGradient *br = NULL;
    if (GdipCreateLineBrushFromRect(&rc, argb1, argb2, vertical ? 1 : 0, 3, &br) == 0 && br) {
        if (r <= 0.5f) {
            GdipFillRectangle(g, br, x, y, w, h);
        } else {
            GpPath *p = make_round_path(x, y, w, h, r);
            if (p) { GdipFillPath(g, br, p); GdipDeletePath(p); }
        }
        GdipDeleteBrush(br);
    }
    release_gfx(g, owned);
}

void uid_card(HDC dc, float x, float y, float w, float h, float r) {
    const UITheme *t = uid_theme();
    uid_fill_round(dc, x, y + 2.5f, w, h, r + 0.5f, t->shadow1);
    uid_fill_round(dc, x, y + 1.0f, w, h, r, t->shadow2);
    uid_fill_round(dc, x, y, w, h, r, RGB_TO_ARGB(t->surface));
    uid_stroke_round(dc, x + 0.5f, y + 0.5f, w - 1.0f, h - 1.0f, r, RGB_TO_ARGB(t->border), 1.0f);
}

void uid_line(HDC dc, float x1, float y1, float x2, float y2, unsigned int argb, float width) {
    int owned = 0;
    GpGraphics *g = acquire_gfx(dc, &owned);
    if (!g) return;
    GpPen *pen = get_pen(argb, width, 1);
    if (pen) GdipDrawLine(g, pen, x1, y1, x2, y2);
    release_gfx(g, owned);
}

void uid_polyline(HDC dc, const float *xy, int count, unsigned int argb, float width) {
    if (count < 2 || count > 64) return;
    int owned = 0;
    GpGraphics *g = acquire_gfx(dc, &owned);
    if (!g) return;
    GpPen *pen = get_pen(argb, width, 1);
    if (pen) {
        GpPointF pts[64];
        for (int i = 0; i < count; i++) { pts[i].X = xy[2 * i]; pts[i].Y = xy[2 * i + 1]; }
        GdipDrawLines(g, pen, pts, count);
    }
    release_gfx(g, owned);
}

void uid_bezier(HDC dc, float x0, float y0, float x1, float y1, float x2, float y2, float x3, float y3,
                unsigned int argb, float width) {
    int owned = 0;
    GpGraphics *g = acquire_gfx(dc, &owned);
    if (!g) return;
    GpPen *pen = get_pen(argb, width, 1);
    if (pen) GdipDrawBezier(g, pen, x0, y0, x1, y1, x2, y2, x3, y3);
    release_gfx(g, owned);
}

void uid_fill_ellipse(HDC dc, float x, float y, float w, float h, unsigned int argb) {
    int owned = 0;
    GpGraphics *g = acquire_gfx(dc, &owned);
    if (!g) return;
    GpSolidFill *br = get_solid_brush(argb);
    if (br) GdipFillEllipse(g, br, x, y, w, h);
    release_gfx(g, owned);
}

/* ==================== Fast UTF-8 Text Helpers ==================== */

wchar_t *uid_to_wide(const char *utf8, int crlf) {
    if (!utf8) return NULL;
    int count = MultiByteToWideChar(CP_UTF8, 0, utf8, -1, NULL, 0);
    if (count <= 0) return NULL;
    wchar_t *w = malloc((size_t)count * (crlf ? 2u : 1u) * sizeof *w);
    if (!w) return NULL;
    MultiByteToWideChar(CP_UTF8, 0, utf8, -1, w, count);
    if (crlf) {
        int j = count - 1;
        for (int i = 0; i < count - 1; i++) if (w[i] == L'\n' && (!i || w[i - 1] != L'\r')) j++;
        for (int i = count - 1; i >= 0; i--) {
            w[j--] = w[i];
            if (w[i] == L'\n' && (!i || w[i - 1] != L'\r')) w[j--] = L'\r';
        }
    }
    return w;
}

int uid_to_wide_buf(const char *utf8, wchar_t *buf, int cap) {
    if (!utf8 || !buf || cap <= 0) return 0;
    int n = MultiByteToWideChar(CP_UTF8, 0, utf8, -1, buf, cap);
    if (n > 0) return n - 1;
    buf[0] = 0;
    return -1;
}

int uid_measure_text(HDC dc, const char *utf8, HFONT fnt) {
    if (!utf8 || !utf8[0]) return 0;
    wchar_t stack_buf[256];
    wchar_t *ws = stack_buf;
    wchar_t *heap = NULL;
    int len = uid_to_wide_buf(utf8, stack_buf, 256);
    if (len < 0) {
        heap = uid_to_wide(utf8, 0);
        if (!heap) return 0;
        ws = heap;
        len = (int)wcslen(ws);
    }
    HGDIOBJ old = fnt ? SelectObject(dc, fnt) : NULL;
    SIZE sz = {0, 0};
    GetTextExtentPoint32W(dc, ws, len, &sz);
    if (old) SelectObject(dc, old);
    free(heap);
    return sz.cx;
}

void uid_text_w(HDC dc, int x, int y, int w, int h, const wchar_t *ws, HFONT fnt, COLORREF col, UINT flags) {
    if (!ws) return;
    RECT rc = {x, y, x + w, y + h};
    SetBkMode(dc, TRANSPARENT);
    SetTextColor(dc, col);
    HGDIOBJ old = fnt ? SelectObject(dc, fnt) : NULL;
    DrawTextW(dc, ws, -1, &rc, flags | DT_NOPREFIX);
    if (old) SelectObject(dc, old);
}

void uid_text(HDC dc, int x, int y, int w, int h, const char *utf8, HFONT fnt, COLORREF col, UINT flags) {
    if (!utf8 || !utf8[0]) return;
    wchar_t stack_buf[256];
    if (uid_to_wide_buf(utf8, stack_buf, 256) >= 0) {
        uid_text_w(dc, x, y, w, h, stack_buf, fnt, col, flags);
        return;
    }
    wchar_t *ws = uid_to_wide(utf8, 0);
    if (!ws) return;
    uid_text_w(dc, x, y, w, h, ws, fnt, col, flags);
    free(ws);
}

int uid_badge(HDC dc, int x, int y, int h, COLORREF bg, COLORREF fg, const char *utf8, HFONT fnt) {
    if (!utf8 || !utf8[0]) return 0;
    wchar_t stack_buf[256];
    wchar_t *ws = stack_buf;
    wchar_t *heap = NULL;
    int len = uid_to_wide_buf(utf8, stack_buf, 256);
    if (len < 0) {
        heap = uid_to_wide(utf8, 0);
        if (!heap) return 0;
        ws = heap;
        len = (int)wcslen(ws);
    }
    HGDIOBJ old = fnt ? SelectObject(dc, fnt) : NULL;
    SIZE sz = {0, 0};
    GetTextExtentPoint32W(dc, ws, len, &sz);
    if (old) SelectObject(dc, old);
    int pad = h / 2;
    int w = sz.cx + pad * 2;
    uid_fill_round(dc, (float)x, (float)y, (float)w, (float)h, (float)h * 0.5f, RGB_TO_ARGB(bg));
    uid_text_w(dc, x, y, w, h, ws, fnt, fg, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
    free(heap);
    return w;
}

void uid_draw_emblem(HDC dc, float x, float y, float sz) {
    uid_fill_grad_round(dc, x, y, sz, sz, sz * 0.26f,
                        ARGB_MK(255, 13, 148, 136), ARGB_MK(255, 15, 98, 110), 1);
    uid_bezier(dc,
               x + sz * 0.14f, y + sz * 0.68f,
               x + sz * 0.36f, y + sz * 0.68f,
               x + sz * 0.44f, y + sz * 0.40f,
               x + sz * 0.54f, y + sz * 0.46f,
               ARGB_MK(200, 167, 243, 232), sz * 0.055f);
    uid_bezier(dc,
               x + sz * 0.54f, y + sz * 0.46f,
               x + sz * 0.66f, y + sz * 0.52f,
               x + sz * 0.76f, y + sz * 0.62f,
               x + sz * 0.88f, y + sz * 0.60f,
               ARGB_MK(200, 167, 243, 232), sz * 0.055f);
    uid_bezier(dc,
               x + sz * 0.62f, y + sz * 0.21f,
               x + sz * 0.50f, y + sz * 0.14f,
               x + sz * 0.48f, y + sz * 0.34f,
               x + sz * 0.49f, y + sz * 0.52f,
               ARGB_MK(255, 255, 252, 240), sz * 0.095f);
    uid_bezier(dc,
               x + sz * 0.49f, y + sz * 0.52f,
               x + sz * 0.50f, y + sz * 0.72f,
               x + sz * 0.46f, y + sz * 0.84f,
               x + sz * 0.36f, y + sz * 0.79f,
               ARGB_MK(255, 254, 240, 188), sz * 0.095f);
    uid_fill_ellipse(dc, x + sz * 0.58f, y + sz * 0.18f, sz * 0.12f, sz * 0.12f, ARGB_MK(255, 255, 252, 240));
    uid_fill_ellipse(dc, x + sz * 0.30f, y + sz * 0.72f, sz * 0.12f, sz * 0.12f, ARGB_MK(255, 254, 236, 170));
}
