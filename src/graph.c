/* Upgraded Studio Interactive Function Graph (Direct2D GPU + DPI-Aware + Dual Theme + Floating Tooltip). */
#include "ui.h"
#include "view.h"
#include "gpu.h"
#include "mathfmt.h"
#include <windowsx.h>
#include <stdio.h>
#include <math.h>
#include <string.h>

/* Harmonious Light & Dark Studio Curve Palettes:
   0: Shinkou Teal, 1: Coral Rose, 2: Math Indigo,
   3: Positive Area Mint, 4: Negative Area Rose, 5: Soft Grid, 6: Crisp Axis */
static const COLORREF colors_light[7] = {
    RGB(13, 148, 136),   /* Teal */
    RGB(225, 29, 72),    /* Rose */
    RGB(79, 70, 229),    /* Indigo */
    RGB(204, 245, 238),  /* Mint shade */
    RGB(254, 226, 226),  /* Rose shade */
    RGB(232, 239, 246),  /* Grid hairline */
    RGB(148, 163, 184)   /* Axis slate */
};

static const COLORREF colors_dark[7] = {
    RGB(45, 212, 191),   /* Luminous Teal */
    RGB(251, 113, 133),  /* Luminous Rose */
    RGB(129, 140, 248),  /* Luminous Indigo */
    RGB(19, 78, 74),     /* Deep Mint shade */
    RGB(76, 29, 44),     /* Deep Rose shade */
    RGB(34, 48, 72),     /* Dark Grid hairline */
    RGB(96, 118, 148)    /* Dark Axis slate */
};

static View view;
static const Plot *src;
static struct {
    int w, h, dirty, hover, drag, lastx, lasty, mousex, mousey;
    int gpu, previous, dpi;
    int left, top, right, bottom;
    HDC cache;
    HBITMAP bitmap;
    HGDIOBJ saved;
    HPEN pens[7];
    int pens_dark;
} g;

static const COLORREF *cur_colors(void) {
    return uid_is_dark() ? colors_dark : colors_light;
}

static int GS(int px) { return MulDiv(px, g.dpi > 0 ? g.dpi : 96, 96); }

static void rebuild_pens(void) {
    int dk = uid_is_dark();
    const COLORREF *pal = cur_colors();
    for (int i = 0; i < 7; i++) {
        if (g.pens[i]) DeleteObject(g.pens[i]);
        g.pens[i] = CreatePen(PS_SOLID, i < 3 ? 2 : 1, pal[i]);
    }
    g.pens_dark = dk;
}

static void update_margins(void) {
    g.left   = GS(58);
    g.top    = GS(34);
    g.right  = GS(18);
    g.bottom = GS(48);
}

static void invalidate(HWND win) {
    g.dirty = 1;
    InvalidateRect(win, NULL, FALSE);
}

static void free_cache(void) {
    if (g.cache) {
        SelectObject(g.cache, g.saved);
        DeleteObject(g.bitmap);
        DeleteDC(g.cache);
    }
    g.cache = NULL;
    g.bitmap = NULL;
}

static int setup(HDC dc, int width, int height) {
    BITMAPINFO info = {0};
    void *bits = NULL;
    info.bmiHeader.biSize = sizeof(BITMAPINFOHEADER);
    info.bmiHeader.biWidth = width;
    info.bmiHeader.biHeight = -height;
    info.bmiHeader.biPlanes = 1;
    info.bmiHeader.biBitCount = 32;
    info.bmiHeader.biCompression = BI_RGB;
    g.cache = CreateCompatibleDC(dc);
    if (!g.cache) return 0;
    g.bitmap = CreateDIBSection(dc, &info, DIB_RGB_COLORS, &bits, NULL, 0);
    if (!g.bitmap) { free_cache(); return 0; }
    g.saved = SelectObject(g.cache, g.bitmap);
    return 1;
}

static void line(void *ignored, int idx, double x, double y, double u, double v) {
    (void)ignored;
    const COLORREF *pal = cur_colors();
    x += g.left; u += g.left; y += g.top; v += g.top;
    if (g.gpu) {
        if (idx < 3) {
            double dx = u - x, dy = v - y, d = sqrt(dx * dx + dy * dy);
            if (d > 0) { dx *= .35 / d; dy *= .35 / d; x -= dx; y -= dy; u += dx; v += dy; }
        }
        if (idx >= 3) { x += .5; y += .5; u += .5; v += .5; }
        gpu_line((float)x, (float)y, (float)u, (float)v, pal[idx], idx < 3 ? 2.4f : (idx == 6 ? 1.3f : 1.0f));
    } else {
        SelectObject(g.cache, g.pens[idx]);
        MoveToEx(g.cache, (int)(x + .5), (int)(y + .5), NULL);
        LineTo(g.cache, (int)(u + .5), (int)(v + .5));
    }
}

static void grid(int numbers) {
    char s[64];
    for (int i = 0; i < 2; i++) {
        double center = i ? view.y : view.x, r = i ? view.ry : view.rx;
        int length = i ? g.h : g.w;
        double step = tick_step(2 * r, length, i ? GS(36) : GS(72));
        double start = ceil((center - r) / step);
        for (int k = 0; k < 1000; k++) {
            double d = (start + k) * step;
            if (d > center + r + .00001 * step) break;
            if (fabs(d) < .001 * step) d = 0;
            int px = (int)(.5 + length * .5 * (1 + (i ? -1 : 1) * (d - center) / r));
            if (!numbers) {
                if (i) line(NULL, d ? 5 : 6, 0, px, g.w, px);
                else line(NULL, d ? 5 : 6, px, 0, px, g.h);
            } else {
                snprintf(s, sizeof s, "%.6g", d);
                if (i) label(g.cache, 0, g.top + px - GS(8), g.left - GS(8), GS(16), s, smallfont, MUTED, DT_RIGHT);
                else label(g.cache, g.left + px - GS(36), g.top + g.h + GS(2), GS(72), GS(18), s, smallfont, MUTED, DT_CENTER);
            }
        }
    }
}

static void marker(HDC dc, double x, double y, COLORREF color) {
    double u = g.left + g.w * .5 * (1 + (x - view.x) / view.rx);
    double v = g.top + g.h * .5 * (1 - (y - view.y) / view.ry);
    if (!(u >= g.left - 1 && u <= g.left + g.w + 1 && v >= g.top - 1 && v <= g.top + g.h + 1)) return;
    float r_out = (float)GS(5), r_in = (float)GS(3);
    uid_fill_ellipse(dc, (float)u - r_out, (float)v - r_out, r_out * 2.0f, r_out * 2.0f, RGB_TO_ARGB(ST_CARD));
    uid_fill_ellipse(dc, (float)u - r_in, (float)v - r_in, r_in * 2.0f, r_in * 2.0f, RGB_TO_ARGB(color));
}

static void render(HWND win, int W, int H) {
    if (g.pens_dark != uid_is_dark()) rebuild_pens();
    const COLORREF *pal = cur_colors();
    g.gpu = gpu_begin(g.cache, W, H, WHITE);
    for (;;) {
        if (!g.gpu) fill(g.cache, 0, 0, W, H, WHITE);
        grid(0);
        trace(&view, src, g.w, g.h, line, NULL);
        if (!g.gpu || gpu_end()) break;
        g.gpu = 0;
    }
    if (g.gpu != g.previous) {
        PostMessage(GetParent(win), WM_ACCEL, g.gpu, 0);
        g.previous = g.gpu;
    }
    grid(1);

    uid_begin(g.cache);

    /* Subtle rounded frame around plot area */
    uid_stroke_round(g.cache, (float)g.left, (float)g.top, (float)g.w, (float)g.h, (float)GS(6),
                     RGB_TO_ARGB(ST_BORDER), 1.0f);

    /* Clean human-readable Unicode curve legend chips */
    int n = !!src->f[0] + !!src->f[1] + !!src->f[2], c = 0;
    int lx = GS(10);
    for (int i = 0; i < 3; i++) if (src->f[i]) {
        char pretty[EXPRLEN] = {0}, name[EXPRLEN + 32];
        MTree mt; mtree_init(&mt);
        if (mtree_parse(&mt, src->labels[i]) && mtree_to_unicode(&mt, 0, pretty, sizeof pretty)) {
            snprintf(name, sizeof name, "%c(x) = %s", 'f' + i, pretty);
        } else {
            snprintf(name, sizeof name, "%c(x) = %s", 'f' + i, src->labels[i]);
        }
        mtree_free(&mt);
        int max_span = (W - GS(24) - (n - 1) * GS(8)) / (n ? n : 1);
        int tw = uid_measure_text(g.cache, name, smallfont) + GS(30);
        if (tw > max_span) tw = max_span;
        int ly = GS(5), lh = GS(22);
        uid_fill_round(g.cache, (float)lx, (float)ly, (float)tw, (float)lh, (float)GS(6), RGB_TO_ARGB(ST_CARD_SOFT));
        uid_stroke_round(g.cache, (float)lx + 0.5f, (float)ly + 0.5f, (float)tw - 1.0f, (float)lh - 1.0f,
                         (float)GS(6), RGB_TO_ARGB(ST_BORDER), 1.0f);
        uid_fill_round(g.cache, (float)(lx + GS(8)), (float)(ly + lh / 2 - GS(2)), (float)GS(10), (float)GS(4),
                       2.0f, RGB_TO_ARGB(pal[i]));
        label(g.cache, lx + GS(22), ly, tw - GS(26), lh, name, smallfont, pal[i], DT_LEFT);
        lx += tw + GS(8);
        c++;
    }

    for (int i = 0; i < src->nroots; i++) marker(g.cache, src->roots[i], 0, pal[1]);
    if (src->mark) marker(g.cache, src->point[0], plot_at(src, 0, src->point[0]), pal[1]);

    /* Modern status footer bar */
    int fh = GS(22), fy = H - fh - GS(4);
    uid_fill_round(g.cache, (float)GS(8), (float)fy, (float)(W - GS(16)), (float)fh, (float)GS(6), RGB_TO_ARGB(ST_CARD_SOFT));
    char note[192];
    snprintf(note, sizeof note, "x ∈ [%.6g, %.6g]    y ∈ [%.6g, %.6g]    ·    滚轮缩放 · 拖动平移 · 双击复位",
             view.x - view.rx, view.x + view.rx, view.y - view.ry, view.y + view.ry);
    label(g.cache, GS(16), fy, W - GS(32), fh, note, smallfont, MUTED, DT_LEFT);
    uid_end();
    g.dirty = 0;
}

static void cursor(HDC dc, int w, int h) {
    int u = g.mousex;
    if (!g.hover || u < g.left || u > g.left + g.w || g.drag) return;
    const COLORREF *pal = cur_colors();
    uid_begin(dc);
    uid_line(dc, (float)u, (float)g.top, (float)u, (float)(g.top + g.h), RGB_ALPHA(ST_ACCENT, 130), 1.2f);
    char text[320];
    double x = view.x + view.rx * (2.0 * (u - g.left) / g.w - 1);
    int len = sprintf(text, "x = %.9g", x);

    /* Collect rows for floating Desmos-style tooltip card */
    char tip_lines[4][96];
    COLORREF tip_cols[4];
    int nlines = 0;
    snprintf(tip_lines[nlines], sizeof tip_lines[0], "x = %.6g", x);
    tip_cols[nlines++] = ST_INK;

    for (int i = 0; i < 3; i++) if (src->f[i]) {
        double y = plot_at(src, i, x);
        if (isfinite(y)) {
            marker(dc, x, y, pal[i]);
            len += sprintf(text + len, "     %c(x) = %.9g", 'f' + i, y);
            snprintf(tip_lines[nlines], sizeof tip_lines[0], "%c(x) = %.6g", 'f' + i, y);
            tip_cols[nlines++] = pal[i];
        } else {
            len += sprintf(text + len, "     %c(x) 未定义", 'f' + i);
        }
    }

    /* Draw compact floating tooltip card inside plot area */
    int max_tw = 0;
    for (int i = 0; i < nlines; i++) {
        int tw = uid_measure_text(dc, tip_lines[i], smallfont);
        if (tw > max_tw) max_tw = tw;
    }
    int line_h = GS(17);
    int box_w = max_tw + GS(22);
    int box_h = nlines * line_h + GS(10);
    int bx = u + GS(12);
    if (bx + box_w > g.left + g.w - GS(6)) bx = u - box_w - GS(12);
    if (bx < g.left + GS(4)) bx = g.left + GS(4);
    int by = g.mousey - box_h / 2;
    if (by < g.top + GS(6)) by = g.top + GS(6);
    if (by + box_h > g.top + g.h - GS(6)) by = g.top + g.h - box_h - GS(6);

    uid_fill_round(dc, (float)bx, (float)by + 2.0f, (float)box_w, (float)box_h, (float)GS(7), uid_theme()->shadow2);
    uid_fill_round(dc, (float)bx, (float)by, (float)box_w, (float)box_h, (float)GS(7), RGB_ALPHA(ST_CARD, 242));
    uid_stroke_round(dc, (float)bx + 0.5f, (float)by + 0.5f, (float)box_w - 1.0f, (float)box_h - 1.0f,
                     (float)GS(7), RGB_TO_ARGB(ST_BORDER), 1.0f);
    for (int i = 0; i < nlines; i++) {
        label(dc, bx + GS(10), by + GS(5) + i * line_h, box_w - GS(16), line_h,
              tip_lines[i], smallfont, tip_cols[i], DT_LEFT);
    }

    int fh = GS(22), fy = h - fh - GS(4);
    uid_fill_round(dc, (float)GS(8), (float)fy, (float)(w - GS(16)), (float)fh, (float)GS(6), RGB_TO_ARGB(ST_ACCENT_SOFT));
    label(dc, GS(16), fy, w - GS(32), fh, text, smallfont, ST_ACCENT_DARK, DT_LEFT);
    uid_end();
}

void graph_set(HWND win, const Plot *p) {
    src = p; g.hover = 0;
    if (p) view_fit(&view, p, 1);
    invalidate(win);
}

void graph_set_dpi(HWND win, int dpi) {
    if (dpi > 0) {
        g.dpi = dpi;
        update_margins();
        invalidate(win);
    }
}

void graph_refresh_theme(HWND win) {
    rebuild_pens();
    invalidate(win);
}

void graph_action(HWND win, int action) {
    if (!src) return;
    if (action == COPY_PICTURE) {
        UpdateWindow(win);
        if (!g.bitmap) return;
        HBITMAP copy = (HBITMAP)CopyImage(g.bitmap, IMAGE_BITMAP, 0, 0, 0);
        int copied = 0;
        if (copy && OpenClipboard(win)) {
            EmptyClipboard(); copied = SetClipboardData(CF_BITMAP, copy) != NULL;
            CloseClipboard();
        }
        if (!copied) { DeleteObject(copy); MessageBeep(MB_ICONEXCLAMATION); }
        return;
    }
    if (action == RESET_VIEW || action == FIT_Y) view_fit(&view, src, action == RESET_VIEW);
    else view_move(&view, 0, 0, action == ZOOM_IN ? .8 : 1.25, 0, 0);
    invalidate(win);
}

LRESULT CALLBACK graph_proc(HWND win, UINT msg, WPARAM wp, LPARAM lp) {
    int x = GET_X_LPARAM(lp), y = GET_Y_LPARAM(lp);
    switch (msg) {
    case WM_CREATE:
        g.previous = -1;
        g.dpi = uid_window_dpi(win);
        update_margins();
        rebuild_pens();
        return 0;
    case WM_SIZE: free_cache(); invalidate(win); return 0;
    case WM_ERASEBKGND: return 1;
    case WM_PAINT: {
        PAINTSTRUCT ps; HDC dc = BeginPaint(win, &ps);
        RECT r; GetClientRect(win, &r);
        int w = r.right, h = r.bottom;
        g.w = w - g.left - g.right; g.h = h - g.top - g.bottom;
        if (src && g.w > 0 && g.h > 0 && (g.cache || setup(dc, w, h))) {
            if (g.dirty) render(win, w, h);
            BitBlt(dc, 0, 0, w, h, g.cache, 0, 0, SRCCOPY);
            cursor(dc, w, h);
        } else fill(dc, 0, 0, w, h, WHITE);
        EndPaint(win, &ps); return 0;
    }
    case WM_LBUTTONDBLCLK: graph_action(win, RESET_VIEW); return 0;
    case WM_LBUTTONDOWN:
        g.lastx = x; g.lasty = y; g.drag = 1; SetCapture(win); SetFocus(win); return 0;
    case WM_LBUTTONUP: ReleaseCapture(); g.drag = 0; return 0;
    case WM_CAPTURECHANGED: g.drag = 0; return 0;
    case WM_MOUSELEAVE: g.hover = 0; InvalidateRect(win, NULL, FALSE); return 0;
    case WM_MOUSEMOVE:
        if (!g.hover) { TRACKMOUSEEVENT t = {sizeof t, TME_LEAVE, win, 0}; TrackMouseEvent(&t); }
        g.hover = 1; g.mousex = x; g.mousey = y;
        if (g.drag && g.w > 0 && g.h > 0) {
            view_move(&view, 0, 0, 1, -2.0 * (x - g.lastx) / g.w, 2.0 * (y - g.lasty) / g.h);
            g.lastx = x; g.lasty = y; invalidate(win);
        } else InvalidateRect(win, NULL, FALSE);
        return 0;
    case WM_MOUSEWHEEL: {
        POINT p = {x, y}; ScreenToClient(win, &p);
        if (g.w > 0 && g.h > 0 && p.x >= g.left && p.x <= g.w + g.left && p.y >= g.top && p.y <= g.h + g.top) {
            double factor = pow(.8, GET_WHEEL_DELTA_WPARAM(wp) / 120.);
            view_move(&view, 2.0 * (p.x - g.left) / g.w - 1, 1 - 2.0 * (p.y - g.top) / g.h, factor, 0, 0);
            g.mousex = p.x; g.mousey = p.y; invalidate(win);
        }
        return 0;
    }
    case WM_DESTROY:
        free_cache(); gpu_close();
        for (int i = 0; i < 7; i++) if (g.pens[i]) DeleteObject(g.pens[i]);
        return 0;
    }
    return DefWindowProcW(win, msg, wp, lp);
}
