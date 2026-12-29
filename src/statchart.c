/* Anti-Aliased GDI+ Statistical Distribution Visualizer (Histogram + Normal Curve + Five-Number Box Plot).
   Pure C99 Win32 control with persistent offscreen back-buffer, interactive bar hover tooltips, and dual theme support. */
#include "statchart.h"
#include "ui_draw.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <windowsx.h>

typedef struct {
    StatsReport data;
    int dpi;
    int hover_bin;
    RECT bar_rc[16];
    HDC buf_dc;
    HBITMAP buf_bm;
    HGDIOBJ buf_old;
    int buf_w, buf_h;
} SCState;

static HFONT sc_font(int px, int bold) {
    static struct { int px, b; HFONT f; } fc[24];
    static int fn = 0;
    if (px < 10) px = 10;
    if (px > 32) px = 32;
    for (int i = 0; i < fn; i++) if (fc[i].px == px && fc[i].b == bold) return fc[i].f;
    HFONT f = CreateFontW(-px, 0, 0, 0, bold ? FW_SEMIBOLD : FW_NORMAL, FALSE, FALSE, FALSE,
                          DEFAULT_CHARSET, OUT_DEFAULT_PRECIS, CLIP_DEFAULT_PRECIS,
                          CLEARTYPE_QUALITY, DEFAULT_PITCH | FF_DONTCARE, L"Microsoft YaHei UI");
    if (fn < 24) { fc[fn].px = px; fc[fn].b = bold; fc[fn].f = f; fn++; }
    return f;
}

static void sc_free_buf(SCState *st) {
    if (st->buf_dc) {
        SelectObject(st->buf_dc, st->buf_old);
        DeleteObject(st->buf_bm);
        DeleteDC(st->buf_dc);
        st->buf_dc = NULL; st->buf_bm = NULL; st->buf_old = NULL;
        st->buf_w = 0; st->buf_h = 0;
    }
}

static HDC sc_ensure_buf(SCState *st, HDC dc, int W, int H) {
    if (st->buf_dc && st->buf_w == W && st->buf_h == H) return st->buf_dc;
    sc_free_buf(st);
    st->buf_dc = CreateCompatibleDC(dc);
    st->buf_bm = CreateCompatibleBitmap(dc, W, H);
    if (!st->buf_dc || !st->buf_bm) { sc_free_buf(st); return NULL; }
    st->buf_old = SelectObject(st->buf_dc, st->buf_bm);
    st->buf_w = W; st->buf_h = H;
    return st->buf_dc;
}

static void sc_paint(HDC dc, SCState *st, int W, int H) {
    HDC mem = sc_ensure_buf(st, dc, W, H);
    if (!mem) return;
    float sc = (float)st->dpi / 96.0f;
    int S = (int)(sc + 0.5f);
    (void)S;
    RECT bg = {0, 0, W, H};
    HBRUSH br = CreateSolidBrush(ST_SURFACE);
    FillRect(mem, &bg, br);
    DeleteObject(br);

    uid_begin(mem);

    HFONT f_lbl  = sc_font((int)(11.5f * sc), 0);
    HFONT f_bold = sc_font((int)(11.5f * sc), 1);
    HFONT f_tiny = sc_font((int)(10.5f * sc), 0);

    const StatsReport *sr = &st->data;
    if (!sr->valid || sr->n <= 0) {
        uid_text(mem, 0, 0, W, H, "输入样本数据后自动生成频率直方图、正态拟合曲线与五数箱线图",
                 f_lbl, ST_MUTED, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        uid_end();
        BitBlt(dc, 0, 0, W, H, mem, 0, 0, SRCCOPY);
        return;
    }

    int pad_l = (int)(44.0f * sc);
    int pad_r = (int)(22.0f * sc);
    int pad_t = (int)(30.0f * sc);
    int pad_b = (int)(20.0f * sc);
    int box_h = (int)(54.0f * sc); /* bottom band for Box-and-Whisker plot */
    int gap_y = (int)(26.0f * sc); /* space for x-axis ticks between histogram and boxplot */

    int plot_x = pad_l;
    int plot_w = W - pad_l - pad_r;
    int hist_y = pad_t;
    int hist_h = H - pad_t - pad_b - box_h - gap_y;
    if (plot_w < 80 || hist_h < 50) {
        uid_end();
        BitBlt(dc, 0, 0, W, H, mem, 0, 0, SRCCOPY);
        return;
    }

    /* Legend strip at top-left */
    {
        float lx = (float)plot_x;
        float ly = (float)(int)(7.0f * sc);
        uid_fill_round(mem, lx, ly + 4.0f * sc, 11.0f * sc, 8.0f * sc, 2.0f * sc, RGB_ALPHA(ST_ACCENT, 190));
        uid_text(mem, (int)(lx + 15.0f * sc), (int)ly, (int)(90.0f * sc), (int)(16.0f * sc),
                 "频率直方图", f_tiny, ST_MUTED, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
        lx += 94.0f * sc;
        if (sr->n >= 2 && sr->samp_std > 1e-12) {
            uid_line(mem, lx, ly + 8.0f * sc, lx + 14.0f * sc, ly + 8.0f * sc, RGB_TO_ARGB(ST_INDIGO), 2.0f * sc);
            uid_text(mem, (int)(lx + 18.0f * sc), (int)ly, (int)(130.0f * sc), (int)(16.0f * sc),
                     "正态拟合 N(x̄, s²)", f_tiny, ST_MUTED, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
            lx += 128.0f * sc;
        }
        uid_fill_round(mem, lx, ly + 5.0f * sc, 11.0f * sc, 6.0f * sc, 2.0f * sc, RGB_ALPHA(ST_GOLD, 220));
        uid_text(mem, (int)(lx + 15.0f * sc), (int)ly, (int)(105.0f * sc), (int)(16.0f * sc),
                 "均值 x̄ / 箱线图", f_tiny, ST_MUTED, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
    }

    /* Subtle horizontal grid lines & Y-axis frequency ticks */
    int ymax = sr->bin_max > 0 ? sr->bin_max : 1;
    int y_steps = ymax <= 4 ? ymax : 4;
    for (int k = 0; k <= y_steps; k++) {
        float frac = (float)k / (float)y_steps;
        float gy = (float)hist_y + (float)hist_h * (1.0f - frac);
        uid_line(mem, (float)plot_x, gy, (float)(plot_x + plot_w), gy,
                 k == 0 ? RGB_TO_ARGB(ST_BORDER_HI) : RGB_ALPHA(ST_BORDER, 150), k == 0 ? 1.2f : 1.0f);
        char ylbl[16];
        snprintf(ylbl, sizeof ylbl, "%d", (int)round((double)ymax * frac));
        uid_text(mem, 4, (int)(gy - 8.0f * sc), pad_l - (int)(10.0f * sc), (int)(16.0f * sc),
                 ylbl, f_tiny, ST_MUTED, DT_RIGHT | DT_VCENTER | DT_SINGLELINE);
    }

    /* Histogram bars with soft vertical teal gradient & rounded tops */
    int nb = sr->nbins > 0 ? sr->nbins : 1;
    float bw = (float)plot_w / (float)nb;
    float bgap = bw > 14.0f * sc ? 4.0f * sc : 2.0f * sc;
    unsigned int bar_top = uid_is_dark() ? ARGB_MK(215, 20, 184, 166) : ARGB_MK(205, 13, 148, 136);
    unsigned int bar_bot = uid_is_dark() ? ARGB_MK(105, 15, 118, 110) : ARGB_MK(110, 45, 212, 191);
    unsigned int bar_hov = uid_is_dark() ? ARGB_MK(250, 45, 212, 191) : ARGB_MK(245, 15, 118, 110);

    for (int i = 0; i < 16; i++) SetRectEmpty(&st->bar_rc[i]);
    for (int i = 0; i < nb; i++) {
        int cnt = sr->bin_cnt[i];
        float bx = (float)plot_x + (float)i * bw + bgap * 0.5f;
        float w_use = bw - bgap;
        if (w_use < 3.0f) w_use = 3.0f;
        float bh = ((float)cnt / (float)ymax) * ((float)hist_h - 14.0f * sc);
        float by = (float)(hist_y + hist_h) - bh;
        SetRect(&st->bar_rc[i], (int)bx, hist_y, (int)(bx + w_use), hist_y + hist_h);

        if (cnt > 0) {
            int hov = (i == st->hover_bin);
            uid_fill_grad_round(mem, bx, by, w_use, bh, 4.0f * sc,
                                hov ? bar_hov : bar_top, hov ? bar_top : bar_bot, 1);
            if (hov) {
                uid_stroke_round(mem, bx, by, w_use, bh, 4.0f * sc, RGB_TO_ARGB(ST_ACCENT_DARK), 1.4f);
            }
            /* Frequency badge cleanly above bar */
            char cbuf[16];
            snprintf(cbuf, sizeof cbuf, "%d", cnt);
            uid_text(mem, (int)bx, (int)(by - 15.0f * sc), (int)w_use, (int)(14.0f * sc),
                     cbuf, hov ? f_bold : f_tiny, hov ? ST_ACCENT_DARK : ST_INK_SOFT,
                     DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        }
    }

    /* Map data value x -> pixel X in [plot_x, plot_x + plot_w] */
    double lo = sr->bin_lo, hi = sr->bin_hi;
    double span = (hi > lo) ? (hi - lo) : 1.0;

    /* Overlaid smooth Normal Density Curve N(mean, s^2) scaled to histogram count scale! */
    if (sr->n >= 2 && sr->samp_std > 1e-12 && hi > lo) {
        double bin_w_data = span / (double)nb;
        float pts[128];
        int npts = 60;
        const double inv_s2pi = 0.39894228040143267794;
        for (int i = 0; i < npts; i++) {
            double u = (double)i / (double)(npts - 1);
            double xv = lo + u * span;
            double z = (xv - sr->mean) / sr->samp_std;
            double pdf = (inv_s2pi / sr->samp_std) * exp(-0.5 * z * z);
            double expected_cnt = pdf * (double)sr->n * bin_w_data;
            float px = (float)plot_x + (float)(u * (double)plot_w);
            float py = (float)(hist_y + hist_h) - (float)(expected_cnt / (double)ymax) * ((float)hist_h - 14.0f * sc);
            if (py < (float)hist_y + 2.0f) py = (float)hist_y + 2.0f;
            if (py > (float)(hist_y + hist_h)) py = (float)(hist_y + hist_h);
            pts[i * 2] = px;
            pts[i * 2 + 1] = py;
        }
        uid_polyline(mem, pts, npts, RGB_TO_ARGB(ST_INDIGO), 2.1f * sc);
    }

    /* Vertical golden marker for Mean x̄ on histogram */
    {
        float mx = (float)plot_x + (float)((sr->mean - lo) / span * (double)plot_w);
        if (mx >= (float)plot_x && mx <= (float)(plot_x + plot_w)) {
            uid_line(mem, mx, (float)hist_y + 2.0f, mx, (float)(hist_y + hist_h), RGB_ALPHA(ST_GOLD, 210), 1.6f * sc);
        }
    }

    /* X-axis ticks (5 crisp ticks along [lo, hi]) */
    for (int k = 0; k <= 4; k++) {
        double u = (double)k / 4.0;
        double xv = lo + u * span;
        float tx = (float)plot_x + (float)(u * (double)plot_w);
        char tbuf[32];
        snprintf(tbuf, sizeof tbuf, "%.5g", fabs(xv) < 1e-12 ? 0.0 : xv);
        UINT al = (k == 0) ? DT_LEFT : (k == 4 ? DT_RIGHT : DT_CENTER);
        int x0 = (k == 0) ? (int)tx : (k == 4 ? (int)tx - (int)(60.0f * sc) : (int)tx - (int)(32.0f * sc));
        uid_text(mem, x0, hist_y + hist_h + (int)(3.0f * sc), (int)(64.0f * sc), (int)(16.0f * sc),
                 tbuf, f_tiny, ST_MUTED, al | DT_VCENTER | DT_SINGLELINE);
    }

    /* Bottom Five-Number Box-and-Whisker Plot (Min -- [Q1 | Median | Q3] -- Max + Mean diamond) */
    {
        int bp_top = hist_y + hist_h + gap_y;
        float bp_y = (float)bp_top + (float)box_h * 0.42f;
        float box_hh = 11.0f * sc;

        uid_fill_round(mem, (float)plot_x, (float)bp_top, (float)plot_w, (float)(box_h - (int)(4.0f * sc)),
                       8.0f * sc, RGB_TO_ARGB(ST_CARD_SOFT));
        uid_stroke_round(mem, (float)plot_x + 0.5f, (float)bp_top + 0.5f, (float)plot_w - 1.0f,
                         (float)(box_h - (int)(4.0f * sc)) - 1.0f, 8.0f * sc, RGB_TO_ARGB(ST_BORDER), 1.0f);

        float x_min = (float)plot_x + 12.0f * sc + (float)((sr->min_v - lo) / span * ((double)plot_w - 24.0 * sc));
        float x_q1  = (float)plot_x + 12.0f * sc + (float)((sr->q1    - lo) / span * ((double)plot_w - 24.0 * sc));
        float x_med = (float)plot_x + 12.0f * sc + (float)((sr->median- lo) / span * ((double)plot_w - 24.0 * sc));
        float x_q3  = (float)plot_x + 12.0f * sc + (float)((sr->q3    - lo) / span * ((double)plot_w - 24.0 * sc));
        float x_max = (float)plot_x + 12.0f * sc + (float)((sr->max_v - lo) / span * ((double)plot_w - 24.0 * sc));
        float x_avg = (float)plot_x + 12.0f * sc + (float)((sr->mean  - lo) / span * ((double)plot_w - 24.0 * sc));

        unsigned int wcol = RGB_TO_ARGB(ST_ACCENT_DARK);
        /* Whiskers */
        uid_line(mem, x_min, bp_y, x_q1, bp_y, wcol, 1.8f * sc);
        uid_line(mem, x_q3, bp_y, x_max, bp_y, wcol, 1.8f * sc);
        uid_line(mem, x_min, bp_y - box_hh * 0.65f, x_min, bp_y + box_hh * 0.65f, wcol, 2.0f * sc);
        uid_line(mem, x_max, bp_y - box_hh * 0.65f, x_max, bp_y + box_hh * 0.65f, wcol, 2.0f * sc);
        /* IQR Box [Q1, Q3] */
        float q_w = x_q3 - x_q1;
        if (q_w < 4.0f * sc) q_w = 4.0f * sc;
        uid_fill_round(mem, x_q1, bp_y - box_hh, q_w, box_hh * 2.0f, 4.0f * sc, RGB_ALPHA(ST_ACCENT, 62));
        uid_stroke_round(mem, x_q1, bp_y - box_hh, q_w, box_hh * 2.0f, 4.0f * sc, RGB_TO_ARGB(ST_ACCENT), 1.8f * sc);
        /* Median vertical line */
        uid_line(mem, x_med, bp_y - box_hh, x_med, bp_y + box_hh, RGB_TO_ARGB(ST_INDIGO), 2.5f * sc);
        /* Mean dot */
        float mr = 4.0f * sc;
        uid_fill_ellipse(mem, x_avg - mr, bp_y - mr, mr * 2.0f, mr * 2.0f, RGB_TO_ARGB(ST_GOLD));

        /* Compact 5-number summary caption along bottom of boxplot well */
        char cap[160];
        snprintf(cap, sizeof cap, "箱线图：Min %.5g  ·  Q1 %.5g  ·  中位数 %.5g  ·  Q3 %.5g  ·  Max %.5g",
                 sr->min_v, sr->q1, sr->median, sr->q3, sr->max_v);
        uid_text(mem, plot_x + (int)(8.0f * sc), bp_top + box_h - (int)(20.0f * sc),
                 plot_w - (int)(16.0f * sc), (int)(15.0f * sc), cap, f_tiny, ST_MUTED,
                 DT_CENTER | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS);
    }

    /* Interactive hover tooltip for hovered histogram bin */
    if (st->hover_bin >= 0 && st->hover_bin < nb) {
        double blo = lo + ((double)st->hover_bin / (double)nb) * span;
        double bhi = lo + ((double)(st->hover_bin + 1) / (double)nb) * span;
        int cnt = sr->bin_cnt[st->hover_bin];
        char tip[128];
        snprintf(tip, sizeof tip, "[%.4g, %.4g%c  ·  频数 %d (%.1f%%)",
                 blo, bhi, st->hover_bin == nb - 1 ? ']' : ')', cnt, 100.0 * (double)cnt / (double)sr->n);
        int tw = uid_measure_text(mem, tip, f_bold) + (int)(18.0f * sc);
        int th = (int)(22.0f * sc);
        int tx = plot_x + plot_w - tw;
        int ty = (int)(4.0f * sc);
        uid_fill_round(mem, (float)tx, (float)ty, (float)tw, (float)th, 6.0f * sc, RGB_TO_ARGB(ST_ACCENT_SOFT));
        uid_stroke_round(mem, (float)tx + 0.5f, (float)ty + 0.5f, (float)tw - 1.0f, (float)th - 1.0f,
                         6.0f * sc, RGB_TO_ARGB(ST_ACCENT), 1.0f);
        uid_text(mem, tx, ty, tw, th, tip, f_bold, ST_ACCENT_DARK, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
    }

    uid_end();
    BitBlt(dc, 0, 0, W, H, mem, 0, 0, SRCCOPY);
}

static LRESULT CALLBACK sc_proc(HWND win, UINT msg, WPARAM wp, LPARAM lp) {
    SCState *st = (SCState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    switch (msg) {
    case WM_CREATE:
        st = calloc(1, sizeof *st);
        if (!st) return -1;
        st->dpi = uid_window_dpi(win);
        st->hover_bin = -1;
        SetWindowLongPtrW(win, GWLP_USERDATA, (LONG_PTR)st);
        return 0;
    case WM_ERASEBKGND:
        return 1;
    case WM_MOUSEMOVE:
        if (st && st->data.valid) {
            POINT pt = { GET_X_LPARAM(lp), GET_Y_LPARAM(lp) };
            int nh = -1;
            for (int i = 0; i < st->data.nbins && i < 16; i++) {
                if (PtInRect(&st->bar_rc[i], pt)) { nh = i; break; }
            }
            if (nh != st->hover_bin) {
                if (st->hover_bin < 0) { TRACKMOUSEEVENT t = { sizeof t, TME_LEAVE, win, 0 }; TrackMouseEvent(&t); }
                st->hover_bin = nh;
                InvalidateRect(win, NULL, FALSE);
            }
        }
        return 0;
    case WM_MOUSELEAVE:
        if (st && st->hover_bin >= 0) { st->hover_bin = -1; InvalidateRect(win, NULL, FALSE); }
        return 0;
    case WM_PAINT: {
        PAINTSTRUCT ps;
        HDC dc = BeginPaint(win, &ps);
        RECT rc; GetClientRect(win, &rc);
        if (rc.right > 0 && rc.bottom > 0 && st) sc_paint(dc, st, rc.right, rc.bottom);
        EndPaint(win, &ps);
        return 0;
    }
    case WM_DESTROY:
        if (st) {
            sc_free_buf(st);
            free(st);
            SetWindowLongPtrW(win, GWLP_USERDATA, 0);
        }
        return 0;
    }
    return DefWindowProcW(win, msg, wp, lp);
}

int statchart_register(HINSTANCE inst) {
    WNDCLASSW wc = {0};
    wc.hInstance = inst;
    wc.lpszClassName = STATCHART_CLASS;
    wc.lpfnWndProc = sc_proc;
    wc.hCursor = LoadCursor(NULL, IDC_ARROW);
    wc.style = CS_HREDRAW | CS_VREDRAW;
    return RegisterClassW(&wc) != 0;
}

void statchart_set_data(HWND win, const StatsReport *sr) {
    SCState *st = (SCState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    if (sr && sr->valid) st->data = *sr;
    else memset(&st->data, 0, sizeof st->data);
    st->hover_bin = -1;
    InvalidateRect(win, NULL, FALSE);
}

void statchart_set_dpi(HWND win, int dpi) {
    SCState *st = (SCState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (st && dpi > 0) { st->dpi = dpi; InvalidateRect(win, NULL, FALSE); }
}

void statchart_refresh_theme(HWND win) {
    InvalidateRect(win, NULL, FALSE);
}
