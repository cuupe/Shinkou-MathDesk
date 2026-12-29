/* Interactive Visual Bracketed Matrix Grid Editor (ShinkouMatEdit).
   Features anti-aliased vector matrix brackets, direct click-to-type cells with
   overwrite-on-focus ergonomics, Tab/Arrow/Enter Excel-style navigation, built-in
   row/col steppers, one-click I / 0 / T actions, smart multi-cell clipboard paste,
   smooth wheel scrolling, and Light/Dark theme support. */
#include "matedit.h"
#include "ui_draw.h"
#include <ctype.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <windowsx.h>

#define MAT_GRID_MAX 12
#define MAT_CELL_CAP 40
#define MAT_TIMER_CARET 1

typedef enum {
    MB_NONE = 0,
    MB_ROW_DEC,
    MB_ROW_INC,
    MB_COL_DEC,
    MB_COL_INC,
    MB_IDENT,
    MB_ZERO,
    MB_TRANS
} MatBtnKind;

typedef struct {
    RECT r;
    MatBtnKind kind;
    char label[16];
    int disabled;
} MatBtn;

typedef struct {
    int dpi;
    int rows, cols;
    char cells[MAT_GRID_MAX][MAT_GRID_MAX][MAT_CELL_CAP];
    char title[48];
    int cur_r, cur_c;
    int caret;
    int sel_all;
    int focused;
    int caret_on;
    int hover_r, hover_c;
    int hover_btn, down_btn;
    int scroll_y, scroll_x;
    int content_h, content_w;
    int notify_suppress;
    /* Fallback raw storage if user pastes > 12x12 matrix */
    char *bulk_raw;
    /* Cached toolbar hit rects & cell geometry */
    MatBtn btns[8];
    int nbtns;
    int grid_x0, grid_y0, cell_w, cell_h, cell_gap;
    RECT rc_grid_area;
    /* Persistent offscreen back-buffer */
    HDC buf_dc;
    HBITMAP buf_bm;
    HGDIOBJ buf_old;
    int buf_w, buf_h;
} MatEditState;

static int ms(const MatEditState *st, int px) {
    return MulDiv(px, st->dpi, 96);
}

static HFONT me_mat_font(int px, int weight, int math_serif) {
    if (px < 10) px = 10;
    if (px > 42) px = 42;
    static struct { int px, w, m; HFONT f; } fc[32];
    static int fn = 0;
    for (int i = 0; i < fn; i++) if (fc[i].px == px && fc[i].w == weight && fc[i].m == math_serif) return fc[i].f;
    HFONT f = CreateFontW(-px, 0, 0, 0, weight, FALSE, FALSE, FALSE,
                          DEFAULT_CHARSET, OUT_DEFAULT_PRECIS, CLIP_DEFAULT_PRECIS,
                          CLEARTYPE_QUALITY, DEFAULT_PITCH | FF_DONTCARE,
                          math_serif ? L"Cambria" : L"Microsoft YaHei UI");
    if (fn < 32) { fc[fn].px = px; fc[fn].w = weight; fc[fn].m = math_serif; fc[fn].f = f; fn++; }
    return f;
}

static void mat_free_backbuf(MatEditState *st) {
    if (st->buf_dc) {
        SelectObject(st->buf_dc, st->buf_old);
        DeleteObject(st->buf_bm);
        DeleteDC(st->buf_dc);
        st->buf_dc = NULL; st->buf_bm = NULL; st->buf_old = NULL;
        st->buf_w = 0; st->buf_h = 0;
    }
}

static HDC mat_ensure_backbuf(MatEditState *st, HDC dc, int W, int H) {
    if (st->buf_dc && st->buf_w == W && st->buf_h == H) return st->buf_dc;
    mat_free_backbuf(st);
    st->buf_dc = CreateCompatibleDC(dc);
    st->buf_bm = CreateCompatibleBitmap(dc, W, H);
    if (!st->buf_dc || !st->buf_bm) { mat_free_backbuf(st); return NULL; }
    st->buf_old = SelectObject(st->buf_dc, st->buf_bm);
    st->buf_w = W; st->buf_h = H;
    return st->buf_dc;
}

static void mat_notify(HWND win, MatEditState *st, int code) {
    if (st->notify_suppress) return;
    HWND par = GetParent(win);
    if (par) SendMessageW(par, WM_COMMAND, MAKEWPARAM(GetDlgCtrlID(win), code), (LPARAM)win);
}

static void mat_reset_blink(HWND win, MatEditState *st) {
    st->caret_on = 1;
    if (st->focused) SetTimer(win, MAT_TIMER_CARET, 530, NULL);
}

static void mat_ensure_cell_nonempty(MatEditState *st, int r, int c) {
    if (r < 0 || r >= st->rows || c < 0 || c >= st->cols) return;
    if (st->cells[r][c][0] == 0) strcpy(st->cells[r][c], "0");
}

static void mat_select_cell(HWND win, MatEditState *st, int r, int c, int select_all) {
    mat_ensure_cell_nonempty(st, st->cur_r, st->cur_c);
    if (r < 0) r = 0;
    if (r >= st->rows) r = st->rows - 1;
    if (c < 0) c = 0;
    if (c >= st->cols) c = st->cols - 1;
    st->cur_r = r;
    st->cur_c = c;
    st->caret = (int)strlen(st->cells[r][c]);
    st->sel_all = select_all;
    mat_reset_blink(win, st);

    /* Auto-scroll active cell smoothly into view */
    int area_h = st->rc_grid_area.bottom - st->rc_grid_area.top;
    int area_w = st->rc_grid_area.right - st->rc_grid_area.left;
    if (area_h > 0 && st->cell_h > 0) {
        int step_y = st->cell_h + st->cell_gap;
        int cy = r * step_y;
        if (cy < st->scroll_y) st->scroll_y = cy;
        if (cy + st->cell_h + ms(st, 12) > st->scroll_y + area_h) st->scroll_y = cy + st->cell_h + ms(st, 12) - area_h;
        if (st->scroll_y < 0) st->scroll_y = 0;
    }
    if (area_w > 0 && st->cell_w > 0) {
        int step_x = st->cell_w + st->cell_gap;
        int cx = c * step_x;
        if (cx < st->scroll_x) st->scroll_x = cx;
        if (cx + st->cell_w + ms(st, 28) > st->scroll_x + area_w) st->scroll_x = cx + st->cell_w + ms(st, 28) - area_w;
        if (st->scroll_x < 0) st->scroll_x = 0;
    }
}

static void mat_parse_into_grid(MatEditState *st, const char *src) {
    free(st->bulk_raw);
    st->bulk_raw = NULL;
    if (!src || !src[0]) {
        st->rows = 2; st->cols = 2;
        for (int r = 0; r < 2; r++) for (int c = 0; c < 2; c++) strcpy(st->cells[r][c], "0");
        st->cur_r = 0; st->cur_c = 0; st->caret = 1; st->sel_all = 1;
        return;
    }
    /* First pass: parse rows and cols cleanly */
    char tmp[MAT_GRID_MAX][MAT_GRID_MAX][MAT_CELL_CAP];
    memset(tmp, 0, sizeof tmp);
    int rows = 0, cols = 0, overflow = 0;
    const char *p = src;
    while (*p) {
        while (*p == ' ' || *p == '\t' || *p == '\r' || *p == '\n' || *p == ';') p++;
        if (!*p) break;
        const char *re = p;
        while (*re && *re != ';' && *re != '\n') re++;
        const char *q = p, *end = re;
        while (q < end && (*q == ' ' || *q == '\t' || *q == '\r')) q++;
        while (end > q && (end[-1] == ' ' || end[-1] == '\t' || end[-1] == '\r')) end--;
        if (q < end && *q == '[') q++;
        if (end > q && end[-1] == ']') end--;

        int c = 0;
        while (q < end) {
            while (q < end && (*q == ' ' || *q == '\t' || *q == ',' || *q == '\r')) q++;
            if (q >= end) break;
            const char *ts = q;
            int depth = 0;
            while (q < end && (depth > 0 || (*q != ' ' && *q != '\t' && *q != ',' && *q != '\r'))) {
                if (*q == '(') depth++;
                else if (*q == ')') depth--;
                q++;
            }
            size_t len = (size_t)(q - ts);
            if (rows < MAT_GRID_MAX && c < MAT_GRID_MAX) {
                if (len >= MAT_CELL_CAP) len = MAT_CELL_CAP - 1;
                memcpy(tmp[rows][c], ts, len);
                tmp[rows][c][len] = 0;
            } else {
                overflow = 1;
            }
            c++;
        }
        if (c > 0) {
            if (c > cols) cols = c;
            rows++;
        }
        p = *re ? re + 1 : re;
    }

    if (overflow || rows > MAT_GRID_MAX || cols > MAT_GRID_MAX) {
        st->bulk_raw = malloc(strlen(src) + 1);
        if (st->bulk_raw) strcpy(st->bulk_raw, src);
    }
    if (rows <= 0) rows = 2;
    if (cols <= 0) cols = 2;
    if (rows > MAT_GRID_MAX) rows = MAT_GRID_MAX;
    if (cols > MAT_GRID_MAX) cols = MAT_GRID_MAX;

    st->rows = rows;
    st->cols = cols;
    for (int r = 0; r < rows; r++) {
        for (int c = 0; c < cols; c++) {
            if (tmp[r][c][0]) strcpy(st->cells[r][c], tmp[r][c]);
            else strcpy(st->cells[r][c], "0");
        }
    }
    st->cur_r = 0;
    st->cur_c = 0;
    st->caret = (int)strlen(st->cells[0][0]);
    st->sel_all = 1;
    st->scroll_x = 0;
    st->scroll_y = 0;
}

static int mat_serialize(const MatEditState *st, char *out, size_t cap) {
    if (!out || cap < 2) return 0;
    if (st->bulk_raw) {
        snprintf(out, cap, "%.*s", (int)(cap - 1), st->bulk_raw);
        return 1;
    }
    size_t u = 0;
    out[0] = 0;
    for (int r = 0; r < st->rows; r++) {
        for (int c = 0; c < st->cols; c++) {
            const char *val = st->cells[r][c][0] ? st->cells[r][c] : "0";
            int n = snprintf(out + u, cap - u, "%s%s", c ? " " : (r ? "\n" : ""), val);
            if (n < 0 || (size_t)n >= cap - u) return 0;
            u += (size_t)n;
        }
    }
    return 1;
}

static void mat_copy_clipboard(HWND win, const char *utf8) {
    if (!utf8 || !utf8[0]) return;
    wchar_t *ws = uid_to_wide(utf8, 1);
    if (!ws) return;
    size_t bytes = (wcslen(ws) + 1) * sizeof(wchar_t);
    HGLOBAL hg = GlobalAlloc(GMEM_MOVEABLE, bytes);
    if (hg) {
        void *p = GlobalLock(hg);
        if (p) { memcpy(p, ws, bytes); GlobalUnlock(hg); }
        if (OpenClipboard(win)) { EmptyClipboard(); SetClipboardData(CF_UNICODETEXT, hg); CloseClipboard(); }
        else GlobalFree(hg);
    }
    free(ws);
}

static void mat_paste_clipboard(HWND win, MatEditState *st) {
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
                    /* Multi-cell paste if contains newline, semicolon, tab, or space/comma separating tokens */
                    int multi = (strchr(u8, '\n') || strchr(u8, ';') || strchr(u8, '\t') || strchr(u8, ' ') || strchr(u8, ','));
                    if (multi) {
                        mat_parse_into_grid(st, u8);
                    } else {
                        free(st->bulk_raw); st->bulk_raw = NULL;
                        char *dst = st->cells[st->cur_r][st->cur_c];
                        snprintf(dst, MAT_CELL_CAP, "%.*s", MAT_CELL_CAP - 1, u8);
                        st->caret = (int)strlen(dst);
                        st->sel_all = 0;
                    }
                    free(u8);
                    mat_notify(win, st, MATEN_CHANGE);
                }
            }
            GlobalUnlock(h);
        }
    }
    CloseClipboard();
}

static void mat_apply_action(HWND win, MatEditState *st, MatBtnKind k) {
    free(st->bulk_raw); st->bulk_raw = NULL;
    mat_ensure_cell_nonempty(st, st->cur_r, st->cur_c);
    switch (k) {
    case MB_ROW_DEC:
        if (st->rows > 1) {
            st->rows--;
            if (st->cur_r >= st->rows) st->cur_r = st->rows - 1;
        }
        break;
    case MB_ROW_INC:
        if (st->rows < MAT_GRID_MAX) {
            for (int c = 0; c < st->cols; c++) strcpy(st->cells[st->rows][c], "0");
            st->rows++;
        }
        break;
    case MB_COL_DEC:
        if (st->cols > 1) {
            st->cols--;
            if (st->cur_c >= st->cols) st->cur_c = st->cols - 1;
        }
        break;
    case MB_COL_INC:
        if (st->cols < MAT_GRID_MAX) {
            for (int r = 0; r < st->rows; r++) strcpy(st->cells[r][st->cols], "0");
            st->cols++;
        }
        break;
    case MB_IDENT:
        for (int r = 0; r < st->rows; r++)
            for (int c = 0; c < st->cols; c++)
                strcpy(st->cells[r][c], r == c ? "1" : "0");
        break;
    case MB_ZERO:
        for (int r = 0; r < st->rows; r++)
            for (int c = 0; c < st->cols; c++)
                strcpy(st->cells[r][c], "0");
        break;
    case MB_TRANS: {
        char tmp[MAT_GRID_MAX][MAT_GRID_MAX][MAT_CELL_CAP];
        for (int r = 0; r < st->rows; r++)
            for (int c = 0; c < st->cols; c++)
                strcpy(tmp[c][r], st->cells[r][c]);
        int nr = st->cols, nc = st->rows;
        st->rows = nr; st->cols = nc;
        for (int r = 0; r < nr; r++)
            for (int c = 0; c < nc; c++)
                strcpy(st->cells[r][c], tmp[r][c]);
        if (st->cur_r >= st->rows) st->cur_r = st->rows - 1;
        if (st->cur_c >= st->cols) st->cur_c = st->cols - 1;
        break;
    }
    default: return;
    }
    st->caret = (int)strlen(st->cells[st->cur_r][st->cur_c]);
    st->sel_all = 1;
    mat_notify(win, st, MATEN_CHANGE);
    InvalidateRect(win, NULL, FALSE);
}

static void mat_layout(MatEditState *st, int W, int H) {
    int hdr_h = ms(st, 32);
    int pad = ms(st, 10);
    st->nbtns = 0;

    /* Right-aligned compact toolbar controls inside header: [- 行 +]  [- 列 +]  [I] [0] [T] */
    int rx = W - pad;
    int bh = ms(st, 21), by = (hdr_h - bh) / 2 + ms(st, 2);
    int bw_sm = ms(st, 21), bw_act = ms(st, 22);

    /* Action pills: T, 0, I */
    rx -= bw_act;
    st->btns[st->nbtns++] = (MatBtn){{rx, by, rx + bw_act, by + bh}, MB_TRANS, "T", 0};
    rx -= ms(st, 3) + bw_act;
    st->btns[st->nbtns++] = (MatBtn){{rx, by, rx + bw_act, by + bh}, MB_ZERO, "0", 0};
    rx -= ms(st, 3) + bw_act;
    st->btns[st->nbtns++] = (MatBtn){{rx, by, rx + bw_act, by + bh}, MB_IDENT, "I", 0};

    rx -= ms(st, 8);
    /* Col stepper: - 列 + */
    rx -= bw_sm;
    st->btns[st->nbtns++] = (MatBtn){{rx, by, rx + bw_sm, by + bh}, MB_COL_INC, "+", st->cols >= MAT_GRID_MAX};
    rx -= ms(st, 18); /* space for "列" label */
    rx -= bw_sm;
    st->btns[st->nbtns++] = (MatBtn){{rx, by, rx + bw_sm, by + bh}, MB_COL_DEC, "\xE2\x88\x92", st->cols <= 1};

    rx -= ms(st, 8);
    /* Row stepper: - 行 + */
    rx -= bw_sm;
    st->btns[st->nbtns++] = (MatBtn){{rx, by, rx + bw_sm, by + bh}, MB_ROW_INC, "+", st->rows >= MAT_GRID_MAX};
    rx -= ms(st, 18); /* space for "行" label */
    rx -= bw_sm;
    st->btns[st->nbtns++] = (MatBtn){{rx, by, rx + bw_sm, by + bh}, MB_ROW_DEC, "\xE2\x88\x92", st->rows <= 1};

    SetRect(&st->rc_grid_area, ms(st, 6), hdr_h + ms(st, 4), W - ms(st, 6), H - ms(st, 6));
    int area_w = st->rc_grid_area.right - st->rc_grid_area.left;
    int area_h = st->rc_grid_area.bottom - st->rc_grid_area.top;

    int gap = ms(st, 6);
    int brk_pad = ms(st, 26);
    int cw = (area_w - brk_pad * 2 - gap * (st->cols - 1)) / (st->cols > 0 ? st->cols : 1);
    if (cw > ms(st, 78)) cw = ms(st, 78);
    if (cw < ms(st, 48)) cw = ms(st, 48);
    int ch = ms(st, 30);
    if (st->rows >= 4 && area_h < st->rows * (ch + gap) + ms(st, 14)) {
        int fit_h = (area_h - ms(st, 14) - gap * (st->rows - 1)) / st->rows;
        if (fit_h >= ms(st, 24)) ch = fit_h;
    }

    st->cell_w = cw;
    st->cell_h = ch;
    st->cell_gap = gap;

    int tot_w = st->cols * cw + (st->cols - 1) * gap;
    int tot_h = st->rows * ch + (st->rows - 1) * gap;
    st->content_w = tot_w + brk_pad * 2;
    st->content_h = tot_h + ms(st, 16);

    int max_sx = st->content_w - area_w; if (max_sx < 0) max_sx = 0;
    int max_sy = st->content_h - area_h; if (max_sy < 0) max_sy = 0;
    if (st->scroll_x > max_sx) st->scroll_x = max_sx;
    if (st->scroll_y > max_sy) st->scroll_y = max_sy;
    if (st->scroll_x < 0) st->scroll_x = 0;
    if (st->scroll_y < 0) st->scroll_y = 0;

    st->grid_x0 = st->rc_grid_area.left + (tot_w + brk_pad * 2 < area_w ? (area_w - tot_w) / 2 : brk_pad) - st->scroll_x;
    st->grid_y0 = st->rc_grid_area.top + (tot_h + ms(st, 12) < area_h ? (area_h - tot_h) / 2 : ms(st, 6)) - st->scroll_y;
}

static void mat_pretty_cell(const char *raw, char *out, size_t cap) {
    /* Display ASCII '-' cleanly as math minus '−' */
    size_t u = 0;
    out[0] = 0;
    for (const char *p = raw; *p && u + 4 < cap; p++) {
        if (*p == '-' && !(p > raw && (p[-1] == 'e' || p[-1] == 'E'))) {
            memcpy(out + u, "\xE2\x88\x92", 3);
            u += 3;
        } else {
            out[u++] = *p;
        }
    }
    out[u] = 0;
}

static void mat_paint(HWND win, HDC dc, MatEditState *st, int W, int H) {
    (void)win;
    const UITheme *th = uid_theme();
    float sc = (float)st->dpi / 96.0f;
    mat_layout(st, W, H);

    HDC mem = mat_ensure_backbuf(st, dc, W, H);
    if (!mem) return;

    RECT bg = {0, 0, W, H};
    HBRUSH pb = CreateSolidBrush(ST_SURFACE);
    FillRect(mem, &bg, pb);
    DeleteObject(pb);

    uid_begin(mem);

    float rad = 11.0f * sc;
    COLORREF card_bg = st->focused ? ST_SURFACE : ST_CARD_SOFT;
    uid_fill_round(mem, 1.0f, 1.0f, (float)W - 2.0f, (float)H - 2.0f, rad, RGB_TO_ARGB(card_bg));
    if (st->focused) {
        uid_stroke_round(mem, 1.0f, 1.0f, (float)W - 2.0f, (float)H - 2.0f, rad, RGB_ALPHA(ST_ACCENT, 55), 3.0f);
        uid_stroke_round(mem, 1.5f, 1.5f, (float)W - 3.0f, (float)H - 3.0f, rad, RGB_TO_ARGB(ST_ACCENT), 1.5f);
    } else {
        uid_stroke_round(mem, 1.0f, 1.0f, (float)W - 2.0f, (float)H - 2.0f, rad, RGB_TO_ARGB(ST_BORDER), 1.1f);
    }

    int hdr_h = ms(st, 32);
    HFONT title_f = me_mat_font(ms(st, 12), FW_SEMIBOLD, 0);
    HFONT tiny_f  = me_mat_font(ms(st, 11), FW_NORMAL, 0);
    HFONT btiny_f = me_mat_font(ms(st, 11), FW_SEMIBOLD, 0);
    HFONT cell_f  = me_mat_font(ms(st, 14), FW_NORMAL, 1);

    /* Header: Title + Dim Badge + Steppers + Quick Actions */
    int tx = ms(st, 12);
    int tw = uid_measure_text(mem, st->title, title_f);
    uid_text(mem, tx, ms(st, 2), tw + ms(st, 6), hdr_h, st->title, title_f, ST_INK, DT_LEFT | DT_VCENTER | DT_SINGLELINE);

    char dim_s[24];
    snprintf(dim_s, sizeof dim_s, "%d \xC3\x97 %d", st->rows, st->cols);
    uid_badge(mem, tx + tw + ms(st, 8), ms(st, 7), ms(st, 20), ST_ACCENT_SOFT, ST_ACCENT_DARK, dim_s, btiny_f);

    /* Draw "行" and "列" labels between stepper pairs */
    if (st->nbtns >= 7) {
        uid_text(mem, st->btns[4].r.right, ms(st, 2), st->btns[3].r.left - st->btns[4].r.right, hdr_h,
                 "列", tiny_f, ST_MUTED, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
        uid_text(mem, st->btns[6].r.right, ms(st, 2), st->btns[5].r.left - st->btns[6].r.right, hdr_h,
                 "行", tiny_f, ST_MUTED, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
    }

    for (int i = 0; i < st->nbtns; i++) {
        const MatBtn *b = &st->btns[i];
        int hov = (st->hover_btn == i && !b->disabled);
        int dn  = (st->down_btn == i && !b->disabled);
        unsigned int bbg = b->disabled ? RGB_TO_ARGB(ST_CARD_SOFT)
                         : (dn ? th->pill_down_bg : (hov ? th->pill_hover_bg : RGB_TO_ARGB(ST_SURFACE)));
        unsigned int bbr = b->disabled ? RGB_ALPHA(ST_BORDER, 130)
                         : (hov ? RGB_TO_ARGB(ST_ACCENT) : RGB_TO_ARGB(ST_BORDER));
        COLORREF bfg = b->disabled ? ST_BORDER_HI : (hov ? ST_ACCENT_DARK : ST_INK_SOFT);
        uid_fill_round(mem, (float)b->r.left, (float)b->r.top,
                       (float)(b->r.right - b->r.left), (float)(b->r.bottom - b->r.top), 5.0f * sc, bbg);
        uid_stroke_round(mem, (float)b->r.left + 0.5f, (float)b->r.top + 0.5f,
                         (float)(b->r.right - b->r.left) - 1.0f, (float)(b->r.bottom - b->r.top) - 1.0f, 5.0f * sc, bbr, 1.0f);
        uid_text(mem, b->r.left, b->r.top, b->r.right - b->r.left, b->r.bottom - b->r.top,
                 b->label, btiny_f, bfg, DT_CENTER | DT_VCENTER | DT_SINGLELINE);
    }

    /* Hairline divider between header and bracketed grid */
    uid_line(mem, (float)ms(st, 10), (float)(hdr_h + ms(st, 2)), (float)(W - ms(st, 10)), (float)(hdr_h + ms(st, 2)),
             RGB_ALPHA(ST_BORDER, 190), 1.0f);

    /* Clip grid body */
    HRGN rgn = CreateRectRgn(st->rc_grid_area.left, st->rc_grid_area.top, st->rc_grid_area.right, st->rc_grid_area.bottom);
    SelectClipRgn(mem, rgn);
    uid_set_clip(mem, (float)st->rc_grid_area.left, (float)st->rc_grid_area.top,
                 (float)(st->rc_grid_area.right - st->rc_grid_area.left),
                 (float)(st->rc_grid_area.bottom - st->rc_grid_area.top));

    /* Draw anti-aliased vector square brackets [ ... ] framing the matrix grid */
    int tot_w = st->cols * st->cell_w + (st->cols - 1) * st->cell_gap;
    int tot_h = st->rows * st->cell_h + (st->rows - 1) * st->cell_gap;
    float bx_l = (float)(st->grid_x0 - ms(st, 11));
    float bx_r = (float)(st->grid_x0 + tot_w + ms(st, 11));
    float by_t = (float)(st->grid_y0 - ms(st, 3));
    float by_b = (float)(st->grid_y0 + tot_h + ms(st, 3));
    float serif = 7.0f * sc;
    unsigned int brk_c = RGB_TO_ARGB(ST_ACCENT_DARK);
    float bthick = 1.9f * sc;

    float lpts[8] = { bx_l + serif, by_t, bx_l, by_t, bx_l, by_b, bx_l + serif, by_b };
    float rpts[8] = { bx_r - serif, by_t, bx_r, by_t, bx_r, by_b, bx_r - serif, by_b };
    uid_polyline(mem, lpts, 4, brk_c, bthick);
    uid_polyline(mem, rpts, 4, brk_c, bthick);

    /* Draw interactive matrix cells */
    for (int r = 0; r < st->rows; r++) {
        for (int c = 0; c < st->cols; c++) {
            int cx = st->grid_x0 + c * (st->cell_w + st->cell_gap);
            int cy = st->grid_y0 + r * (st->cell_h + st->cell_gap);
            int is_cur = (st->focused && r == st->cur_r && c == st->cur_c);
            int is_hov = (r == st->hover_r && c == st->hover_c);

            unsigned int cbg = is_cur ? RGB_TO_ARGB(ST_SURFACE)
                             : (is_hov ? th->pill_hover_bg : RGB_TO_ARGB(ST_SURFACE));
            unsigned int cbr = is_cur ? RGB_TO_ARGB(ST_ACCENT)
                             : (is_hov ? th->pill_hover_brd : RGB_TO_ARGB(ST_BORDER));

            uid_fill_round(mem, (float)cx, (float)cy, (float)st->cell_w, (float)st->cell_h, 6.0f * sc, cbg);
            uid_stroke_round(mem, (float)cx + 0.5f, (float)cy + 0.5f,
                             (float)st->cell_w - 1.0f, (float)st->cell_h - 1.0f,
                             6.0f * sc, cbr, is_cur ? 1.55f : 1.0f);

            const char *raw_v = st->cells[r][c];
            char disp[64];
            mat_pretty_cell(raw_v, disp, sizeof disp);

            /* Measure cell text width for highlight & caret placement */
            wchar_t wdisp[64];
            int wlen = uid_to_wide_buf(disp, wdisp, 64);
            if (wlen < 0) { wdisp[0] = 0; wlen = 0; }
            HGDIOBJ old = SelectObject(mem, cell_f);
            SIZE tsz = {0, 0};
            if (wlen > 0) GetTextExtentPoint32W(mem, wdisp, wlen, &tsz);

            int text_x = cx + (st->cell_w - tsz.cx) / 2;
            int min_tx = cx + ms(st, 4);
            if (text_x < min_tx) text_x = min_tx;

            if (is_cur && st->sel_all && wlen > 0) {
                float sx = (float)(text_x - ms(st, 3));
                float sw = (float)(tsz.cx + ms(st, 6));
                if (sx < (float)(cx + 2)) sx = (float)(cx + 2);
                if (sx + sw > (float)(cx + st->cell_w - 2)) sw = (float)(cx + st->cell_w - 2) - sx;
                uid_fill_round(mem, sx, (float)(cy + ms(st, 4)), sw, (float)(st->cell_h - ms(st, 8)), 4.0f, th->sel_bg);
            }

            SetBkMode(mem, TRANSPARENT);
            SetTextColor(mem, (!raw_v[0] || strcmp(raw_v, "0") == 0) && !is_cur ? ST_MUTED : ST_INK);
            RECT trc = {cx + ms(st, 3), cy, cx + st->cell_w - ms(st, 3), cy + st->cell_h};
            DrawTextW(mem, wdisp, wlen, &trc, DT_CENTER | DT_VCENTER | DT_SINGLELINE | DT_NOPREFIX);

            if (is_cur && st->caret_on && !st->sel_all) {
                /* Compute exact caret x inside cell */
                char pref[64];
                int cl = st->caret;
                int rl = (int)strlen(raw_v);
                if (cl > rl) cl = rl;
                char psub[MAT_CELL_CAP];
                memcpy(psub, raw_v, (size_t)cl); psub[cl] = 0;
                mat_pretty_cell(psub, pref, sizeof pref);
                wchar_t wpref[64];
                int plen = uid_to_wide_buf(pref, wpref, 64);
                SIZE psz = {0, 0};
                if (plen > 0) GetTextExtentPoint32W(mem, wpref, plen, &psz);
                float caretx = (float)(text_x + psz.cx);
                if (caretx > (float)(cx + st->cell_w - ms(st, 4))) caretx = (float)(cx + st->cell_w - ms(st, 4));
                uid_line(mem, caretx, (float)(cy + ms(st, 6)), caretx, (float)(cy + st->cell_h - ms(st, 6)),
                         RGB_TO_ARGB(ST_ACCENT), 1.8f);
            }
            SelectObject(mem, old);
        }
    }

    uid_reset_clip(mem);
    SelectClipRgn(mem, NULL);
    DeleteObject(rgn);
    uid_end();

    BitBlt(dc, 0, 0, W, H, mem, 0, 0, SRCCOPY);
}

static int mat_hit_btn(const MatEditState *st, int mx, int my) {
    POINT pt = {mx, my};
    for (int i = 0; i < st->nbtns; i++) if (PtInRect(&st->btns[i].r, pt)) return i;
    return -1;
}

static int mat_hit_cell(const MatEditState *st, int mx, int my, int *out_r, int *out_c) {
    POINT pt = {mx, my};
    if (!PtInRect(&st->rc_grid_area, pt)) return 0;
    for (int r = 0; r < st->rows; r++) {
        for (int c = 0; c < st->cols; c++) {
            int cx = st->grid_x0 + c * (st->cell_w + st->cell_gap);
            int cy = st->grid_y0 + r * (st->cell_h + st->cell_gap);
            if (mx >= cx && mx <= cx + st->cell_w && my >= cy && my <= cy + st->cell_h) {
                *out_r = r; *out_c = c;
                return 1;
            }
        }
    }
    return 0;
}

static void mat_handle_char(HWND win, MatEditState *st, wchar_t ch) {
    if (ch < 32) return;
    /* Map full-width Chinese IME characters cleanly */
    if (ch >= 0xFF10 && ch <= 0xFF19) ch = (wchar_t)(L'0' + (ch - 0xFF10));
    else if (ch == 0xFF0D || ch == 0x2212) ch = L'-';
    else if (ch == 0xFF0B) ch = L'+';
    else if (ch == 0xFF0E || ch == 0x3002) ch = L'.';
    else if (ch == 0xFF0F) ch = L'/';
    else if (ch == 0xFF08) ch = L'(';
    else if (ch == 0xFF09) ch = L')';
    else if (ch == 0xFF49 || ch == 0xFF29) ch = L'i';

    if (ch == ' ' || ch == ',' || ch == '\t') {
        /* Quick Space / Comma advances cleanly to next cell! */
        int nr = st->cur_r, nc = st->cur_c + 1;
        if (nc >= st->cols) { nc = 0; nr = (nr + 1) % st->rows; }
        mat_select_cell(win, st, nr, nc, 1);
        InvalidateRect(win, NULL, FALSE);
        return;
    }

    if (ch >= 127 || (!isdigit((unsigned char)ch) && !strchr(".-+/*()iIeE", (int)ch))) return;

    free(st->bulk_raw); st->bulk_raw = NULL;
    char *cell = st->cells[st->cur_r][st->cur_c];
    if (st->sel_all) {
        cell[0] = (char)ch;
        cell[1] = 0;
        st->caret = 1;
        st->sel_all = 0;
    } else {
        int len = (int)strlen(cell);
        if (len + 1 < MAT_CELL_CAP) {
            if (st->caret > len) st->caret = len;
            memmove(cell + st->caret + 1, cell + st->caret, (size_t)(len - st->caret + 1));
            cell[st->caret++] = (char)ch;
        }
    }
    mat_reset_blink(win, st);
    mat_notify(win, st, MATEN_CHANGE);
    InvalidateRect(win, NULL, FALSE);
}

static LRESULT CALLBACK matedit_proc(HWND win, UINT msg, WPARAM wp, LPARAM lp) {
    MatEditState *st = (MatEditState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    switch (msg) {
    case WM_CREATE:
        st = calloc(1, sizeof *st);
        if (!st) return -1;
        st->dpi = uid_window_dpi(win);
        st->rows = 3; st->cols = 3;
        strcpy(st->title, "矩阵 A");
        for (int r = 0; r < 3; r++) for (int c = 0; c < 3; c++) strcpy(st->cells[r][c], r == c ? "1" : "0");
        st->hover_r = st->hover_c = st->hover_btn = st->down_btn = -1;
        st->caret_on = 1;
        SetWindowLongPtrW(win, GWLP_USERDATA, (LONG_PTR)st);
        return 0;
    case WM_ERASEBKGND:
        return 1;
    case WM_GETDLGCODE:
        return DLGC_WANTALLKEYS | DLGC_WANTARROWS | DLGC_WANTCHARS | DLGC_WANTTAB;
    case WM_SETFOCUS:
        if (st) { st->focused = 1; st->sel_all = 1; mat_reset_blink(win, st); InvalidateRect(win, NULL, FALSE); }
        return 0;
    case WM_KILLFOCUS:
        if (st) {
            st->focused = 0;
            KillTimer(win, MAT_TIMER_CARET);
            mat_ensure_cell_nonempty(st, st->cur_r, st->cur_c);
            InvalidateRect(win, NULL, FALSE);
        }
        return 0;
    case WM_TIMER:
        if (st && wp == MAT_TIMER_CARET) { st->caret_on = !st->caret_on; InvalidateRect(win, NULL, FALSE); }
        return 0;
    case WM_SIZE:
        InvalidateRect(win, NULL, FALSE);
        return 0;
    case WM_PAINT: {
        PAINTSTRUCT ps;
        HDC dc = BeginPaint(win, &ps);
        RECT rc; GetClientRect(win, &rc);
        if (rc.right > 0 && rc.bottom > 0 && st) mat_paint(win, dc, st, rc.right, rc.bottom);
        EndPaint(win, &ps);
        return 0;
    }
    case WM_MOUSEMOVE:
        if (st) {
            int mx = GET_X_LPARAM(lp), my = GET_Y_LPARAM(lp);
            if (st->hover_btn < 0 && st->hover_r < 0) {
                TRACKMOUSEEVENT t = {sizeof t, TME_LEAVE, win, 0}; TrackMouseEvent(&t);
            }
            int hb = mat_hit_btn(st, mx, my);
            int hr = -1, hc = -1;
            if (hb < 0) mat_hit_cell(st, mx, my, &hr, &hc);
            if (hb != st->hover_btn || hr != st->hover_r || hc != st->hover_c) {
                st->hover_btn = hb; st->hover_r = hr; st->hover_c = hc;
                InvalidateRect(win, NULL, FALSE);
            }
            SetCursor(LoadCursor(NULL, (hb >= 0 && !st->btns[hb].disabled) ? IDC_HAND : (hr >= 0 ? IDC_IBEAM : IDC_ARROW)));
        }
        return 0;
    case WM_MOUSELEAVE:
        if (st) {
            st->hover_btn = st->down_btn = st->hover_r = st->hover_c = -1;
            InvalidateRect(win, NULL, FALSE);
        }
        return 0;
    case WM_LBUTTONDOWN:
        if (st) {
            int mx = GET_X_LPARAM(lp), my = GET_Y_LPARAM(lp);
            int hb = mat_hit_btn(st, mx, my);
            if (hb >= 0 && !st->btns[hb].disabled) {
                st->down_btn = hb;
                SetCapture(win);
                InvalidateRect(win, NULL, FALSE);
                return 0;
            }
            int hr = -1, hc = -1;
            if (mat_hit_cell(st, mx, my, &hr, &hc)) {
                int already = (st->focused && hr == st->cur_r && hc == st->cur_c);
                SetFocus(win);
                mat_select_cell(win, st, hr, hc, already ? 0 : 1);
                InvalidateRect(win, NULL, FALSE);
                return 0;
            }
            SetFocus(win);
        }
        return 0;
    case WM_LBUTTONUP:
        if (st && st->down_btn >= 0) {
            int prev = st->down_btn;
            st->down_btn = -1;
            if (GetCapture() == win) ReleaseCapture();
            int hb = mat_hit_btn(st, GET_X_LPARAM(lp), GET_Y_LPARAM(lp));
            if (hb == prev) mat_apply_action(win, st, st->btns[hb].kind);
            else InvalidateRect(win, NULL, FALSE);
        }
        return 0;
    case WM_MOUSEWHEEL:
        if (st) {
            int delta = GET_WHEEL_DELTA_WPARAM(wp);
            if (GetKeyState(VK_SHIFT) & 0x8000) st->scroll_x -= delta / 3;
            else st->scroll_y -= delta / 3;
            InvalidateRect(win, NULL, FALSE);
        }
        return 0;
    case WM_RBUTTONUP:
        if (st) {
            HMENU m = CreatePopupMenu();
            AppendMenuW(m, MF_STRING, 1, L"粘贴矩阵（支持表格 / 分号格式）\tCtrl+V");
            AppendMenuW(m, MF_STRING, 2, L"复制矩阵文本\tCtrl+C");
            AppendMenuW(m, MF_SEPARATOR, 0, NULL);
            AppendMenuW(m, MF_STRING, 3, L"填充单位矩阵 I");
            AppendMenuW(m, MF_STRING, 4, L"全部清零");
            AppendMenuW(m, MF_STRING, 5, L"就地转置 Aᵀ");
            POINT pt = {GET_X_LPARAM(lp), GET_Y_LPARAM(lp)};
            ClientToScreen(win, &pt);
            int sel = TrackPopupMenu(m, TPM_RETURNCMD | TPM_NONOTIFY, pt.x, pt.y, 0, win, NULL);
            DestroyMenu(m);
            if (sel == 1) { mat_paste_clipboard(win, st); InvalidateRect(win, NULL, FALSE); }
            else if (sel == 2) { char buf[8192]; if (mat_serialize(st, buf, sizeof buf)) mat_copy_clipboard(win, buf); }
            else if (sel == 3) mat_apply_action(win, st, MB_IDENT);
            else if (sel == 4) mat_apply_action(win, st, MB_ZERO);
            else if (sel == 5) mat_apply_action(win, st, MB_TRANS);
        }
        return 0;
    case WM_KEYDOWN:
        if (st) {
            int ctrl = (GetKeyState(VK_CONTROL) & 0x8000) != 0;
            int shift = (GetKeyState(VK_SHIFT) & 0x8000) != 0;
            char *cell = st->cells[st->cur_r][st->cur_c];
            int clen = (int)strlen(cell);

            if (ctrl && wp == 'C') {
                char buf[8192];
                if (mat_serialize(st, buf, sizeof buf)) mat_copy_clipboard(win, buf);
                return 0;
            }
            if (ctrl && wp == 'V') {
                mat_paste_clipboard(win, st);
                InvalidateRect(win, NULL, FALSE);
                return 0;
            }
            if (ctrl && wp == 'A') {
                st->sel_all = 1;
                InvalidateRect(win, NULL, FALSE);
                return 0;
            }
            if (wp == VK_RETURN) {
                if (ctrl) {
                    mat_ensure_cell_nonempty(st, st->cur_r, st->cur_c);
                    mat_notify(win, st, MATEN_SUBMIT);
                } else {
                    int nr = st->cur_r, nc = st->cur_c + 1;
                    if (nc >= st->cols) { nc = 0; nr = (nr + 1) % st->rows; }
                    mat_select_cell(win, st, nr, nc, 1);
                    InvalidateRect(win, NULL, FALSE);
                }
                return 0;
            }
            if (wp == VK_TAB) {
                int idx = st->cur_r * st->cols + st->cur_c + (shift ? -1 : 1);
                int tot = st->rows * st->cols;
                if (idx < 0) idx = tot - 1;
                if (idx >= tot) idx = 0;
                mat_select_cell(win, st, idx / st->cols, idx % st->cols, 1);
                InvalidateRect(win, NULL, FALSE);
                return 0;
            }
            if (wp == VK_UP)    { mat_select_cell(win, st, st->cur_r - 1, st->cur_c, 1); InvalidateRect(win, NULL, FALSE); return 0; }
            if (wp == VK_DOWN)  { mat_select_cell(win, st, st->cur_r + 1, st->cur_c, 1); InvalidateRect(win, NULL, FALSE); return 0; }
            if (wp == VK_LEFT) {
                if (!st->sel_all && st->caret > 0) { st->caret--; mat_reset_blink(win, st); }
                else {
                    int nc = st->cur_c - 1, nr = st->cur_r;
                    if (nc < 0 && nr > 0) { nr--; nc = st->cols - 1; }
                    mat_select_cell(win, st, nr, nc, 1);
                }
                InvalidateRect(win, NULL, FALSE);
                return 0;
            }
            if (wp == VK_RIGHT) {
                if (!st->sel_all && st->caret < clen) { st->caret++; mat_reset_blink(win, st); }
                else {
                    int nc = st->cur_c + 1, nr = st->cur_r;
                    if (nc >= st->cols && nr + 1 < st->rows) { nr++; nc = 0; }
                    mat_select_cell(win, st, nr, nc, 1);
                }
                InvalidateRect(win, NULL, FALSE);
                return 0;
            }
            if (wp == VK_BACK) {
                free(st->bulk_raw); st->bulk_raw = NULL;
                if (st->sel_all) { cell[0] = 0; st->caret = 0; st->sel_all = 0; }
                else if (st->caret > 0) {
                    memmove(cell + st->caret - 1, cell + st->caret, (size_t)(clen - st->caret + 1));
                    st->caret--;
                }
                mat_reset_blink(win, st);
                mat_notify(win, st, MATEN_CHANGE);
                InvalidateRect(win, NULL, FALSE);
                return 0;
            }
            if (wp == VK_DELETE) {
                free(st->bulk_raw); st->bulk_raw = NULL;
                if (st->sel_all) { cell[0] = 0; st->caret = 0; st->sel_all = 0; }
                else if (st->caret < clen) {
                    memmove(cell + st->caret, cell + st->caret + 1, (size_t)(clen - st->caret));
                }
                mat_reset_blink(win, st);
                mat_notify(win, st, MATEN_CHANGE);
                InvalidateRect(win, NULL, FALSE);
                return 0;
            }
        }
        return 0;
    case WM_CHAR:
        if (st) mat_handle_char(win, st, (wchar_t)wp);
        return 0;
    case WM_DESTROY:
        if (st) {
            KillTimer(win, MAT_TIMER_CARET);
            mat_free_backbuf(st);
            free(st->bulk_raw);
            free(st);
            SetWindowLongPtrW(win, GWLP_USERDATA, 0);
        }
        return 0;
    }
    return DefWindowProcW(win, msg, wp, lp);
}

int matedit_register(HINSTANCE inst) {
    WNDCLASSW wc = {0};
    wc.hInstance = inst;
    wc.lpszClassName = MATEDIT_CLASS;
    wc.lpfnWndProc = matedit_proc;
    wc.hCursor = LoadCursor(NULL, IDC_ARROW);
    wc.style = CS_HREDRAW | CS_VREDRAW | CS_DBLCLKS;
    return RegisterClassW(&wc) != 0;
}

void matedit_set_title(HWND win, const char *title) {
    MatEditState *st = (MatEditState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st || !title) return;
    snprintf(st->title, sizeof st->title, "%.*s", (int)sizeof st->title - 1, title);
    InvalidateRect(win, NULL, FALSE);
}

void matedit_set_text(HWND win, const char *matrix_str) {
    MatEditState *st = (MatEditState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    st->notify_suppress = 1;
    mat_parse_into_grid(st, matrix_str);
    st->notify_suppress = 0;
    InvalidateRect(win, NULL, FALSE);
}

int matedit_get_text(HWND win, char *out, size_t cap) {
    MatEditState *st = (MatEditState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return 0;
    return mat_serialize(st, out, cap);
}

void matedit_set_dims(HWND win, int rows, int cols) {
    MatEditState *st = (MatEditState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    if (rows < 1) rows = 1;
    if (rows > MAT_GRID_MAX) rows = MAT_GRID_MAX;
    if (cols < 1) cols = 1;
    if (cols > MAT_GRID_MAX) cols = MAT_GRID_MAX;
    free(st->bulk_raw); st->bulk_raw = NULL;
    for (int r = 0; r < rows; r++)
        for (int c = 0; c < cols; c++)
            if (r >= st->rows || c >= st->cols || !st->cells[r][c][0]) strcpy(st->cells[r][c], "0");
    st->rows = rows; st->cols = cols;
    if (st->cur_r >= rows) st->cur_r = rows - 1;
    if (st->cur_c >= cols) st->cur_c = cols - 1;
    InvalidateRect(win, NULL, FALSE);
}

void matedit_get_dims(HWND win, int *rows, int *cols) {
    MatEditState *st = (MatEditState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    if (rows) *rows = st->rows;
    if (cols) *cols = st->cols;
}

void matedit_set_identity(HWND win) {
    MatEditState *st = (MatEditState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (st) mat_apply_action(win, st, MB_IDENT);
}

void matedit_zero(HWND win) {
    MatEditState *st = (MatEditState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (st) mat_apply_action(win, st, MB_ZERO);
}

void matedit_transpose(HWND win) {
    MatEditState *st = (MatEditState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (st) mat_apply_action(win, st, MB_TRANS);
}

void matedit_set_dpi(HWND win, int dpi) {
    MatEditState *st = (MatEditState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (st && dpi > 0) { st->dpi = dpi; InvalidateRect(win, NULL, FALSE); }
}

void matedit_refresh_theme(HWND win) {
    InvalidateRect(win, NULL, FALSE);
}
