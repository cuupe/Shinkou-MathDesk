/* Textbook-Grade 2D Mathematical Typesetting Renderer & Scrollable MathView Control.
   Features memoized O(n) layout measurement, persistent offscreen back-buffer,
   batched GDI+ anti-aliased vector radicals/delimiters/integrals/sigmas,
   Ctrl+Wheel zoom, Shift+Wheel horizontal scroll, right-click context menu, and dual theme support. */
#include "mathview.h"
#include "ui_draw.h"
#include <ctype.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <windowsx.h>

/* ==================== Cached Cambria / YaHei Font Pool ==================== */
typedef struct {
    int px;
    int italic;
    int bold;
    int ui;
    HFONT f;
} FontEntry;

#define FONT_POOL_CAP 96
static FontEntry fpool[FONT_POOL_CAP];
static int fpool_n = 0;

static HFONT get_math_font(float size_px, int italic, int bold, int ui_font) {
    int px = (int)(size_px + 0.5f);
    if (px < 10) px = 10;
    if (px > 84) px = 84;
    for (int i = 0; i < fpool_n; i++) {
        if (fpool[i].px == px && fpool[i].italic == italic &&
            fpool[i].bold == bold && fpool[i].ui == ui_font)
            return fpool[i].f;
    }
    HFONT f = CreateFontW(-px, 0, 0, 0, bold ? FW_SEMIBOLD : FW_NORMAL,
                          italic ? TRUE : FALSE, FALSE, FALSE,
                          DEFAULT_CHARSET, OUT_DEFAULT_PRECIS, CLIP_DEFAULT_PRECIS,
                          CLEARTYPE_QUALITY, DEFAULT_PITCH | FF_DONTCARE,
                          ui_font == 2 ? L"Consolas" : (ui_font ? L"Microsoft YaHei UI" : L"Cambria"));
    if (fpool_n < FONT_POOL_CAP) {
        fpool[fpool_n].px = px;
        fpool[fpool_n].italic = italic;
        fpool[fpool_n].bold = bold;
        fpool[fpool_n].ui = ui_font;
        fpool[fpool_n].f = f;
        fpool_n++;
    }
    return f;
}

static MBox measure_str_w(HDC dc, const wchar_t *ws, float font_px, int italic, int bold, int ui_font) {
    HFONT f = get_math_font(font_px, italic, bold, ui_font);
    HGDIOBJ old = SelectObject(dc, f);
    SIZE sz = {0, 0};
    GetTextExtentPoint32W(dc, ws, (int)wcslen(ws), &sz);
    SelectObject(dc, old);
    MBox b;
    b.w = (float)sz.cx + (italic ? font_px * 0.08f : 0.0f);
    b.ascent = font_px * 0.78f;
    b.descent = font_px * 0.24f;
    return b;
}

static MBox measure_str_u8(HDC dc, const char *utf8, float font_px, int italic, int bold, int ui_font) {
    wchar_t wbuf[128];
    if (uid_to_wide_buf(utf8, wbuf, 128) >= 0) {
        return measure_str_w(dc, wbuf, font_px, italic, bold, ui_font);
    }
    wchar_t *ws = uid_to_wide(utf8, 0);
    MBox b = ws ? measure_str_w(dc, ws, font_px, italic, bold, ui_font) : (MBox){0, font_px * 0.72f, font_px * 0.24f};
    free(ws);
    return b;
}

static void draw_str_w(HDC dc, const wchar_t *ws, float x, float baseline_y,
                       float font_px, int italic, int bold, int ui_font, COLORREF col) {
    HFONT f = get_math_font(font_px, italic, bold, ui_font);
    HGDIOBJ old = SelectObject(dc, f);
    UINT old_align = SetTextAlign(dc, TA_BASELINE | TA_LEFT);
    SetBkMode(dc, TRANSPARENT);
    SetTextColor(dc, col);
    TextOutW(dc, (int)(x + 0.5f), (int)(baseline_y + 0.5f), ws, (int)wcslen(ws));
    SetTextAlign(dc, old_align);
    SelectObject(dc, old);
}

static void draw_str_u8(HDC dc, const char *utf8, float x, float baseline_y,
                        float font_px, int italic, int bold, int ui_font, COLORREF col) {
    wchar_t wbuf[128];
    if (uid_to_wide_buf(utf8, wbuf, 128) >= 0) {
        draw_str_w(dc, wbuf, x, baseline_y, font_px, italic, bold, ui_font, col);
        return;
    }
    wchar_t *ws = uid_to_wide(utf8, 0);
    if (ws) { draw_str_w(dc, ws, x, baseline_y, font_px, italic, bold, ui_font, col); free(ws); }
}

static const wchar_t *sym_glyph(const char *name) {
    if (strcmp(name, "pi") == 0) return L"\u03C0";
    if (strcmp(name, "tau") == 0) return L"\u03C4";
    if (strcmp(name, "alpha") == 0) return L"\u03B1";
    if (strcmp(name, "inf") == 0) return L"\u221E";
    return NULL;
}

/* ==================== Stretchy Vector Delimiters & Symbols ==================== */

void math_draw_paren(HDC dc, float x, float top, float h, int is_right, COLORREF color, float thick) {
    unsigned int argb = RGB_TO_ARGB(color);
    float w = h * 0.20f;
    if (w < 5.0f) w = 5.0f;
    if (w > 13.0f) w = 13.0f;
    if (!is_right) {
        uid_bezier(dc,
                   x + w, top + 1.0f,
                   x + w * 0.10f, top + h * 0.22f,
                   x + w * 0.10f, top + h * 0.78f,
                   x + w, top + h - 1.0f,
                   argb, thick);
    } else {
        uid_bezier(dc,
                   x, top + 1.0f,
                   x + w * 0.90f, top + h * 0.22f,
                   x + w * 0.90f, top + h * 0.78f,
                   x, top + h - 1.0f,
                   argb, thick);
    }
}

static float paren_width(float h) {
    float w = h * 0.20f;
    if (w < 5.0f) w = 5.0f;
    if (w > 13.0f) w = 13.0f;
    return w + 3.5f;
}

void math_draw_radical(HDC dc, float x, float top, float content_w, float content_h, COLORREF color, float thick) {
    unsigned int argb = RGB_TO_ARGB(color);
    float hook_w = content_h * 0.34f;
    if (hook_w < 10.0f) hook_w = 10.0f;
    if (hook_w > 22.0f) hook_w = 22.0f;
    float y_mid = top + content_h * 0.58f;
    float y_bot = top + content_h - 1.5f;
    float y_top = top + 1.5f;
    float pts[10] = {
        x + 1.0f, y_mid + 2.0f,
        x + hook_w * 0.26f, y_mid - 1.0f,
        x + hook_w * 0.56f, y_bot,
        x + hook_w, y_top,
        x + hook_w + content_w + 3.0f, y_top
    };
    uid_polyline(dc, pts, 5, argb, thick);
}

static float radical_hook_w(float h) {
    float w = h * 0.34f;
    if (w < 10.0f) w = 10.0f;
    if (w > 22.0f) w = 22.0f;
    return w;
}

void math_draw_integral_sign(HDC dc, float x, float top, float h, COLORREF color) {
    unsigned int argb = RGB_TO_ARGB(color);
    float w = h * 0.38f;
    float thick = h * 0.058f;
    if (thick < 1.8f) thick = 1.8f;
    if (thick > 3.6f) thick = 3.6f;
    uid_bezier(dc,
               x + w * 0.86f, top + h * 0.08f,
               x + w * 0.58f, top + h * 0.00f,
               x + w * 0.52f, top + h * 0.26f,
               x + w * 0.50f, top + h * 0.50f,
               argb, thick);
    uid_bezier(dc,
               x + w * 0.50f, top + h * 0.50f,
               x + w * 0.48f, top + h * 0.74f,
               x + w * 0.42f, top + h * 1.00f,
               x + w * 0.14f, top + h * 0.92f,
               argb, thick);
    float r = thick * 1.15f;
    uid_fill_ellipse(dc, x + w * 0.86f - r * 0.7f, top + h * 0.08f - r * 0.4f, r * 1.6f, r * 1.6f, argb);
    uid_fill_ellipse(dc, x + w * 0.14f - r * 0.9f, top + h * 0.92f - r * 1.1f, r * 1.6f, r * 1.6f, argb);
}

void math_draw_sigma_sign(HDC dc, float x, float top, float w, float h, COLORREF color) {
    unsigned int argb = RGB_TO_ARGB(color);
    float thick = h * 0.07f;
    if (thick < 1.8f) thick = 1.8f;
    float serif = h * 0.14f;
    float pts[14] = {
        x + w, top + serif,
        x + w, top + 1.5f,
        x + 1.5f, top + 1.5f,
        x + w * 0.54f, top + h * 0.50f,
        x + 1.5f, top + h - 1.5f,
        x + w, top + h - 1.5f,
        x + w, top + h - serif
    };
    uid_polyline(dc, pts, 7, argb, thick);
}

/* ==================== O(n) Memoized Node Box Measurement & Rendering ==================== */

typedef struct {
    const MTree *tree;
    MBox *boxes;
    int *px_tag;
    int cap;
} MMeasureCache;

static MMeasureCache *active_mc = NULL;

static int mul_needs_dot_nd(const MTree *t, int a, int b) {
    MNodeKind ka = t->nodes[a].kind, kb = t->nodes[b].kind;
    if (kb == MN_NUM) return 1;
    if (ka == MN_FRAC && kb == MN_FRAC) return 1;
    if (ka == MN_SQRT && kb == MN_SQRT) return 1;
    if (ka == MN_FUNC && (kb == MN_VAR || kb == MN_NUM || kb == MN_SYM)) return 1;
    return 0;
}

static int func_needs_parens_nd(const MTree *t, int arg) {
    if (arg <= 0) return 1;
    MNodeKind k = t->nodes[arg].kind;
    return !(k == MN_ABS || k == MN_VAR || k == MN_SYM || k == MN_NUM);
}

static float maxf(float a, float b) { return a > b ? a : b; }

static MBox mbox_join(MBox a, MBox b, float gap) {
    MBox r;
    r.w = a.w + gap + b.w;
    r.ascent = maxf(a.ascent, b.ascent);
    r.descent = maxf(a.descent, b.descent);
    return r;
}

static float frac_child_size(float px) {
    float s = px * 0.84f;
    return s < 13.0f ? 13.0f : s;
}

static float script_child_size(float px) {
    float s = px * 0.68f;
    return s < 11.0f ? 11.0f : s;
}

static MBox measure_func_name(HDC dc, const char *fn, float font_px) {
    const char *us = strchr(fn, '_');
    if (us && us[1]) {
        char base[32];
        size_t bl = (size_t)(us - fn);
        if (bl >= sizeof base) bl = sizeof base - 1;
        memcpy(base, fn, bl);
        base[bl] = 0;
        MBox bb = measure_str_u8(dc, base, font_px, 0, 0, 0);
        float spx = script_child_size(font_px);
        MBox bs = measure_str_u8(dc, us + 1, spx, 0, 0, 0);
        MBox r = {bb.w + bs.w, bb.ascent, maxf(bb.descent, bs.descent + font_px * 0.22f)};
        return r;
    }
    return measure_str_u8(dc, fn, font_px, 0, 0, 0);
}

static void draw_func_name(HDC dc, const char *fn, float x, float baseline_y, float font_px, COLORREF col) {
    const char *us = strchr(fn, '_');
    if (us && us[1]) {
        char base[32];
        size_t bl = (size_t)(us - fn);
        if (bl >= sizeof base) bl = sizeof base - 1;
        memcpy(base, fn, bl);
        base[bl] = 0;
        MBox bb = measure_str_u8(dc, base, font_px, 0, 0, 0);
        draw_str_u8(dc, base, x, baseline_y, font_px, 0, 0, 0, col);
        draw_str_u8(dc, us + 1, x + bb.w, baseline_y + font_px * 0.22f, script_child_size(font_px), 0, 0, 0, col);
        return;
    }
    draw_str_u8(dc, fn, x, baseline_y, font_px, 0, 0, 0, col);
}

MBox math_measure_node(HDC dc, const MTree *t, int id, float font_px) {
    MBox zero = {0, font_px * 0.72f, font_px * 0.24f};
    if (!t || id <= 0 || id >= t->count) return zero;

    int ipx = (int)(font_px * 4.0f + 0.5f);
    if (active_mc && active_mc->tree == t && id < active_mc->cap && active_mc->px_tag[id] == ipx) {
        return active_mc->boxes[id];
    }

    const MNode *nd = &t->nodes[id];
    float axis = font_px * 0.30f;
    MBox res = zero;

    switch (nd->kind) {
    case MN_NUM:
    case MN_TEXT:
        res = measure_str_u8(dc, nd->text, font_px, 0, 0, 0);
        break;
    case MN_VAR:
        res = measure_str_u8(dc, nd->text, font_px, 1, 0, 0);
        break;
    case MN_SYM: {
        const wchar_t *g = sym_glyph(nd->text);
        if (g) res = measure_str_w(dc, g, font_px, strcmp(nd->text, "alpha") == 0, 0, 0);
        else res = measure_str_u8(dc, nd->text, font_px, 0, 0, 0);
        break;
    }
    case MN_NEG: {
        MBox op = measure_str_w(dc, L"\u2212", font_px, 0, 0, 0);
        int need_p = (t->nodes[nd->a].kind == MN_ADD || t->nodes[nd->a].kind == MN_SUB);
        MBox inner = math_measure_node(dc, t, nd->a, font_px);
        if (need_p) {
            float h = inner.ascent + inner.descent;
            inner.w += 2.0f * paren_width(h) + 2.0f;
        }
        res = mbox_join(op, inner, font_px * 0.06f);
        break;
    }
    case MN_ADD:
    case MN_SUB: {
        MBox a = math_measure_node(dc, t, nd->a, font_px);
        MBox b = math_measure_node(dc, t, nd->b, font_px);
        if (nd->kind == MN_SUB && (t->nodes[nd->b].kind == MN_ADD || t->nodes[nd->b].kind == MN_SUB)) {
            b.w += 2.0f * paren_width(b.ascent + b.descent) + 2.0f;
        }
        MBox op = measure_str_w(dc, nd->kind == MN_ADD ? L"+" : L"\u2212", font_px, 0, 0, 0);
        float sp = font_px * 0.24f;
        res = mbox_join(mbox_join(a, op, sp), b, sp);
        break;
    }
    case MN_MUL: {
        MBox a = math_measure_node(dc, t, nd->a, font_px);
        MBox b = math_measure_node(dc, t, nd->b, font_px);
        if (t->nodes[nd->a].kind == MN_ADD || t->nodes[nd->a].kind == MN_SUB)
            a.w += 2.0f * paren_width(a.ascent + a.descent) + 2.0f;
        if (t->nodes[nd->b].kind == MN_ADD || t->nodes[nd->b].kind == MN_SUB)
            b.w += 2.0f * paren_width(b.ascent + b.descent) + 2.0f;
        if (mul_needs_dot_nd(t, nd->a, nd->b)) {
            MBox dot = measure_str_w(dc, L"\u00B7", font_px, 0, 0, 0);
            float sp = font_px * 0.10f;
            res = mbox_join(mbox_join(a, dot, sp), b, sp);
        } else {
            float sp = (t->nodes[nd->b].kind == MN_FUNC || t->nodes[nd->a].kind == MN_FRAC)
                       ? font_px * 0.16f : font_px * 0.05f;
            res = mbox_join(a, b, sp);
        }
        break;
    }
    case MN_FRAC: {
        float cpx = frac_child_size(font_px);
        MBox num = math_measure_node(dc, t, nd->a, cpx);
        MBox den = math_measure_node(dc, t, nd->b, cpx);
        float gap = font_px * 0.17f;
        float pad = font_px * 0.25f;
        res.w = maxf(num.w, den.w) + pad * 2.0f;
        res.ascent = axis + gap + num.ascent + num.descent;
        res.descent = (den.ascent + den.descent) + gap - axis;
        if (res.descent < font_px * 0.24f) res.descent = font_px * 0.24f;
        break;
    }
    case MN_POW: {
        MBox base = math_measure_node(dc, t, nd->a, font_px);
        MNodeKind bk = t->nodes[nd->a].kind;
        int pb = (bk == MN_ADD || bk == MN_SUB || bk == MN_MUL || bk == MN_FRAC ||
                  bk == MN_NEG || bk == MN_POW || bk == MN_FUNC || bk == MN_SQRT || bk == MN_NROOT);
        if (pb) base.w += 2.0f * paren_width(base.ascent + base.descent) + 2.0f;
        float spx = script_child_size(font_px);
        MBox ex = math_measure_node(dc, t, nd->b, spx);
        float lift = maxf(base.ascent * 0.48f, font_px * 0.42f);
        res.w = base.w + ex.w + font_px * 0.04f;
        res.ascent = maxf(base.ascent, lift + ex.ascent);
        res.descent = base.descent;
        break;
    }
    case MN_SQRT:
    case MN_NROOT: {
        MBox inner = math_measure_node(dc, t, nd->a, font_px);
        float top_pad = font_px * 0.19f;
        float h = inner.ascent + inner.descent + top_pad;
        float hw = radical_hook_w(h);
        float idx_extra = 0.0f;
        if (nd->kind == MN_NROOT && nd->b > 0) {
            MBox ib = math_measure_node(dc, t, nd->b, script_child_size(font_px) * 0.90f);
            idx_extra = maxf(0.0f, ib.w - hw * 0.35f);
        }
        res.w = idx_extra + hw + inner.w + 5.5f;
        res.ascent = inner.ascent + top_pad;
        res.descent = inner.descent + 1.5f;
        break;
    }
    case MN_ABS: {
        MBox inner = math_measure_node(dc, t, nd->a, font_px);
        float pad = font_px * 0.25f;
        res = (MBox){inner.w + pad * 2.0f, inner.ascent + 1.0f, inner.descent + 1.0f};
        break;
    }
    case MN_PAREN: {
        MBox inner = math_measure_node(dc, t, nd->a, font_px);
        float h = inner.ascent + inner.descent;
        res = (MBox){inner.w + 2.0f * paren_width(h) + 2.5f, inner.ascent + 1.0f, inner.descent + 1.0f};
        break;
    }
    case MN_FUNC: {
        MBox fn = measure_func_name(dc, nd->text, font_px);
        MBox arg = math_measure_node(dc, t, nd->a, font_px);
        if (nd->b > 0) {
            MBox cm = measure_str_w(dc, L", ", font_px, 0, 0, 0);
            MBox arg2 = math_measure_node(dc, t, nd->b, font_px);
            arg = mbox_join(mbox_join(arg, cm, 0), arg2, 0);
            if (nd->c > 0) {
                MBox arg3 = math_measure_node(dc, t, nd->c, font_px);
                arg = mbox_join(mbox_join(arg, cm, 0), arg3, 0);
            }
        }
        if (func_needs_parens_nd(t, nd->a) || nd->b > 0 || nd->c > 0) {
            float h = arg.ascent + arg.descent;
            arg.w += 2.0f * paren_width(h) + 3.5f;
            res = mbox_join(fn, arg, font_px * 0.06f);
        } else {
            res = mbox_join(fn, arg, t->nodes[nd->a].kind == MN_ABS ? font_px * 0.08f : font_px * 0.16f);
        }
        break;
    }
    case MN_FACT: {
        MBox a = math_measure_node(dc, t, nd->a, font_px);
        MBox ex = measure_str_w(dc, L"!", font_px, 0, 0, 0);
        res = mbox_join(a, ex, 1.0f);
        break;
    }
    case MN_EQ: {
        MBox a = math_measure_node(dc, t, nd->a, font_px);
        MBox b = math_measure_node(dc, t, nd->b, font_px);
        MBox op = measure_str_w(dc, strcmp(nd->text, "approx") == 0 ? L"\u2248" : L"=", font_px, 0, 0, 0);
        float sp = font_px * 0.34f;
        res = mbox_join(mbox_join(a, op, sp), b, sp);
        break;
    }
    case MN_INT: {
        MBox body = math_measure_node(dc, t, nd->a, font_px);
        float ih = maxf(font_px * 2.05f, (body.ascent + body.descent) * 1.15f);
        if (ih > font_px * 3.1f) ih = font_px * 3.1f;
        float iw = ih * 0.42f;
        float spx = script_child_size(font_px);
        float lim_w = 0.0f, top_ex = 0.0f, bot_ex = 0.0f;
        if (nd->b > 0) {
            MBox lb = math_measure_node(dc, t, nd->b, spx);
            lim_w = maxf(lim_w, lb.w); bot_ex = lb.descent;
        }
        if (nd->c > 0) {
            MBox hb = math_measure_node(dc, t, nd->c, spx);
            lim_w = maxf(lim_w, hb.w); top_ex = hb.ascent;
        }
        MBox dv_d = measure_str_w(dc, L"d", font_px, 0, 0, 0);
        MBox dv_v = measure_str_u8(dc, nd->text[0] == 'd' ? nd->text + 1 : nd->text, font_px, 1, 0, 0);
        res.w = iw + lim_w + font_px * 0.24f + body.w + font_px * 0.28f + dv_d.w + dv_v.w;
        res.ascent = maxf(body.ascent, ih * 0.5f + axis + top_ex * 0.35f);
        res.descent = maxf(body.descent, ih * 0.5f - axis + bot_ex * 0.35f);
        break;
    }
    case MN_ROOTSUM: {
        float sh = font_px * 1.45f;
        float sw = font_px * 1.10f;
        float spx = script_child_size(font_px);
        MBox pbox = math_measure_node(dc, t, nd->a, spx);
        MBox pref = measure_str_w(dc, L"\u03B1: ", spx, 1, 0, 0);
        MBox eqz = measure_str_w(dc, L" = 0", spx, 0, 0, 0);
        float sub_w = pref.w + pbox.w + eqz.w;
        float sub_h = pbox.ascent + pbox.descent;
        MBox body = math_measure_node(dc, t, nd->b, font_px);
        res.w = maxf(sw, sub_w) + font_px * 0.26f + body.w;
        res.ascent = maxf(body.ascent, sh * 0.5f + axis);
        res.descent = maxf(body.descent, sh * 0.5f - axis + sub_h + 4.0f);
        break;
    }
    case MN_DERIV: {
        float cpx = frac_child_size(font_px);
        MBox dtop = measure_str_w(dc, L"d", cpx, 0, 0, 0);
        MBox dvar = measure_str_u8(dc, nd->text, cpx, 1, 0, 0);
        MBox ord = nd->b > 0 ? math_measure_node(dc, t, nd->b, script_child_size(cpx)) : (MBox){0, 0, 0};
        float num_w = dtop.w + ord.w;
        float den_w = dtop.w + dvar.w + ord.w;
        float frac_w = maxf(num_w, den_w) + font_px * 0.36f;
        float gap = font_px * 0.16f;
        MBox arg = math_measure_node(dc, t, nd->a, font_px);
        float ah = arg.ascent + arg.descent;
        float pw = paren_width(ah);
        res.w = frac_w + font_px * 0.14f + arg.w + 2.0f * pw + 2.5f;
        res.ascent = maxf(arg.ascent, axis + gap + dtop.ascent + dtop.descent + (nd->b > 0 ? ord.ascent * 0.45f : 0));
        res.descent = maxf(arg.descent, dtop.ascent + dtop.descent + gap - axis);
        break;
    }
    case MN_LIMIT: {
        MBox lb = measure_str_w(dc, L"lim", font_px, 0, 0, 0);
        float spx = script_child_size(font_px);
        char vn[2] = { nd->text[0] ? nd->text[0] : 'x', 0 };
        MBox vb = measure_str_u8(dc, vn, spx, 1, 0, 0);
        MBox ab = measure_str_w(dc, L"\u2192", spx, 0, 0, 0);
        MBox pb = nd->b > 0 ? math_measure_node(dc, t, nd->b, spx) : measure_str_w(dc, L"0", spx, 0, 0, 0);
        float dir_w = (nd->text[1] == '+' || nd->text[1] == '-')
                      ? measure_str_w(dc, nd->text[1] == '+' ? L"+" : L"\u2212", spx * 0.78f, 0, 0, 0).w : 0.0f;
        float sub_w = vb.w + spx * 0.24f + ab.w + pb.w + dir_w;
        float sub_a = maxf(vb.ascent, pb.ascent);
        float sub_d = maxf(vb.descent, pb.descent);
        float col_w = maxf(lb.w, sub_w);
        MBox body = math_measure_node(dc, t, nd->a, font_px);
        int wrap = (nd->a > 0 && (t->nodes[nd->a].kind == MN_ADD || t->nodes[nd->a].kind == MN_SUB));
        float bw = body.w + (wrap ? 2.0f * paren_width(body.ascent + body.descent) + 2.5f : 0.0f);
        res.w = col_w + font_px * 0.24f + bw;
        res.ascent = maxf(lb.ascent, body.ascent);
        res.descent = maxf(body.descent, lb.descent + 2.5f + sub_a + sub_d);
        break;
    }
    case MN_SUM: {
        float sh = font_px * 1.48f;
        float sw = font_px * 1.12f;
        float spx = script_child_size(font_px);
        MBox hi_b = nd->c > 0 ? math_measure_node(dc, t, nd->c, spx) : (MBox){0, 0, 0};
        MBox vb = measure_str_u8(dc, nd->text[0] ? nd->text : "n", spx, 1, 0, 0);
        MBox eqb = measure_str_w(dc, L"=", spx, 0, 0, 0);
        MBox lob = nd->b > 0 ? math_measure_node(dc, t, nd->b, spx) : (MBox){0, 0, 0};
        float lo_w = nd->b > 0 ? (vb.w + eqb.w + lob.w + spx * 0.14f) : 0.0f;
        float lo_h = nd->b > 0 ? (maxf(vb.ascent, lob.ascent) + maxf(vb.descent, lob.descent)) : 0.0f;
        float col_w = maxf(sw, maxf(hi_b.w, lo_w));
        MBox body = math_measure_node(dc, t, nd->a, font_px);
        int wrap = (nd->a > 0 && (t->nodes[nd->a].kind == MN_ADD || t->nodes[nd->a].kind == MN_SUB));
        float bw = body.w + (wrap ? 2.0f * paren_width(body.ascent + body.descent) + 2.5f : 0.0f);
        res.w = col_w + font_px * 0.26f + bw;
        res.ascent = maxf(body.ascent, sh * 0.5f + axis + (nd->c > 0 ? hi_b.ascent + hi_b.descent + 3.0f : 0.0f));
        res.descent = maxf(body.descent, sh * 0.5f - axis + (nd->b > 0 ? lo_h + 3.5f : 0.0f));
        break;
    }
    case MN_MATRIX: {
        float cpx = font_px * 0.88f;
        float col_w[16] = {0}, row_a[16] = {0}, row_d[16] = {0};
        int nr = nd->rows > 16 ? 16 : nd->rows;
        int nc = nd->cols > 16 ? 16 : nd->cols;
        int aug = (nd->a > 0 && nd->a < nc) ? nd->a : 0;
        for (int r = 0; r < nr; r++) {
            for (int c = 0; c < nc; c++) {
                MBox cb = math_measure_node(dc, t, t->extra[nd->child_off + r * nd->cols + c], cpx);
                if (cb.w > col_w[c]) col_w[c] = cb.w;
                if (cb.ascent > row_a[r]) row_a[r] = cb.ascent;
                if (cb.descent > row_d[r]) row_d[r] = cb.descent;
            }
        }
        float tot_w = 0, tot_h = 0;
        for (int c = 0; c < nc; c++) {
            if (c > 0) tot_w += (c == aug) ? font_px * 1.15f : font_px * 0.75f;
            tot_w += col_w[c];
        }
        for (int r = 0; r < nr; r++) tot_h += row_a[r] + row_d[r] + (r > 0 ? font_px * 0.35f : 0);
        float pw = paren_width(tot_h + 6.0f);
        res = (MBox){tot_w + 2.0f * pw + 10.0f, tot_h * 0.5f + axis + 3.0f, tot_h * 0.5f - axis + 3.0f};
        break;
    }
    default:
        break;
    }

    if (active_mc && active_mc->tree == t && id < active_mc->cap) {
        active_mc->boxes[id] = res;
        active_mc->px_tag[id] = ipx;
    }
    return res;
}

void math_draw_node(HDC dc, const MTree *t, int id, float x, float baseline_y, float font_px, COLORREF color) {
    if (!t || id <= 0 || id >= t->count) return;
    const MNode *nd = &t->nodes[id];
    float axis = font_px * 0.30f;
    float bar_thick = font_px * 0.068f;
    if (bar_thick < 1.2f) bar_thick = 1.2f;

    switch (nd->kind) {
    case MN_NUM:
    case MN_TEXT:
        draw_str_u8(dc, nd->text, x, baseline_y, font_px, 0, 0, 0, color);
        break;
    case MN_VAR:
        draw_str_u8(dc, nd->text, x, baseline_y, font_px, 1, 0, 0, color);
        break;
    case MN_SYM: {
        const wchar_t *g = sym_glyph(nd->text);
        if (g) draw_str_w(dc, g, x, baseline_y, font_px, strcmp(nd->text, "alpha") == 0, 0, 0, color);
        else draw_str_u8(dc, nd->text, x, baseline_y, font_px, 0, 0, 0, color);
        break;
    }
    case MN_NEG: {
        MBox op = measure_str_w(dc, L"\u2212", font_px, 0, 0, 0);
        draw_str_w(dc, L"\u2212", x, baseline_y, font_px, 0, 0, 0, color);
        float cx = x + op.w + font_px * 0.06f;
        int need_p = (t->nodes[nd->a].kind == MN_ADD || t->nodes[nd->a].kind == MN_SUB);
        if (need_p) {
            MBox ib = math_measure_node(dc, t, nd->a, font_px);
            float h = ib.ascent + ib.descent, pw = paren_width(h);
            math_draw_paren(dc, cx, baseline_y - ib.ascent, h, 0, color, bar_thick);
            math_draw_node(dc, t, nd->a, cx + pw, baseline_y, font_px, color);
            math_draw_paren(dc, cx + pw + ib.w + 3.0f, baseline_y - ib.ascent, h, 1, color, bar_thick);
        } else {
            math_draw_node(dc, t, nd->a, cx, baseline_y, font_px, color);
        }
        break;
    }
    case MN_ADD:
    case MN_SUB: {
        MBox ab = math_measure_node(dc, t, nd->a, font_px);
        math_draw_node(dc, t, nd->a, x, baseline_y, font_px, color);
        float sp = font_px * 0.24f;
        const wchar_t *sym = nd->kind == MN_ADD ? L"+" : L"\u2212";
        MBox op = measure_str_w(dc, sym, font_px, 0, 0, 0);
        draw_str_w(dc, sym, x + ab.w + sp, baseline_y, font_px, 0, 0, 0, ST_INK_SOFT);
        float bx = x + ab.w + sp + op.w + sp;
        if (nd->kind == MN_SUB && (t->nodes[nd->b].kind == MN_ADD || t->nodes[nd->b].kind == MN_SUB)) {
            MBox bb = math_measure_node(dc, t, nd->b, font_px);
            float h = bb.ascent + bb.descent, pw = paren_width(h);
            math_draw_paren(dc, bx, baseline_y - bb.ascent, h, 0, color, bar_thick);
            math_draw_node(dc, t, nd->b, bx + pw, baseline_y, font_px, color);
            math_draw_paren(dc, bx + pw + bb.w + 3.0f, baseline_y - bb.ascent, h, 1, color, bar_thick);
        } else {
            math_draw_node(dc, t, nd->b, bx, baseline_y, font_px, color);
        }
        break;
    }
    case MN_MUL: {
        MBox ab = math_measure_node(dc, t, nd->a, font_px);
        int pa = (t->nodes[nd->a].kind == MN_ADD || t->nodes[nd->a].kind == MN_SUB);
        int pb = (t->nodes[nd->b].kind == MN_ADD || t->nodes[nd->b].kind == MN_SUB);
        float cx = x;
        if (pa) {
            float h = ab.ascent + ab.descent, pw = paren_width(h);
            math_draw_paren(dc, cx, baseline_y - ab.ascent, h, 0, color, bar_thick);
            math_draw_node(dc, t, nd->a, cx + pw, baseline_y, font_px, color);
            math_draw_paren(dc, cx + pw + ab.w + 3.0f, baseline_y - ab.ascent, h, 1, color, bar_thick);
            cx += ab.w + 2.0f * pw + 2.0f;
        } else {
            math_draw_node(dc, t, nd->a, cx, baseline_y, font_px, color);
            cx += ab.w;
        }
        if (mul_needs_dot_nd(t, nd->a, nd->b)) {
            MBox dot = measure_str_w(dc, L"\u00B7", font_px, 0, 0, 0);
            float sp = font_px * 0.10f;
            draw_str_w(dc, L"\u00B7", cx + sp, baseline_y, font_px, 0, 0, 0, ST_INK_SOFT);
            cx += sp + dot.w + sp;
        } else {
            cx += (t->nodes[nd->b].kind == MN_FUNC || t->nodes[nd->a].kind == MN_FRAC)
                  ? font_px * 0.16f : font_px * 0.05f;
        }
        if (pb) {
            MBox bb = math_measure_node(dc, t, nd->b, font_px);
            float h = bb.ascent + bb.descent, pw = paren_width(h);
            math_draw_paren(dc, cx, baseline_y - bb.ascent, h, 0, color, bar_thick);
            math_draw_node(dc, t, nd->b, cx + pw, baseline_y, font_px, color);
            math_draw_paren(dc, cx + pw + bb.w + 3.0f, baseline_y - bb.ascent, h, 1, color, bar_thick);
        } else {
            math_draw_node(dc, t, nd->b, cx, baseline_y, font_px, color);
        }
        break;
    }
    case MN_FRAC: {
        float cpx = frac_child_size(font_px);
        MBox num = math_measure_node(dc, t, nd->a, cpx);
        MBox den = math_measure_node(dc, t, nd->b, cpx);
        float gap = font_px * 0.17f;
        float pad = font_px * 0.25f;
        float w = maxf(num.w, den.w) + pad * 2.0f;
        float bar_y = baseline_y - axis;
        math_draw_node(dc, t, nd->a, x + (w - num.w) * 0.5f, bar_y - gap - num.descent, cpx, color);
        uid_line(dc, x + pad * 0.42f, bar_y, x + w - pad * 0.42f, bar_y, RGB_TO_ARGB(color), bar_thick);
        math_draw_node(dc, t, nd->b, x + (w - den.w) * 0.5f, bar_y + gap + den.ascent, cpx, color);
        break;
    }
    case MN_POW: {
        MBox base = math_measure_node(dc, t, nd->a, font_px);
        MNodeKind bk = t->nodes[nd->a].kind;
        int pb = (bk == MN_ADD || bk == MN_SUB || bk == MN_MUL || bk == MN_FRAC ||
                  bk == MN_NEG || bk == MN_POW || bk == MN_FUNC || bk == MN_SQRT || bk == MN_NROOT);
        float cx = x;
        if (pb) {
            float h = base.ascent + base.descent, pw = paren_width(h);
            math_draw_paren(dc, cx, baseline_y - base.ascent, h, 0, color, bar_thick);
            math_draw_node(dc, t, nd->a, cx + pw, baseline_y, font_px, color);
            math_draw_paren(dc, cx + pw + base.w + 3.0f, baseline_y - base.ascent, h, 1, color, bar_thick);
            cx += base.w + 2.0f * pw + 2.0f;
        } else {
            math_draw_node(dc, t, nd->a, cx, baseline_y, font_px, color);
            cx += base.w;
        }
        float spx = script_child_size(font_px);
        float lift = maxf(base.ascent * 0.48f, font_px * 0.42f);
        math_draw_node(dc, t, nd->b, cx + font_px * 0.03f, baseline_y - lift, spx, color);
        break;
    }
    case MN_SQRT:
    case MN_NROOT: {
        MBox inner = math_measure_node(dc, t, nd->a, font_px);
        float top_pad = font_px * 0.19f;
        float top = baseline_y - inner.ascent - top_pad;
        float h = inner.ascent + inner.descent + top_pad;
        float hw = radical_hook_w(h);
        float idx_extra = 0.0f;
        if (nd->kind == MN_NROOT && nd->b > 0) {
            float ipx = script_child_size(font_px) * 0.90f;
            MBox ib = math_measure_node(dc, t, nd->b, ipx);
            idx_extra = maxf(0.0f, ib.w - hw * 0.35f);
            math_draw_node(dc, t, nd->b, x + idx_extra + hw * 0.35f - ib.w,
                           top + h * 0.46f, ipx, color);
        }
        math_draw_radical(dc, x + idx_extra, top, inner.w, h, color, bar_thick * 1.05f);
        math_draw_node(dc, t, nd->a, x + idx_extra + hw + 1.5f, baseline_y, font_px, color);
        break;
    }
    case MN_ABS: {
        MBox inner = math_measure_node(dc, t, nd->a, font_px);
        float pad = font_px * 0.25f;
        float top = baseline_y - inner.ascent;
        float bot = baseline_y + inner.descent;
        uid_line(dc, x + pad * 0.5f, top, x + pad * 0.5f, bot, RGB_TO_ARGB(color), bar_thick);
        math_draw_node(dc, t, nd->a, x + pad, baseline_y, font_px, color);
        uid_line(dc, x + pad + inner.w + pad * 0.5f, top, x + pad + inner.w + pad * 0.5f, bot,
                 RGB_TO_ARGB(color), bar_thick);
        break;
    }
    case MN_PAREN: {
        MBox inner = math_measure_node(dc, t, nd->a, font_px);
        float h = inner.ascent + inner.descent, pw = paren_width(h);
        math_draw_paren(dc, x, baseline_y - inner.ascent, h, 0, color, bar_thick);
        math_draw_node(dc, t, nd->a, x + pw, baseline_y, font_px, color);
        math_draw_paren(dc, x + pw + inner.w + 3.5f, baseline_y - inner.ascent, h, 1, color, bar_thick);
        break;
    }
    case MN_FUNC: {
        MBox fn = measure_func_name(dc, nd->text, font_px);
        draw_func_name(dc, nd->text, x, baseline_y, font_px, color);
        float cx = x + fn.w;
        if (func_needs_parens_nd(t, nd->a) || nd->b > 0 || nd->c > 0) {
            MBox arg = math_measure_node(dc, t, nd->a, font_px);
            MBox arg2 = nd->b > 0 ? math_measure_node(dc, t, nd->b, font_px) : (MBox){0, 0, 0};
            MBox arg3 = nd->c > 0 ? math_measure_node(dc, t, nd->c, font_px) : (MBox){0, 0, 0};
            MBox cm = (nd->b > 0 || nd->c > 0) ? measure_str_w(dc, L", ", font_px, 0, 0, 0) : (MBox){0, 0, 0};
            float total_w = arg.w + (nd->b > 0 ? cm.w + arg2.w : 0) + (nd->c > 0 ? cm.w + arg3.w : 0);
            float asc = maxf(arg.ascent, maxf(arg2.ascent, arg3.ascent));
            float desc = maxf(arg.descent, maxf(arg2.descent, arg3.descent));
            float h = asc + desc, pw = paren_width(h);
            cx += font_px * 0.06f;
            math_draw_paren(dc, cx, baseline_y - asc, h, 0, color, bar_thick);
            float ax = cx + pw;
            math_draw_node(dc, t, nd->a, ax, baseline_y, font_px, color);
            ax += arg.w;
            if (nd->b > 0) {
                draw_str_w(dc, L", ", ax, baseline_y, font_px, 0, 0, 0, color);
                ax += cm.w;
                math_draw_node(dc, t, nd->b, ax, baseline_y, font_px, color);
                ax += arg2.w;
            }
            if (nd->c > 0) {
                draw_str_w(dc, L", ", ax, baseline_y, font_px, 0, 0, 0, color);
                ax += cm.w;
                math_draw_node(dc, t, nd->c, ax, baseline_y, font_px, color);
            }
            math_draw_paren(dc, cx + pw + total_w + 4.5f, baseline_y - asc, h, 1, color, bar_thick);
        } else {
            cx += (t->nodes[nd->a].kind == MN_ABS) ? font_px * 0.08f : font_px * 0.16f;
            math_draw_node(dc, t, nd->a, cx, baseline_y, font_px, color);
        }
        break;
    }
    case MN_FACT: {
        MBox ab = math_measure_node(dc, t, nd->a, font_px);
        math_draw_node(dc, t, nd->a, x, baseline_y, font_px, color);
        draw_str_w(dc, L"!", x + ab.w + 1.0f, baseline_y, font_px, 0, 0, 0, color);
        break;
    }
    case MN_EQ: {
        MBox ab = math_measure_node(dc, t, nd->a, font_px);
        math_draw_node(dc, t, nd->a, x, baseline_y, font_px, color);
        float sp = font_px * 0.34f;
        const wchar_t *sym = strcmp(nd->text, "approx") == 0 ? L"\u2248" : L"=";
        MBox op = measure_str_w(dc, sym, font_px, 0, 0, 0);
        draw_str_w(dc, sym, x + ab.w + sp, baseline_y, font_px, 0, 0, 0, ST_ACCENT_DARK);
        math_draw_node(dc, t, nd->b, x + ab.w + sp + op.w + sp, baseline_y, font_px, color);
        break;
    }
    case MN_INT: {
        MBox body = math_measure_node(dc, t, nd->a, font_px);
        float ih = maxf(font_px * 2.05f, (body.ascent + body.descent) * 1.15f);
        if (ih > font_px * 3.1f) ih = font_px * 3.1f;
        float iw = ih * 0.42f;
        float top = (baseline_y - axis) - ih * 0.5f;
        math_draw_integral_sign(dc, x, top, ih, ST_ACCENT_DARK);
        float spx = script_child_size(font_px);
        float lim_w = 0.0f;
        if (nd->b > 0) {
            MBox lb = math_measure_node(dc, t, nd->b, spx);
            lim_w = maxf(lim_w, lb.w);
            math_draw_node(dc, t, nd->b, x + iw * 0.85f, top + ih - lb.descent * 0.4f, spx, color);
        }
        if (nd->c > 0) {
            MBox hb = math_measure_node(dc, t, nd->c, spx);
            lim_w = maxf(lim_w, hb.w);
            math_draw_node(dc, t, nd->c, x + iw * 0.95f, top + hb.ascent * 0.85f, spx, color);
        }
        float bx = x + iw + lim_w + font_px * 0.24f;
        math_draw_node(dc, t, nd->a, bx, baseline_y, font_px, color);
        float dx_x = bx + body.w + font_px * 0.28f;
        MBox dv_d = measure_str_w(dc, L"d", font_px, 0, 0, 0);
        draw_str_w(dc, L"d", dx_x, baseline_y, font_px, 0, 0, 0, ST_INK_SOFT);
        draw_str_u8(dc, nd->text[0] == 'd' ? nd->text + 1 : nd->text, dx_x + dv_d.w, baseline_y, font_px, 1, 0, 0, color);
        break;
    }
    case MN_ROOTSUM: {
        float sh = font_px * 1.45f;
        float sw = font_px * 1.10f;
        float spx = script_child_size(font_px);
        MBox pbox = math_measure_node(dc, t, nd->a, spx);
        MBox pref = measure_str_w(dc, L"\u03B1: ", spx, 1, 0, 0);
        MBox eqz = measure_str_w(dc, L" = 0", spx, 0, 0, 0);
        float sub_w = pref.w + pbox.w + eqz.w;
        float col_w = maxf(sw, sub_w);
        float top = (baseline_y - axis) - sh * 0.5f;
        math_draw_sigma_sign(dc, x + (col_w - sw) * 0.5f, top, sw, sh, ST_INDIGO);
        float sx = x + (col_w - sub_w) * 0.5f;
        float sy = top + sh + 4.0f + pbox.ascent;
        draw_str_w(dc, L"\u03B1: ", sx, sy, spx, 1, 0, 0, ST_INDIGO);
        math_draw_node(dc, t, nd->a, sx + pref.w, sy, spx, ST_INK_SOFT);
        draw_str_w(dc, L" = 0", sx + pref.w + pbox.w, sy, spx, 0, 0, 0, ST_INK_SOFT);
        math_draw_node(dc, t, nd->b, x + col_w + font_px * 0.26f, baseline_y, font_px, color);
        break;
    }
    case MN_DERIV: {
        float cpx = frac_child_size(font_px);
        MBox dtop = measure_str_w(dc, L"d", cpx, 0, 0, 0);
        MBox dvar = measure_str_u8(dc, nd->text, cpx, 1, 0, 0);
        MBox ord = nd->b > 0 ? math_measure_node(dc, t, nd->b, script_child_size(cpx)) : (MBox){0, 0, 0};
        float num_w = dtop.w + ord.w;
        float den_w = dtop.w + dvar.w + ord.w;
        float frac_w = maxf(num_w, den_w) + font_px * 0.36f;
        float gap = font_px * 0.16f;
        float bar_y = baseline_y - axis;
        float nx = x + (frac_w - num_w) * 0.5f;
        draw_str_w(dc, L"d", nx, bar_y - gap - dtop.descent, cpx, 0, 0, 0, ST_ACCENT_DARK);
        if (nd->b > 0) math_draw_node(dc, t, nd->b, nx + dtop.w, bar_y - gap - dtop.descent - cpx * 0.42f, script_child_size(cpx), ST_ACCENT_DARK);
        uid_line(dc, x + 3.0f, bar_y, x + frac_w - 3.0f, bar_y, RGB_TO_ARGB(ST_ACCENT_DARK), bar_thick);
        float dx = x + (frac_w - den_w) * 0.5f;
        draw_str_w(dc, L"d", dx, bar_y + gap + dtop.ascent, cpx, 0, 0, 0, ST_ACCENT_DARK);
        draw_str_u8(dc, nd->text, dx + dtop.w, bar_y + gap + dtop.ascent, cpx, 1, 0, 0, ST_ACCENT_DARK);
        if (nd->b > 0) math_draw_node(dc, t, nd->b, dx + dtop.w + dvar.w, bar_y + gap + dtop.ascent - cpx * 0.42f, script_child_size(cpx), ST_ACCENT_DARK);
        MBox arg = math_measure_node(dc, t, nd->a, font_px);
        float ah = arg.ascent + arg.descent, pw = paren_width(ah);
        float ax = x + frac_w + font_px * 0.14f;
        math_draw_paren(dc, ax, baseline_y - arg.ascent, ah, 0, color, bar_thick);
        math_draw_node(dc, t, nd->a, ax + pw, baseline_y, font_px, color);
        math_draw_paren(dc, ax + pw + arg.w + 3.0f, baseline_y - arg.ascent, ah, 1, color, bar_thick);
        break;
    }
    case MN_LIMIT: {
        MBox lb = measure_str_w(dc, L"lim", font_px, 0, 0, 0);
        float spx = script_child_size(font_px);
        char vn[2] = { nd->text[0] ? nd->text[0] : 'x', 0 };
        MBox vb = measure_str_u8(dc, vn, spx, 1, 0, 0);
        MBox ab = measure_str_w(dc, L"\u2192", spx, 0, 0, 0);
        MBox pb = nd->b > 0 ? math_measure_node(dc, t, nd->b, spx) : measure_str_w(dc, L"0", spx, 0, 0, 0);
        float dir_w = (nd->text[1] == '+' || nd->text[1] == '-')
                      ? measure_str_w(dc, nd->text[1] == '+' ? L"+" : L"\u2212", spx * 0.78f, 0, 0, 0).w : 0.0f;
        float sub_w = vb.w + spx * 0.24f + ab.w + pb.w + dir_w;
        float sub_a = maxf(vb.ascent, pb.ascent);
        float col_w = maxf(lb.w, sub_w);
        draw_str_w(dc, L"lim", x + (col_w - lb.w) * 0.5f, baseline_y, font_px, 0, 0, 0, ST_ACCENT_DARK);
        float sx = x + (col_w - sub_w) * 0.5f;
        float sy = baseline_y + lb.descent + 2.5f + sub_a;
        draw_str_u8(dc, vn, sx, sy, spx, 1, 0, 0, ST_INK_SOFT);
        draw_str_w(dc, L"\u2192", sx + vb.w + spx * 0.12f, sy, spx, 0, 0, 0, ST_ACCENT_DARK);
        float px0 = sx + vb.w + spx * 0.24f + ab.w;
        if (nd->b > 0) math_draw_node(dc, t, nd->b, px0, sy, spx, color);
        else draw_str_w(dc, L"0", px0, sy, spx, 0, 0, 0, color);
        if (nd->text[1] == '+' || nd->text[1] == '-') {
            draw_str_w(dc, nd->text[1] == '+' ? L"+" : L"\u2212", px0 + pb.w, sy - spx * 0.36f,
                       spx * 0.78f, 0, 0, 0, ST_ACCENT_DARK);
        }
        float bx = x + col_w + font_px * 0.24f;
        MBox body = math_measure_node(dc, t, nd->a, font_px);
        int wrap = (nd->a > 0 && (t->nodes[nd->a].kind == MN_ADD || t->nodes[nd->a].kind == MN_SUB));
        if (wrap) {
            float h = body.ascent + body.descent, pw = paren_width(h);
            math_draw_paren(dc, bx, baseline_y - body.ascent, h, 0, color, bar_thick);
            math_draw_node(dc, t, nd->a, bx + pw, baseline_y, font_px, color);
            math_draw_paren(dc, bx + pw + body.w + 2.5f, baseline_y - body.ascent, h, 1, color, bar_thick);
        } else {
            math_draw_node(dc, t, nd->a, bx, baseline_y, font_px, color);
        }
        break;
    }
    case MN_SUM: {
        float sh = font_px * 1.48f;
        float sw = font_px * 1.12f;
        float spx = script_child_size(font_px);
        MBox hi_b = nd->c > 0 ? math_measure_node(dc, t, nd->c, spx) : (MBox){0, 0, 0};
        const char *vn = nd->text[0] ? nd->text : "n";
        MBox vb = measure_str_u8(dc, vn, spx, 1, 0, 0);
        MBox eqb = measure_str_w(dc, L"=", spx, 0, 0, 0);
        MBox lob = nd->b > 0 ? math_measure_node(dc, t, nd->b, spx) : (MBox){0, 0, 0};
        float lo_w = nd->b > 0 ? (vb.w + eqb.w + lob.w + spx * 0.14f) : 0.0f;
        float col_w = maxf(sw, maxf(hi_b.w, lo_w));
        float top = (baseline_y - axis) - sh * 0.5f;
        math_draw_sigma_sign(dc, x + (col_w - sw) * 0.5f, top, sw, sh, ST_ACCENT_DARK);
        if (nd->c > 0) {
            math_draw_node(dc, t, nd->c, x + (col_w - hi_b.w) * 0.5f, top - 3.0f - hi_b.descent, spx, ST_INK_SOFT);
        }
        if (nd->b > 0) {
            float sx = x + (col_w - lo_w) * 0.5f;
            float sy = top + sh + 3.5f + maxf(vb.ascent, lob.ascent);
            draw_str_u8(dc, vn, sx, sy, spx, 1, 0, 0, ST_INK_SOFT);
            draw_str_w(dc, L"=", sx + vb.w + spx * 0.07f, sy, spx, 0, 0, 0, ST_INK_SOFT);
            math_draw_node(dc, t, nd->b, sx + vb.w + eqb.w + spx * 0.14f, sy, spx, color);
        }
        float bx = x + col_w + font_px * 0.26f;
        MBox body = math_measure_node(dc, t, nd->a, font_px);
        int wrap = (nd->a > 0 && (t->nodes[nd->a].kind == MN_ADD || t->nodes[nd->a].kind == MN_SUB));
        if (wrap) {
            float h = body.ascent + body.descent, pw = paren_width(h);
            math_draw_paren(dc, bx, baseline_y - body.ascent, h, 0, color, bar_thick);
            math_draw_node(dc, t, nd->a, bx + pw, baseline_y, font_px, color);
            math_draw_paren(dc, bx + pw + body.w + 2.5f, baseline_y - body.ascent, h, 1, color, bar_thick);
        } else {
            math_draw_node(dc, t, nd->a, bx, baseline_y, font_px, color);
        }
        break;
    }
    case MN_MATRIX: {
        float cpx = font_px * 0.88f;
        float col_w[16] = {0}, row_a[16] = {0}, row_d[16] = {0};
        int nr = nd->rows > 16 ? 16 : nd->rows;
        int nc = nd->cols > 16 ? 16 : nd->cols;
        int aug = (nd->a > 0 && nd->a < nc) ? nd->a : 0;
        for (int r = 0; r < nr; r++) {
            for (int c = 0; c < nc; c++) {
                MBox cb = math_measure_node(dc, t, t->extra[nd->child_off + r * nd->cols + c], cpx);
                if (cb.w > col_w[c]) col_w[c] = cb.w;
                if (cb.ascent > row_a[r]) row_a[r] = cb.ascent;
                if (cb.descent > row_d[r]) row_d[r] = cb.descent;
            }
        }
        float tot_w = 0, tot_h = 0;
        for (int c = 0; c < nc; c++) {
            if (c > 0) tot_w += (c == aug) ? font_px * 1.15f : font_px * 0.75f;
            tot_w += col_w[c];
        }
        for (int r = 0; r < nr; r++) tot_h += row_a[r] + row_d[r] + (r > 0 ? font_px * 0.35f : 0);
        float top = (baseline_y - axis) - tot_h * 0.5f - 3.0f;
        float pw = paren_width(tot_h + 6.0f);
        math_draw_paren(dc, x, top, tot_h + 6.0f, 0, ST_ACCENT_DARK, bar_thick * 1.1f);
        float ry = top + 3.0f;
        float aug_x = 0.0f;
        for (int r = 0; r < nr; r++) {
            float rbase = ry + row_a[r];
            float rx = x + pw + 5.0f;
            for (int c = 0; c < nc; c++) {
                if (c > 0) {
                    if (c == aug) {
                        aug_x = rx + font_px * 0.57f;
                        rx += font_px * 1.15f;
                    } else {
                        rx += font_px * 0.75f;
                    }
                }
                int cid = t->extra[nd->child_off + r * nd->cols + c];
                MBox cb = math_measure_node(dc, t, cid, cpx);
                math_draw_node(dc, t, cid, rx + (col_w[c] - cb.w) * 0.5f, rbase, cpx, color);
                rx += col_w[c];
            }
            ry += row_a[r] + row_d[r] + font_px * 0.35f;
        }
        if (aug > 0 && aug_x > 0.0f) {
            uid_line(dc, aug_x, top + 3.0f, aug_x, top + tot_h + 3.0f, RGB_ALPHA(ST_ACCENT_DARK, 155), 1.25f);
        }
        math_draw_paren(dc, x + pw + tot_w + 10.0f, top, tot_h + 6.0f, 1, ST_ACCENT_DARK, bar_thick * 1.1f);
        break;
    }
    default: break;
    }
}

/* ==================== Wrapped Top-Level Sum Layout Helper ==================== */

typedef struct { int sign; int node; } FlatTerm;

static void flatten_sum(const MTree *t, int id, int sign, FlatTerm *out, int *n, int cap) {
    if (id <= 0 || *n >= cap) return;
    const MNode *nd = &t->nodes[id];
    if (nd->kind == MN_ADD) {
        flatten_sum(t, nd->a, sign, out, n, cap);
        flatten_sum(t, nd->b, sign, out, n, cap);
    } else if (nd->kind == MN_SUB) {
        flatten_sum(t, nd->a, sign, out, n, cap);
        flatten_sum(t, nd->b, -sign, out, n, cap);
    } else if (nd->kind == MN_NEG && *n > 0) {
        flatten_sum(t, nd->a, -sign, out, n, cap);
    } else {
        out[*n].sign = sign;
        out[*n].node = id;
        (*n)++;
    }
}

static float render_wrapped_tree(HDC dc, const MTree *t, int draw, float x0, float y0,
                                 float max_w, float font_px, COLORREF color, float *used_w_out) {
    if (!t || t->root <= 0) { if (used_w_out) *used_w_out = 0; return 0; }
    MBox full = math_measure_node(dc, t, t->root, font_px);
    if (full.w <= max_w) {
        if (draw) math_draw_node(dc, t, t->root, x0, y0 + full.ascent, font_px, color);
        if (used_w_out) *used_w_out = full.w;
        return full.ascent + full.descent;
    }

    const MNode *root_nd = &t->nodes[t->root];
    float cur_y = y0, best_w = 0;
    int rhs_node = t->root, has_eq = 0;
    const wchar_t *eq_sym = L"=";
    if (root_nd->kind == MN_EQ) {
        has_eq = 1;
        eq_sym = strcmp(root_nd->text, "approx") == 0 ? L"\u2248" : L"=";
        MBox lb = math_measure_node(dc, t, root_nd->a, font_px);
        if (draw) math_draw_node(dc, t, root_nd->a, x0, cur_y + lb.ascent, font_px, color);
        cur_y += lb.ascent + lb.descent + font_px * 0.48f;
        best_w = maxf(best_w, lb.w);
        rhs_node = root_nd->b;
    }

    FlatTerm terms[128];
    int nt = 0;
    flatten_sum(t, rhs_node, 1, terms, &nt, 128);
    if (nt <= 1) {
        MBox rb = math_measure_node(dc, t, rhs_node, font_px);
        MBox eqb = has_eq ? measure_str_w(dc, eq_sym, font_px, 0, 0, 0) : (MBox){0, 0, 0};
        float pref_w = has_eq ? (eqb.w + font_px * 0.35f) : 0;
        if (draw) {
            if (has_eq) draw_str_w(dc, eq_sym, x0, cur_y + rb.ascent, font_px, 0, 0, 0, ST_ACCENT_DARK);
            math_draw_node(dc, t, rhs_node, x0 + pref_w, cur_y + rb.ascent, font_px, color);
        }
        if (used_w_out) *used_w_out = maxf(best_w, pref_w + rb.w);
        return (cur_y - y0) + rb.ascent + rb.descent;
    }

    MBox plus_b = measure_str_w(dc, L"+", font_px, 0, 0, 0);
    MBox minus_b = measure_str_w(dc, L"\u2212", font_px, 0, 0, 0);
    MBox eqb = has_eq ? measure_str_w(dc, eq_sym, font_px, 0, 0, 0) : (MBox){0, 0, 0};
    float sp = font_px * 0.24f;
    float indent = has_eq ? (eqb.w + font_px * 0.38f) : font_px * 0.8f;

    int idx = 0, line_no = 0;
    while (idx < nt) {
        int start = idx;
        float lw = (line_no == 0 && has_eq) ? indent : (line_no > 0 ? indent : 0.0f);
        float lasc = font_px * 0.75f, ldesc = font_px * 0.28f;
        while (idx < nt) {
            MBox tb = math_measure_node(dc, t, terms[idx].node, font_px);
            float op_w = 0.0f;
            if (idx > 0 || terms[idx].sign < 0) {
                op_w = (terms[idx].sign > 0 ? plus_b.w : minus_b.w) + (idx == start && line_no == 0 ? font_px * 0.08f : sp * 2.0f);
            }
            if (idx > start && lw + op_w + tb.w > max_w) break;
            lw += op_w + tb.w;
            lasc = maxf(lasc, tb.ascent);
            ldesc = maxf(ldesc, tb.descent);
            idx++;
        }
        if (draw) {
            float base_y = cur_y + lasc;
            float cx = x0;
            if (line_no == 0 && has_eq) {
                draw_str_w(dc, eq_sym, cx, base_y, font_px, 0, 0, 0, ST_ACCENT_DARK);
                cx += indent;
            } else if (line_no > 0) {
                cx += indent;
            }
            for (int k = start; k < idx; k++) {
                if (k > 0 || terms[k].sign < 0) {
                    const wchar_t *os = terms[k].sign > 0 ? L"+" : L"\u2212";
                    MBox ob = terms[k].sign > 0 ? plus_b : minus_b;
                    if (k == start && line_no == 0) {
                        draw_str_w(dc, os, cx, base_y, font_px, 0, 0, 0, ST_INK_SOFT);
                        cx += ob.w + font_px * 0.08f;
                    } else {
                        draw_str_w(dc, os, cx + sp, base_y, font_px, 0, 0, 0, ST_INK_SOFT);
                        cx += sp + ob.w + sp;
                    }
                }
                MBox tb = math_measure_node(dc, t, terms[k].node, font_px);
                math_draw_node(dc, t, terms[k].node, cx, base_y, font_px, color);
                cx += tb.w;
            }
        }
        best_w = maxf(best_w, lw);
        cur_y += lasc + ldesc + font_px * 0.42f;
        line_no++;
    }
    if (used_w_out) *used_w_out = best_w;
    return cur_y - y0;
}

/* ==================== Structured Derivation & Proof Document Model ==================== */

typedef enum {
    SBL_GOAL = 0,     /* Top teal-accented Goal Card with 2D formula */
    SBL_STEP,         /* Numbered / named Derivation Step Card */
    SBL_ANSWER,       /* Highlighted Final Answer / Conclusion Card with 2D formula */
    SBL_VERIFY,       /* Collapsible Verification / Quadrature Trace Card */
    SBL_NOTE          /* Emerald verified banner or standalone highlight note */
} StepBlockKind;

typedef enum {
    SLL_PROSE = 0,    /* Clean readable explanation with prettified inline math */
    SLL_EQUATION,     /* Tinted Cambria formula strip */
    SLL_MATH2D,       /* Full 2D typeset MTree formula inside the step */
    SLL_CODE,         /* Aligned monospace numeric / quadrature table row */
    SLL_MUTED         /* Quiet secondary footnote / domain caveat */
} StepLineKind;

typedef struct {
    StepLineKind kind;
    char *text;
    char *label;
    MTree *tree;
} StepLine;

typedef struct {
    StepBlockKind kind;
    char badge[40];
    char title[256];
    char summary[256];
    int is_warn;
    int is_ok;
    int collapsible;
    int collapsed;
    RECT toggle_rc;
    MTree *hero;
    StepLine *lines;
    int nlines, cap_lines;
} StepBlock;

static char *mv_strdup_n(const char *s, size_t n) {
    char *r = malloc(n + 1);
    if (!r) return NULL;
    memcpy(r, s, n);
    r[n] = 0;
    return r;
}

static char *mv_strdup(const char *s) {
    return s ? mv_strdup_n(s, strlen(s)) : NULL;
}

static void sb_free(StepBlock *b) {
    if (!b) return;
    if (b->hero) { mtree_free(b->hero); free(b->hero); b->hero = NULL; }
    for (int i = 0; i < b->nlines; i++) {
        free(b->lines[i].text);
        free(b->lines[i].label);
        if (b->lines[i].tree) { mtree_free(b->lines[i].tree); free(b->lines[i].tree); }
    }
    free(b->lines);
    b->lines = NULL;
    b->nlines = b->cap_lines = 0;
}

static StepLine *sb_add_line(StepBlock *b, StepLineKind kind, const char *text, const char *label, MTree *tree) {
    if (!b) return NULL;
    if (b->nlines >= b->cap_lines) {
        int nc = b->cap_lines ? b->cap_lines * 2 : 8;
        StepLine *nl = realloc(b->lines, (size_t)nc * sizeof(StepLine));
        if (!nl) return NULL;
        b->lines = nl;
        b->cap_lines = nc;
    }
    StepLine *sl = &b->lines[b->nlines++];
    memset(sl, 0, sizeof *sl);
    sl->kind = kind;
    sl->text = text ? mv_strdup(text) : NULL;
    sl->label = label ? mv_strdup(label) : NULL;
    sl->tree = tree;
    return sl;
}

/* ==================== Inline Math Prettifier for Readable Steps Prose ==================== */

static const char *mv_sup_glyph(char c) {
    switch (c) {
    case '0': return "\xE2\x81\xB0";
    case '1': return "\xC2\xB9";
    case '2': return "\xC2\xB2";
    case '3': return "\xC2\xB3";
    case '4': return "\xE2\x81\xB4";
    case '5': return "\xE2\x81\xB5";
    case '6': return "\xE2\x81\xB6";
    case '7': return "\xE2\x81\xB7";
    case '8': return "\xE2\x81\xB8";
    case '9': return "\xE2\x81\xB9";
    case '-': return "\xE2\x81\xBB";
    case '+': return "\xE2\x81\xBA";
    case 'n': return "\xE2\x81\xBF";
    case 'i': return "\xE2\x81\xB1";
    case 'j': return "\xCA\xB2";
    case 'k': return "\xE1\xB5\x8F";
    case 'x': return "\xCB\xA3";
    case 'p': return "\xE1\xB5\x96";
    case 't': return "\xE1\xB5\x97";
    default:  return NULL;
    }
}

static void mv_buf_puts(char *out, size_t *len, size_t cap, const char *s) {
    if (!s) return;
    size_t n = strlen(s);
    if (*len + n >= cap) return;
    memcpy(out + *len, s, n);
    *len += n;
    out[*len] = 0;
}

static void mv_buf_putc(char *out, size_t *len, size_t cap, char c) {
    if (*len + 1 >= cap) return;
    out[(*len)++] = c;
    out[*len] = 0;
}

static int mv_is_greek_sym(const char *p) {
    unsigned char c0 = (unsigned char)p[0], c1 = (unsigned char)p[1];
    /* α (CE B1), β (CE B2), π (CF 80), η (CE B7), τ (CF 84) */
    return (c0 == 0xCE || c0 == 0xCF) && c1 >= 0x80;
}

static void mv_prettify_math_line(const char *src, char *out, size_t cap) {
    if (!src || !out || cap < 4) { if (out && cap) out[0] = 0; return; }
    size_t o = 0;
    out[0] = 0;
    size_t n = strlen(src);
    int prev_val = 0; /* 1 if previous emitted token ends a math operand */

    for (size_t i = 0; i < n && o + 8 < cap; ) {
        unsigned char uc = (unsigned char)src[i];

        /* Strip redundant single-atom parens right before '/': e.g. (1)/(...) -> 1/(...) */
        if (uc == '(') {
            size_t j = i + 1;
            int simple = 1;
            while (j < n && src[j] != ')' && j - i < 12) {
                if (!isalnum((unsigned char)src[j])) { simple = 0; break; }
                j++;
            }
            if (simple && j > i + 1 && j < n && src[j] == ')' && j + 1 < n && src[j + 1] == '/' &&
                (i == 0 || src[i - 1] == ' ' || src[i - 1] == '=' || src[i - 1] == '(' || src[i - 1] == '+' || src[i - 1] == '-')) {
                for (size_t k = i + 1; k < j; k++) mv_buf_putc(out, &o, cap, src[k]);
                i = j + 1;
                prev_val = 1;
                continue;
            }
        }

        /* sqrt(pi) -> √π ; sqrt( -> √( */
        if (strncmp(src + i, "sqrt(pi)", 8) == 0 && (i == 0 || !isalnum((unsigned char)src[i - 1]))) {
            mv_buf_puts(out, &o, cap, "\xE2\x88\x9A\xCF\x80");
            i += 8; prev_val = 1; continue;
        }
        if (strncmp(src + i, "sqrt(", 5) == 0 && (i == 0 || !isalnum((unsigned char)src[i - 1]))) {
            mv_buf_puts(out, &o, cap, "\xE2\x88\x9A(");
            i += 5; prev_val = 0; continue;
        }

        /* Standalone word pi -> π */
        if (src[i] == 'p' && src[i + 1] == 'i' &&
            (i == 0 || !isalpha((unsigned char)src[i - 1])) &&
            !isalpha((unsigned char)src[i + 2])) {
            mv_buf_puts(out, &o, cap, "\xCF\x80");
            i += 2; prev_val = 1; continue;
        }

        /* Exponents: ^5, ^12, ^j, ^(-1), ^(p-1), ^(5) -> Unicode superscripts */
        if (uc == '^' && i + 1 < n) {
            if (src[i + 1] == '(') {
                size_t j = i + 2;
                int all_ok = (j < n && src[j] != ')');
                while (j < n && src[j] != ')') {
                    if (!mv_sup_glyph(src[j])) { all_ok = 0; break; }
                    j++;
                }
                if (all_ok && j < n && src[j] == ')') {
                    for (size_t k = i + 2; k < j; k++) mv_buf_puts(out, &o, cap, mv_sup_glyph(src[k]));
                    i = j + 1; prev_val = 1; continue;
                }
            } else if (isdigit((unsigned char)src[i + 1])) {
                size_t j = i + 1;
                while (j < n && isdigit((unsigned char)src[j])) {
                    mv_buf_puts(out, &o, cap, mv_sup_glyph(src[j]));
                    j++;
                }
                i = j; prev_val = 1; continue;
            } else if (mv_sup_glyph(src[i + 1]) && (i + 2 >= n || !isalnum((unsigned char)src[i + 2]))) {
                mv_buf_puts(out, &o, cap, mv_sup_glyph(src[i + 1]));
                i += 2; prev_val = 1; continue;
            }
        }

        /* Multiplication '*': omit between digit & single variable/Greek (5*α -> 5α, 3*x -> 3x), else middle dot · */
        if (uc == '*') {
            int prev_digit = (i > 0 && isdigit((unsigned char)src[i - 1]));
            int next_single_var = 0;
            if (i + 1 < n) {
                if (mv_is_greek_sym(src + i + 1)) next_single_var = 1;
                else if (isalpha((unsigned char)src[i + 1]) && (i + 2 >= n || !isalpha((unsigned char)src[i + 2]))) next_single_var = 1;
                else if (strncmp(src + i + 1, "pi", 2) == 0 && (i + 3 >= n || !isalpha((unsigned char)src[i + 3]))) next_single_var = 1;
            }
            if (prev_digit && next_single_var) {
                i++; prev_val = 0; continue;
            }
            mv_buf_puts(out, &o, cap, "\xC2\xB7");
            i++; prev_val = 0; continue;
        }

        /* ASCII prime ' -> ′ */
        if (uc == '\'' && prev_val) {
            mv_buf_puts(out, &o, cap, "\xE2\x80\xB2");
            i++; prev_val = 1; continue;
        }

        /* Comparisons <= >= != */
        if (uc == '<' && src[i + 1] == '=') { mv_buf_puts(out, &o, cap, "\xE2\x89\xA4"); i += 2; prev_val = 0; continue; }
        if (uc == '>' && src[i + 1] == '=') { mv_buf_puts(out, &o, cap, "\xE2\x89\xA5"); i += 2; prev_val = 0; continue; }
        if (uc == '!' && src[i + 1] == '=') { mv_buf_puts(out, &o, cap, "\xE2\x89\xA0"); i += 2; prev_val = 0; continue; }

        /* Binary/unary '+' and '-' (preserving scientific notation & hyphenated proper names like Rothstein-Trager!) */
        if ((uc == '-' || uc == '+') &&
            !(i >= 2 && (src[i - 1] == 'e' || src[i - 1] == 'E') && isdigit((unsigned char)src[i - 2]) && isdigit((unsigned char)src[i + 1]))) {
            /* Keep hyphen inside multi-letter English names (e.g. Rothstein-Trager, Abel-Chebyshev) */
            if (uc == '-' && i >= 2 && isalpha((unsigned char)src[i - 1]) && isalpha((unsigned char)src[i - 2]) &&
                isalpha((unsigned char)src[i + 1]) && isalpha((unsigned char)src[i + 2])) {
                mv_buf_putc(out, &o, cap, '-');
                i++; prev_val = 0; continue;
            }
            int next_operand = (i + 1 < n && (isalnum((unsigned char)src[i + 1]) || src[i + 1] == '(' ||
                                              mv_is_greek_sym(src + i + 1)));
            if (uc == '-') {
                if (prev_val && next_operand) {
                    if (o > 0 && out[o - 1] != ' ') mv_buf_putc(out, &o, cap, ' ');
                    mv_buf_puts(out, &o, cap, "\xE2\x88\x92 ");
                } else {
                    mv_buf_puts(out, &o, cap, "\xE2\x88\x92");
                }
                i++; prev_val = 0; continue;
            } else { /* '+' */
                if (prev_val && next_operand) {
                    if (o > 0 && out[o - 1] != ' ') mv_buf_putc(out, &o, cap, ' ');
                    mv_buf_puts(out, &o, cap, "+ ");
                    i++; prev_val = 0; continue;
                }
            }
        }

        /* UTF-8 minus '−' tight between operands (e.g. x−α -> x − α) */
        if (uc == 0xE2 && (unsigned char)src[i + 1] == 0x88 && (unsigned char)src[i + 2] == 0x92) {
            int next_op = (i + 3 < n && (isalnum((unsigned char)src[i + 3]) || src[i + 3] == '(' || mv_is_greek_sym(src + i + 3)));
            if (prev_val && next_op) {
                if (o > 0 && out[o - 1] != ' ') mv_buf_putc(out, &o, cap, ' ');
                mv_buf_puts(out, &o, cap, "\xE2\x88\x92 ");
                i += 3; prev_val = 0; continue;
            }
            mv_buf_puts(out, &o, cap, "\xE2\x88\x92");
            i += 3; prev_val = 0; continue;
        }

        /* Tight ASCII comma inside math: gcd(Q,Q') -> gcd(Q, Q′) */
        if (uc == ',' && i + 1 < n && src[i + 1] != ' ') {
            mv_buf_puts(out, &o, cap, ", ");
            i++; prev_val = 0; continue;
        }

        /* Copy UTF-8 character intact */
        if (uc >= 0x80) {
            int clen = (uc >= 0xF0) ? 4 : (uc >= 0xE0 ? 3 : 2);
            int is_grk = mv_is_greek_sym(src + i);
            int is_prime = (uc == 0xE2 && (unsigned char)src[i + 1] == 0x80 && (unsigned char)src[i + 2] == 0xB2);
            for (int k = 0; k < clen && i < n; k++) mv_buf_putc(out, &o, cap, src[i++]);
            prev_val = (is_grk || is_prime);
        } else {
            mv_buf_putc(out, &o, cap, src[i++]);
            prev_val = (isalnum(uc) || uc == ')' || uc == ']');
        }
    }
}

/* ==================== Smart Steps Text -> Structured Card Document Parser ==================== */

static int mv_starts_with(const char *s, const char *pref) {
    return strncmp(s, pref, strlen(pref)) == 0;
}

static int mv_count_cjk(const char *s) {
    int cnt = 0;
    for (const unsigned char *p = (const unsigned char *)s; *p; ) {
        if (*p >= 0xE4 && *p <= 0xE9 && p[1] && p[2]) { cnt++; p += 3; }
        else p++;
    }
    return cnt;
}

static int mv_is_table_row(const char *raw_line, const char *trimmed) {
    /* Detect Gauss-Kronrod table or Newton iteration table (multiple >=3-space column gaps) */
    int wide_gaps = 0, run = 0;
    for (const char *p = trimmed; *p; p++) {
        if (*p == ' ') run++;
        else { if (run >= 3) wide_gaps++; run = 0; }
    }
    if (wide_gaps >= 2) return 1;
    if (raw_line[0] == ' ' && raw_line[1] == ' ' && isdigit((unsigned char)trimmed[0]) && strstr(trimmed, "   ")) return 1;
    if (trimmed[0] == '(' && strstr(trimmed, "f = ") && strstr(trimmed, "F' = ")) return 1;
    return 0;
}

static int mv_is_equation_line(const char *trimmed) {
    if (!trimmed || !trimmed[0]) return 0;
    if (mv_starts_with(trimmed, "D_x[") || mv_starts_with(trimmed, "D_y[") || mv_starts_with(trimmed, "D_z[")) return 1;
    if (mv_starts_with(trimmed, "dy/dx") || mv_starts_with(trimmed, "dz/dx")) return 1;
    if (mv_starts_with(trimmed, "主元归一：") || mv_starts_with(trimmed, "行消元：") || mv_starts_with(trimmed, "交换行：")) return 1;
    if (trimmed[0] == 'R' && isdigit((unsigned char)trimmed[1]) && strstr(trimmed, "\xE2\x86\x90")) return 1;
    if (!strchr(trimmed, '=')) return 0;
    int cjk = mv_count_cjk(trimmed);
    if (mv_starts_with(trimmed, "\xE8\xAE\xB0 ") && cjk <= 2) return 1; /* "记 S(α) = ..." */
    if (cjk <= 10 && (isalpha((unsigned char)trimmed[0]) || mv_starts_with(trimmed, "F_"))) return 1;
    return 0;
}

static MTree *mv_try_parse_expr(const char *expr) {
    if (!expr || !expr[0]) return NULL;
    /* Strip leading/trailing whitespace and trailing Chinese period */
    while (*expr == ' ' || *expr == '\t') expr++;
    size_t len = strlen(expr);
    while (len > 0 && (expr[len - 1] == ' ' || expr[len - 1] == '\t' || expr[len - 1] == '.')) len--;
    if (len >= 3 && memcmp(expr + len - 3, "\xE3\x80\x82", 3) == 0) len -= 3;
    if (len == 0 || len > 1500) return NULL;
    char buf[1600];
    memcpy(buf, expr, len);
    buf[len] = 0;
    MTree *t = calloc(1, sizeof(MTree));
    if (!t) return NULL;
    mtree_init(t);
    if (mtree_parse(t, buf)) return t;
    mtree_free(t);
    free(t);
    return NULL;
}

static MTree *mv_try_parse_integral_goal(const char *line) {
    const char *isign = strstr(line, "\xE2\x88\xAB"); /* ∫ */
    if (!isign) return NULL;
    const char *p = isign + 3;
    while (*p == ' ') p++;
    /* Locate trailing " dx" / " dy" / " dz" */
    size_t len = strlen(p);
    while (len > 0 && p[len - 1] == ' ') len--;
    char vname[4] = "x";
    if (len >= 3 && p[len - 3] == ' ' && p[len - 2] == 'd' && isalpha((unsigned char)p[len - 1])) {
        vname[0] = p[len - 1]; vname[1] = 0;
        len -= 3;
    }
    while (len > 0 && p[len - 1] == ' ') len--;
    if (len == 0 || len > 1500) return NULL;
    char body[1600];
    memcpy(body, p, len);
    body[len] = 0;
    MTree *t = calloc(1, sizeof(MTree));
    if (!t) return NULL;
    mtree_init(t);
    if (mtree_parse(t, body)) {
        mtree_wrap_integral(t, t->root, vname, 0, 0, 0, 0);
        return t;
    }
    mtree_free(t);
    free(t);
    return NULL;
}

/* ==================== Relaxed Line-Height UTF-16 Text Wrapper ==================== */

static int mv_layout_text(HDC dc, HFONT font, const char *utf8, int x, int y, int max_w, int line_gap, COLORREF col, int draw) {
    if (!utf8 || !utf8[0] || max_w <= 20) return 0;
    wchar_t wstack[512];
    wchar_t *heap_w = NULL;
    const wchar_t *ws = NULL;
    if (uid_to_wide_buf(utf8, wstack, 512) >= 0) {
        ws = wstack;
    } else {
        heap_w = uid_to_wide(utf8, 0);
        ws = heap_w;
    }
    if (!ws || !ws[0]) { free(heap_w); return 0; }

    HGDIOBJ old = SelectObject(dc, font);
    TEXTMETRICW tm;
    GetTextMetricsW(dc, &tm);
    int lh = tm.tmHeight + line_gap;
    if (draw) {
        SetBkMode(dc, TRANSPARENT);
        SetTextColor(dc, col);
        SetTextAlign(dc, TA_TOP | TA_LEFT);
    }

    int cur_y = y;
    int lines_drawn = 0;
    const wchar_t *p = ws;
    while (*p) {
        const wchar_t *nl = wcschr(p, L'\n');
        int seg_len = nl ? (int)(nl - p) : (int)wcslen(p);
        if (seg_len == 0) {
            cur_y += lh / 2;
            p = nl ? nl + 1 : p;
            continue;
        }
        int pos = 0;
        while (pos < seg_len) {
            int rem = seg_len - pos;
            int fit = 0;
            SIZE sz = {0, 0};
            GetTextExtentExPointW(dc, p + pos, rem, max_w, &fit, NULL, &sz);
            if (fit <= 0) fit = 1;
            int cut = fit;
            if (cut < rem) {
                /* Prefer clean break at space, CJK char, or closing punctuation, avoiding orphan leading punctuation */
                int back_lim = cut > 24 ? cut - 24 : 1;
                for (int k = cut; k >= back_lim; k--) {
                    wchar_t prev_c = p[pos + k - 1];
                    wchar_t cur_c = p[pos + k];
                    int bad_lead = (cur_c == 0x3002 || cur_c == 0xFF0C || cur_c == 0xFF1B ||
                                    cur_c == 0xFF01 || cur_c == 0xFF1F || cur_c == 0xFF09 ||
                                    cur_c == 0x3001 || cur_c == L',' || cur_c == L'.' || cur_c == L')');
                    if (bad_lead) continue;
                    if (cur_c == L' ' || prev_c == L' ' || prev_c >= 0x2E80 ||
                        prev_c == L',' || prev_c == L';' || prev_c == L')' || prev_c == L']') {
                        cut = k;
                        break;
                    }
                }
            }
            if (draw) TextOutW(dc, x, cur_y, p + pos, cut);
            cur_y += lh;
            lines_drawn++;
            pos += cut;
            while (pos < seg_len && p[pos] == L' ') pos++;
        }
        if (nl) p = nl + 1;
        else break;
    }

    SelectObject(dc, old);
    free(heap_w);
    return lines_drawn > 0 ? (cur_y - y - line_gap) : 0;
}

/* ==================== MathView Custom Scrollable Window Control ==================== */

typedef struct {
    int dpi;
    int zoom_pct; /* 70..160, default 100 */
    int is_text_mode;
    int is_steps_mode;
    int is_stats_mode;
    int is_error;
    StatsReport stats_data;
    int stats_exact;
    int has_prob_gauge;
    double prob_val;
    MVBadgeKind badge_kind;
    char badge_text[192];
    char title[192];
    MTree *trees;
    int ntrees;
    char *notes;
    char *raw_steps;
    StepBlock *blocks;
    int nblocks;
    int hover_block;
    int scroll_y;
    int scroll_x;
    int content_h;
    int content_w;
    /* Memoization buffer reused across frames */
    MBox *mc_boxes;
    int *mc_px;
    int mc_cap;
    /* Persistent offscreen back-buffer */
    HDC buf_dc;
    HBITMAP buf_bm;
    HGDIOBJ buf_old;
    int buf_w, buf_h;
} MVState;

static void mv_free_backbuf(MVState *st) {
    if (st->buf_dc) {
        SelectObject(st->buf_dc, st->buf_old);
        DeleteObject(st->buf_bm);
        DeleteDC(st->buf_dc);
        st->buf_dc = NULL; st->buf_bm = NULL; st->buf_old = NULL;
        st->buf_w = 0; st->buf_h = 0;
    }
}

static HDC mv_ensure_backbuf(MVState *st, HDC dc, int W, int H) {
    if (st->buf_dc && st->buf_w == W && st->buf_h == H) return st->buf_dc;
    mv_free_backbuf(st);
    st->buf_dc = CreateCompatibleDC(dc);
    st->buf_bm = CreateCompatibleBitmap(dc, W, H);
    if (!st->buf_dc || !st->buf_bm) { mv_free_backbuf(st); return NULL; }
    st->buf_old = SelectObject(st->buf_dc, st->buf_bm);
    st->buf_w = W; st->buf_h = H;
    return st->buf_dc;
}

static void mv_ensure_mc(MVState *st, int need) {
    if (need <= st->mc_cap) return;
    int nc = need + 64;
    MBox *nb = realloc(st->mc_boxes, (size_t)nc * sizeof(MBox));
    int *np = realloc(st->mc_px, (size_t)nc * sizeof(int));
    if (nb) st->mc_boxes = nb;
    if (np) st->mc_px = np;
    if (nb && np) st->mc_cap = nc;
}

static void mv_clear(MVState *st) {
    if (st->trees) {
        for (int i = 0; i < st->ntrees; i++) mtree_free(&st->trees[i]);
        free(st->trees);
        st->trees = NULL;
        st->ntrees = 0;
    }
    if (st->blocks) {
        for (int i = 0; i < st->nblocks; i++) sb_free(&st->blocks[i]);
        free(st->blocks);
        st->blocks = NULL;
        st->nblocks = 0;
    }
    free(st->notes);
    st->notes = NULL;
    free(st->raw_steps);
    st->raw_steps = NULL;
    st->badge_kind = MV_BADGE_NONE;
    st->badge_text[0] = 0;
    st->title[0] = 0;
    st->hover_block = -1;
    st->scroll_y = 0;
    st->scroll_x = 0;
    st->content_h = 0;
    st->content_w = 0;
    st->is_text_mode = 0;
    st->is_steps_mode = 0;
    st->is_stats_mode = 0;
    st->is_error = 0;
    st->has_prob_gauge = 0;
    st->prob_val = 0.0;
    memset(&st->stats_data, 0, sizeof st->stats_data);
}

static StepBlock *mv_push_block(MVState *st, StepBlockKind kind, const char *badge, const char *title) {
    StepBlock *nb = realloc(st->blocks, (size_t)(st->nblocks + 1) * sizeof(StepBlock));
    if (!nb) return NULL;
    st->blocks = nb;
    StepBlock *b = &st->blocks[st->nblocks++];
    memset(b, 0, sizeof *b);
    b->kind = kind;
    if (badge) snprintf(b->badge, sizeof b->badge, "%.*s", (int)sizeof b->badge - 1, badge);
    if (title) snprintf(b->title, sizeof b->title, "%.*s", (int)sizeof b->title - 1, title);
    return b;
}

static void mv_parse_steps_doc(MVState *st, const char *raw) {
    if (!raw || !raw[0]) return;
    StepBlock *cur = NULL;
    int in_verify = 0;
    int has_goal = 0;

    const char *p = raw;
    while (*p) {
        const char *eol = strchr(p, '\n');
        size_t rlen = eol ? (size_t)(eol - p) : strlen(p);
        while (rlen > 0 && p[rlen - 1] == '\r') rlen--;

        char line_buf[2048];
        if (rlen >= sizeof line_buf) rlen = sizeof line_buf - 1;
        memcpy(line_buf, p, rlen);
        line_buf[rlen] = 0;
        p = eol ? eol + 1 : p + strlen(p);

        const char *tr = line_buf;
        while (*tr == ' ' || *tr == '\t') tr++;
        size_t tlen = strlen(tr);
        while (tlen > 0 && (tr[tlen - 1] == ' ' || tr[tlen - 1] == '\t')) tlen--;
        char trimmed[2048];
        memcpy(trimmed, tr, tlen);
        trimmed[tlen] = 0;

        if (!trimmed[0]) continue;

        /* 1. Collapsible Verification / Detailed Quadrature Trace Triggers */
        if (mv_starts_with(trimmed, "精确回代") || mv_starts_with(trimmed, "反向检查") ||
            mv_starts_with(trimmed, "数值求积  \xC2\xB7") || mv_starts_with(trimmed, "数值求积 ·")) {
            const char *badge = mv_starts_with(trimmed, "精确回代") ? "符号回代"
                              : (mv_starts_with(trimmed, "反向检查") ? "数值复核" : "数值求积");
            const char *title = mv_starts_with(trimmed, "精确回代") ? "精确符号求导回代验证"
                              : (mv_starts_with(trimmed, "反向检查") ? "数值采样反向检查" : "Gauss\xE2\x80\x93Kronrod 7/15 数值求积详情");
            cur = mv_push_block(st, SBL_VERIFY, badge, title);
            if (cur) {
                cur->collapsible = 1;
                cur->collapsed = 1;
                cur->is_ok = !mv_starts_with(trimmed, "数值求积");
                if (!mv_starts_with(trimmed, "数值求积")) {
                    const char *desc = strstr(trimmed, "  ");
                    if (desc) {
                        while (*desc == ' ') desc++;
                        if (*desc) {
                            char nice[512];
                            mv_prettify_math_line(desc, nice, sizeof nice);
                            snprintf(cur->summary, sizeof cur->summary, "%.*s", (int)sizeof cur->summary - 1, nice);
                        }
                    }
                }
            }
            in_verify = 1;
            continue;
        }

        /* 2. Goal Card Triggers (top of document) */
        if (!has_goal && mv_starts_with(trimmed, "矩阵目标")) {
            const char *desc = trimmed + strlen("矩阵目标");
            while (*desc == ' ') desc++;
            cur = mv_push_block(st, SBL_GOAL, "矩阵目标", desc[0] ? desc : "矩阵运算");
            has_goal = 1;
            in_verify = 0;
            continue;
        }
        if (!has_goal && (mv_starts_with(trimmed, "目标") && strstr(trimmed, "\xE2\x88\xAB"))) {
            cur = mv_push_block(st, SBL_GOAL, "计算目标", "待求不定积分");
            if (cur) {
                cur->hero = mv_try_parse_integral_goal(trimmed);
                if (!cur->hero) {
                    char nice[1024];
                    mv_prettify_math_line(trimmed, nice, sizeof nice);
                    sb_add_line(cur, SLL_EQUATION, nice, NULL, NULL);
                }
            }
            has_goal = 1;
            in_verify = 0;
            continue;
        }
        if (!has_goal && mv_starts_with(trimmed, "被积函数")) {
            const char *expr = trimmed + strlen("被积函数");
            while (*expr == ' ') expr++;
            cur = mv_push_block(st, SBL_GOAL, "计算目标", "定积分被积函数");
            if (cur) {
                cur->hero = mv_try_parse_expr(expr);
                if (!cur->hero) {
                    char nice[1024]; mv_prettify_math_line(expr, nice, sizeof nice);
                    sb_add_line(cur, SLL_EQUATION, nice, NULL, NULL);
                }
            }
            has_goal = 1;
            in_verify = 0;
            continue;
        }
        if (!has_goal && mv_starts_with(trimmed, "极限目标")) {
            cur = mv_push_block(st, SBL_GOAL, "极限目标", "求函数极限");
            const char *lb = strchr(trimmed, '[');
            const char *rb = lb ? strchr(lb, ']') : NULL;
            const char *lp = rb ? strchr(rb, '(') : NULL;
            const char *rp = lp ? strrchr(lp, ')') : NULL;
            if (cur && lb && rb && lp && rp && rp > lp + 1) {
                char expr_s[1024] = {0}, pt_s[128] = {0}, var_dir[8] = "x";
                size_t el = (size_t)(rp - (lp + 1)); if (el >= sizeof expr_s) el = sizeof expr_s - 1;
                memcpy(expr_s, lp + 1, el); expr_s[el] = 0;
                const char *arr = strstr(lb, "\xE2\x86\x92");
                if (arr && arr < rb) {
                    const char *ps = arr + 3;
                    while (ps < rb && *ps == ' ') ps++;
                    size_t pl = (size_t)(rb - ps); if (pl >= sizeof pt_s) pl = sizeof pt_s - 1;
                    memcpy(pt_s, ps, pl); pt_s[pl] = 0;
                    if (pl >= 3 && memcmp(pt_s + pl - 3, "\xE2\x81\xBA", 3) == 0) { pt_s[pl - 3] = 0; strcpy(var_dir, "x+"); }
                    else if (pl >= 3 && memcmp(pt_s + pl - 3, "\xE2\x81\xBB", 3) == 0) { pt_s[pl - 3] = 0; strcpy(var_dir, "x-"); }
                }
                MTree *mt = mv_try_parse_expr(expr_s);
                if (mt) {
                    MTree tmp_pt; mtree_init(&tmp_pt);
                    int pt_nd = 0;
                    if (pt_s[0] && mtree_parse(&tmp_pt, pt_s)) {
                        int base = mt->count - 1;
                        for (int k = 1; k < tmp_pt.count; k++) {
                            MNode nd = tmp_pt.nodes[k];
                            mtree_add_node(mt, nd.kind, nd.a ? nd.a + base : 0, nd.b ? nd.b + base : 0, nd.c ? nd.c + base : 0, nd.text);
                        }
                        pt_nd = tmp_pt.root + base;
                    } else {
                        pt_nd = mtree_add_node(mt, MN_TEXT, 0, 0, 0, pt_s[0] ? pt_s : "0");
                    }
                    mtree_free(&tmp_pt);
                    mtree_wrap_limit(mt, mt->root, var_dir, pt_nd, 0);
                    cur->hero = mt;
                } else {
                    char nice[1024]; mv_prettify_math_line(trimmed, nice, sizeof nice);
                    sb_add_line(cur, SLL_EQUATION, nice, NULL, NULL);
                }
            }
            has_goal = 1;
            in_verify = 0;
            continue;
        }
        if (!has_goal && mv_starts_with(trimmed, "级数目标")) {
            cur = mv_push_block(st, SBL_GOAL, "级数目标", "无穷级数敛散性与求和");
            const char *eq = strstr(trimmed, "n=");
            const char *cm = eq ? strchr(eq, ',') : NULL;
            const char *rb = cm ? strchr(cm, ']') : NULL;
            const char *lp = rb ? strchr(rb, '(') : NULL;
            const char *rp = lp ? strrchr(lp, ')') : NULL;
            if (cur && eq && cm && rb && lp && rp && rp > lp + 1) {
                char expr_s[1024] = {0}, lo_s[64] = {0};
                size_t el = (size_t)(rp - (lp + 1)); if (el >= sizeof expr_s) el = sizeof expr_s - 1;
                memcpy(expr_s, lp + 1, el); expr_s[el] = 0;
                size_t ll = (size_t)(cm - (eq + 2)); if (ll >= sizeof lo_s) ll = sizeof lo_s - 1;
                memcpy(lo_s, eq + 2, ll); lo_s[ll] = 0;
                MTree *mt = mv_try_parse_expr(expr_s);
                if (mt) {
                    int lo_nd = mtree_add_node(mt, MN_NUM, 0, 0, 0, lo_s[0] ? lo_s : "1");
                    int hi_nd = mtree_add_node(mt, MN_SYM, 0, 0, 0, "inf");
                    mtree_wrap_sum(mt, mt->root, "n", lo_nd, hi_nd, 0);
                    cur->hero = mt;
                } else {
                    char nice[1024]; mv_prettify_math_line(trimmed, nice, sizeof nice);
                    sb_add_line(cur, SLL_EQUATION, nice, NULL, NULL);
                }
            }
            has_goal = 1;
            in_verify = 0;
            continue;
        }
        if (!has_goal && mv_starts_with(trimmed, "原函数 f = ")) {
            const char *expr = trimmed + strlen("原函数 f = ");
            cur = mv_push_block(st, SBL_GOAL, "计算目标", "目标函数 f");
            if (cur) {
                cur->hero = mv_try_parse_expr(expr);
                if (!cur->hero) {
                    char nice[1024]; mv_prettify_math_line(trimmed, nice, sizeof nice);
                    sb_add_line(cur, SLL_EQUATION, nice, NULL, NULL);
                }
            }
            has_goal = 1;
            in_verify = 0;
            continue;
        }
        if (!has_goal && (mv_starts_with(trimmed, "隐函数求导") || mv_starts_with(trimmed, "实数与复数求根"))) {
            const char *sp = strstr(trimmed, "  ");
            const char *lbl = mv_starts_with(trimmed, "隐函数求导") ? "隐函数求导方程" : "方程求根目标";
            cur = mv_push_block(st, SBL_GOAL, "计算目标", lbl);
            if (cur && sp) {
                while (*sp == ' ') sp++;
                cur->hero = mv_try_parse_expr(sp);
                if (!cur->hero) {
                    char nice[1024]; mv_prettify_math_line(sp, nice, sizeof nice);
                    sb_add_line(cur, SLL_EQUATION, nice, NULL, NULL);
                }
            }
            has_goal = 1;
            in_verify = 0;
            continue;
        }

        /* 2b. Embedded 2D Matrix Block ("矩阵 A =", "当前增广矩阵 =", "最终结果矩阵 =") followed by [ ... ] rows */
        if (tlen >= 2 && trimmed[tlen - 1] == '=' && *p == '[') {
            char mat_buf[4096];
            size_t mlen = 0;
            mat_buf[0] = 0;
            while (*p == '[') {
                const char *meol = strchr(p, '\n');
                size_t l = meol ? (size_t)(meol - p) : strlen(p);
                while (l > 0 && p[l - 1] == '\r') l--;
                if (mlen + l + 2 < sizeof mat_buf) {
                    memcpy(mat_buf + mlen, p, l);
                    mlen += l;
                    mat_buf[mlen++] = '\n';
                    mat_buf[mlen] = 0;
                }
                p = meol ? meol + 1 : p + strlen(p);
            }
            MTree *mt = calloc(1, sizeof(MTree));
            if (mt) {
                mtree_init(mt);
                if (!mtree_parse_matrix(mt, mat_buf)) { mtree_free(mt); free(mt); mt = NULL; }
            }
            if (mt) {
                if (mv_starts_with(trimmed, "最终结果矩阵")) {
                    cur = mv_push_block(st, SBL_ANSWER, "最终结果", "矩阵运算结果");
                    if (cur) { cur->is_ok = 1; cur->hero = mt; }
                    else { mtree_free(mt); free(mt); }
                    in_verify = 0;
                } else {
                    if (!cur) cur = mv_push_block(st, SBL_STEP, "矩阵", "矩阵步骤");
                    char lbl[128];
                    size_t ll = tlen - 1;
                    while (ll > 0 && trimmed[ll - 1] == ' ') ll--;
                    if (ll >= sizeof lbl) ll = sizeof lbl - 1;
                    memcpy(lbl, trimmed, ll); lbl[ll] = 0;
                    sb_add_line(cur, SLL_MATH2D, NULL, lbl, mt);
                }
                continue;
            }
        }

        /* 3. Final Answer / Proof Conclusion Card Triggers */
        if (mv_starts_with(trimmed, "原函数  ") || mv_starts_with(trimmed, "原函数 ")) {
            if (!mv_starts_with(trimmed, "原函数 f =")) {
                const char *rhs = trimmed + strlen("原函数");
                while (*rhs == ' ') rhs++;
                cur = mv_push_block(st, SBL_ANSWER, "最终原函数", "原函数解析解");
                if (cur) {
                    cur->is_ok = 1;
                    cur->hero = mv_try_parse_expr(rhs);
                    if (!cur->hero) {
                        char nice[1536]; mv_prettify_math_line(rhs, nice, sizeof nice);
                        sb_add_line(cur, SLL_EQUATION, nice, NULL, NULL);
                    }
                }
                in_verify = 0;
                continue;
            }
        }
        if (mv_starts_with(trimmed, "最终结果 = ")) {
            const char *rhs = trimmed + strlen("最终结果 = ");
            cur = mv_push_block(st, SBL_ANSWER, "最终结果", "符号推导结果");
            if (cur) {
                cur->is_ok = 1;
                cur->hero = mv_try_parse_expr(rhs);
                if (!cur->hero) {
                    char nice[1536]; mv_prettify_math_line(rhs, nice, sizeof nice);
                    sb_add_line(cur, SLL_EQUATION, nice, NULL, NULL);
                }
            }
            in_verify = 0;
            continue;
        }
        if (mv_starts_with(trimmed, "已证明无初等原函数")) {
            cur = mv_push_block(st, SBL_ANSWER, "证明结论", "已严格证明无初等原函数");
            if (cur) {
                cur->is_warn = 1;
                snprintf(cur->summary, sizeof cur->summary, "Liouville / Risch 严格定理证明");
            }
            in_verify = 0;
            continue;
        }
        if (!in_verify && (mv_starts_with(trimmed, "精确求导核验通过") || mv_starts_with(trimmed, "精确核验通过"))) {
            StepBlock *nb = mv_push_block(st, SBL_NOTE, "✓ 核验通过", trimmed);
            if (nb) nb->is_ok = 1;
            cur = nb;
            continue;
        }
        if (mv_starts_with(trimmed, "数值求积汇总")) {
            cur = mv_push_block(st, SBL_ANSWER, "求积汇总", "数值求积结果汇总");
            if (cur) cur->is_ok = 1;
            in_verify = 0;
            continue;
        }
        if (mv_starts_with(trimmed, "计算结果")) {
            cur = mv_push_block(st, SBL_ANSWER, "计算结果", "最终结论");
            if (cur) cur->is_ok = 1;
            in_verify = 0;
            continue;
        }

        /* 4. Inside Collapsible Verify Block -> harvest smart summary & keep all trace lines */
        if (in_verify && cur && cur->kind == SBL_VERIFY) {
            if (strstr(trimmed, "恒等于 0")) {
                snprintf(cur->summary, sizeof cur->summary, "已严格验证 F\xE2\x80\xB2 \xE2\x88\x92 f \xE2\x89\xA1 0（符号恒等式通过）");
                cur->is_ok = 1;
            } else if (strstr(trimmed, "最大比例误差")) {
                char nice[512]; mv_prettify_math_line(trimmed, nice, sizeof nice);
                char *dot = strstr(nice, "。抽查");
                if (dot) *dot = 0;
                snprintf(cur->summary, sizeof cur->summary, "%.*s", (int)sizeof cur->summary - 1, nice);
                cur->is_ok = 1;
            } else if (strstr(trimmed, "停止细分") && cur->summary[0] == 0) {
                char nice[512]; mv_prettify_math_line(trimmed, nice, sizeof nice);
                snprintf(cur->summary, sizeof cur->summary, "%.*s", (int)sizeof cur->summary - 1, nice);
            }
            if (mv_is_table_row(line_buf, trimmed)) {
                sb_add_line(cur, SLL_CODE, trimmed, NULL, NULL);
            } else {
                char nice[2048];
                mv_prettify_math_line(trimmed, nice, sizeof nice);
                StepLineKind lk = mv_is_equation_line(trimmed) ? SLL_EQUATION : SLL_PROSE;
                sb_add_line(cur, lk, nice, NULL, NULL);
            }
            continue;
        }

        /* 5. Numbered Step Header: "1. ..." / "2. ..." / "3. ..." */
        if (isdigit((unsigned char)trimmed[0])) {
            const char *q = trimmed;
            while (isdigit((unsigned char)*q)) q++;
            if (q[0] == '.' && q[1] == ' ') {
                char num_b[16];
                size_t nl = (size_t)(q - trimmed);
                if (nl >= sizeof num_b) nl = sizeof num_b - 1;
                memcpy(num_b, trimmed, nl); num_b[nl] = 0;

                const char *rest = q + 2;
                while (*rest == ' ') rest++;
                /* Split headline at first Chinese period '。' if additional formulas follow on same line! */
                const char *cper = strstr(rest, "\xE3\x80\x82");
                if (cper && cper[3] != 0) {
                    char head[256];
                    size_t hl = (size_t)(cper - rest);
                    if (hl >= sizeof head) hl = sizeof head - 1;
                    memcpy(head, rest, hl); head[hl] = 0;
                    char head_nice[256];
                    mv_prettify_math_line(head, head_nice, sizeof head_nice);
                    cur = mv_push_block(st, SBL_STEP, num_b, head_nice);
                    const char *tail = cper + 3;
                    while (*tail == ' ') tail++;
                    if (*tail && cur) {
                        char tail_nice[1024];
                        mv_prettify_math_line(tail, tail_nice, sizeof tail_nice);
                        StepLineKind lk = mv_is_equation_line(tail) ? SLL_EQUATION : SLL_PROSE;
                        if (lk == SLL_EQUATION) {
                            size_t nl2 = strlen(tail_nice);
                            if (nl2 >= 3 && memcmp(tail_nice + nl2 - 3, "\xE3\x80\x82", 3) == 0) tail_nice[nl2 - 3] = 0;
                        }
                        sb_add_line(cur, lk, tail_nice, NULL, NULL);
                    }
                } else {
                    char head_nice[256];
                    mv_prettify_math_line(rest, head_nice, sizeof head_nice);
                    /* Strip trailing '。' from card headline for crisp visual hierarchy */
                    size_t hl = strlen(head_nice);
                    if (hl >= 3 && memcmp(head_nice + hl - 3, "\xE3\x80\x82", 3) == 0) head_nice[hl - 3] = 0;
                    cur = mv_push_block(st, SBL_STEP, num_b, head_nice);
                }
                continue;
            }
        }

        /* 6. Named Step / Algorithm Stage Headers */
        if (mv_starts_with(trimmed, "第 ") && (strstr(trimmed, " 步") || strstr(trimmed, " 层"))) {
            const char *q = trimmed + strlen("第 ");
            char num_b[16] = "1";
            int ni = 0;
            while (isdigit((unsigned char)*q) && ni < 10) num_b[ni++] = *q++;
            num_b[ni] = 0;
            const char *rest = strstr(q, "步");
            if (!rest) rest = strstr(q, "层");
            if (rest) { rest += 3; while (*rest == ' ') rest++; }
            else rest = trimmed;
            char head_nice[256];
            mv_prettify_math_line(rest, head_nice, sizeof head_nice);
            size_t hl = strlen(head_nice);
            if (hl >= 3 && memcmp(head_nice + hl - 3, "\xE3\x80\x82", 3) == 0) head_nice[hl - 3] = 0;
            cur = mv_push_block(st, SBL_STEP, num_b[0] ? num_b : "步", head_nice);
            continue;
        }
        if (mv_starts_with(trimmed, "完整 Risch") || mv_starts_with(trimmed, "代数函数域积分") ||
            mv_starts_with(trimmed, "在微分扩张层") || mv_starts_with(trimmed, "计算一阶偏导") ||
            mv_starts_with(trimmed, "继续寻找特殊函数") || mv_starts_with(trimmed, "配方  ") ||
            mv_starts_with(trimmed, "误差函数  ")) {
            const char *badge = mv_starts_with(trimmed, "完整 Risch") ? "微分塔"
                              : (mv_starts_with(trimmed, "在微分扩张层") ? "Risch 约化"
                              : (mv_starts_with(trimmed, "代数函数域") ? "代数域"
                              : (mv_starts_with(trimmed, "计算一阶偏导") ? "偏导"
                              : "特殊函数")));
            char head_nice[256];
            mv_prettify_math_line(trimmed, head_nice, sizeof head_nice);
            size_t hl = strlen(head_nice);
            if (hl >= 3 && memcmp(head_nice + hl - 3, "\xE3\x80\x82", 3) == 0) head_nice[hl - 3] = 0;
            cur = mv_push_block(st, SBL_STEP, badge, head_nice);
            continue;
        }

        /* Ensure we always have a block for orphan introductory lines */
        if (!cur) {
            cur = mv_push_block(st, SBL_STEP, "说明", "计算说明与过程");
        }

        /* 7. Attach Child Lines Smartly to Active Block */
        if (cur->kind == SBL_GOAL) {
            /* Upgrade definite integral Goal Card when "dx  [lo, hi]" follows "被积函数" */
            if (cur->hero && (mv_starts_with(trimmed, "dx") || mv_starts_with(trimmed, "dy") || mv_starts_with(trimmed, "dz"))) {
                const char *lb = strchr(trimmed, '[');
                const char *cm = lb ? strchr(lb, ',') : NULL;
                const char *rb = cm ? strchr(cm, ']') : NULL;
                if (lb && cm && rb) {
                    char lo_s[128] = {0}, hi_s[128] = {0};
                    size_t ll = (size_t)(cm - (lb + 1)); if (ll >= sizeof lo_s) ll = sizeof lo_s - 1;
                    memcpy(lo_s, lb + 1, ll); lo_s[ll] = 0;
                    const char *hs = cm + 1; while (*hs == ' ') hs++;
                    size_t hlen = (size_t)(rb - hs); if (hlen >= sizeof hi_s) hlen = sizeof hi_s - 1;
                    memcpy(hi_s, hs, hlen); hi_s[hlen] = 0;
                    MTree tmp_lo, tmp_hi; mtree_init(&tmp_lo); mtree_init(&tmp_hi);
                    int lo_nd = 0, hi_nd = 0;
                    if (mtree_parse(&tmp_lo, lo_s)) {
                        int b = cur->hero->count - 1;
                        for (int k = 1; k < tmp_lo.count; k++) { MNode nd = tmp_lo.nodes[k]; mtree_add_node(cur->hero, nd.kind, nd.a?nd.a+b:0, nd.b?nd.b+b:0, nd.c?nd.c+b:0, nd.text); }
                        lo_nd = tmp_lo.root + b;
                    }
                    if (mtree_parse(&tmp_hi, hi_s)) {
                        int b = cur->hero->count - 1;
                        for (int k = 1; k < tmp_hi.count; k++) { MNode nd = tmp_hi.nodes[k]; mtree_add_node(cur->hero, nd.kind, nd.a?nd.a+b:0, nd.b?nd.b+b:0, nd.c?nd.c+b:0, nd.text); }
                        hi_nd = tmp_hi.root + b;
                    }
                    mtree_free(&tmp_lo); mtree_free(&tmp_hi);
                    char vn[4] = { trimmed[1], 0 };
                    mtree_wrap_integral(cur->hero, cur->hero->root, vn, lo_nd, hi_nd, 0, 0);
                    continue;
                }
            }
            char nice[1024]; mv_prettify_math_line(trimmed, nice, sizeof nice);
            sb_add_line(cur, SLL_MUTED, nice, NULL, NULL);
            continue;
        }

        if (cur->kind == SBL_ANSWER) {
            if (strstr(trimmed, "精确有限根和")) {
                snprintf(cur->summary, sizeof cur->summary, "精确有限根和 · 代数恒等式核验通过");
                continue;
            }
            if (mv_starts_with(trimmed, "dy/dx = ") || mv_starts_with(trimmed, "dz/dx = ")) {
                MTree *mt = mv_try_parse_expr(trimmed + 8);
                if (mt && !cur->hero) { cur->hero = mt; continue; }
                if (mt) { mtree_free(mt); free(mt); }
            }
            char nice[1024]; mv_prettify_math_line(trimmed, nice, sizeof nice);
            sb_add_line(cur, cur->hero ? SLL_MUTED : SLL_PROSE, nice, NULL, NULL);
            continue;
        }

        if (cur->kind == SBL_NOTE) {
            char nice[1024]; mv_prettify_math_line(trimmed, nice, sizeof nice);
            sb_add_line(cur, SLL_MUTED, nice, NULL, NULL);
            continue;
        }

        /* Step Card Child Lines: 2D sub-result, equation strip, table row, caveat, or prose */
        if (mv_starts_with(trimmed, "第 ") && strstr(trimmed, " 阶结果 = ")) {
            const char *eq = strstr(trimmed, " = ");
            if (eq) {
                MTree *mt = mv_try_parse_expr(eq + 3);
                if (mt) {
                    char lbl[64];
                    size_t ll = (size_t)(eq - trimmed);
                    if (ll >= sizeof lbl) ll = sizeof lbl - 1;
                    memcpy(lbl, trimmed, ll); lbl[ll] = 0;
                    sb_add_line(cur, SLL_MATH2D, NULL, lbl, mt);
                    continue;
                }
            }
        }
        if (mv_is_table_row(line_buf, trimmed)) {
            sb_add_line(cur, SLL_CODE, trimmed, NULL, NULL);
            continue;
        }
        if (mv_starts_with(trimmed, "结果只用于") || mv_starts_with(trimmed, "Log 在无极点") ||
            mv_starts_with(trimmed, "结论仅在") || mv_starts_with(trimmed, "此验证未使用")) {
            char nice[1024]; mv_prettify_math_line(trimmed, nice, sizeof nice);
            sb_add_line(cur, SLL_MUTED, nice, NULL, NULL);
            continue;
        }
        {
            char nice[2048];
            mv_prettify_math_line(trimmed, nice, sizeof nice);
            StepLineKind lk = mv_is_equation_line(trimmed) ? SLL_EQUATION : SLL_PROSE;
            /* Merge comma-continued Chinese prose sentences onto previous prose bullet */
            if (lk == SLL_PROSE && cur->nlines > 0 && cur->lines[cur->nlines - 1].kind == SLL_PROSE &&
                cur->lines[cur->nlines - 1].text) {
                char *prev_t = cur->lines[cur->nlines - 1].text;
                size_t pl = strlen(prev_t);
                if (pl >= 3 && memcmp(prev_t + pl - 3, "\xEF\xBC\x8C", 3) == 0) {
                    size_t nl2 = strlen(nice);
                    char *merged = malloc(pl + nl2 + 1);
                    if (merged) {
                        memcpy(merged, prev_t, pl);
                        memcpy(merged + pl, nice, nl2 + 1);
                        free(prev_t);
                        cur->lines[cur->nlines - 1].text = merged;
                        continue;
                    }
                }
            }
            /* Remove trailing '。' on standalone equation callouts for clean textbook look */
            if (lk == SLL_EQUATION) {
                size_t nl = strlen(nice);
                if (nl >= 3 && memcmp(nice + nl - 3, "\xE3\x80\x82", 3) == 0) nice[nl - 3] = 0;
            }
            sb_add_line(cur, lk, nice, NULL, NULL);
        }
    }
}

static void mv_clone_tree(MTree *dst, const MTree *src) {
    memset(dst, 0, sizeof *dst);
    if (!src || src->count <= 0 || !src->nodes) return;
    dst->count = src->count;
    dst->cap = src->count;
    dst->root = src->root;
    dst->nodes = malloc((size_t)dst->count * sizeof(MNode));
    if (dst->nodes) memcpy(dst->nodes, src->nodes, (size_t)dst->count * sizeof(MNode));
    if (src->extra_count > 0 && src->extra) {
        dst->extra_count = src->extra_count;
        dst->extra_cap = src->extra_count;
        dst->extra = malloc((size_t)dst->extra_count * sizeof(int));
        if (dst->extra) memcpy(dst->extra, src->extra, (size_t)dst->extra_count * sizeof(int));
    }
}

static void mv_update_scrollbars(HWND win, MVState *st) {
    RECT rc; GetClientRect(win, &rc);
    int w = rc.right, h = rc.bottom;
    if (st->scroll_y > st->content_h - h) st->scroll_y = st->content_h - h;
    if (st->scroll_y < 0) st->scroll_y = 0;
    if (st->scroll_x > st->content_w - w) st->scroll_x = st->content_w - w;
    if (st->scroll_x < 0) st->scroll_x = 0;

    SCROLLINFO si = {sizeof si, SIF_RANGE | SIF_PAGE | SIF_POS, 0, 0, 0, 0, 0};
    si.nMax = st->content_h > h ? st->content_h : 0;
    si.nPage = (UINT)(h > 1 ? h : 1);
    si.nPos = st->scroll_y;
    SetScrollInfo(win, SB_VERT, &si, TRUE);

    si.nMax = st->content_w > w ? st->content_w : 0;
    si.nPage = (UINT)(w > 1 ? w : 1);
    si.nPos = st->scroll_x;
    SetScrollInfo(win, SB_HORZ, &si, TRUE);
}

static void mv_copy_u8(HWND win, const char *utf8) {
    if (!utf8 || !utf8[0]) return;
    wchar_t *ws = uid_to_wide(utf8, 1);
    if (!ws) return;
    size_t bytes = (wcslen(ws) + 1) * sizeof(wchar_t);
    HGLOBAL hg = GlobalAlloc(GMEM_MOVEABLE, bytes);
    if (hg) {
        void *p = GlobalLock(hg);
        if (p) { memcpy(p, ws, bytes); GlobalUnlock(hg); }
        if (OpenClipboard(win)) {
            EmptyClipboard();
            SetClipboardData(CF_UNICODETEXT, hg);
            CloseClipboard();
        } else GlobalFree(hg);
    }
    free(ws);
}

static float mv_measure_or_draw_tree(HDC dc, MVState *st, const MTree *t, int draw,
                                     float x, float y, float avail_w, float fpx, COLORREF col, float *used_w) {
    mv_ensure_mc(st, t->count + 2);
    MMeasureCache mc = { t, st->mc_boxes, st->mc_px, st->mc_cap };
    if (mc.px_tag && t->count <= mc.cap) memset(mc.px_tag, 0, (size_t)t->count * sizeof(int));
    active_mc = (mc.boxes && mc.px_tag) ? &mc : NULL;
    float h = render_wrapped_tree(dc, t, draw, x, y, avail_w, fpx, col, used_w);
    active_mc = NULL;
    return h;
}

/* ==================== Rich Card-Based Steps Document Painting ==================== */

static void mv_paint_steps(HDC dc, MVState *st, int W, int H) {
    const UITheme *th = uid_theme();
    float sc = (float)st->dpi / 96.0f;
    float zoom = (float)st->zoom_pct / 100.0f;

    int pad_x = (int)(16.0f * sc);
    int pad_y = (int)(14.0f * sc);
    int card_w = W - pad_x * 2;
    if (card_w < 220) card_w = 220;
    int card_gap = (int)(12.0f * sc);
    int cpad_x = (int)(16.0f * sc);
    int cpad_y = (int)(13.0f * sc);
    int line_gap = (int)(6.0f * sc * zoom);
    int item_gap = (int)(8.0f * sc);

    HFONT head_f  = get_math_font(14.5f * sc * zoom, 0, 1, 1);
    HFONT prose_f = get_math_font(13.5f * sc * zoom, 0, 0, 1);
    HFONT eq_f    = get_math_font(14.5f * sc * zoom, 0, 0, 0); /* Cambria math font! */
    HFONT code_f  = get_math_font(12.0f * sc * zoom, 0, 0, 2); /* Consolas monospace */
    HFONT muted_f = get_math_font(12.5f * sc * zoom, 0, 0, 1);
    HFONT badge_f = get_math_font(11.5f * sc,        0, 1, 1);
    HFONT num_f   = get_math_font(12.5f * sc,        0, 1, 1);
    float hero_px = 21.5f * sc * zoom;
    float sub_px  = 17.5f * sc * zoom;

    int y = pad_y - st->scroll_y;
    int total_w = W;

    if (st->nblocks == 0) {
        mv_layout_text(dc, muted_f, "当前计算模式下暂无分步推导说明。", pad_x, y + (int)(10.0f * sc), card_w, line_gap, ST_MUTED, 1);
        st->content_h = H;
        st->content_w = W;
        return;
    }

    for (int bi = 0; bi < st->nblocks; bi++) {
        StepBlock *b = &st->blocks[bi];
        SetRectEmpty(&b->toggle_rc);

        int is_num_badge = (b->kind == SBL_STEP && isdigit((unsigned char)b->badge[0]));
        int body_indent = is_num_badge ? (int)(32.0f * sc) : 0;
        int inner_w = card_w - cpad_x * 2;
        int text_w = inner_w - body_indent;
        if (text_w < 120) text_w = 120;

        /* --- Pass 1: Measure exact card height --- */
        int ch = cpad_y;
        int hdr_h = (int)(26.0f * sc);

        if (b->kind == SBL_VERIFY) {
            int sum_h = b->summary[0] ? mv_layout_text(dc, muted_f, b->summary, 0, 0, inner_w - (int)(110.0f * sc), (int)(3.0f * sc), ST_MUTED, 0) : 0;
            int top_h = hdr_h + (sum_h > 0 ? sum_h + (int)(5.0f * sc) : 0);
            ch += top_h;
            if (!b->collapsed && b->nlines > 0) {
                ch += (int)(10.0f * sc);
                for (int li = 0; li < b->nlines; li++) {
                    StepLine *sl = &b->lines[li];
                    if (sl->kind == SLL_CODE) {
                        ch += mv_layout_text(dc, code_f, sl->text, 0, 0, inner_w - (int)(14.0f * sc), (int)(3.0f * sc), ST_INK_SOFT, 0) + (int)(4.0f * sc);
                    } else if (sl->kind == SLL_EQUATION) {
                        ch += mv_layout_text(dc, eq_f, sl->text, 0, 0, inner_w - (int)(20.0f * sc), (int)(4.0f * sc), ST_INK, 0) + (int)(10.0f * sc);
                    } else {
                        ch += mv_layout_text(dc, prose_f, sl->text, 0, 0, inner_w, line_gap, ST_INK_SOFT, 0) + (int)(5.0f * sc);
                    }
                }
            }
            ch += cpad_y;
        } else if (b->kind == SBL_NOTE) {
            int bw = uid_measure_text(dc, b->badge, badge_f) + (int)(20.0f * sc);
            int nh = mv_layout_text(dc, prose_f, b->title, 0, 0, inner_w - bw - (int)(10.0f * sc), line_gap, ST_OK_FG, 0);
            if (nh < (int)(22.0f * sc)) nh = (int)(22.0f * sc);
            ch += nh;
            for (int li = 0; li < b->nlines; li++) {
                ch += (int)(5.0f * sc) + mv_layout_text(dc, muted_f, b->lines[li].text, 0, 0, inner_w, (int)(4.0f * sc), ST_MUTED, 0);
            }
            ch += cpad_y;
        } else {
            /* Header row height */
            int title_h = hdr_h;
            if (b->kind == SBL_STEP && b->title[0]) {
                int bw = is_num_badge ? (int)(32.0f * sc) : (uid_measure_text(dc, b->badge, badge_f) + (int)(28.0f * sc));
                int th_m = mv_layout_text(dc, head_f, b->title, 0, 0, inner_w - bw, (int)(4.0f * sc), ST_INK, 0);
                if (th_m + (int)(2.0f * sc) > title_h) title_h = th_m + (int)(2.0f * sc);
            }
            ch += title_h;

            /* Hero 2D math tree height (Goal or Final Answer) */
            if (b->hero) {
                float uw = 0;
                float hh = mv_measure_or_draw_tree(dc, st, b->hero, 0, 0, 0, (float)(inner_w - (int)(20.0f * sc)), hero_px, ST_INK, &uw);
                if ((int)uw + pad_x * 2 + cpad_x * 2 + (int)(24.0f * sc) > total_w)
                    total_w = (int)uw + pad_x * 2 + cpad_x * 2 + (int)(24.0f * sc);
                ch += (int)(10.0f * sc) + (int)hh + (int)(16.0f * sc);
            }

            /* Child lines height */
            if (b->nlines > 0) ch += (int)(8.0f * sc);
            for (int li = 0; li < b->nlines; li++) {
                StepLine *sl = &b->lines[li];
                if (sl->kind == SLL_MATH2D && sl->tree) {
                    float uw = 0;
                    float mh = mv_measure_or_draw_tree(dc, st, sl->tree, 0, 0, 0, (float)(text_w - (int)(24.0f * sc)), sub_px, ST_INK, &uw);
                    int lh_m = sl->label ? (int)(20.0f * sc) : 0;
                    ch += lh_m + (int)mh + (int)(18.0f * sc) + item_gap;
                } else if (sl->kind == SLL_EQUATION) {
                    int eh = mv_layout_text(dc, eq_f, sl->text, 0, 0, text_w - (int)(24.0f * sc), (int)(5.0f * sc), ST_INK, 0);
                    ch += eh + (int)(14.0f * sc) + item_gap;
                } else if (sl->kind == SLL_CODE) {
                    int eh = mv_layout_text(dc, code_f, sl->text, 0, 0, text_w - (int)(16.0f * sc), (int)(3.0f * sc), ST_INK_SOFT, 0);
                    ch += eh + (int)(6.0f * sc);
                } else if (sl->kind == SLL_MUTED) {
                    int mh = mv_layout_text(dc, muted_f, sl->text, 0, 0, text_w - (int)(12.0f * sc), (int)(4.0f * sc), ST_MUTED, 0);
                    ch += mh + (int)(6.0f * sc);
                } else {
                    int ph = mv_layout_text(dc, prose_f, sl->text, 0, 0, text_w - (int)(14.0f * sc), line_gap, ST_INK_SOFT, 0);
                    ch += ph + item_gap;
                }
            }
            if (b->nlines > 0) ch -= item_gap / 2;
            ch += cpad_y;
        }

        /* Save clickable toggle rect for collapsible verify headers */
        if (b->collapsible) {
            SetRect(&b->toggle_rc, pad_x, y, pad_x + card_w, y + (b->collapsed ? ch : (int)(52.0f * sc)));
        }

        /* --- Pass 2: Draw card only if intersecting viewport (fast culling!) --- */
        if (y + ch >= -20 && y <= H + 20) {
            float cx = (float)pad_x, cy = (float)y, cw = (float)card_w, cfh = (float)ch;
            float rad = 11.0f * sc;

            if (b->kind == SBL_GOAL) {
                uid_fill_round(dc, cx, cy, cw, cfh, rad, RGB_TO_ARGB(ST_CARD_SOFT));
                uid_stroke_round(dc, cx + 0.5f, cy + 0.5f, cw - 1.0f, cfh - 1.0f, rad, RGB_TO_ARGB(ST_BORDER), 1.0f);
                uid_fill_round(dc, cx, cy + 8.0f * sc, 3.5f * sc, cfh - 16.0f * sc, 2.0f, RGB_TO_ARGB(ST_ACCENT));
            } else if (b->kind == SBL_ANSWER) {
                unsigned int abg = b->is_warn ? RGB_ALPHA(ST_WARN_BG, 185) : RGB_ALPHA(ST_ACCENT_SOFT, 145);
                unsigned int abr = b->is_warn ? RGB_TO_ARGB(ST_WARN_FG) : RGB_TO_ARGB(ST_ACCENT);
                uid_fill_round(dc, cx, cy + 1.5f, cw, cfh, rad, th->shadow1);
                uid_fill_round(dc, cx, cy, cw, cfh, rad, abg);
                uid_stroke_round(dc, cx + 0.5f, cy + 0.5f, cw - 1.0f, cfh - 1.0f, rad, abr, 1.35f);
            } else if (b->kind == SBL_NOTE) {
                uid_fill_round(dc, cx, cy, cw, cfh, 9.0f * sc, RGB_TO_ARGB(ST_OK_BG));
                uid_stroke_round(dc, cx + 0.5f, cy + 0.5f, cw - 1.0f, cfh - 1.0f, 9.0f * sc, RGB_ALPHA(ST_OK_FG, 95), 1.0f);
            } else if (b->kind == SBL_VERIFY) {
                int hov = (st->hover_block == bi);
                uid_fill_round(dc, cx, cy, cw, cfh, rad, hov ? th->pill_hover_bg : RGB_TO_ARGB(ST_CARD_SOFT));
                uid_stroke_round(dc, cx + 0.5f, cy + 0.5f, cw - 1.0f, cfh - 1.0f, rad,
                                 hov ? RGB_TO_ARGB(ST_ACCENT) : RGB_TO_ARGB(ST_BORDER), 1.0f);
            } else {
                uid_fill_round(dc, cx, cy + 1.5f, cw, cfh, rad, th->shadow1);
                uid_fill_round(dc, cx, cy, cw, cfh, rad, RGB_TO_ARGB(ST_SURFACE));
                uid_stroke_round(dc, cx + 0.5f, cy + 0.5f, cw - 1.0f, cfh - 1.0f, rad, RGB_TO_ARGB(ST_BORDER), 1.0f);
            }

            int iy = y + cpad_y;
            int ix = pad_x + cpad_x;

            if (b->kind == SBL_NOTE) {
                int bh = (int)(22.0f * sc);
                int bw = uid_badge(dc, ix, iy, bh, ST_SURFACE, ST_OK_FG, b->badge, badge_f);
                int nh = mv_layout_text(dc, prose_f, b->title, ix + bw + (int)(10.0f * sc), iy + (int)(1.0f * sc),
                                        inner_w - bw - (int)(10.0f * sc), line_gap, ST_OK_FG, 1);
                iy += (nh > bh ? nh : bh);
                for (int li = 0; li < b->nlines; li++) {
                    iy += (int)(5.0f * sc);
                    iy += mv_layout_text(dc, muted_f, b->lines[li].text, ix, iy, inner_w, (int)(4.0f * sc), ST_MUTED, 1);
                }
            } else if (b->kind == SBL_VERIFY) {
                int bh = (int)(22.0f * sc);
                int bw = uid_badge(dc, ix, iy, bh, b->is_ok ? ST_OK_BG : ST_INFO_BG,
                                   b->is_ok ? ST_OK_FG : ST_INFO_FG, b->badge, badge_f);
                /* Toggle button pill on right */
                char tlbl[48];
                if (b->collapsed) snprintf(tlbl, sizeof tlbl, "展开详情 (%d 行) \xE2\x96\xBE", b->nlines);
                else snprintf(tlbl, sizeof tlbl, "收起详情 \xE2\x96\xB4");
                int tw = uid_measure_text(dc, tlbl, badge_f) + (int)(20.0f * sc);
                uid_badge(dc, pad_x + card_w - cpad_x - tw, iy, bh, ST_SURFACE, ST_ACCENT_DARK, tlbl, badge_f);
                uid_text(dc, ix + bw + (int)(10.0f * sc), iy - (int)(1.0f * sc),
                         inner_w - bw - tw - (int)(18.0f * sc), bh + (int)(2.0f * sc),
                         b->title, head_f, ST_INK, DT_LEFT | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS);
                iy += hdr_h;
                if (b->summary[0]) {
                    iy += mv_layout_text(dc, muted_f, b->summary, ix, iy + (int)(2.0f * sc),
                                         inner_w - (int)(20.0f * sc), (int)(3.0f * sc), ST_MUTED, 1) + (int)(5.0f * sc);
                }
                if (!b->collapsed && b->nlines > 0) {
                    uid_line(dc, (float)ix, (float)(iy + (int)(2.0f * sc)), (float)(ix + inner_w), (float)(iy + (int)(2.0f * sc)),
                             RGB_TO_ARGB(ST_BORDER), 1.0f);
                    iy += (int)(10.0f * sc);
                    for (int li = 0; li < b->nlines; li++) {
                        StepLine *sl = &b->lines[li];
                        if (sl->kind == SLL_CODE) {
                            int lh_c = mv_layout_text(dc, code_f, sl->text, ix + (int)(8.0f * sc), iy,
                                                      inner_w - (int)(14.0f * sc), (int)(3.0f * sc), ST_INK_SOFT, 1);
                            iy += lh_c + (int)(4.0f * sc);
                        } else if (sl->kind == SLL_EQUATION) {
                            int lh_e = mv_layout_text(dc, eq_f, sl->text, ix + (int)(12.0f * sc), iy + (int)(3.0f * sc),
                                                      inner_w - (int)(20.0f * sc), (int)(4.0f * sc), ST_INK, 1);
                            uid_fill_round(dc, (float)ix, (float)iy, 3.0f * sc, (float)(lh_e + (int)(6.0f * sc)), 1.5f, RGB_TO_ARGB(ST_ACCENT));
                            iy += lh_e + (int)(10.0f * sc);
                        } else {
                            int lh_p = mv_layout_text(dc, prose_f, sl->text, ix, iy, inner_w, line_gap, ST_INK_SOFT, 1);
                            iy += lh_p + (int)(5.0f * sc);
                        }
                    }
                }
            } else {
                /* SBL_GOAL / SBL_STEP / SBL_ANSWER Header */
                int bh = (int)(23.0f * sc);
                if (is_num_badge) {
                    float d = 23.0f * sc;
                    uid_fill_ellipse(dc, (float)ix, (float)iy, d, d, RGB_TO_ARGB(ST_ACCENT));
                    uid_text(dc, ix, iy, (int)d, (int)d, b->badge, num_f, RGB(255, 255, 255),
                             DT_CENTER | DT_VCENTER | DT_SINGLELINE);
                    int th_d = mv_layout_text(dc, head_f, b->title, ix + body_indent, iy + (int)(1.0f * sc),
                                              text_w, (int)(4.0f * sc), ST_INK, 1);
                    iy += (th_d + (int)(2.0f * sc) > hdr_h ? th_d + (int)(2.0f * sc) : hdr_h);
                } else {
                    COLORREF bbg = b->kind == SBL_ANSWER ? (b->is_warn ? ST_WARN_FG : ST_ACCENT)
                                 : (b->kind == SBL_GOAL ? ST_ACCENT_SOFT : ST_ACCENT_SOFT);
                    COLORREF bfg = b->kind == SBL_ANSWER ? RGB(255, 255, 255) : ST_ACCENT_DARK;
                    int bw = uid_badge(dc, ix, iy, bh, bbg, bfg, b->badge, badge_f);
                    if (b->kind == SBL_STEP) {
                        int th_d = mv_layout_text(dc, head_f, b->title, ix + bw + (int)(10.0f * sc), iy + (int)(1.0f * sc),
                                                  inner_w - bw - (int)(10.0f * sc), (int)(4.0f * sc), ST_INK, 1);
                        iy += (th_d + (int)(2.0f * sc) > hdr_h ? th_d + (int)(2.0f * sc) : hdr_h);
                    } else {
                        if (b->summary[0]) {
                            uid_badge(dc, ix + bw + (int)(8.0f * sc), iy, bh,
                                      b->is_warn ? ST_WARN_BG : ST_OK_BG,
                                      b->is_warn ? ST_WARN_FG : ST_OK_FG,
                                      b->summary, badge_f);
                        } else if (b->title[0]) {
                            uid_text(dc, ix + bw + (int)(10.0f * sc), iy, inner_w - bw - (int)(12.0f * sc), bh,
                                     b->title, muted_f, b->is_warn ? ST_WARN_FG : ST_MUTED,
                                     DT_LEFT | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS);
                        }
                        iy += hdr_h;
                    }
                }

                /* Hero 2D math tree (Goal or Final Answer) */
                if (b->hero) {
                    iy += (int)(8.0f * sc);
                    float uw = 0;
                    float avail = (float)(inner_w - (int)(20.0f * sc));
                    float mh = mv_measure_or_draw_tree(dc, st, b->hero, 0, 0, 0, avail, hero_px, ST_INK, &uw);
                    if (b->kind == SBL_ANSWER) {
                        uid_fill_round(dc, (float)ix, (float)iy, (float)inner_w, mh + 16.0f * sc, 9.0f * sc, RGB_TO_ARGB(ST_SURFACE));
                        uid_stroke_round(dc, (float)ix + 0.5f, (float)iy + 0.5f, (float)inner_w - 1.0f, mh + 16.0f * sc - 1.0f,
                                         9.0f * sc, RGB_ALPHA(ST_BORDER, 190), 1.0f);
                    }
                    mv_measure_or_draw_tree(dc, st, b->hero, 1, (float)(ix + (int)(10.0f * sc)),
                                            (float)(iy + (int)(8.0f * sc)), avail, hero_px, ST_INK, NULL);
                    iy += (int)mh + (int)(18.0f * sc);
                }

                /* Child lines */
                if (b->nlines > 0) iy += (int)(8.0f * sc);
                int lx = ix + body_indent;
                for (int li = 0; li < b->nlines; li++) {
                    StepLine *sl = &b->lines[li];
                    if (sl->kind == SLL_MATH2D && sl->tree) {
                        float avail = (float)(text_w - (int)(24.0f * sc));
                        float mh = mv_measure_or_draw_tree(dc, st, sl->tree, 0, 0, 0, avail, sub_px, ST_INK, NULL);
                        int lh_m = sl->label ? (int)(20.0f * sc) : 0;
                        float bh_box = (float)(lh_m + (int)mh + (int)(16.0f * sc));
                        uid_fill_round(dc, (float)lx, (float)iy, (float)text_w, bh_box, 8.0f * sc,
                                       RGB_TO_ARGB(b->kind == SBL_GOAL ? ST_SURFACE : ST_CARD_SOFT));
                        if (b->kind == SBL_GOAL) {
                            uid_stroke_round(dc, (float)lx + 0.5f, (float)iy + 0.5f, (float)text_w - 1.0f, bh_box - 1.0f,
                                             8.0f * sc, RGB_TO_ARGB(ST_BORDER), 1.0f);
                        }
                        uid_fill_round(dc, (float)lx, (float)iy + 5.0f * sc, 3.0f * sc, bh_box - 10.0f * sc, 1.5f, RGB_TO_ARGB(ST_ACCENT));
                        if (sl->label) {
                            uid_text(dc, lx + (int)(12.0f * sc), iy + (int)(4.0f * sc), text_w - (int)(18.0f * sc),
                                     (int)(18.0f * sc), sl->label, badge_f, ST_ACCENT_DARK, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
                        }
                        mv_measure_or_draw_tree(dc, st, sl->tree, 1, (float)(lx + (int)(12.0f * sc)),
                                                (float)(iy + lh_m + (int)(8.0f * sc)), avail, sub_px, ST_INK, NULL);
                        iy += (int)bh_box + item_gap;
                    } else if (sl->kind == SLL_EQUATION) {
                        int eh = mv_layout_text(dc, eq_f, sl->text, 0, 0, text_w - (int)(24.0f * sc), (int)(5.0f * sc), ST_INK, 0);
                        float box_h = (float)(eh + (int)(14.0f * sc));
                        uid_fill_round(dc, (float)lx, (float)iy, (float)text_w, box_h, 7.0f * sc, RGB_TO_ARGB(ST_CARD_SOFT));
                        uid_fill_round(dc, (float)lx, (float)iy + 4.0f * sc, 3.0f * sc, box_h - 8.0f * sc, 1.5f, RGB_TO_ARGB(ST_ACCENT));
                        mv_layout_text(dc, eq_f, sl->text, lx + (int)(13.0f * sc), iy + (int)(7.0f * sc),
                                       text_w - (int)(24.0f * sc), (int)(5.0f * sc), ST_INK, 1);
                        iy += (int)box_h + item_gap;
                    } else if (sl->kind == SLL_CODE) {
                        int eh = mv_layout_text(dc, code_f, sl->text, 0, 0, text_w - (int)(16.0f * sc), (int)(3.0f * sc), ST_INK_SOFT, 0);
                        uid_fill_round(dc, (float)lx, (float)iy, (float)text_w, (float)(eh + (int)(4.0f * sc)), 4.0f * sc, RGB_TO_ARGB(ST_CARD_SOFT));
                        mv_layout_text(dc, code_f, sl->text, lx + (int)(8.0f * sc), iy + (int)(2.0f * sc),
                                       text_w - (int)(16.0f * sc), (int)(3.0f * sc), ST_INK_SOFT, 1);
                        iy += eh + (int)(6.0f * sc);
                    } else if (sl->kind == SLL_MUTED) {
                        int mh = mv_layout_text(dc, muted_f, sl->text, lx + (int)(10.0f * sc), iy,
                                                text_w - (int)(12.0f * sc), (int)(4.0f * sc), ST_MUTED, 1);
                        uid_line(dc, (float)(lx + (int)(2.0f * sc)), (float)(iy + (int)(2.0f * sc)),
                                 (float)(lx + (int)(2.0f * sc)), (float)(iy + mh - (int)(2.0f * sc)),
                                 RGB_TO_ARGB(ST_BORDER_HI), 1.5f);
                        iy += mh + (int)(6.0f * sc);
                    } else {
                        /* Clean bullet dot + generous line-height prose */
                        float dr = 4.2f * sc;
                        uid_fill_ellipse(dc, (float)lx + 1.0f * sc, (float)iy + 7.5f * sc * zoom, dr, dr, RGB_ALPHA(ST_ACCENT, 180));
                        int ph = mv_layout_text(dc, prose_f, sl->text, lx + (int)(13.0f * sc), iy,
                                                text_w - (int)(14.0f * sc), line_gap, ST_INK_SOFT, 1);
                        iy += ph + item_gap;
                    }
                }
            }
        }

        y += ch + card_gap;
    }

    st->content_h = y + st->scroll_y + pad_y;
    st->content_w = total_w;
}

static void mv_fmt_stat_val(char *dst, size_t cap, int show_exact, int exact_avail,
                            const char *ex_str, int is_rat, double dv) {
    char dstr[48];
    snprintf(dstr, sizeof dstr, "%.7g", dv == 0.0 ? 0.0 : dv);
    if (!show_exact || !exact_avail || !ex_str || !ex_str[0]) {
        snprintf(dst, cap, "%s", dstr);
        return;
    }
    char nice[96];
    mv_prettify_math_line(ex_str, nice, sizeof nice);
    if (!is_rat) {
        /* Irrational (e.g. sqrt std dev): decimal primary + exact radical alongside */
        snprintf(dst, cap, "%.32s  (= %.64s)", dstr, nice);
    } else if (strchr(nice, '/')) {
        snprintf(dst, cap, "%.56s  (\xE2\x89\x88 %.32s)", nice, dstr);
    } else {
        snprintf(dst, cap, "%.96s", nice);
    }
}

static void mv_paint_stats(HDC dc, MVState *st, int W, int H) {
    (void)H;
    const StatsReport *sr = &st->stats_data;
    float sc = (float)st->dpi / 96.0f;
    float zoom = (float)st->zoom_pct / 100.0f;
    int pad = (int)(11.0f * sc);
    int max_w = W - pad * 2;
    if (max_w < 220) max_w = 220;
    int y = pad - st->scroll_y;

    HFONT kpi_lbl_f = get_math_font(11.0f * sc * zoom, 0, 1, 1);
    HFONT kpi_val_f = get_math_font(17.5f * sc * zoom, 0, 1, 0);
    HFONT kpi_sub_f = get_math_font(10.5f * sc * zoom, 0, 0, 1);
    HFONT sec_hdr_f = get_math_font(12.5f * sc * zoom, 0, 1, 1);
    HFONT row_lbl_f = get_math_font(12.0f * sc * zoom, 0, 0, 1);
    HFONT row_val_f = get_math_font(12.5f * sc * zoom, 0, 1, 0);

    int dark = uid_is_dark();
    unsigned int acc_cols[4] = {
        ARGB_MK(255, 13, 148, 136), /* teal: n */
        ARGB_MK(255, 79, 70, 229),  /* indigo: mean */
        ARGB_MK(255, 16, 185, 129), /* emerald: median */
        ARGB_MK(255, 217, 119, 6)   /* amber: std dev */
    };
    if (dark) {
        acc_cols[0] = ARGB_MK(255, 45, 212, 191);
        acc_cols[1] = ARGB_MK(255, 129, 140, 248);
        acc_cols[2] = ARGB_MK(255, 52, 211, 153);
        acc_cols[3] = ARGB_MK(255, 251, 191, 36);
    }

    /* 1. Top 4 KPI Highlight Cards */
    const char *kpi_titles[4] = {
        "\xE6\xA0\xB7\xE6\x9C\xAC\xE9\x87\x8F  n",
        "\xE5\x9D\x87\xE5\x80\xBC  x\xCC\x84",
        "\xE4\xB8\xAD\xE4\xBD\x8D\xE6\x95\xB0  M",
        "\xE6\xA0\xB7\xE6\x9C\xAC\xE6\xA0\x87\xE5\x87\x86\xE5\xB7\xAE  s"
    };
    char kpi_vals[4][96], kpi_subs[4][96];
    int use_ex = st->stats_exact && sr->exact_avail;

    snprintf(kpi_vals[0], sizeof kpi_vals[0], "%d", sr->n);
    snprintf(kpi_subs[0], sizeof kpi_subs[0], use_ex ? "\xE7\xB2\xBE\xE7\xA1\xAE\xE6\x9C\x89\xE7\x90\x86\xE6\xA8\xA1\xE5\xBC\x8F" : "\xE5\x8D\x81\xE8\xBF\x9B\xE5\x88\xB6\xE8\xBF\x91\xE4\xBC\xBC\xE6\xA8\xA1\xE5\xBC\x8F");

    if (use_ex && sr->ex_mean[0]) {
        mv_prettify_math_line(sr->ex_mean, kpi_vals[1], sizeof kpi_vals[1]);
        if (strchr(kpi_vals[1], '/')) snprintf(kpi_subs[1], sizeof kpi_subs[1], "\xE2\x89\x88 %.6g", sr->mean);
        else snprintf(kpi_subs[1], sizeof kpi_subs[1], "\xE6\x80\xBB\xE5\x92\x8C \xCE\xA3 = %s", sr->ex_sum[0] ? sr->ex_sum : "");
    } else {
        snprintf(kpi_vals[1], sizeof kpi_vals[1], "%.6g", sr->mean == 0.0 ? 0.0 : sr->mean);
        snprintf(kpi_subs[1], sizeof kpi_subs[1], "\xE6\x80\xBB\xE5\x92\x8C \xCE\xA3 = %.6g", sr->sum == 0.0 ? 0.0 : sr->sum);
    }

    if (use_ex && sr->ex_med[0]) {
        mv_prettify_math_line(sr->ex_med, kpi_vals[2], sizeof kpi_vals[2]);
        if (strchr(kpi_vals[2], '/')) snprintf(kpi_subs[2], sizeof kpi_subs[2], "\xE2\x89\x88 %.6g  \xC2\xB7  IQR %s", sr->median, sr->ex_iqr);
        else snprintf(kpi_subs[2], sizeof kpi_subs[2], "IQR = %s", sr->ex_iqr[0] ? sr->ex_iqr : "");
    } else {
        snprintf(kpi_vals[2], sizeof kpi_vals[2], "%.6g", sr->median == 0.0 ? 0.0 : sr->median);
        snprintf(kpi_subs[2], sizeof kpi_subs[2], "IQR = %.5g", sr->iqr == 0.0 ? 0.0 : sr->iqr);
    }

    if (sr->n > 1) {
        if (use_ex && sr->sstd_rat && sr->ex_sstd[0]) {
            mv_prettify_math_line(sr->ex_sstd, kpi_vals[3], sizeof kpi_vals[3]);
            snprintf(kpi_subs[3], sizeof kpi_subs[3], "\xE6\x80\xBB\xE4\xBD\x93 \xCF\x83 = %.5g", sr->pop_std);
        } else {
            snprintf(kpi_vals[3], sizeof kpi_vals[3], "%.6g", sr->samp_std == 0.0 ? 0.0 : sr->samp_std);
            if (use_ex && sr->ex_sstd[0]) {
                char rad[80];
                mv_prettify_math_line(sr->ex_sstd, rad, sizeof rad);
                snprintf(kpi_subs[3], sizeof kpi_subs[3], "\xE7\xB2\xBE\xE7\xA1\xAE %s", rad);
            } else {
                snprintf(kpi_subs[3], sizeof kpi_subs[3], "\xE6\x80\xBB\xE4\xBD\x93 \xCF\x83 = %.5g", sr->pop_std);
            }
        }
    } else {
        strcpy(kpi_vals[3], "\xE2\x80\x94");
        strcpy(kpi_subs[3], "\xE9\x9C\x80 n \xE2\x89\xA5 2");
    }

    int kpi_gap = (int)(8.0f * sc);
    int kpi_cols = (max_w >= (int)(430.0f * sc)) ? 4 : 2;
    int kpi_w = (max_w - kpi_gap * (kpi_cols - 1)) / kpi_cols;
    int kpi_h = (int)(62.0f * sc * zoom);
    for (int i = 0; i < 4; i++) {
        int r = i / kpi_cols, c = i % kpi_cols;
        int kx = pad + c * (kpi_w + kpi_gap);
        int ky = y + r * (kpi_h + kpi_gap);
        int kw = (c == kpi_cols - 1) ? (pad + max_w - kx) : kpi_w;
        uid_fill_round(dc, (float)kx, (float)ky, (float)kw, (float)kpi_h, 9.0f * sc, RGB_TO_ARGB(ST_CARD_SOFT));
        uid_stroke_round(dc, (float)kx + 0.5f, (float)ky + 0.5f, (float)kw - 1.0f, (float)kpi_h - 1.0f, 9.0f * sc, RGB_TO_ARGB(ST_BORDER), 1.0f);
        /* Left accent stripe */
        uid_fill_round(dc, (float)kx + 3.0f * sc, (float)ky + 8.0f * sc, 3.0f * sc, (float)kpi_h - 16.0f * sc, 1.5f * sc, acc_cols[i]);
        int tx = kx + (int)(12.0f * sc);
        int tw = kw - (int)(16.0f * sc);
        uid_text(dc, tx, ky + (int)(5.0f * sc), tw, (int)(15.0f * sc * zoom), kpi_titles[i], kpi_lbl_f, ST_MUTED, DT_LEFT | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS);
        HFONT vf = (strlen(kpi_vals[i]) > 9) ? sec_hdr_f : kpi_val_f;
        uid_text(dc, tx, ky + (int)(20.0f * sc * zoom), tw, (int)(24.0f * sc * zoom), kpi_vals[i], vf, ST_INK, DT_LEFT | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS);
        uid_text(dc, tx, ky + kpi_h - (int)(17.0f * sc * zoom), tw, (int)(14.0f * sc * zoom), kpi_subs[i], kpi_sub_f, ST_MUTED, DT_LEFT | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS);
    }
    int kpi_rows = (4 + kpi_cols - 1) / kpi_cols;
    y += kpi_rows * kpi_h + (kpi_rows - 1) * kpi_gap + (int)(9.0f * sc);

    /* 2. Two-Column Structured Metrics Grid */
    typedef struct { const char *k; char v[112]; } StatRow;
    StatRow left_rows[7], right_rows[7];

    left_rows[0].k = "\xE6\x9C\x80\xE5\xB0\x8F\xE5\x80\xBC  Min";
    mv_fmt_stat_val(left_rows[0].v, sizeof left_rows[0].v, st->stats_exact, sr->exact_avail, sr->ex_min, 1, sr->min_v);
    left_rows[1].k = "\xE4\xB8\x8B\xE5\x9B\x9B\xE5\x88\x86\xE4\xBD\x8D  Q\xE2\x82\x81";
    mv_fmt_stat_val(left_rows[1].v, sizeof left_rows[1].v, st->stats_exact, sr->exact_avail, sr->ex_q1, 1, sr->q1);
    left_rows[2].k = "\xE4\xB8\xAD\xE4\xBD\x8D\xE6\x95\xB0  Q\xE2\x82\x82";
    mv_fmt_stat_val(left_rows[2].v, sizeof left_rows[2].v, st->stats_exact, sr->exact_avail, sr->ex_med, 1, sr->median);
    left_rows[3].k = "\xE4\xB8\x8A\xE5\x9B\x9B\xE5\x88\x86\xE4\xBD\x8D  Q\xE2\x82\x83";
    mv_fmt_stat_val(left_rows[3].v, sizeof left_rows[3].v, st->stats_exact, sr->exact_avail, sr->ex_q3, 1, sr->q3);
    left_rows[4].k = "\xE6\x9C\x80\xE5\xA4\xA7\xE5\x80\xBC  Max";
    mv_fmt_stat_val(left_rows[4].v, sizeof left_rows[4].v, st->stats_exact, sr->exact_avail, sr->ex_max, 1, sr->max_v);
    left_rows[5].k = "\xE6\x9E\x81\xE5\xB7\xAE  R";
    mv_fmt_stat_val(left_rows[5].v, sizeof left_rows[5].v, st->stats_exact, sr->exact_avail, sr->ex_range, 1, sr->range);
    left_rows[6].k = "\xE5\x9B\x9B\xE5\x88\x86\xE4\xBD\x8D\xE8\xB7\x9D  IQR";
    mv_fmt_stat_val(left_rows[6].v, sizeof left_rows[6].v, st->stats_exact, sr->exact_avail, sr->ex_iqr, 1, sr->iqr);

    right_rows[0].k = "\xE6\xA0\xB7\xE6\x9C\xAC\xE6\x80\xBB\xE5\x92\x8C  \xCE\xA3x";
    mv_fmt_stat_val(right_rows[0].v, sizeof right_rows[0].v, st->stats_exact, sr->exact_avail, sr->ex_sum, 1, sr->sum);
    right_rows[1].k = "\xE6\x80\xBB\xE4\xBD\x93\xE6\x96\xB9\xE5\xB7\xAE  \xCF\x83\xC2\xB2";
    mv_fmt_stat_val(right_rows[1].v, sizeof right_rows[1].v, st->stats_exact, sr->exact_avail, sr->ex_pvar, 1, sr->pop_var);
    right_rows[2].k = "\xE6\x80\xBB\xE4\xBD\x93\xE6\xA0\x87\xE5\x87\x86\xE5\xB7\xAE  \xCF\x83";
    mv_fmt_stat_val(right_rows[2].v, sizeof right_rows[2].v, st->stats_exact, sr->exact_avail, sr->ex_pstd, sr->pstd_rat, sr->pop_std);
    right_rows[3].k = "\xE6\xA0\xB7\xE6\x9C\xAC\xE6\x96\xB9\xE5\xB7\xAE  s\xC2\xB2";
    if (sr->n > 1) mv_fmt_stat_val(right_rows[3].v, sizeof right_rows[3].v, st->stats_exact, sr->exact_avail, sr->ex_svar, 1, sr->samp_var);
    else strcpy(right_rows[3].v, "\xE2\x80\x94");
    right_rows[4].k = "\xE6\xA0\xB7\xE6\x9C\xAC\xE6\xA0\x87\xE5\x87\x86\xE5\xB7\xAE  s";
    if (sr->n > 1) mv_fmt_stat_val(right_rows[4].v, sizeof right_rows[4].v, st->stats_exact, sr->exact_avail, sr->ex_sstd, sr->sstd_rat, sr->samp_std);
    else strcpy(right_rows[4].v, "\xE2\x80\x94");
    right_rows[5].k = "\xE5\x8F\x98\xE5\xBC\x82\xE7\xB3\xBB\xE6\x95\xB0  CV";
    if (sr->n > 1 && isfinite(sr->cv)) snprintf(right_rows[5].v, sizeof right_rows[5].v, "%.4g%%", sr->cv * 100.0);
    else strcpy(right_rows[5].v, "\xE2\x80\x94");
    right_rows[6].k = "\xE6\xA0\xB7\xE6\x9C\xAC\xE5\x81\x8F\xE5\xBA\xA6  g\xE2\x82\x81";
    if (sr->n >= 3 && isfinite(sr->skew)) {
        const char *tag = sr->skew > 0.25 ? "\xE5\x8F\xB3\xE5\x81\x8F" : (sr->skew < -0.25 ? "\xE5\xB7\xA6\xE5\x81\x8F" : "\xE8\xBF\x91\xE4\xBC\xBC\xE5\xAF\xB9\xE7\xA7\xB0");
        snprintf(right_rows[6].v, sizeof right_rows[6].v, "%.4g  (%s)", sr->skew == 0.0 ? 0.0 : sr->skew, tag);
    } else strcpy(right_rows[6].v, "\xE2\x80\x94");

    int two_col = (max_w >= (int)(470.0f * sc));
    int cgap = (int)(9.0f * sc);
    int cw = two_col ? (max_w - cgap) / 2 : max_w;
    int row_h = (int)(22.0f * sc * zoom);
    int hdr_h = (int)(26.0f * sc * zoom);
    int card_h = hdr_h + 7 * row_h + (int)(8.0f * sc);

    const char *card_titles[2] = {
        "\xE4\xBD\x8D\xE7\xBD\xAE\xE4\xB8\x8E\xE4\xBA\x94\xE6\x95\xB0\xE6\xA6\x82\xE6\x8B\xAC",
        "\xE7\xA6\xBB\xE6\x95\xA3\xE7\xA8\x8B\xE5\xBA\xA6\xE4\xB8\x8E\xE5\x88\x86\xE5\xB8\x83\xE5\xBD\xA2\xE6\x80\x81"
    };
    const StatRow *cards[2] = { left_rows, right_rows };

    for (int ci = 0; ci < 2; ci++) {
        int cx = two_col ? (pad + ci * (cw + cgap)) : pad;
        int cy = two_col ? y : (y + ci * (card_h + cgap));
        int w_use = (two_col && ci == 1) ? (pad + max_w - cx) : cw;
        uid_fill_round(dc, (float)cx, (float)cy, (float)w_use, (float)card_h, 9.0f * sc, RGB_TO_ARGB(ST_CARD_SOFT));
        uid_stroke_round(dc, (float)cx + 0.5f, (float)cy + 0.5f, (float)w_use - 1.0f, (float)card_h - 1.0f, 9.0f * sc, RGB_TO_ARGB(ST_BORDER), 1.0f);
        uid_text(dc, cx + (int)(12.0f * sc), cy + (int)(4.0f * sc), w_use - (int)(24.0f * sc), hdr_h - (int)(4.0f * sc),
                 card_titles[ci], sec_hdr_f, ST_ACCENT_DARK, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
        uid_line(dc, (float)(cx + (int)(10.0f * sc)), (float)(cy + hdr_h),
                 (float)(cx + w_use - (int)(10.0f * sc)), (float)(cy + hdr_h), RGB_TO_ARGB(ST_BORDER), 1.0f);

        int kw_lbl = (int)(116.0f * sc);
        if (kw_lbl > w_use * 45 / 100) kw_lbl = w_use * 45 / 100;
        for (int r = 0; r < 7; r++) {
            int ry = cy + hdr_h + (int)(4.0f * sc) + r * row_h;
            if (r % 2 == 0) {
                uid_fill_round(dc, (float)(cx + (int)(6.0f * sc)), (float)ry, (float)(w_use - (int)(12.0f * sc)), (float)row_h,
                               5.0f * sc, RGB_ALPHA(ST_SURFACE, dark ? 120 : 190));
            }
            uid_text(dc, cx + (int)(12.0f * sc), ry, kw_lbl - (int)(6.0f * sc), row_h,
                     cards[ci][r].k, row_lbl_f, ST_MUTED, DT_LEFT | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS);
            uid_text(dc, cx + kw_lbl + (int)(6.0f * sc), ry, w_use - kw_lbl - (int)(18.0f * sc), row_h,
                     cards[ci][r].v, row_val_f, ST_INK, DT_RIGHT | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS);
        }
    }

    y += two_col ? card_h : (card_h * 2 + cgap);
    st->content_h = y + st->scroll_y + pad;
    st->content_w = W;
}

static void mv_paint_content(HWND win, HDC dc, MVState *st, int W, int H) {
    (void)win;
    float sc = (float)st->dpi / 96.0f;
    float zoom = (float)st->zoom_pct / 100.0f;
    int pad = (int)(18.0f * sc);
    float math_px = 25.0f * sc * zoom;
    HFONT badge_f = get_math_font(12.5f * sc, 0, 1, 1);
    HFONT note_f = get_math_font(14.0f * sc * zoom, 0, 0, 1);
    HFONT title_f = get_math_font(15.0f * sc * zoom, 0, 1, 1);

    RECT bg = {0, 0, W, H};
    HBRUSH wb = CreateSolidBrush(ST_CARD);
    FillRect(dc, &bg, wb);
    DeleteObject(wb);

    uid_begin(dc);

    if (st->is_steps_mode) {
        mv_paint_steps(dc, st, W, H);
        uid_end();
        return;
    }

    if (st->is_stats_mode && st->stats_data.valid) {
        mv_paint_stats(dc, st, W, H);
        uid_end();
        return;
    }

    int y = pad - st->scroll_y;
    int max_w = W - pad * 2;
    if (max_w < 120) max_w = 120;
    int total_w = W;

    if (st->is_text_mode) {
        if (st->title[0]) {
            uid_text(dc, pad, y, max_w, (int)(26.0f * sc), st->title, title_f,
                     st->is_error ? ST_WARN_FG : ST_ACCENT_DARK, DT_LEFT | DT_SINGLELINE);
            y += (int)(32.0f * sc);
        }
        if (st->notes && st->notes[0]) {
            int lgap = (int)(7.0f * sc * zoom);
            if (st->is_error) {
                int th = mv_layout_text(dc, note_f, st->notes, pad + (int)(12.0f * sc), y + (int)(10.0f * sc),
                                        max_w - (int)(24.0f * sc), lgap, ST_WARN_FG, 0);
                uid_fill_round(dc, (float)pad, (float)y, (float)max_w, (float)(th + (int)(20.0f * sc)), 9.0f * sc, RGB_TO_ARGB(ST_WARN_BG));
                uid_stroke_round(dc, (float)pad + 0.5f, (float)y + 0.5f, (float)max_w - 1.0f, (float)(th + (int)(20.0f * sc)) - 1.0f,
                                 9.0f * sc, RGB_ALPHA(ST_WARN_FG, 110), 1.0f);
                mv_layout_text(dc, note_f, st->notes, pad + (int)(12.0f * sc), y + (int)(10.0f * sc),
                               max_w - (int)(24.0f * sc), lgap, ST_WARN_FG, 1);
                y += th + (int)(28.0f * sc);
            } else {
                /* Render clean structured lines with inline math prettification & generous spacing */
                const char *p = st->notes;
                int row = 0;
                while (*p) {
                    const char *eol = strchr(p, '\n');
                    size_t len = eol ? (size_t)(eol - p) : strlen(p);
                    while (len > 0 && p[len - 1] == '\r') len--;
                    char raw_l[1024];
                    if (len >= sizeof raw_l) len = sizeof raw_l - 1;
                    memcpy(raw_l, p, len); raw_l[len] = 0;
                    p = eol ? eol + 1 : p + strlen(p);
                    if (!raw_l[0]) { y += (int)(8.0f * sc); continue; }
                    char nice[1536];
                    mv_prettify_math_line(raw_l, nice, sizeof nice);
                    char *eq = strstr(nice, " = ");
                    if (eq && (eq - nice) < 40) {
                        char kbuf[128];
                        size_t kl = (size_t)(eq - nice);
                        if (kl >= sizeof kbuf) kl = sizeof kbuf - 1;
                        memcpy(kbuf, nice, kl); kbuf[kl] = 0;
                        int row_h = (int)(30.0f * sc * zoom);
                        if (row % 2 == 0) {
                            uid_fill_round(dc, (float)pad, (float)y, (float)max_w, (float)row_h, 6.0f * sc, RGB_TO_ARGB(ST_CARD_SOFT));
                        }
                        int kw = (int)(165.0f * sc);
                        if (kw > max_w / 2) kw = max_w / 2;
                        uid_text(dc, pad + (int)(12.0f * sc), y, kw - (int)(12.0f * sc), row_h, kbuf, note_f, ST_MUTED,
                                 DT_LEFT | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS);
                        HFONT vf = get_math_font(14.5f * sc * zoom, 0, 0, 0);
                        uid_text(dc, pad + kw + (int)(8.0f * sc), y, max_w - kw - (int)(18.0f * sc), row_h, eq + 3, vf, ST_INK,
                                 DT_LEFT | DT_VCENTER | DT_SINGLELINE | DT_END_ELLIPSIS);
                        y += row_h + (int)(2.0f * sc);
                        row++;
                    } else {
                        int th = mv_layout_text(dc, note_f, nice, pad + (int)(4.0f * sc), y, max_w - (int)(8.0f * sc), lgap, ST_INK_SOFT, 1);
                        y += th + (int)(8.0f * sc);
                        row = 0;
                    }
                }
            }
        }
        st->content_h = y + st->scroll_y + pad;
        st->content_w = W;
        uid_end();
        return;
    }

    /* 1. Optional status pill badge + optional zoom indicator */
    if (st->badge_kind != MV_BADGE_NONE && st->badge_text[0]) {
        COLORREF bbg = ST_OK_BG, bfg = ST_OK_FG;
        if (st->badge_kind == MV_BADGE_WARN) { bbg = ST_WARN_BG; bfg = ST_WARN_FG; }
        else if (st->badge_kind == MV_BADGE_INFO) { bbg = ST_INFO_BG; bfg = ST_INFO_FG; }
        int bh = (int)(26.0f * sc);
        int bw = uid_badge(dc, pad, y, bh, bbg, bfg, st->badge_text, badge_f);
        if (st->zoom_pct != 100) {
            char zt[32];
            snprintf(zt, sizeof zt, "缩放 %d%%", st->zoom_pct);
            uid_badge(dc, pad + bw + (int)(8.0f * sc), y, bh, ST_CARD_SOFT, ST_MUTED, zt, badge_f);
        }
        y += bh + (int)(13.0f * sc);
    }

    /* 2. Render 2D math trees inside a serene math showcase well */
    if (st->ntrees > 0) {
        float well_pad_x = 22.0f * sc, well_pad_y = 18.0f * sc;
        float avail_w = (float)max_w - well_pad_x * 2.0f;
        if (avail_w < 100.0f) avail_w = 100.0f;
        float fpx = st->ntrees > 1 ? 19.5f * sc * zoom : math_px;

        int max_cnt = 0;
        for (int i = 0; i < st->ntrees; i++) if (st->trees[i].count > max_cnt) max_cnt = st->trees[i].count;
        mv_ensure_mc(st, max_cnt + 2);

        float sum_h = 0, max_tw = 0;
        for (int i = 0; i < st->ntrees; i++) {
            float uw = 0;
            float th = mv_measure_or_draw_tree(dc, st, &st->trees[i], 0, 0, 0, avail_w, fpx, ST_INK, &uw);
            sum_h += th + (i + 1 < st->ntrees ? 14.0f * sc : 0);
            if (uw > max_tw) max_tw = uw;
        }
        float well_w = maxf((float)max_w, max_tw + well_pad_x * 2.0f);
        float well_h = sum_h + well_pad_y * 2.0f;
        if ((int)well_w + pad * 2 > total_w) total_w = (int)well_w + pad * 2;

        if (st->badge_kind == MV_BADGE_NONE && !st->has_prob_gauge && (!st->notes || !st->notes[0]) &&
            st->scroll_y == 0 && well_h + pad * 2 < (float)H) {
            y = (int)(((float)H - well_h) * 0.45f);
            if (y < pad) y = pad;
        }

        uid_fill_round(dc, (float)(pad - st->scroll_x), (float)y, well_w, well_h, 11.0f * sc,
                       RGB_TO_ARGB(ST_CARD_SOFT));
        uid_stroke_round(dc, (float)(pad - st->scroll_x) + 0.5f, (float)y + 0.5f, well_w - 1.0f, well_h - 1.0f,
                         11.0f * sc, RGB_TO_ARGB(ST_BORDER), 1.0f);

        float ty = (float)y + well_pad_y;
        for (int i = 0; i < st->ntrees; i++) {
            float uw = 0;
            float th = mv_measure_or_draw_tree(dc, st, &st->trees[i], 1,
                                               (float)(pad - st->scroll_x) + well_pad_x, ty,
                                               avail_w, fpx, ST_INK, &uw);
            ty += th + 14.0f * sc;
        }
        if (st->zoom_pct != 100 && st->badge_kind == MV_BADGE_NONE) {
            char zt[32];
            snprintf(zt, sizeof zt, "%d%%", st->zoom_pct);
            int zb_h = (int)(20.0f * sc);
            int zb_w = uid_measure_text(dc, zt, badge_f) + zb_h;
            uid_badge(dc, W - pad - zb_w, (int)(10.0f * sc), zb_h, ST_CARD_SOFT, ST_MUTED, zt, badge_f);
        }
        y += (int)well_h + (int)(14.0f * sc);
    }

    /* 2b. Optional Visual Probability Gauge Card ([0, 1]) */
    if (st->has_prob_gauge && st->prob_val >= 0.0 && st->prob_val <= 1.0) {
        double pv = st->prob_val;
        double qv = 1.0 - pv;
        if (qv < 0.0) qv = 0.0;
        int gh = (int)(66.0f * sc);
        uid_fill_round(dc, (float)pad, (float)y, (float)max_w, (float)gh, 10.0f * sc, RGB_TO_ARGB(ST_CARD_SOFT));
        uid_stroke_round(dc, (float)pad + 0.5f, (float)y + 0.5f, (float)max_w - 1.0f, (float)gh - 1.0f, 10.0f * sc, RGB_TO_ARGB(ST_BORDER), 1.0f);

        int gx = pad + (int)(16.0f * sc);
        int gw = max_w - (int)(32.0f * sc);
        HFONT g_bold = get_math_font(12.5f * sc, 0, 1, 1);
        HFONT g_tiny = get_math_font(11.0f * sc, 0, 0, 1);

        /* Dot + P% on left, 1-P% on right */
        uid_fill_ellipse(dc, (float)gx, (float)(y + (int)(14.0f * sc)), 8.0f * sc, 8.0f * sc, RGB_TO_ARGB(ST_ACCENT));
        char plbl[96], qlbl[96];
        snprintf(plbl, sizeof plbl, "\xE5\x8F\x91\xE7\x94\x9F\xE6\xA6\x82\xE7\x8E\x87  P = %.4f%%", pv * 100.0);
        snprintf(qlbl, sizeof qlbl, "\xE4\xBA\x92\xE8\xA1\xA5\xE6\xA6\x82\xE7\x8E\x87  1 \xE2\x88\x92 P = %.4f%%", qv * 100.0);
        uid_text(dc, gx + (int)(13.0f * sc), y + (int)(9.0f * sc), gw / 2, (int)(18.0f * sc), plbl, g_bold, ST_ACCENT_DARK, DT_LEFT | DT_VCENTER | DT_SINGLELINE);
        uid_text(dc, gx + gw / 2, y + (int)(9.0f * sc), gw - gw / 2, (int)(18.0f * sc), qlbl, g_tiny, ST_MUTED, DT_RIGHT | DT_VCENTER | DT_SINGLELINE);

        /* Progress Track + Gradient Fill */
        float bar_y = (float)(y + (int)(34.0f * sc));
        float bar_h = 10.0f * sc;
        uid_fill_round(dc, (float)gx, bar_y, (float)gw, bar_h, bar_h * 0.5f, RGB_TO_ARGB(ST_TRACK));
        float fill_w = (float)(pv * (double)gw);
        if (pv > 0.0 && fill_w < 7.0f * sc) fill_w = 7.0f * sc;
        if (fill_w > (float)gw) fill_w = (float)gw;
        if (fill_w > 0.5f) {
            unsigned int c1 = uid_is_dark() ? ARGB_MK(255, 45, 212, 191) : ARGB_MK(255, 20, 184, 166);
            unsigned int c2 = uid_is_dark() ? ARGB_MK(255, 13, 148, 136) : ARGB_MK(255, 15, 118, 110);
            uid_fill_grad_round(dc, (float)gx, bar_y, fill_w, bar_h, bar_h * 0.5f, c1, c2, 0);
        }
        /* Subtle scale ticks 0% · 50% · 100% */
        int ty_t = y + (int)(47.0f * sc);
        uid_text(dc, gx, ty_t, (int)(40.0f * sc), (int)(14.0f * sc), "0%", g_tiny, ST_MUTED, DT_LEFT | DT_SINGLELINE);
        uid_text(dc, gx + gw / 2 - (int)(20.0f * sc), ty_t, (int)(40.0f * sc), (int)(14.0f * sc), "50%", g_tiny, ST_MUTED, DT_CENTER | DT_SINGLELINE);
        uid_text(dc, gx + gw - (int)(44.0f * sc), ty_t, (int)(44.0f * sc), (int)(14.0f * sc), "100%", g_tiny, ST_MUTED, DT_RIGHT | DT_SINGLELINE);

        y += gh + (int)(12.0f * sc);
    }

    /* 3. Clean explanatory notes below the 2D formula */
    if (st->notes && st->notes[0]) {
        char nice[4096];
        mv_prettify_math_line(st->notes, nice, sizeof nice);
        int th = mv_layout_text(dc, note_f, nice, pad, y, max_w, (int)(6.0f * sc), ST_MUTED, 1);
        y += th + (int)(8.0f * sc);
    }

    st->content_h = y + st->scroll_y;
    st->content_w = total_w;
    uid_end();
}

static int mv_hit_collapsible(const MVState *st, int mx, int my) {
    if (!st || !st->is_steps_mode) return -1;
    POINT pt = {mx, my};
    for (int i = 0; i < st->nblocks; i++) {
        if (st->blocks[i].collapsible && PtInRect(&st->blocks[i].toggle_rc, pt)) return i;
    }
    return -1;
}

static LRESULT CALLBACK mv_proc(HWND win, UINT msg, WPARAM wp, LPARAM lp) {
    MVState *st = (MVState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    switch (msg) {
    case WM_CREATE:
        st = calloc(1, sizeof *st);
        if (!st) return -1;
        st->dpi = uid_window_dpi(win);
        st->zoom_pct = 100;
        st->hover_block = -1;
        SetWindowLongPtrW(win, GWLP_USERDATA, (LONG_PTR)st);
        return 0;
    case WM_ERASEBKGND:
        return 1;
    case WM_SIZE:
        if (st) { mv_update_scrollbars(win, st); InvalidateRect(win, NULL, FALSE); }
        return 0;
    case WM_MOUSEMOVE:
        if (st && st->is_steps_mode) {
            int hb = mv_hit_collapsible(st, GET_X_LPARAM(lp), GET_Y_LPARAM(lp));
            if (hb != st->hover_block) {
                st->hover_block = hb;
                InvalidateRect(win, NULL, FALSE);
            }
        }
        return 0;
    case WM_SETCURSOR:
        if (st && st->is_steps_mode && LOWORD(lp) == HTCLIENT) {
            POINT pt; GetCursorPos(&pt); ScreenToClient(win, &pt);
            if (mv_hit_collapsible(st, pt.x, pt.y) >= 0) {
                SetCursor(LoadCursor(NULL, IDC_HAND));
                return TRUE;
            }
        }
        break;
    case WM_LBUTTONUP:
        if (st && st->is_steps_mode) {
            int hb = mv_hit_collapsible(st, GET_X_LPARAM(lp), GET_Y_LPARAM(lp));
            if (hb >= 0) {
                st->blocks[hb].collapsed = !st->blocks[hb].collapsed;
                InvalidateRect(win, NULL, FALSE);
                return 0;
            }
        }
        return 0;
    case WM_PAINT: {
        PAINTSTRUCT ps;
        HDC dc = BeginPaint(win, &ps);
        RECT rc; GetClientRect(win, &rc);
        int W = rc.right, H = rc.bottom;
        if (W > 0 && H > 0 && st) {
            HDC mem = mv_ensure_backbuf(st, dc, W, H);
            if (mem) {
                mv_paint_content(win, mem, st, W, H);
                BitBlt(dc, 0, 0, W, H, mem, 0, 0, SRCCOPY);
            }
            mv_update_scrollbars(win, st);
        }
        EndPaint(win, &ps);
        return 0;
    }
    case WM_RBUTTONUP:
        if (st) {
            HMENU m = CreatePopupMenu();
            if (st->is_steps_mode) {
                int has_col = 0;
                for (int i = 0; i < st->nblocks; i++) if (st->blocks[i].collapsible) has_col = 1;
                AppendMenuW(m, MF_STRING | (st->raw_steps && st->raw_steps[0] ? 0 : MF_GRAYED), 10, L"复制完整推导步骤");
                if (has_col) {
                    AppendMenuW(m, MF_STRING, 11, L"展开全部验证详情");
                    AppendMenuW(m, MF_STRING, 12, L"收起全部验证详情");
                }
                AppendMenuW(m, MF_SEPARATOR, 0, NULL);
            } else {
                AppendMenuW(m, MF_STRING | (st->ntrees > 0 ? 0 : MF_GRAYED), 1, L"复制 LaTeX 公式");
                AppendMenuW(m, MF_STRING | (st->ntrees > 0 ? 0 : MF_GRAYED), 2, L"复制 Unicode 文本");
                AppendMenuW(m, MF_SEPARATOR, 0, NULL);
            }
            AppendMenuW(m, MF_STRING, 3, L"放大视图 (+15%)\tCtrl+滚轮");
            AppendMenuW(m, MF_STRING, 4, L"缩小视图 (-15%)\tCtrl+滚轮");
            AppendMenuW(m, MF_STRING | (st->zoom_pct == 100 ? MF_GRAYED : 0), 5, L"重置缩放 (100%)");
            POINT pt = {GET_X_LPARAM(lp), GET_Y_LPARAM(lp)};
            ClientToScreen(win, &pt);
            int sel = TrackPopupMenu(m, TPM_RETURNCMD | TPM_NONOTIFY, pt.x, pt.y, 0, win, NULL);
            DestroyMenu(m);
            if (sel == 1 && st->ntrees > 0) {
                char buf[8192] = {0};
                if (mtree_to_latex(&st->trees[0], 0, buf, sizeof buf)) mv_copy_u8(win, buf);
            } else if (sel == 2 && st->ntrees > 0) {
                char buf[8192] = {0};
                if (mtree_to_unicode(&st->trees[0], 0, buf, sizeof buf)) mv_copy_u8(win, buf);
            } else if (sel == 10 && st->raw_steps) {
                mv_copy_u8(win, st->raw_steps);
            } else if (sel == 11) {
                for (int i = 0; i < st->nblocks; i++) if (st->blocks[i].collapsible) st->blocks[i].collapsed = 0;
                InvalidateRect(win, NULL, FALSE);
            } else if (sel == 12) {
                for (int i = 0; i < st->nblocks; i++) if (st->blocks[i].collapsible) st->blocks[i].collapsed = 1;
                InvalidateRect(win, NULL, FALSE);
            } else if (sel == 3) {
                mathview_set_zoom(win, st->zoom_pct + 15);
            } else if (sel == 4) {
                mathview_set_zoom(win, st->zoom_pct - 15);
            } else if (sel == 5) {
                mathview_set_zoom(win, 100);
            }
        }
        return 0;
    case WM_MOUSEWHEEL:
        if (st) {
            int delta = GET_WHEEL_DELTA_WPARAM(wp);
            if (GetKeyState(VK_CONTROL) & 0x8000) {
                mathview_set_zoom(win, st->zoom_pct + (delta > 0 ? 10 : -10));
                return 0;
            }
            if (GetKeyState(VK_SHIFT) & 0x8000) {
                st->scroll_x -= delta / 2;
            } else {
                st->scroll_y -= delta / 2;
            }
            mv_update_scrollbars(win, st);
            InvalidateRect(win, NULL, FALSE);
        }
        return 0;
    case WM_VSCROLL:
        if (st) {
            SCROLLINFO si = {sizeof si, SIF_ALL, 0, 0, 0, 0, 0};
            GetScrollInfo(win, SB_VERT, &si);
            int pos = si.nPos;
            switch (LOWORD(wp)) {
            case SB_LINEUP: pos -= 34; break;
            case SB_LINEDOWN: pos += 34; break;
            case SB_PAGEUP: pos -= (int)si.nPage; break;
            case SB_PAGEDOWN: pos += (int)si.nPage; break;
            case SB_THUMBTRACK: pos = si.nTrackPos; break;
            }
            st->scroll_y = pos;
            mv_update_scrollbars(win, st);
            InvalidateRect(win, NULL, FALSE);
        }
        return 0;
    case WM_HSCROLL:
        if (st) {
            SCROLLINFO si = {sizeof si, SIF_ALL, 0, 0, 0, 0, 0};
            GetScrollInfo(win, SB_HORZ, &si);
            int pos = si.nPos;
            switch (LOWORD(wp)) {
            case SB_LINELEFT: pos -= 34; break;
            case SB_LINERIGHT: pos += 34; break;
            case SB_PAGELEFT: pos -= (int)si.nPage; break;
            case SB_PAGERIGHT: pos += (int)si.nPage; break;
            case SB_THUMBTRACK: pos = si.nTrackPos; break;
            }
            st->scroll_x = pos;
            mv_update_scrollbars(win, st);
            InvalidateRect(win, NULL, FALSE);
        }
        return 0;
    case WM_DESTROY:
        if (st) {
            mv_clear(st);
            mv_free_backbuf(st);
            free(st->mc_boxes);
            free(st->mc_px);
            free(st);
            SetWindowLongPtrW(win, GWLP_USERDATA, 0);
        }
        return 0;
    }
    return DefWindowProcW(win, msg, wp, lp);
}

int mathview_register(HINSTANCE inst) {
    WNDCLASSW wc = {0};
    wc.hInstance = inst;
    wc.lpszClassName = MATHVIEW_CLASS;
    wc.lpfnWndProc = mv_proc;
    wc.hCursor = LoadCursor(NULL, IDC_ARROW);
    wc.style = CS_HREDRAW | CS_VREDRAW;
    return RegisterClassW(&wc) != 0;
}

void mathview_set_math(HWND win, MVBadgeKind badge_kind, const char *badge_text,
                       const MTree *tree, const char *notes) {
    MVState *st = (MVState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    mv_clear(st);
    st->badge_kind = badge_kind;
    if (badge_text) snprintf(st->badge_text, sizeof st->badge_text, "%s", badge_text);
    if (tree && tree->root > 0) {
        st->trees = calloc(1, sizeof(MTree));
        if (st->trees) { mv_clone_tree(&st->trees[0], tree); st->ntrees = 1; }
    }
    if (notes && notes[0]) {
        st->notes = mv_strdup(notes);
    }
    InvalidateRect(win, NULL, FALSE);
}

void mathview_set_multi(HWND win, MVBadgeKind badge_kind, const char *badge_text,
                        const char *const *exprs, int count, const char *notes) {
    MVState *st = (MVState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    mv_clear(st);
    st->badge_kind = badge_kind;
    if (badge_text) snprintf(st->badge_text, sizeof st->badge_text, "%s", badge_text);
    if (exprs && count > 0) {
        st->trees = calloc((size_t)count, sizeof(MTree));
        if (st->trees) {
            for (int i = 0; i < count; i++) {
                mtree_init(&st->trees[st->ntrees]);
                if (mtree_parse(&st->trees[st->ntrees], exprs[i])) st->ntrees++;
                else mtree_free(&st->trees[st->ntrees]);
            }
        }
    }
    if (notes && notes[0]) {
        st->notes = mv_strdup(notes);
    }
    InvalidateRect(win, NULL, FALSE);
}

void mathview_set_text(HWND win, const char *title, const char *body, int is_error) {
    MVState *st = (MVState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    mv_clear(st);
    st->is_text_mode = 1;
    st->is_error = is_error;
    if (title) snprintf(st->title, sizeof st->title, "%s", title);
    if (body) st->notes = mv_strdup(body);
    InvalidateRect(win, NULL, FALSE);
}

void mathview_set_steps(HWND win, const char *steps_text) {
    MVState *st = (MVState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    mv_clear(st);
    st->is_steps_mode = 1;
    if (steps_text && steps_text[0]) {
        st->raw_steps = mv_strdup(steps_text);
        mv_parse_steps_doc(st, steps_text);
    }
    InvalidateRect(win, NULL, FALSE);
}

void mathview_set_stats(HWND win, const StatsReport *sr, int show_exact) {
    MVState *st = (MVState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    mv_clear(st);
    if (sr && sr->valid) {
        st->is_stats_mode = 1;
        st->stats_data = *sr;
        st->stats_exact = show_exact ? 1 : 0;
    }
    InvalidateRect(win, NULL, FALSE);
}

void mathview_set_prob_gauge(HWND win, int enabled, double prob_val) {
    MVState *st = (MVState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    st->has_prob_gauge = enabled ? 1 : 0;
    st->prob_val = prob_val;
    InvalidateRect(win, NULL, FALSE);
}

int mathview_get_latex(HWND win, char *buf, size_t cap) {
    MVState *st = (MVState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st || st->ntrees <= 0 || !buf || cap < 2) return 0;
    return mtree_to_latex(&st->trees[0], 0, buf, cap);
}

void mathview_set_dpi(HWND win, int dpi) {
    MVState *st = (MVState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (st && dpi > 0) { st->dpi = dpi; InvalidateRect(win, NULL, FALSE); }
}

void mathview_set_zoom(HWND win, int pct) {
    MVState *st = (MVState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    if (!st) return;
    if (pct < 70) pct = 70;
    if (pct > 160) pct = 160;
    if (st->zoom_pct != pct) { st->zoom_pct = pct; InvalidateRect(win, NULL, FALSE); }
}

int mathview_get_zoom(HWND win) {
    MVState *st = (MVState *)GetWindowLongPtrW(win, GWLP_USERDATA);
    return st ? st->zoom_pct : 100;
}
