#ifndef UI_H
#define UI_H
#include <windows.h>
#include "work.h"
#include "ui_draw.h"

#define IDI_APPICON 101

/* Legacy color macros mapped dynamically onto current Studio Theme */
#define BG     ST_BG
#define WHITE  ST_CARD
#define INK    ST_INK
#define MUTED  ST_MUTED
#define TEAL   ST_ACCENT
#define EDGE   ST_BORDER
#define WARN   ST_WARN_FG

#define GRAPH_CLASS L"ShinkouMathDeskChart"
#define WM_ACCEL (WM_APP+5)

extern HFONT normal, smallfont, heading, mono;

void fill(HDC dc, int x, int y, int w, int h, COLORREF color);
void label(HDC dc, int x, int y, int w, int h, const char *s, HFONT font, COLORREF color, UINT style);
LRESULT CALLBACK graph_proc(HWND hwnd, UINT msg, WPARAM wp, LPARAM lp);
void graph_set(HWND win, const Plot *p);
void graph_set_dpi(HWND win, int dpi);
void graph_refresh_theme(HWND win);
enum GraphAction { RESET_VIEW, FIT_Y, ZOOM_IN, ZOOM_OUT, COPY_PICTURE };
void graph_action(HWND win, int action);

#endif
