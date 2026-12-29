#ifndef MD_STATCHART_H
#define MD_STATCHART_H
#include <windows.h>
#include "work.h"

#define STATCHART_CLASS L"ShinkouStatChart"

int  statchart_register(HINSTANCE inst);
void statchart_set_data(HWND win, const StatsReport *sr);
void statchart_set_dpi(HWND win, int dpi);
void statchart_refresh_theme(HWND win);

#endif
