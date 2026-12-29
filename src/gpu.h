#ifndef CALC_GPU_H
#define CALC_GPU_H
#include <windows.h>

/* Single UI thread. A successful begin must be paired with end before
   using the same HDC for GDI. Repaint via GDI on either failure. */
int gpu_begin(HDC dc, int width, int height, COLORREF background);
int gpu_end(void);
void gpu_line(float x0, float y0, float x1, float y1, COLORREF color, float width);
void gpu_close(void);
#endif
